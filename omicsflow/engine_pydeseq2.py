"""Differential expression engine: PyDESeq2 (default engine, no Docker needed).

The engine is borrowed, not reimplemented: this module only prepares the inputs, calls
:class:`pydeseq2.dds.DeseqDataSet` / :class:`pydeseq2.ds.DeseqStats`, and writes the result in
the project's standard columns so that the delivery and report layers do not care which
engine produced it.
"""

from __future__ import annotations

import csv
from .errors import OmicsFlowError, Severity

import json
import platform
import time
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from . import __version__
from .inputs import design_formula
from .plots import LFC_THRESHOLD, ma_plot, pca_plot, sample_distance_plot, top_genes_heatmap, volcano_plot

STANDARD_COLUMNS = ["gene_id", "gene_name", "baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]


class EngineError(OmicsFlowError, RuntimeError):
    """Raised when the inputs cannot be handed to PyDESeq2 as they are."""

    code = "E_ENGINE"
    severity = Severity.NEEDS_HUMAN
    hint = "检查计数矩阵 / 样本表 / 对比定义；omicsflow validate 能提前发现大多数问题"


# ----------------------------------------------------------------------
# loading
# ----------------------------------------------------------------------
def _reject_duplicate_columns(path: str | Path, sep: str = "\t") -> None:
    try:
        with open(path, encoding="utf-8", newline="") as handle:
            header = next(csv.reader(handle, delimiter=sep), [])
    except (UnicodeDecodeError, OSError) as exc:
        raise EngineError(f"{Path(path).name} 读取失败：{exc}") from exc
    seen: set[str] = set()
    duplicated: list[str] = []
    for name in header:
        if name in seen and name not in duplicated:
            duplicated.append(name)
        seen.add(name)
    if duplicated:
        raise EngineError(f"{Path(path).name} 列名重复：{', '.join(duplicated)}（pandas 会静默改名，必须拒绝）")


def _read_tsv(path: str | Path, label: str) -> pd.DataFrame:
    path = Path(path)
    try:
        return pd.read_csv(path, sep="\t")
    except FileNotFoundError as exc:
        raise EngineError(f"{label} 不存在：{path}", code="E_FILE_MISSING") from exc
    except (pd.errors.EmptyDataError, pd.errors.ParserError, UnicodeDecodeError, ValueError, OSError) as exc:
        raise EngineError(f"{label} 读取失败（空文件/格式损坏/编码错误）：{exc}") from exc


def load_counts(path: str | Path) -> tuple[pd.DataFrame, pd.Series]:
    """Read a gene x sample count matrix. Returns ``(counts, gene_names)``."""
    frame = _read_tsv(path, "计数矩阵")
    _reject_duplicate_columns(path)
    if frame.shape[1] < 3:
        raise EngineError(f"{Path(path).name} 至少需要基因 ID 列、基因名列和 1 个样本列")
    if frame.shape[0] == 0:
        raise EngineError(f"{Path(path).name} 没有基因行")
    id_column = "gene_id" if "gene_id" in frame.columns else frame.columns[0]
    name_column = "gene_name" if "gene_name" in frame.columns else None
    frame = frame.set_index(id_column)
    frame.index = frame.index.astype(str)
    if frame.index.duplicated().any():
        duplicated = frame.index[frame.index.duplicated()].unique()[:3]
        raise EngineError(f"基因 ID 重复：{', '.join(map(str, duplicated))}")
    if name_column:
        names = frame[name_column].astype(str)
        counts = frame.drop(columns=[name_column])
    else:
        names = pd.Series(frame.index, index=frame.index, name="gene_name")
        counts = frame
    if counts.shape[1] == 0:
        raise EngineError(f"{Path(path).name} 没有样本列")
    try:
        counts = counts.apply(pd.to_numeric, errors="raise")
    except (ValueError, TypeError) as exc:
        raise EngineError(f"{Path(path).name} 含非数值计数：{exc}") from exc
    values = counts.to_numpy(dtype=float)
    if not np.isfinite(values).all():
        raise EngineError(f"{Path(path).name} 含 NaN 或无穷值")
    if (values < 0).any():
        raise EngineError(f"{Path(path).name} 含负计数")
    return counts, names


def load_observations(path: str | Path) -> pd.DataFrame:
    """Read ``observations.tsv`` and index it by sample ID (first column named ``sample``)."""
    frame = _read_tsv(path, "样本表")
    _reject_duplicate_columns(path)
    if frame.shape[1] < 1:
        raise EngineError("observations.tsv 至少需要一列")
    if frame.shape[0] == 0:
        raise EngineError("observations.tsv 没有样本行")
    id_column = "sample" if "sample" in frame.columns else frame.columns[0]
    frame = frame.set_index(id_column)
    if frame.index.isna().any():
        raise EngineError("observations.tsv 含空样本 ID")
    frame.index = frame.index.astype(str)
    if frame.index.duplicated().any():
        raise EngineError("observations.tsv 里样本 ID 重复（应已在输入层去重）")
    return frame


def load_contrasts(path: str | Path) -> list[dict]:
    """Read a contrasts file in the nf-core/differentialabundance shape."""
    path = Path(path)
    try:
        text = path.read_text(encoding="utf-8")
    except FileNotFoundError as exc:
        raise EngineError(f"对比文件不存在：{path}", code="E_FILE_MISSING") from exc
    except (UnicodeDecodeError, OSError) as exc:
        raise EngineError(f"对比文件读取失败：{exc}") from exc
    try:
        data = yaml.safe_load(text) or {}
    except yaml.YAMLError as exc:
        raise EngineError(f"对比文件不是合法 YAML：{exc}") from exc
    contrasts = data.get("contrasts") if isinstance(data, dict) else data
    if not contrasts:
        raise EngineError(f"{path.name} 里没有 contrasts")
    if not isinstance(contrasts, list):
        raise EngineError(f"{path.name} 里 contrasts 必须是列表")
    parsed = []
    for entry in contrasts:
        if not isinstance(entry, dict):
            raise EngineError(f"对比条目必须是对象，收到：{type(entry).__name__}")
        comparison = entry.get("comparison")
        if not (isinstance(comparison, list) and len(comparison) == 3
                and all(isinstance(x, (str, int, float)) and not isinstance(x, bool) for x in comparison)):
            raise EngineError(f"对比 {entry.get('id')} 的 comparison 必须是 [variable, reference, target]")
        blocking = entry.get("blocking_factors", [])
        if blocking is None:
            blocking = []
        if isinstance(blocking, str):
            blocking = [blocking]
        if not isinstance(blocking, list):
            raise EngineError(f"对比 {entry.get('id')} 的 blocking_factors 必须是列表")
        parsed.append({
            "id": str(entry.get("id") or f"{comparison[0]}_{comparison[1]}_{comparison[2]}"),
            "variable": str(comparison[0]),
            "reference": str(comparison[1]),
            "target": str(comparison[2]),
            "blocking_factors": [str(b) for b in blocking],
        })
    return parsed


# ----------------------------------------------------------------------
# engine
# ----------------------------------------------------------------------
def _standardise(results: pd.DataFrame, names: pd.Series) -> pd.DataFrame:
    frame = results.copy()
    frame.index = frame.index.astype(str)
    frame.index.name = "gene_id"
    frame["gene_name"] = names.reindex(frame.index).astype(str).to_numpy()
    missing = [c for c in STANDARD_COLUMNS if c not in frame.columns and c != "gene_id"]
    if missing:
        raise EngineError(f"引擎结果缺少标准列：{', '.join(missing)}")
    frame = frame.reset_index()[STANDARD_COLUMNS]
    frame = frame.sort_values("padj", na_position="last", kind="stable")
    return frame


def run_differential(counts_path: str | Path, observations_path: str | Path, contrasts_path: str | Path,
                     outdir: str | Path, alpha: float = 0.1, n_cpus: int = 4,
                     quiet: bool = True, round_counts: bool = True,
                     reproducible: bool = False) -> dict:
    """Run PyDESeq2 for every contrast and write the standard outputs into ``outdir``.

    ``reproducible=True`` (used by ``omicsflow project run``) writes ``0.0`` for every timing
    field so that two runs with the same inputs produce byte-identical ``engine.json``.
    """
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    import pydeseq2

    outdir = Path(outdir)
    (outdir / "differential").mkdir(parents=True, exist_ok=True)
    (outdir / "plots").mkdir(parents=True, exist_ok=True)
    timings: dict[str, float] = {}
    started = time.time()

    # ---- inputs ----------------------------------------------------
    counts, names = load_counts(counts_path)
    observations = load_observations(observations_path)
    contrasts = load_contrasts(contrasts_path)

    missing = [s for s in observations.index if s not in counts.columns]
    if missing:
        raise EngineError(f"计数矩阵缺少样本列：{', '.join(missing)}")
    counts = counts.loc[:, list(observations.index)]
    values = counts.to_numpy(dtype=float)
    if not np.all(np.isfinite(values)) or (values < 0).any():
        raise EngineError("计数矩阵里有负数或非数值")
    non_integer = int((~np.isclose(values, np.round(values))).sum())
    if non_integer:
        if not round_counts:
            raise EngineError("计数矩阵必须是非负整数（DESeq2 的要求）；"
                              "请给原始 counts，或允许取整（--round-counts）")
        # nf-core's deseq2/differential module feeds `round(count.table)` to DESeq2, so the same
        # is done here for length-scaled matrices.
        counts = counts.round().astype(int)
    else:
        counts = counts.astype(int)

    metadata = observations.copy()
    for column in metadata.columns:
        metadata[column] = metadata[column].astype(str)
    sample_counts = counts.T  # samples x genes
    timings["load"] = 0.0 if reproducible else round(time.time() - started, 2)

    # ---- fit one model per distinct design --------------------------
    fitted: dict[str, object] = {}
    formulas: dict[str, str] = {}
    fit_started = time.time()
    for contrast in contrasts:
        for column in [contrast["variable"], *contrast["blocking_factors"]]:
            if column not in metadata.columns:
                raise EngineError(f"对比 {contrast['id']} 用到的列 {column} 不在 observations.tsv 里")
        for level in (contrast["reference"], contrast["target"]):
            if level not in set(metadata[contrast["variable"]]):
                raise EngineError(f"对比 {contrast['id']} 的水平 {level} 不在 observations.tsv 里")
        formula = design_formula(contrast["variable"], contrast["blocking_factors"])
        formulas[contrast["id"]] = formula
        if formula in fitted:
            continue
        dds = DeseqDataSet(counts=sample_counts, metadata=metadata, design=formula,
                           refit_cooks=True, n_cpus=n_cpus, quiet=quiet)
        dds.deseq2()
        fitted[formula] = dds
    timings["fit"] = 0.0 if reproducible else round(time.time() - fit_started, 2)

    # ---- statistics, standard tables, per-contrast figures ----------
    stats_started = time.time()
    first_dds = next(iter(fitted.values()))
    first_dds.vst()
    vst = pd.DataFrame(np.asarray(first_dds.layers["vst_counts"]),
                       index=first_dds.obs_names, columns=first_dds.var_names)
    normed = pd.DataFrame(np.asarray(first_dds.layers["normed_counts"]),
                          index=first_dds.obs_names, columns=first_dds.var_names).T
    vst.T.to_csv(outdir / "vst_counts.tsv", sep="\t", index_label="gene_id")
    normed.to_csv(outdir / "normalised_counts.tsv", sep="\t", index_label="gene_id")

    group_column = contrasts[0]["variable"]
    groups = metadata[group_column]
    figures = {
        "pca": pca_plot(vst, groups, outdir / "plots" / "pca.png").replace(str(outdir) + "/", ""),
        "sample_distance": sample_distance_plot(vst, outdir / "plots" / "sample_distance.png")
        .replace(str(outdir) + "/", ""),
    }

    summaries = []
    for contrast in contrasts:
        dds = fitted[formulas[contrast["id"]]]
        contrast_started = time.time()
        stats = DeseqStats(dds, contrast=[contrast["variable"], contrast["target"], contrast["reference"]],
                           alpha=alpha, quiet=quiet, n_cpus=n_cpus)
        stats.summary()
        table = _standardise(stats.results_df, names)
        path = outdir / "differential" / f"{contrast['id']}.tsv"
        table.to_csv(path, sep="\t", index=False)

        significant = table["padj"].fillna(1.0) < alpha
        fc_pass = table["log2FoldChange"].fillna(0.0).abs() >= LFC_THRESHOLD
        title = f"{contrast['target']} vs {contrast['reference']}"
        volcano = volcano_plot(table, outdir / "plots" / f"{contrast['id']}_volcano.png",
                               alpha=alpha, lfc_threshold=LFC_THRESHOLD, title=title)
        ma = ma_plot(table, outdir / "plots" / f"{contrast['id']}_ma.png", alpha=alpha,
                     lfc_threshold=LFC_THRESHOLD, title=title)
        heatmap = top_genes_heatmap(
            vst.T, table, groups, outdir / "plots" / f"{contrast['id']}_top_genes_heatmap.png",
            level_order=[contrast["reference"], contrast["target"]], title=title)
        summaries.append({
            **contrast,
            "design": formulas[contrast["id"]],
            "n_significant": int(significant.sum()),
            "n_up": int((significant & (table["log2FoldChange"] > 0)).sum()),
            "n_down": int((significant & (table["log2FoldChange"] < 0)).sum()),
            "n_both_thresholds": int((significant & fc_pass).sum()),
            "n_up_both": int((significant & fc_pass & (table["log2FoldChange"] > 0)).sum()),
            "n_down_both": int((significant & fc_pass & (table["log2FoldChange"] < 0)).sum()),
            "n_tested": int(table["padj"].notna().sum()),
            "table": f"differential/{contrast['id']}.tsv",
            "volcano": volcano.replace(str(outdir) + "/", ""),
            "ma": ma.replace(str(outdir) + "/", ""),
            "heatmap": heatmap.replace(str(outdir) + "/", "") if heatmap else None,
            "seconds": 0.0 if reproducible else round(time.time() - contrast_started, 2),
        })
    timings["stats_and_plots"] = 0.0 if reproducible else round(time.time() - stats_started, 2)
    timings["total"] = 0.0 if reproducible else round(time.time() - started, 2)

    info = {
        "engine": "pydeseq2",
        "engine_version": pydeseq2.__version__,
        "omicsflow_version": __version__,
        "python": platform.python_version(),
        "alpha": alpha,
        "lfc_threshold": LFC_THRESHOLD,
        "counts_rounded": non_integer > 0,
        "non_integer_cells": non_integer,
        "n_genes": int(counts.shape[0]),
        "n_samples": int(counts.shape[1]),
        "samples": list(observations.index),
        "inputs": {"counts": Path(counts_path).name, "observations": Path(observations_path).name,
                   "contrasts": Path(contrasts_path).name},
        "tables": {"normalised_counts": "normalised_counts.tsv", "vst_counts": "vst_counts.tsv"},
        "figures": figures,
        "contrasts": summaries,
        "timings": timings,
    }
    (outdir / "engine.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n",
                                        encoding="utf-8")
    return info


def cmd_differential(args) -> int:
    if getattr(args, "engine", "pydeseq2") != "pydeseq2":
        print("[differential] 引擎 da（nf-core/differentialabundance）需要 Docker，"
              "本轮未启用（见 docs/ROADMAP.md）；请用 --engine pydeseq2。")
        return 2
    info = run_differential(args.counts, args.observations, args.contrasts, args.out,
                            alpha=getattr(args, "alpha", 0.1))
    print(f"[differential] 引擎 PyDESeq2 {info['engine_version']}；"
          f"{info['n_genes']} 个基因 × {info['n_samples']} 个样本；"
          f"总耗时 {info['timings']['total']} 秒")
    for contrast in info["contrasts"]:
        print(f"  {contrast['id']}：{contrast['target']} vs {contrast['reference']}，"
              f"显著 {contrast['n_significant']}（上调 {contrast['n_up']} / 下调 {contrast['n_down']}），"
              f"padj 非空 {contrast['n_tested']}，{contrast['seconds']} 秒")
    print(f"  结果表：{args.out}/differential/；图：{args.out}/plots/")
    return 0
