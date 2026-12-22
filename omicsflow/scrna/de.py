"""Pseudobulk differential expression (sample x cell type -> DESeq2 via PyDESeq2).

Pre-registered rule: when biological replicates exist, between-group DE is only tested on
pseudobulk aggregates (one count vector per sample x cell type) using a negative-binomial
model (PyDESeq2); single-cell Wilcoxon is never used as a biological replicate test.
Cell types with fewer than 3 samples per group are not tested (reported descriptively).
"""

from __future__ import annotations

import re
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from .common import ScrnaError, bh_adjust, set_seeds

DE_MIN_CELLS_PER_SAMPLE = 10
MIN_REPLICATES_PER_GROUP = 3
ALPHA = 0.05


def _safe_name(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(text))


def _aggregate_pseudobulk(adata, cell_types: np.ndarray) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Sum raw counts by (sample, cell_type); returns (genes x pseudosamples, metadata)."""
    counts = adata.layers["counts"]
    counts = sp.csr_matrix(counts) if not sp.issparse(counts) else counts.tocsr()
    samples = adata.obs["sample"].astype(str).to_numpy()
    genes = adata.var_names.astype(str).to_numpy()
    bufs = []
    meta_rows = []
    for sample in sorted(np.unique(samples)):
        for ct in sorted(np.unique(cell_types)):
            mask = (samples == sample) & (cell_types == ct)
            n_cells = int(mask.sum())
            if n_cells == 0:
                continue
            summed = np.asarray(counts[mask].sum(axis=0)).ravel()
            name = f"{_safe_name(sample)}__{_safe_name(ct)}"
            bufs.append(pd.Series(summed, index=genes, name=name))
            meta_rows.append({"pseudosample": name, "sample": sample, "cell_type": ct, "n_cells": n_cells})
    if not bufs:
        return pd.DataFrame(), pd.DataFrame()
    mat = pd.concat(bufs, axis=1)
    return mat, pd.DataFrame(meta_rows)


def _run_pydeseq2(counts_gene_by_sample: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                  batch_col: str | None, reference: str, target: str) -> pd.DataFrame | None:
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    trials = []
    if batch_col:
        trials.append(f"~{batch_col}+{group_col}")
    trials.append(f"~{group_col}")
    last_error = None
    for design in trials:
        try:
            sample_meta = meta.set_index("pseudosample")[[c for c in (batch_col, group_col) if c]].copy()
            for c in sample_meta.columns:
                sample_meta[c] = sample_meta[c].astype(str)
            dds = DeseqDataSet(counts=counts_gene_by_sample.T.astype(int), metadata=sample_meta,
                               design=design, refit_cooks=True, n_cpus=1, quiet=True)
            dds.deseq2()
            stat = DeseqStats(dds, contrast=[group_col, target, reference], alpha=ALPHA,
                              quiet=True, n_cpus=1)
            stat.summary()
            res = stat.results_df.reset_index().rename(columns={"index": "gene"})
            res.attrs["design"] = design
            return res
        except Exception as exc:  # noqa: BLE001
            last_error = exc
            continue
    if last_error is not None:
        raise last_error
    return None


def _run_r_deseq2(counts_gene_by_sample: pd.DataFrame, meta: pd.DataFrame, group_col: str,
                  batch_col: str | None, reference: str, target: str) -> pd.DataFrame | None:
    """Fallback: independent R DESeq2 script (scripts/scrna/pseudobulk_deseq2.R)."""
    root = Path(__file__).resolve().parents[2]
    script = root / "scripts" / "scrna" / "pseudobulk_deseq2.R"
    if not script.is_file():
        return None
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        counts_path = tmp / "counts.tsv"
        meta_path = tmp / "meta.tsv"
        out_path = tmp / "result.tsv"
        counts_gene_by_sample.to_csv(counts_path, sep="\t", index_label="gene")
        meta.to_csv(meta_path, sep="\t", index=False)
        design = f"~{batch_col}+{group_col}" if batch_col else f"~{group_col}"
        cmd = ["Rscript", str(script), "--counts", str(counts_path), "--meta", str(meta_path),
               "--out", str(out_path), "--group", group_col, "--reference", reference,
               "--target", target, "--design", design]
        proc = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
        if proc.returncode != 0 or not out_path.is_file():
            return None
        res = pd.read_csv(out_path, sep="\t")
        res.attrs["design"] = design
        return res


def run_pseudobulk_de(
    adata,
    cell_types: pd.Series,
    group_col: str | None,
    batch_col: str | None,
    reference: str | None = None,
    target: str | None = None,
    seed: int = 123,
    min_cells_per_sample: int = DE_MIN_CELLS_PER_SAMPLE,
    alpha: float = ALPHA,
) -> tuple[dict, dict]:
    """Aggregate pseudobulk and test one contrast (or all vs the first level).

    Returns (tables, info).
    """
    set_seeds(seed)
    warnings: list[dict] = []
    cell_types = pd.Series(cell_types, index=adata.obs_names).astype(str)

    columns = ["cell_type", "gene", "log2FoldChange", "pvalue", "padj", "direction", "contrast",
               "baseMean", "stat"]
    empty = pd.DataFrame(columns=columns)
    summary_cols = ["cell_type", "contrast", "n_samples_ref", "n_samples_target", "n_cells",
                    "tested", "reason", "design", "n_genes_tested", "n_significant", "n_up", "n_down"]
    info: dict = {
        "tested": False, "alpha": alpha, "min_cells_per_sample": int(min_cells_per_sample),
        "min_replicates_per_group": MIN_REPLICATES_PER_GROUP, "contrasts": [],
        "warnings": warnings,
        "method": "pseudobulk (sample x cell_type sum of raw counts) -> DESeq2 (PyDESeq2)",
    }
    tables: dict = {"pseudobulk_de": empty, "pseudobulk_summary": pd.DataFrame(columns=summary_cols),
                    "pseudobulk_counts": pd.DataFrame()}

    # aggregate regardless (useful even when no test is possible)
    pb_counts, pb_meta = _aggregate_pseudobulk(adata, cell_types.to_numpy())
    tables["pseudobulk_counts"] = pb_counts

    if group_col is None or group_col not in adata.obs.columns:
        info["reason"] = "no group column; descriptive markers only, no between-group DE test"
        warnings.append({
            "code": "W_NO_BIOLOGICAL_REPLICATES", "level": "yellow",
            "zh": "未指定分组列或无生物重复：未做组间显著性检验，仅展示描述性 marker/差异排序。",
            "en": "No group column or no biological replicates: no between-group significance test; descriptive markers only.",
        })
        summary = pd.DataFrame([{k: None for k in summary_cols}])
        summary.loc[0, ["cell_type", "tested", "reason"]] = ["all", False, info["reason"]]
        tables["pseudobulk_summary"] = summary
        return tables, info

    samples = adata.obs["sample"].astype(str)
    groups = adata.obs[group_col].astype(str)
    sample_group = groups.groupby(samples).agg(lambda s: s.iloc[0])
    levels = sorted(sample_group.unique())
    if reference is None or target is None:
        if len(levels) == 2:
            reference, target = levels[0], levels[1]
        elif len(levels) > 2:
            reference = levels[0]
            targets = levels[1:]
        else:
            reference = levels[0]
            target = levels[0]
    else:
        targets = [target]
    if reference not in levels or target not in levels:
        raise ScrnaError(
            f"reference/target 不在分组水平中：reference={reference!r}, target={target!r}, levels={levels}",
            code="E_SCRNA_DESIGN", hint="用 --reference/--target 指定分组列中已有的水平",
        )
    if reference == target and len(levels) > 2:
        targets = [lv for lv in levels if lv != reference]
    else:
        targets = [target]

    n_samples_total = int(samples.nunique())
    if n_samples_total < 2:
        info["reason"] = (f"single sample ({n_samples_total}); no biological replicates, "
                          "no between-group significance test")
        warnings.append({
            "code": "W_NO_BIOLOGICAL_REPLICATES", "level": "yellow",
            "zh": f"仅 1 个样本（样本数={n_samples_total}），无生物重复：未做组间显著性检验，仅展示描述性 marker/差异排序。",
            "en": f"Single sample ({n_samples_total}); no biological replicates: no between-group significance test, descriptive markers only.",
        })
        summary = pd.DataFrame([{k: None for k in summary_cols}])
        summary.loc[0, ["cell_type", "tested", "reason"]] = ["all", False, info["reason"]]
        tables["pseudobulk_summary"] = summary
        return tables, info

    # determine batch covariate (only when it is not identical to sample? donor can equal sample -> paired)
    batch_use = None
    if batch_col and batch_col in adata.obs.columns:
        sb = adata.obs.groupby(samples)[batch_col].agg(lambda s: s.iloc[0])
        if sb.nunique() >= 2 and sb.nunique() <= max(2, n_samples_total - 2):
            batch_use = batch_col

    de_parts = []
    summary_rows = []
    contrast_strings = []
    for target_lv in targets:
        contrast_name = f"{target_lv}_vs_{reference}"
        contrast_strings.append(contrast_name)
        # filter pseudosamples with enough cells
        keep_meta = pb_meta[pb_meta["n_cells"] >= min_cells_per_sample].copy()
        keep_meta["group"] = keep_meta["sample"].map(sample_group).astype(str)
        if batch_use is not None:
            map_batch = adata.obs.groupby(samples)[batch_use].agg(lambda s: s.iloc[0])
            keep_meta["batch"] = keep_meta["sample"].map(map_batch).astype(str)
        for ct in sorted(np.unique(cell_types)):
            if ct in ("未注释", "Unannotated"):
                continue
            sub_meta = keep_meta[(keep_meta["cell_type"] == ct) &
                                 (keep_meta["group"].isin([reference, target_lv]))].copy()
            n_ref = int(sub_meta.loc[sub_meta["group"] == reference, "sample"].nunique())
            n_tgt = int(sub_meta.loc[sub_meta["group"] == target_lv, "sample"].nunique())
            n_cells_ct = int((cell_types == ct).sum())
            tested = bool(n_ref >= MIN_REPLICATES_PER_GROUP and n_tgt >= MIN_REPLICATES_PER_GROUP
                          and len(sub_meta) >= 2)
            reason = ""
            if not tested:
                reason = (f"insufficient replicates after filtering (reference={n_ref}, "
                          f"{target_lv}={n_tgt}; need >= {MIN_REPLICATES_PER_GROUP} per group and >= {min_cells_per_sample} cells/pseudosample)")
                warnings.append({
                    "code": "W_LOW_REPLICATES", "level": "yellow",
                    "zh": f"细胞类型 {ct} 在对比 {contrast_name} 中每组重复不足（{reference}={n_ref}, {target_lv}={n_tgt}），未做显著性检验。",
                    "en": f"Cell type {ct}, contrast {contrast_name}: fewer than {MIN_REPLICATES_PER_GROUP} replicates per group (reference={n_ref}, {target_lv}={n_tgt}); no test performed.",
                })
                summary_rows.append({
                    "cell_type": ct, "contrast": contrast_name, "n_samples_ref": n_ref,
                    "n_samples_target": n_tgt, "n_cells": n_cells_ct, "tested": False,
                    "reason": reason, "design": None, "n_genes_tested": 0,
                    "n_significant": 0, "n_up": 0, "n_down": 0,
                })
                continue
            counts_sub = pb_counts[sub_meta["pseudosample"].tolist()]
            # drop genes with zero counts in all selected pseudosamples
            counts_sub = counts_sub[(counts_sub.sum(axis=1) > 0)]
            design_desc = None
            res = None
            try:
                res = _run_pydeseq2(counts_sub, sub_meta, "group", "batch" if batch_use else None,
                                    reference, target_lv)
            except Exception as exc:  # noqa: BLE001
                warnings.append({
                    "code": "W_PYDESEQ2_FALLBACK", "level": "yellow",
                    "zh": f"PyDESeq2 在 {ct}/{contrast_name} 失败（{type(exc).__name__}），尝试 R DESeq2 回退。",
                    "en": f"PyDESeq2 failed for {ct}/{contrast_name} ({type(exc).__name__}); trying R DESeq2 fallback.",
                })
                try:
                    res = _run_r_deseq2(counts_sub, sub_meta, "group", "batch" if batch_use else None,
                                        reference, target_lv)
                except Exception as exc2:  # noqa: BLE001
                    res = None
                    warnings.append({
                        "code": "W_DE_FAILED", "level": "red",
                        "zh": f"伪批量差异检验失败（{ct}/{contrast_name}）：{type(exc2).__name__}。",
                        "en": f"Pseudobulk DE failed ({ct}/{contrast_name}): {type(exc2).__name__}.",
                    })
            if res is None or res.empty:
                summary_rows.append({
                    "cell_type": ct, "contrast": contrast_name, "n_samples_ref": n_ref,
                    "n_samples_target": n_tgt, "n_cells": n_cells_ct, "tested": False,
                    "reason": "model failed; see warnings", "design": None, "n_genes_tested": 0,
                    "n_significant": 0, "n_up": 0, "n_down": 0,
                })
                continue
            design_desc = res.attrs.get("design")
            res = res.copy()
            res["padj"] = pd.to_numeric(res.get("padj"), errors="coerce")
            res["pvalue"] = pd.to_numeric(res.get("pvalue"), errors="coerce")
            res["log2FoldChange"] = pd.to_numeric(res.get("log2FoldChange"), errors="coerce")
            sig = res["padj"] < alpha
            direction = np.where(sig & (res["log2FoldChange"] > 0), "up",
                                 np.where(sig & (res["log2FoldChange"] < 0), "down", "ns"))
            part = pd.DataFrame({
                "cell_type": ct,
                "gene": res["gene"].astype(str),
                "log2FoldChange": res["log2FoldChange"],
                "pvalue": res["pvalue"],
                "padj": res["padj"],
                "direction": direction,
                "contrast": contrast_name,
                "baseMean": pd.to_numeric(res.get("baseMean"), errors="coerce"),
                "stat": pd.to_numeric(res.get("stat"), errors="coerce"),
            })
            de_parts.append(part)
            summary_rows.append({
                "cell_type": ct, "contrast": contrast_name, "n_samples_ref": n_ref,
                "n_samples_target": n_tgt, "n_cells": n_cells_ct, "tested": True,
                "reason": "", "design": design_desc, "n_genes_tested": int(len(part)),
                "n_significant": int((part["direction"] != "ns").sum()),
                "n_up": int((part["direction"] == "up").sum()),
                "n_down": int((part["direction"] == "down").sum()),
            })
    de_table = pd.concat(de_parts, ignore_index=True) if de_parts else empty
    summary_table = pd.DataFrame(summary_rows, columns=summary_cols)
    info["contrasts"] = contrast_strings
    info["tested"] = bool(summary_table["tested"].any()) if len(summary_table) else False
    info["tested_cell_types"] = int(summary_table["tested"].sum()) if len(summary_table) else 0
    info["n_significant_total"] = int(summary_table["n_significant"].sum()) if len(summary_table) else 0
    info["design"] = ("~batch+group (paired)" if batch_use else "~group")
    tables["pseudobulk_de"] = de_table
    tables["pseudobulk_summary"] = summary_table
    return tables, info