"""Engine consistency check (OP 2.3): PyDESeq2 vs R DESeq2 vs R edgeR on the same data.

Thresholds are pre-registered in ``docs/CONSISTENCY_RULES.md`` (written before this module) and
live in :data:`PAIR_RULES`. The R engines are invoked as independent local tools through
``Rscript scripts/consistency/run_engine.R``; their code is not part of OmicsFlow.
"""

from __future__ import annotations

import json
import math
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr

from .errors import OmicsFlowError, Severity

CONSISTENCY_SCHEMA = "omicsflow.consistency/1"
R_SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "consistency" / "run_engine.R"

# Pre-registered in docs/CONSISTENCY_RULES.md - do not tune per dataset.
PAIR_RULES = {
    "pydeseq2__deseq2": {"common_frac": 0.95, "lfc_spearman": 0.95, "lfc_pearson": 0.90,
                         "padj_spearman": 0.90, "jaccard": 0.60, "overlap": 0.60, "direction": 0.95},
    "pydeseq2__edger": {"common_frac": 0.95, "lfc_spearman": 0.90, "lfc_pearson": 0.85,
                        "padj_spearman": 0.80, "jaccard": 0.40, "overlap": 0.50, "direction": 0.90},
    "deseq2__edger": {"common_frac": 0.80, "lfc_spearman": 0.90, "lfc_pearson": 0.85,
                      "padj_spearman": 0.80, "jaccard": 0.40, "overlap": 0.50, "direction": 0.90},
}
PAIRS = [("pydeseq2", "deseq2"), ("pydeseq2", "edger"), ("deseq2", "edger")]
SIG_METRICS = ("jaccard", "overlap", "direction")
ENGINE_LABELS = {"pydeseq2": "PyDESeq2", "deseq2": "DESeq2", "edger": "edgeR"}


class ConsistencyError(OmicsFlowError, RuntimeError):
    """Raised when the consistency comparison cannot run (missing Rscript, R failure, ...)."""

    code = "E_CONSISTENCY"
    severity = Severity.NEEDS_HUMAN
    hint = "确认本机有 Rscript 且装有 DESeq2 与 edgeR（只用于对照，不随 OmicsFlow 分发）"


def _finite(value) -> float | None:
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return value if math.isfinite(value) else None


def _read_table(path: str | Path) -> pd.DataFrame:
    frame = pd.read_csv(path, sep="\t")
    for column in ("gene_id", "gene_name", "log2FoldChange", "padj"):
        if column not in frame.columns:
            raise ConsistencyError(f"{Path(path).name} 缺少列 {column}")
    frame["gene_id"] = frame["gene_id"].astype(str)
    if frame["gene_id"].duplicated().any():
        raise ConsistencyError(f"{Path(path).name} 里 gene_id 重复")
    for column in ("log2FoldChange", "padj", "pvalue", "baseMean"):
        if column in frame.columns:
            frame[column] = pd.to_numeric(frame[column], errors="coerce")
    return frame.set_index("gene_id")


def compare_tables(table_a: pd.DataFrame, table_b: pd.DataFrame, alpha: float,
                   rules: dict | None = None) -> dict:
    """Metrics and pass/fail checks for one pair of standard result tables (pure function)."""
    a, b = _read_table(table_a) if not isinstance(table_a, pd.DataFrame) else table_a, \
           _read_table(table_b) if not isinstance(table_b, pd.DataFrame) else table_b
    rules = rules or {}
    joined = a[["gene_name", "log2FoldChange", "padj"]].join(
        b[["log2FoldChange", "padj"]], how="outer", suffixes=("_a", "_b"))
    tested_a = joined["padj_a"].notna()
    tested_b = joined["padj_b"].notna()
    common = tested_a & tested_b

    n_a_tested = int(tested_a.sum())
    n_b_tested = int(tested_b.sum())
    n_common = int(common.sum())
    metrics: dict = {"n_tested_a": n_a_tested, "n_tested_b": n_b_tested, "n_common": n_common,
                     "common_frac": _finite(n_common / n_a_tested) if n_a_tested else None}

    lfc_a = joined.loc[common, "log2FoldChange_a"].to_numpy(dtype=float)
    lfc_b = joined.loc[common, "log2FoldChange_b"].to_numpy(dtype=float)
    padj_a = joined.loc[common, "padj_a"].to_numpy(dtype=float)
    padj_b = joined.loc[common, "padj_b"].to_numpy(dtype=float)
    valid = np.isfinite(lfc_a) & np.isfinite(lfc_b)
    if valid.sum() >= 3 and np.std(lfc_a[valid]) > 0 and np.std(lfc_b[valid]) > 0:
        metrics["lfc_spearman"] = _finite(spearmanr(lfc_a[valid], lfc_b[valid]).statistic)
        metrics["lfc_pearson"] = _finite(pearsonr(lfc_a[valid], lfc_b[valid]).statistic)
    else:
        metrics["lfc_spearman"] = None
        metrics["lfc_pearson"] = None
    if n_common >= 3 and np.std(padj_a) > 0 and np.std(padj_b) > 0:
        metrics["padj_spearman"] = _finite(spearmanr(padj_a, padj_b).statistic)
    else:
        metrics["padj_spearman"] = None

    sig_a = joined.index[common & (joined["padj_a"] < alpha)]
    sig_b = joined.index[common & (joined["padj_b"] < alpha)]
    set_a, set_b = set(sig_a), set(sig_b)
    both = set_a & set_b
    union = set_a | set_b
    metrics.update({"n_sig_a": len(set_a), "n_sig_b": len(set_b), "n_both": len(both),
                    "only_a": sorted(set_a - set_b), "only_b": sorted(set_b - set_a)})
    if union:
        metrics["jaccard"] = _finite(len(both) / len(union))
        smallest = min(len(set_a), len(set_b))
        metrics["overlap"] = _finite(len(both) / smallest) if smallest else None
        signs = []
        for gene in sorted(union):
            la = joined.at[gene, "log2FoldChange_a"]
            lb = joined.at[gene, "log2FoldChange_b"]
            if pd.notna(la) and pd.notna(lb) and la != 0 and lb != 0:
                signs.append(np.sign(la) == np.sign(lb))
        metrics["direction"] = _finite(sum(signs) / len(signs)) if signs else None
    else:
        metrics["jaccard"] = None
        metrics["overlap"] = None
        metrics["direction"] = None

    checks = {}
    failures = []
    for name in ("common_frac", "lfc_spearman", "lfc_pearson", "padj_spearman"):
        threshold = rules.get(name)
        value = metrics.get(name)
        if threshold is None:
            continue
        ok = value is not None and value >= threshold
        checks[name] = {"value": value, "threshold": threshold, "ok": ok}
        if not ok:
            failures.append(name)
    if union:
        for name in SIG_METRICS:
            threshold = rules.get(name)
            value = metrics.get(name)
            if threshold is None:
                continue
            if value is None:  # e.g. overlap undefined when one side has zero significant genes
                checks[name] = {"value": None, "threshold": threshold, "ok": True, "na": True}
                continue
            ok = value >= threshold
            checks[name] = {"value": value, "threshold": threshold, "ok": ok}
            if not ok:
                failures.append(name)
    else:
        for name in SIG_METRICS:
            if name in rules:
                checks[name] = {"value": None, "threshold": rules[name], "ok": True, "na": True}
    # keep gene lists out of the compact metrics block
    gene_examples = {"only_a": metrics.pop("only_a")[:5], "only_b": metrics.pop("only_b")[:5]}
    for key in list(metrics):
        if isinstance(metrics[key], float):
            metrics[key] = round(metrics[key], 4)
    return {"metrics": metrics, "checks": checks, "failures": failures,
            "status": "PASS" if not failures else "FAIL", "examples": gene_examples}


def _resolve_rscript(rscript: str | None) -> str:
    candidate = rscript or os.environ.get("OMICSFLOW_RSCRIPT") or shutil.which("Rscript")
    if not candidate:
        raise ConsistencyError("找不到 Rscript（PATH 里没有，也没有设置 OMICSFLOW_RSCRIPT）",
                              hint="安装 R 或设置 OMICSFLOW_RSCRIPT=/path/to/Rscript；没有 R 时不能做引擎对照")
    path = Path(candidate)
    if not path.is_file():
        raise ConsistencyError(f"Rscript 不存在：{candidate}")
    return str(path)


def _run(cmd: list[str], *, timeout: int = 3600) -> subprocess.CompletedProcess:
    proc = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    if proc.returncode != 0:
        tail = (proc.stderr or proc.stdout or "").strip().splitlines()[-5:]
        raise ConsistencyError(f"命令失败（退出码 {proc.returncode}）：{' '.join(cmd[:3])} …\n" + "\n".join(tail))
    return proc


def _r_versions(rscript: str) -> dict:
    code = ('cat(as.character(getRversion()), '
            'as.character(tryCatch(packageVersion("DESeq2"), error=function(e) NA)), '
            'as.character(tryCatch(packageVersion("edgeR"), error=function(e) NA)), sep="\\t")')
    proc = _run([rscript, "-e", code], timeout=120)
    parts = (proc.stdout.strip().splitlines() or ["\t\t"])[-1].split("\t")
    while len(parts) < 3:
        parts.append("NA")
    return {"r": parts[0], "deseq2": parts[1], "edger": parts[2]}


def run_consistency(counts_path: str | Path, observations_path: str | Path, contrasts_path: str | Path,
                    out_dir: str | Path, *, alpha: float = 0.1, rscript: str | None = None) -> dict:
    """Run PyDESeq2, R DESeq2 and R edgeR on the same inputs and compare them.

    Writes ``<out>/consistency.json``, ``<out>/consistency_report.md`` and the per-engine
    result tables; returns the JSON dict. ``passed`` is True only if every contrast passes every
    pre-registered threshold for every engine pair.
    """
    from .engine_pydeseq2 import load_contrasts, run_differential

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    rscript = _resolve_rscript(rscript)
    contrasts = load_contrasts(contrasts_path)

    engine_result = run_differential(counts_path, observations_path, contrasts_path, out / "pydeseq2",
                                     alpha=alpha, quiet=True)
    versions = {"pydeseq2": engine_result["engine_version"], **_r_versions(rscript),
                "python": engine_result.get("python")}
    pydeseq2_tables = {c["id"]: out / "pydeseq2" / c["table"] for c in engine_result["contrasts"]}

    r_tables: dict[str, dict[str, Path]] = {"deseq2": {}, "edger": {}}
    for contrast in contrasts:
        for engine in ("deseq2", "edger"):
            (out / engine).mkdir(parents=True, exist_ok=True)
            target = out / engine / f"{contrast['id']}.tsv"
            _run([rscript, str(R_SCRIPT), str(counts_path), str(observations_path),
                  contrast["variable"], contrast["reference"], contrast["target"],
                  str(alpha), engine, str(target)])
            r_tables[engine][contrast["id"]] = target

    per_contrast = []
    all_pass = True
    for contrast in contrasts:
        cid = contrast["id"]
        tables = {"pydeseq2": pydeseq2_tables[cid], "deseq2": r_tables["deseq2"][cid],
                  "edger": r_tables["edger"][cid]}
        loaded = {name: _read_table(path) for name, path in tables.items()}
        engines_summary = {}
        for name, frame in loaded.items():
            engines_summary[name] = {"n_genes": int(len(frame)),
                                     "n_tested": int(frame["padj"].notna().sum()),
                                     "n_significant": int((frame["padj"] < alpha).sum())}
        pairs = {}
        for a, b in PAIRS:
            key = f"{a}__{b}"
            result = compare_tables(loaded[a], loaded[b], alpha, PAIR_RULES[key])
            result.update({"a": ENGINE_LABELS[a], "b": ENGINE_LABELS[b]})
            pairs[key] = result
            if result["status"] != "PASS":
                all_pass = False
        per_contrast.append({"id": cid, "variable": contrast["variable"],
                             "reference": contrast["reference"], "target": contrast["target"],
                             "engines": engines_summary, "pairs": pairs})

    report = {
        "schema": CONSISTENCY_SCHEMA,
        "alpha": alpha,
        "versions": versions,
        "rules": PAIR_RULES,
        "contrasts": per_contrast,
        "passed": all_pass,
        "status": "PASS" if all_pass else "FAIL",
    }
    (out / "consistency.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n",
                                         encoding="utf-8")
    (out / "consistency_report.md").write_text(_markdown(report), encoding="utf-8")
    return report


def _fmt(value, digits: int = 3) -> str:
    return "—" if value is None else f"{value:.{digits}f}"


def _markdown(report: dict) -> str:
    v = report["versions"]
    lines = ["# 引擎一致性对照报告", "",
             f"- 显著阈值：padj < {report['alpha']}",
             f"- 引擎版本：PyDESeq2 {v.get('pydeseq2', '?')}（Python {v.get('python', '?')}），"
             f"R {v.get('r', '?')} 的 DESeq2 {v.get('deseq2', '?')} 与 edgeR {v.get('edger', '?')}",
             f"- 规则：`docs/CONSISTENCY_RULES.md`（阈值预先写定）；总结论：**{report['status']}**", ""]
    for contrast in report["contrasts"]:
        lines += [f"## 对比 {contrast['id']}（{contrast['target']} vs {contrast['reference']}）", "",
                  "| 引擎 | 检验基因数 | 显著基因数 |", "|---|---:|---:|"]
        for name, summary in contrast["engines"].items():
            lines.append(f"| {ENGINE_LABELS.get(name, name)} | {summary['n_tested']} | {summary['n_significant']} |")
        lines += ["", "| 引擎对 | common_frac | LFC Spearman | LFC Pearson | padj Spearman | 显著 A / B / 共同 | Jaccard | overlap | 方向一致 | 结论 |",
                  "|---|---:|---:|---:|---:|---|---:|---:|---:|---|"]
        for key, pair in contrast["pairs"].items():
            c = pair["checks"]
            def cell(name):
                item = c.get(name)
                if item is None:
                    return "—"
                if item.get("na"):
                    return "不适用"
                mark = "" if item["ok"] else " ✗"
                return f"{_fmt(item['value'])}{mark}"
            m = pair["metrics"]
            lines.append(
                f"| {pair['a']} vs {pair['b']} | {cell('common_frac')} | {cell('lfc_spearman')} | "
                f"{cell('lfc_pearson')} | {cell('padj_spearman')} | "
                f"{m['n_sig_a']} / {m['n_sig_b']} / {m['n_both']} | {cell('jaccard')} | {cell('overlap')} | "
                f"{cell('direction')} | {pair['status']} |")
        lines.append("")
        for key, pair in contrast["pairs"].items():
            ex = pair["examples"]
            only_a = ", ".join(ex["only_a"]) or "无"
            only_b = ", ".join(ex["only_b"]) or "无"
            lines.append(f"- {pair['a']} vs {pair['b']}：仅 {pair['a']} 显著 {pair['metrics']['n_sig_a'] - pair['metrics']['n_both']} 个"
                         f"（示例：{only_a}）；仅 {pair['b']} 显著 {pair['metrics']['n_sig_b'] - pair['metrics']['n_both']} 个"
                         f"（示例：{only_b}）"
                         + (f"；未达标项：{', '.join(pair['failures'])}" if pair["failures"] else ""))
        lines.append("")
    lines += ["## 差异来源（方法学事实）", "",
              "- PyDESeq2 与 DESeq2 是同一个负二项模型（中位数比率标准化 + Wald 检验 + BH 校正），但两者默认都做独立过滤且"
              "估计过滤阈值的方式不同，保留的 padj 非 NA 基因集合不同；DESeq2 还会对高 Cook's 距离的离群基因置 NA。"
              "`common_frac` 低说明两者检验范围不同，不必然代表效应量或 p 值排序不一致（看 LFC / padj 相关）。",
              "- edgeR 使用 `filterByExpr` 过滤低计数基因、TMM 标准化、经验贝叶斯 quasi-likelihood F 检验（不是 Wald 检验），"
              "因此检验基因数更少、效应量估计与 p 值排序和 DESeq2 家族不同；检验功效也可能明显更低（显著基因为 0 时重合率与 Jaccard 无从谈起）。",
              "- 以上是方法本身的性质，不构成任何一方“错误”的判定；一致性的用途是发现实现层面的偏差（例如数值错误），而不是要求三个引擎给出同一张显著基因表。",
              ""]
    return "\n".join(lines)


def format_summary(report: dict) -> str:
    lines = [f"[consistency] 总结论：{report['status']}（alpha={report['alpha']}）"]
    for contrast in report["contrasts"]:
        for key, pair in contrast["pairs"].items():
            m = pair["metrics"]
            lines.append(
                f"  {contrast['id']} {pair['a']} vs {pair['b']}：LFC Spearman {_fmt(m.get('lfc_spearman'))}，"
                f"显著 {m['n_sig_a']}/{m['n_sig_b']}（共同 {m['n_both']}，Jaccard {_fmt(m.get('jaccard'))}），"
                f"方向一致 {_fmt(m.get('direction'))} → {pair['status']}")
    return "\n".join(lines)


def cmd_consistency(args) -> int:
    report = run_consistency(args.counts, args.observations, args.contrasts, args.out,
                             alpha=args.alpha, rscript=args.rscript)
    print(format_summary(report))
    print(f"[consistency] 报告：{Path(args.out) / 'consistency_report.md'}；JSON：{Path(args.out) / 'consistency.json'}")
    return 0 if report["passed"] else 3