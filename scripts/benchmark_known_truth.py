#!/usr/bin/env python3
"""Known-truth benchmark (OP 2.5): simulated negative-binomial counts with planted DE genes.

Pre-registered criteria live in ``docs/KNOWN_TRUTH_RULES.md`` (written before this script ran).
Usage::

    .venv/bin/python scripts/benchmark_known_truth.py [--out-dir docs]

Writes ``docs/BENCHMARK_KNOWN_TRUTH.md`` and ``docs/BENCHMARK_KNOWN_TRUTH.json``.
"""

from __future__ import annotations

import argparse
import json
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from omicsflow.engine_pydeseq2 import run_differential  # noqa: E402

SEEDS = {"mixed": 20261216, "null": 20261217}
ALPHA_PRIMARY = 0.05
ALPHA_SECONDARY = 0.10
N_GENES = 8000
N_PER_GROUP = 6
DE_SPEC = (("strong", 2.0, 200), ("moderate", 1.0, 300), ("weak", 0.5, 300))
THRESHOLDS = {
    "recall_strong": (">=", 0.90),
    "recall_moderate": (">=", 0.60),
    "fpr_null": ("<=", 0.010),
    "fdp": ("<=", 0.080),
    "direction": (">=", 0.95),
    "null_rejections": ("<=", 5),
    "null_p_lt_005": ("<=", 0.10),
}


def simulate_counts(seed: int, *, n_genes: int = N_GENES, n_per_group: int = N_PER_GROUP,
                    de_spec: tuple = DE_SPEC) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Return (counts frame with gene_id/gene_name + 2*n_per_group sample columns, truth frame)."""
    if sum(count for _, _, count in de_spec) > n_genes:
        raise ValueError("de_spec 里的差异基因总数不能超过 n_genes")
    rng = np.random.default_rng(seed)
    gene_ids = [f"G{i:05d}" for i in range(n_genes)]
    base_mean = np.exp(rng.normal(0.0, 1.2, n_genes) + np.log(80.0)).clip(1.0, 200000.0)
    dispersion = (0.02 + 1.0 / base_mean) * np.exp(rng.normal(0.0, 0.3, n_genes))
    dispersion = dispersion.clip(1e-4, 5.0)

    true_lfc = np.zeros(n_genes)
    tier = np.array(["null"] * n_genes, dtype=object)
    order = rng.permutation(n_genes)
    cursor = 0
    for name, magnitude, count in de_spec:
        chosen = order[cursor:cursor + count]
        cursor += count
        half = count // 2
        signs = np.array([1.0] * half + [-1.0] * (count - half))
        true_lfc[chosen] = signs * magnitude
        tier[chosen] = name
    truth = pd.DataFrame({"gene_id": gene_ids, "true_log2fc": true_lfc, "tier": tier})

    n_samples = 2 * n_per_group
    size_factors = np.exp(rng.normal(0.0, 0.25, n_samples))
    size_factors = size_factors / np.exp(np.mean(np.log(size_factors)))
    is_treated = np.array([False] * n_per_group + [True] * n_per_group)
    group_mean = base_mean[:, None] * np.power(2.0, true_lfc[:, None] * is_treated[None, :])
    mu = group_mean * size_factors[None, :]
    nb_n = (1.0 / dispersion)[:, None]
    nb_p = nb_n / (nb_n + mu)
    counts = rng.negative_binomial(nb_n, nb_p)

    samples = [f"C{j + 1}" for j in range(n_per_group)] + [f"T{j + 1}" for j in range(n_per_group)]
    frame = pd.DataFrame(counts, columns=samples)
    frame.insert(0, "gene_name", gene_ids)
    frame.insert(0, "gene_id", gene_ids)
    return frame, truth


def _write_inputs(tmp: Path, counts: pd.DataFrame, n_per_group: int) -> tuple[Path, Path, Path]:
    counts_path = tmp / "counts.tsv"
    counts.to_csv(counts_path, sep="\t", index=False)
    samples = list(counts.columns[2:])
    groups = ["Control"] * n_per_group + ["Treated"] * n_per_group
    obs_path = tmp / "observations.tsv"
    pd.DataFrame({"sample": samples, "group": groups}).to_csv(obs_path, sep="\t", index=False)
    contrasts_path = tmp / "contrasts.yaml"
    contrasts_path.write_text(
        "contrasts:\n- id: group_Control_Treated\n  comparison:\n  - group\n  - Control\n  - Treated\n",
        encoding="utf-8",
    )
    return counts_path, obs_path, contrasts_path


def run_engine(counts: pd.DataFrame, *, n_per_group: int = N_PER_GROUP) -> pd.DataFrame:
    with tempfile.TemporaryDirectory() as tmp:
        tmp_path = Path(tmp)
        counts_path, obs_path, contrasts_path = _write_inputs(tmp_path, counts, n_per_group)
        result = run_differential(counts_path, obs_path, contrasts_path, tmp_path / "out",
                                  alpha=ALPHA_PRIMARY, quiet=True)
        table_rel = result["contrasts"][0]["table"]
        return pd.read_csv(tmp_path / "out" / table_rel, sep="\t")


def score_table(table: pd.DataFrame, truth: pd.DataFrame, alpha: float) -> dict:
    merged = truth.merge(table[["gene_id", "log2FoldChange", "pvalue", "padj"]], on="gene_id", how="left")
    significant = merged["padj"].notna() & (merged["padj"] < alpha)
    true_de = merged["tier"] != "null"
    same_sign = np.sign(merged["log2FoldChange"].fillna(0.0)) == np.sign(merged["true_log2fc"])
    tp_mask = significant & true_de & same_sign
    wrong_dir = significant & true_de & ~same_sign
    fp_null = significant & ~true_de
    n_tp = int(tp_mask.sum())
    n_fp = int(fp_null.sum() + wrong_dir.sum())
    recall = {}
    for name in ("strong", "moderate", "weak"):
        in_tier = merged["tier"] == name
        recall[name] = round(float(tp_mask[in_tier].sum() / max(int(in_tier.sum()), 1)), 4)
    called_de = int((tp_mask | wrong_dir).sum())
    return {
        "n_true_de": int(true_de.sum()),
        "n_null": int((~true_de).sum()),
        "n_significant": int(significant.sum()),
        "tp": n_tp,
        "fp_null": int(fp_null.sum()),
        "wrong_direction": int(wrong_dir.sum()),
        "fn": int((true_de & ~significant).sum()),
        "recall_strong": recall["strong"],
        "recall_moderate": recall["moderate"],
        "recall_weak": recall["weak"],
        "fpr_null": round(float(fp_null.sum() / max(int((~true_de).sum()), 1)), 4),
        "fdp": round(float(n_fp / max(n_tp + n_fp, 1)), 4) if (n_tp + n_fp) else 0.0,
        "direction": round(float(n_tp / called_de), 4) if called_de else 1.0,
    }


def score_null(table: pd.DataFrame) -> dict:
    return {
        "null_rejections": int((table["padj"] < ALPHA_PRIMARY).sum()),
        "null_p_lt_005": round(float((table["pvalue"] < ALPHA_PRIMARY).mean()), 4),
        "null_min_padj": float(table["padj"].min()),
    }


def evaluate(metrics: dict) -> dict:
    checks = {}
    failures = []
    for name, (op, threshold) in THRESHOLDS.items():
        value = metrics.get(name)
        ok = value is not None and (value >= threshold if op == ">=" else value <= threshold)
        checks[name] = {"value": value, "threshold": threshold, "op": op, "ok": bool(ok)}
        if not ok:
            failures.append(name)
    return {"checks": checks, "failures": failures, "status": "PASS" if not failures else "FAIL"}


def _markdown(report: dict) -> str:
    mixed = report["mixed"]
    null = report["null"]
    checks = report["checks"]["checks"]
    lines = [
        "# 已知真值验证实测（OP 2.5）", "",
        "- 规则与阈值预先写定在 `docs/KNOWN_TRUTH_RULES.md`（2026-12-16，先于脚本与运行）；"
        f"脚本 `scripts/benchmark_known_truth.py`，种子 mixed={SEEDS['mixed']} / null={SEEDS['null']}。",
        f"- 引擎：PyDESeq2 {report['pydeseq2_version']}；主阈值 alpha = {ALPHA_PRIMARY}；总耗时 {report['seconds']} 秒。",
        f"- 总结论：**{report['status']}**" + ("（全部标准满足）" if report["status"] == "PASS" else
                                          f"（未达标：{', '.join(report['failures'])}，不放行）"), "",
        "## 数据集 A（8,000 基因 × 12 样本，6 vs 6；800 个真 DE：strong 200 / moderate 300 / weak 300）", "",
        "| 指标 | α = 0.05 | α = 0.10 | 预登记标准（α = 0.05） | 是否达标 |",
        "|---|---:|---:|---|---|",
    ]

    def row(label, key, fmt="{:.4f}"):
        v1 = mixed["alpha_005"][key] if key in mixed["alpha_005"] else mixed[key]
        v2 = mixed["alpha_010"][key] if key in mixed["alpha_010"] else mixed[key]
        check = checks.get(key)
        rule = f"{check['op']} {check['threshold']}" if check else "仅报告"
        mark = ("✓" if check["ok"] else "✗") if check else "—"
        return f"| {label} | {fmt.format(v1)} | {fmt.format(v2)} | {rule} | {mark} |"

    lines += [
        row("`recall_strong`（|log2FC| = 2.0）", "recall_strong"),
        row("`recall_moderate`（|log2FC| = 1.0）", "recall_moderate"),
        row("`recall_weak`（|log2FC| = 0.5）", "recall_weak"),
        row("`fpr_null`（真实 null 基因被判显著）", "fpr_null"),
        row("`fdp`（显著基因中假阳比例）", "fdp"),
        row("`direction`（检出真 DE 的方向一致）", "direction"),
        f"| 显著基因数（TP + FP） | {mixed['alpha_005']['n_significant']} | {mixed['alpha_010']['n_significant']} | 仅报告 | — |",
        f"| TP / FP（null）/ 方向反 | {mixed['alpha_005']['tp']} / {mixed['alpha_005']['fp_null']} / {mixed['alpha_005']['wrong_direction']} | "
        f"{mixed['alpha_010']['tp']} / {mixed['alpha_010']['fp_null']} / {mixed['alpha_010']['wrong_direction']} | 仅报告 | — |",
        f"| 假阴 FN（真 DE 未检出） | {mixed['alpha_005']['fn']} | {mixed['alpha_010']['fn']} | 仅报告 | — |",
        "",
        "## 数据集 B（纯 null，8,000 基因 × 12 样本）", "",
        "| 指标 | 实测（α = 0.05） | 预登记标准 | 是否达标 |", "|---|---:|---|---|",
        f"| `null_rejections`（padj < 0.05 的基因数） | {null['null_rejections']} | ≤ 5 | {'✓' if checks['null_rejections']['ok'] else '✗'} |",
        f"| `null_p_lt_005`（p < 0.05 的比例） | {null['null_p_lt_005']:.4f} | ≤ 0.10 | {'✓' if checks['null_p_lt_005']['ok'] else '✗'} |",
        f"| 最小 padj | {null['null_min_padj']:.4g} | 仅报告 | — |",
        "",
        "## 说明", "",
        "- 合成数据用负二项分布按真值生成（样本文库因子、基因离散度随均值变化、基因级离散度噪声），"
        "真值表随脚本固定种子可完全复现；它检验的是「实现不产生假阳性、能检出应检出的差异」，不等同于真实实验数据上的表现。",
        "- 弱效应（|log2FC| = 0.5）不设阈值：6 vs 6、BH 0.05 下本来就难检出，如实记录。",
        "- 未验证：本轮没有用含 ERCC/spike-in 的公开基准数据（例如 ERCC 混合样本计数表）复测；"
        "合成基准只覆盖负二项计数与两组比较这一种设计。",
        "",
    ]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=str(ROOT / "docs"))
    args = parser.parse_args()
    out_dir = Path(args.out_dir)
    started = time.time()

    counts_a, truth_a = simulate_counts(SEEDS["mixed"])
    counts_b, _ = simulate_counts(SEEDS["null"], de_spec=())
    table_a = run_engine(counts_a)
    table_b = run_engine(counts_b)

    a005 = score_table(table_a, truth_a, ALPHA_PRIMARY)
    a010 = score_table(table_a, truth_a, ALPHA_SECONDARY)
    null = score_null(table_b)
    combined = {**{k: a005[k] for k in ("recall_strong", "recall_moderate", "fpr_null", "fdp", "direction")},
                "null_rejections": null["null_rejections"], "null_p_lt_005": null["null_p_lt_005"]}
    verdict = evaluate(combined)
    import pydeseq2
    version = pydeseq2.__version__

    report = {
        "schema": "omicsflow.known_truth/1",
        "seeds": SEEDS,
        "alpha_primary": ALPHA_PRIMARY,
        "alpha_secondary": ALPHA_SECONDARY,
        "pydeseq2_version": version,
        "thresholds": {k: {"op": v[0], "threshold": v[1]} for k, v in THRESHOLDS.items()},
        "mixed": {"alpha_005": a005, "alpha_010": a010},
        "null": null,
        "checks": verdict,
        "failures": verdict["failures"],
        "status": verdict["status"],
        "seconds": round(time.time() - started, 2),
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "BENCHMARK_KNOWN_TRUTH.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out_dir / "BENCHMARK_KNOWN_TRUTH.md").write_text(_markdown(report), encoding="utf-8")
    print(f"[known-truth] 总结论：{report['status']}（alpha={ALPHA_PRIMARY}，{report['seconds']} 秒）")
    print(f"  A: recall strong {a005['recall_strong']:.3f}, moderate {a005['recall_moderate']:.3f}, "
          f"weak {a005['recall_weak']:.3f}; FPR {a005['fpr_null']:.4f}; FDP {a005['fdp']:.4f}; "
          f"direction {a005['direction']:.4f}")
    print(f"  B (null): rejections {null['null_rejections']}, p<0.05 fraction {null['null_p_lt_005']:.4f}")
    if report["failures"]:
        print("  未达标：" + ", ".join(report["failures"]))
    return 0 if report["status"] == "PASS" else 3


if __name__ == "__main__":
    raise SystemExit(main())