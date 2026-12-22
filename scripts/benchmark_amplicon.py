#!/usr/bin/env python3
"""Known-truth benchmark for 16S amplicon pipeline (OP 3.3).

Pre-registered design & criteria live in ``docs/AMPLICON_RULES.md`` §5 (written before this ran).
Usage::

    .venv/bin/python scripts/benchmark_amplicon.py [--out-dir docs] [--cache-dir .cache/w3_amp_truth]

Writes ``docs/BENCHMARK_AMPLICON.md`` and ``docs/BENCHMARK_AMPLICON.json``.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from omicsflow.amplicon import run_amplicon  # noqa: E402

SEED_MIXED = 20261218
SEED_NULL = 20261219
N_TAXA = 60
N_PER_GROUP = 8
N_DE_EACH = 10
LFC_STRONG = 1.5
DISPERSION = 0.05
DEPTH_MEDIAN = 5000.0
ALPHA = 0.05
ALPHA_DA = 0.10
PERMUTATIONS = 999
PERM_SEED = 123

THRESHOLDS = {
    "permanova_p": ("<", ALPHA),
    "permanova_r2": (">=", 0.10),
    "abundance_spearman_mean": (">=", 0.90),
    "abundance_log2_abs_median": ("<=", 0.50),
    "recall_strong": (">=", 0.60),
    "fpr_null": ("<=", 0.05),
    "direction_accuracy": (">=", 0.90),
    "fdp_consensus": ("<=", 0.20),
    "null_fpr": ("<=", 0.05),
    "null_consensus_calls": ("<=", 2),
}


def simulate(seed: int, *, with_de: bool = True) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    """Return (raw counts features×samples, truth frame, true per-sample proportions taxa×samples)."""
    rng = np.random.default_rng(seed)
    taxa = [f"T{i:02d}" for i in range(N_TAXA)]
    base = rng.lognormal(0.0, 1.2, N_TAXA)
    base = base / base.sum()
    n_samples = 2 * N_PER_GROUP
    samples = [f"A{j + 1}" for j in range(N_PER_GROUP)] + [f"B{j + 1}" for j in range(N_PER_GROUP)]
    is_target = np.array([False] * N_PER_GROUP + [True] * N_PER_GROUP)
    true_lfc = np.zeros(N_TAXA)
    if with_de:
        order = rng.permutation(N_TAXA)
        true_lfc[order[:N_DE_EACH]] = LFC_STRONG
        true_lfc[order[N_DE_EACH:2 * N_DE_EACH]] = -LFC_STRONG
    depth = rng.lognormal(np.log(DEPTH_MEDIAN), 0.3, n_samples)
    # 每组内真实比例（按该组的总和归一化）
    true_prop = np.zeros((N_TAXA, n_samples))
    mu = np.zeros((N_TAXA, n_samples))
    for g_val, mask in ((0.0, ~is_target), (1.0, is_target)):
        w = base * np.power(2.0, true_lfc * g_val)
        w = w / w.sum()
        true_prop[:, mask] = w[:, None]
        mu[:, mask] = np.outer(w, depth[mask])
    r = 1.0 / DISPERSION
    p = r / (r + mu)
    counts = rng.negative_binomial(r, np.clip(p, 1e-12, 1.0 - 1e-12)).astype(float)
    frame = pd.DataFrame(counts, index=taxa, columns=samples)
    frame.insert(0, "feature_id", frame.index)
    truth = pd.DataFrame({
        "feature_id": taxa,
        "true_log2fc": true_lfc,
        "class": np.where(true_lfc > 0, "up_target", np.where(true_lfc < 0, "down_target", "null")),
    })
    return frame, truth, true_prop


def write_inputs(cache: Path, name: str, frame: pd.DataFrame) -> tuple[Path, Path]:
    d = cache / name
    d.mkdir(parents=True, exist_ok=True)
    tpath = d / "table.tsv"
    opath = d / "observations.tsv"
    frame.to_csv(tpath, sep="\t", index=False)
    obs = pd.DataFrame({"sample": list(frame.columns[1:]),
                        "group": ["A"] * N_PER_GROUP + ["B"] * N_PER_GROUP})
    obs.to_csv(opath, sep="\t", index=False)
    return tpath, opath


def abundance_reconstruction(frame: pd.DataFrame, true_prop: np.ndarray) -> dict:
    counts = frame.set_index("feature_id").to_numpy(dtype=float)
    obs_prop = counts / counts.sum(axis=0, keepdims=True)
    rhos, log2_devs = [], []
    eps = 1e-6
    for j in range(counts.shape[1]):
        rhos.append(float(spearmanr(obs_prop[:, j], true_prop[:, j]).statistic))
        mask = true_prop[:, j] >= 0.005
        log2_devs.extend(np.abs(np.log2((obs_prop[mask, j] + eps) / (true_prop[mask, j] + eps))).tolist())
    return {
        "spearman_per_sample": [round(r, 4) for r in rhos],
        "spearman_mean": round(float(np.mean(rhos)), 4),
        "log2_abs_dev_median": round(float(np.median(log2_devs)), 4),
        "n_taxa_true_ge_0_005": int(len(log2_devs)),
    }


def score(res: dict, out_dir: Path, truth: pd.DataFrame) -> dict:
    cons = pd.read_csv(out_dir / "differential_consensus.tsv", sep="\t")
    merged = truth.merge(cons[["feature_id", "consensus_significant", "direction"]], on="feature_id", how="left")
    merged["consensus_significant"] = merged["consensus_significant"].fillna(False).astype(bool)
    de = merged[merged["class"] != "null"]
    null = merged[merged["class"] == "null"]
    detected = de[de["consensus_significant"]]
    tp = int(len(detected))
    fp = int(null["consensus_significant"].sum())
    correct_dir = int(((detected["class"] == "up_target") & (detected["direction"] == "+") |
                       (detected["class"] == "down_target") & (detected["direction"] == "-")).sum())
    calls = tp + fp
    bray = res["beta_diversity"]["bray_curtis"]["permanova"]
    return {
        "permanova_bray_curtis": {k: bray[k] for k in ("pseudo_f", "r2", "p_value", "significant")},
        "n_true_de": int(len(de)),
        "n_null": int(len(null)),
        "consensus_calls": int(calls),
        "true_positives": tp,
        "false_positives": fp,
        "recall_strong": round(tp / len(de), 4) if len(de) else None,
        "fpr_null": round(fp / len(null), 4) if len(null) else None,
        "direction_accuracy": round(correct_dir / tp, 4) if tp else None,
        "fdp_consensus": round(fp / calls, 4) if calls >= 5 else None,
        "da_method_status": {m: v.get("status") for m, v in res["da"]["methods"].items()},
    }


def _check(op: str, value, threshold) -> dict:
    if value is None:
        return {"value": None, "op": op, "threshold": threshold, "passed": None}
    if op == ">=":
        ok = value >= threshold
    elif op == "<=":
        ok = value <= threshold
    elif op == "<":
        ok = value < threshold
    else:
        raise ValueError(op)
    return {"value": value, "op": op, "threshold": threshold, "passed": bool(ok)}


def evaluate(mixed: dict, recon: dict, null: dict) -> dict:
    checks = {
        "permanova_p": _check("<", mixed["permanova_bray_curtis"]["p_value"], ALPHA),
        "permanova_r2": _check(">=", mixed["permanova_bray_curtis"]["r2"], 0.10),
        "abundance_spearman_mean": _check(">=", recon["spearman_mean"], 0.90),
        "abundance_log2_abs_median": _check("<=", recon["log2_abs_dev_median"], 0.50),
        "recall_strong": _check(">=", mixed["recall_strong"], 0.60),
        "fpr_null": _check("<=", mixed["fpr_null"], 0.05),
        "direction_accuracy": _check(">=", mixed["direction_accuracy"], 0.90),
        "fdp_consensus": _check("<=", mixed["fdp_consensus"], 0.20),
        "null_fpr": _check("<=", null["fpr_null"], 0.05),
        "null_consensus_calls": _check("<=", null["consensus_calls"], 2),
    }
    failures = [k for k, v in checks.items() if v["passed"] is False]
    failures += [k for k, v in checks.items() if v["passed"] is None and k != "fdp_consensus"]
    return {"checks": checks, "failures": failures,
            "status": "PASS" if not failures else "FAIL"}


def _markdown(report: dict) -> str:
    m, n, recon, checks = report["mixed"], report["null"], report["abundance_reconstruction"], report["checks"]
    lines = [
        "# 16S 扩增子已知真值验证（OP 3.3）",
        "",
        f"生成时间：{report['generated']}；耗时 {report['seconds']} 秒；"
        f"规则与阈值预登记见 `docs/AMPLICON_RULES.md` §5（先于运行写定）。",
        "",
        f"**总结论：{report['status']}**",
        "",
        "## 模拟设计",
        "",
        "- 60 个 feature，16 个样本（A 8 vs B 8，target=B 相对 reference=A）",
        "- 基准相对丰度 ~ LogNormal(0, 1.2) 归一化；样本深度 ~ LogNormal(log 5000, 0.3)",
        "- target 组 20 个强差异 feature：10 个 log2FC = +1.5、10 个 = −1.5；其余 40 个不变",
        "- 负二项（Gamma-Poisson）抽样，dispersion = 0.05；seed = 20261218（纯 null 数据 seed = 20261219）",
        "- 流程：过滤（总计数 ≥ 10 且 ≥ 10% 样本检出）→ CLR / α / β / PERMANOVA（999 置换，seed 123）→ 4 方法差异丰度共识（q < 0.10，≥2 方法显著且方向一致）",
        "",
        "## 结果",
        "",
        "| 检查 | 值 | 预登记标准 | 结果 |",
        "|---|---|---|---|",
    ]
    labels = {
        "permanova_p": "PERMANOVA（Bray-Curtis）p 值",
        "permanova_r2": "PERMANOVA R²",
        "abundance_spearman_mean": "相对丰度 Spearman 相关（样本均值）",
        "abundance_log2_abs_median": "log2(obs/true) 绝对值中位数（true ≥ 0.005）",
        "recall_strong": "强差异真值召回（20 个）",
        "fpr_null": "不变 feature 假阳性率（40 个）",
        "direction_accuracy": "共识真阳性方向正确率",
        "fdp_consensus": "共识假发现比例（calls ≥ 5 时）",
        "null_fpr": "纯 null 数据假阳性率",
        "null_consensus_calls": "纯 null 数据共识阳性数",
    }
    for key, c in checks.items():
        result = "PASS" if c["passed"] else ("FAIL" if c["passed"] is False else "不适用")
        lines.append(f"| {labels[key]} | {c['value']} | {c['op']} {c['threshold']} | {result} |")
    lines += ["", "## 细节", "",
              f"- 混合数据集 consensus 阳性 {m['consensus_calls']} 个（真实 DE 检出 {m['true_positives']}，"
              f"假阳 {m['false_positives']}）；各方法状态：{m['da_method_status']}",
              f"- 纯 null 数据集 PERMANOVA（Bray-Curtis）p={n['permanova_bray_curtis']['p_value']}、R²={n['permanova_bray_curtis']['r2']}"
              f"（无真实差异时 α=0.05 下约 5% 概率出现假阳）；consensus 阳性 {n['consensus_calls']} 个（FPR {n['fpr_null']}）；"
              f"各方法状态：{n['da_method_status']}",
              f"- 相对丰度重建：样本 Spearman {recon['spearman_per_sample']}，"
              f"|log2| 偏差中位数 {recon['log2_abs_dev_median']}",
              "",
              "## 未验证项与说明", "",
              "- 模拟只覆盖“两组、平衡设计、已知强效应、无阴性对照”一种场景；未覆盖低生物量、批次效应与真实污染。",
              "- 未与作者论文的 16S 数字做回归（仓库无公开数字，硬规则不读取真实课题数据；待作者提供可公开数字）。",
              "- 方法在零膨胀、稀疏或不等深度下的表现未做系统评估。",
              ""]
    return "\n".join(lines)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=str(ROOT / "docs"))
    parser.add_argument("--cache-dir", default=str(ROOT / ".cache" / "w3_amp_truth"))
    args = parser.parse_args()
    out_dir = Path(args.out_dir)
    cache = Path(args.cache_dir)
    started = time.time()

    frame_m, truth_m, prop_m = simulate(SEED_MIXED, with_de=True)
    frame_n, truth_n, prop_n = simulate(SEED_NULL, with_de=False)
    recon = abundance_reconstruction(frame_m, prop_m)

    tpath_m, opath_m = write_inputs(cache, "mixed", frame_m)
    res_m = run_amplicon(tpath_m, opath_m, cache / "mixed" / "out",
                         permutations=PERMUTATIONS, seed=PERM_SEED, alpha=ALPHA, alpha_da=ALPHA_DA)
    mixed_score = score(res_m, cache / "mixed" / "out", truth_m)

    tpath_n, opath_n = write_inputs(cache, "null", frame_n)
    res_n = run_amplicon(tpath_n, opath_n, cache / "null" / "out",
                         permutations=PERMUTATIONS, seed=PERM_SEED, alpha=ALPHA, alpha_da=ALPHA_DA)
    null_score = score(res_n, cache / "null" / "out", truth_n)

    verdict = evaluate(mixed_score, recon, null_score)
    report = {
        "schema": "omicsflow.amplicon_benchmark/1",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "seconds": round(time.time() - started, 2),
        "seeds": {"mixed": SEED_MIXED, "null": SEED_NULL},
        "design": {"n_taxa": N_TAXA, "n_per_group": N_PER_GROUP, "n_de_each": N_DE_EACH,
                   "lfc_strong": LFC_STRONG, "dispersion": DISPERSION,
                   "depth_median": DEPTH_MEDIAN, "alpha": ALPHA, "alpha_da": ALPHA_DA,
                   "permutations": PERMUTATIONS, "perm_seed": PERM_SEED},
        "thresholds": {k: {"op": v[0], "threshold": v[1]} for k, v in THRESHOLDS.items()},
        "abundance_reconstruction": recon,
        "mixed": mixed_score,
        "null": null_score,
        "checks": verdict["checks"],
        "failures": verdict["failures"],
        "status": verdict["status"],
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "BENCHMARK_AMPLICON.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out_dir / "BENCHMARK_AMPLICON.md").write_text(_markdown(report), encoding="utf-8")
    print(f"[amplicon-truth] 总结论：{report['status']}（{report['seconds']} 秒）")
    print(f"  mixed: recall {mixed_score['recall_strong']} FPR {mixed_score['fpr_null']} "
          f"direction {mixed_score['direction_accuracy']} FDP {mixed_score['fdp_consensus']} "
          f"PERMANOVA p={mixed_score['permanova_bray_curtis']['p_value']} R2={mixed_score['permanova_bray_curtis']['r2']}")
    print(f"  null: calls {null_score['consensus_calls']} FPR {null_score['fpr_null']}")
    print(f"  reconstruction: spearman {recon['spearman_mean']} log2_median {recon['log2_abs_dev_median']}")
    if report["failures"]:
        print("  未达标：" + ", ".join(report["failures"]))
    return 0 if report["status"] == "PASS" else 3


if __name__ == "__main__":
    raise SystemExit(main())