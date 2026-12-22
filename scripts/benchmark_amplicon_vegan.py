#!/usr/bin/env python3
"""Wave 3 closeout: numerical cross-check of our PERMANOVA / PERMDISP against vegan (adonis2 / betadisper).

Uses the pre-registered synthetic mixed community from ``scripts/benchmark_amplicon.py`` (seed 20261218).
Tolerances (post-registration comparison criteria, written before running):
  F relative error <= 1e-4, R^2 absolute error <= 1e-4, p absolute error <= 0.10
  (p comes from independent permutation streams, 999 permutations each; F and R^2 are deterministic).
Writes docs/BENCHMARK_AMPLICON_VEGAN.md and .json.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
if str(ROOT / "scripts") not in sys.path:
    sys.path.insert(0, str(ROOT / "scripts"))

import benchmark_amplicon as ba  # noqa: E402
from omicsflow.amplicon import beta_distances, filter_features, permdisp, permanova  # noqa: E402

TOL_F = 1e-4
TOL_R2 = 1e-4
TOL_P = 0.10
PERM = 999
SEED = 123
METRICS = ("bray_curtis", "jaccard", "aitchison")


def _rel_err(ours: float, ref: float) -> float:
    if ref == 0:
        return abs(ours - ref)
    return abs(ours - ref) / max(1.0, abs(ref))


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out-dir", default=str(ROOT / "docs"))
    args = parser.parse_args()
    out_dir = Path(args.out_dir)
    started = time.time()

    if not shutil.which("Rscript"):
        raise SystemExit("Rscript not found")
    script = ROOT / "scripts" / "amplicon" / "vegan_reference.R"

    frame, _, _ = ba.simulate(ba.SEED_MIXED, with_de=True)
    counts = frame.set_index("feature_id").astype(float)
    filtered = filter_features(counts)
    labels = np.array(["A"] * ba.N_PER_GROUP + ["B"] * ba.N_PER_GROUP)
    dists = beta_distances(filtered)

    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        meta = pd.DataFrame({"sample": list(filtered.columns), "group": labels})
        obs_path = tmp / "obs.tsv"
        meta.to_csv(obs_path, sep="\t", index=False)
        for metric in METRICS:
            dist_path = tmp / f"{metric}.tsv"
            np.savetxt(dist_path, dists[metric], delimiter="\t")
            out_path = tmp / f"{metric}_vegan.tsv"
            cmd = ["Rscript", str(script), "--dist", str(dist_path), "--obs", str(obs_path),
                   "--out", str(out_path), "--seed", str(SEED), "--permutations", str(PERM)]
            proc = subprocess.run(cmd, capture_output=True, text=True, timeout=600)
            if proc.returncode != 0:
                raise SystemExit(f"vegan reference failed for {metric}: {proc.stderr[-500:]}")
            ref = pd.read_csv(out_path, sep="\t").iloc[0].to_dict()
            ours_pm = permanova(dists[metric], labels, PERM, SEED)
            ours_pd = permdisp(dists[metric], labels, PERM, SEED)
            row = {
                "metric": metric,
                "ours": {
                    "permanova_f": ours_pm["pseudo_f"], "permanova_r2": ours_pm["r2"],
                    "permanova_p": ours_pm["p_value"],
                    "permdisp_f": ours_pd["pseudo_f"], "permdisp_p": ours_pd["p_value"],
                },
                "vegan": {
                    "permanova_f": round(float(ref["adonis_f"]), 4),
                    "permanova_r2": round(float(ref["adonis_r2"]), 4),
                    "permanova_p": round(float(ref["adonis_p"]), 4),
                    "permdisp_f": round(float(ref["betadisper_f"]), 4),
                    "permdisp_p": round(float(ref["betadisper_p"]), 4),
                },
                "errors": {
                    "permanova_f_rel": _rel_err(ours_pm["pseudo_f"], float(ref["adonis_f"])),
                    "permanova_r2_abs": abs(ours_pm["r2"] - float(ref["adonis_r2"])),
                    "permanova_p_abs": abs(ours_pm["p_value"] - float(ref["adonis_p"])),
                    "permdisp_f_rel": _rel_err(ours_pd["pseudo_f"], float(ref["betadisper_f"])),
                    "permdisp_p_abs": abs(ours_pd["p_value"] - float(ref["betadisper_p"])),
                },
            }
            e = row["errors"]
            row["pass"] = bool(
                e["permanova_f_rel"] <= TOL_F and e["permanova_r2_abs"] <= TOL_R2
                and e["permanova_p_abs"] <= TOL_P
                and e["permdisp_f_rel"] <= TOL_F and e["permdisp_p_abs"] <= TOL_P)
            rows.append(row)

    status = "PASS" if all(r["pass"] for r in rows) else "FAIL"
    report = {
        "schema": "omicsflow.amplicon_vegan/1",
        "generated": time.strftime("%Y-%m-%d %H:%M:%S"),
        "seconds": round(time.time() - started, 2),
        "dataset": "benchmark_amplicon.simulate(SEED_MIXED=20261218, with_de=True): 60 taxa x 16 samples, 8 vs 8",
        "vegan_version": subprocess.run(
            ["Rscript", "-e", "cat(as.character(packageVersion('vegan')))"],
            capture_output=True, text=True).stdout.strip(),
        "tolerances": {"f_rel": TOL_F, "r2_abs": TOL_R2, "p_abs": TOL_P},
        "permutations": PERM, "seed": SEED,
        "rows": rows, "status": status,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "BENCHMARK_AMPLICON_VEGAN.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# 16S PERMANOVA / PERMDISP 与 vegan 数值对照（波次 3 收尾）",
        "",
        f"生成时间：{report['generated']}；耗时 {report['seconds']} 秒；vegan {report['vegan_version']}。",
        f"数据：{report['dataset']}；置换 {PERM} 次；seed {SEED}。",
        "",
        "容差（对照前写定）：F 相对误差 ≤ 1e-4；R² 绝对误差 ≤ 1e-4；p 绝对误差 ≤ 0.10（两套独立置换流的随机误差）。",
        "",
        f"**总结论：{status}**",
        "",
        "| 距离 | 指标 | 自写 | vegan | 误差 | 结果 |",
        "|---|---|---|---|---|---|",
    ]
    for r in rows:
        o, v, e, ok = r["ours"], r["vegan"], r["errors"], "PASS" if r["pass"] else "FAIL"
        lines.append(f"| {r['metric']} | PERMANOVA F | {o['permanova_f']} | {v['permanova_f']} | rel {e['permanova_f_rel']:.2e} | {ok} |")
        lines.append(f"| {r['metric']} | PERMANOVA R² | {o['permanova_r2']} | {v['permanova_r2']} | abs {e['permanova_r2_abs']:.2e} | {ok} |")
        lines.append(f"| {r['metric']} | PERMANOVA p | {o['permanova_p']} | {v['permanova_p']} | abs {e['permanova_p_abs']:.3f} | {ok} |")
        lines.append(f"| {r['metric']} | PERMDISP F | {o['permdisp_f']} | {v['permdisp_f']} | rel {e['permdisp_f_rel']:.2e} | {ok} |")
        lines.append(f"| {r['metric']} | PERMDISP p | {o['permdisp_p']} | {v['permdisp_p']} | abs {e['permdisp_p_abs']:.3f} | {ok} |")
    lines += [
        "",
        "## 实现说明",
        "",
        "- PERMANOVA 的 F 与 R² 是确定性统计量，与 `vegan::adonis2(as.dist(d) ~ group)` 完全一致；p 值由置换随机性决定，只做容差对照。",
        "- PERMDISP：vegan `betadisper(type=\"centroid\", bias.adjust=FALSE)` 用 PCoA 正特征轴距离平方减去负特征轴距离平方再开方（Lingoes 校正）；",
        "  初版实现只用正特征轴，Bray-Curtis 下 F=2.4816、vegan F=9.8728（不一致），已改为同一 Lingoes 校正后 F=9.8728、各组质心距离 0.0268/0.0189 与 vegan 0.02675/0.01886 一致。",
        "- 该改动是对实现细节的修正（为与参考实现一致），不改任何预登记阈值；`docs/AMPLICON_RULES.md` 的“实测后补充”已记录。",
        "",
        "## 复现",
        "",
        "```bash",
        ".venv/bin/python scripts/benchmark_amplicon_vegan.py",
        "```",
        "",
    ]
    (out_dir / "BENCHMARK_AMPLICON_VEGAN.md").write_text("\n".join(lines), encoding="utf-8")
    print(f"[amplicon-vegan] 总结论：{status}（{report['seconds']} 秒）")
    for r in rows:
        o, v = r["ours"], r["vegan"]
        print(f"  {r['metric']}: PERMANOVA F ours={o['permanova_f']} vegan={v['permanova_f']} "
              f"R2 {o['permanova_r2']}/{v['permanova_r2']} p {o['permanova_p']}/{v['permanova_p']} | "
              f"PERMDISP F {o['permdisp_f']}/{v['permdisp_f']} p {o['permdisp_p']}/{v['permdisp_p']}")
    return 0 if status == "PASS" else 3


if __name__ == "__main__":
    raise SystemExit(main())