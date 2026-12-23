#!/usr/bin/env python3
"""T1 交付验收：bulk RNA、16S 与 bulk+单细胞联合分析各跑一遍甲方路径（公开数据），逐项机器核对。

每个模态检查：出包命令成功；MD5.txt 与全包一致；数值核对 0 项不符；包内 repro/run.sh
重跑后结果表一致；交换比较方向返工后标签与效应方向同步更新，且原包未改动。

用法：python scripts/accept_t1.py [--out 目录]     退出码 0=全部通过
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ENV = {**os.environ, "PYTHONPATH": str(ROOT),
       "PATH": f"{Path(sys.executable).parent}{os.pathsep}{os.environ.get('PATH', '')}"}
CHECKS: list[tuple[str, str, bool, str]] = []


def check(modality: str, name: str, ok: bool, detail: str = "") -> None:
    CHECKS.append((modality, name, bool(ok), detail))
    print(f"{'PASS' if ok else 'FAIL'}  {modality:6} {name}  {detail}", flush=True)


def run(cmd: list[str], log: Path) -> bool:
    with log.open("w") as fh:
        return subprocess.run(cmd, cwd=ROOT, env=ENV, stdout=fh, stderr=subprocess.STDOUT).returncode == 0


def cli(*args: str) -> list[str]:
    return [sys.executable, "-m", "omicsflow", *args]


def md5_problems(pkg: Path) -> list[str]:
    listed = {}
    for line in (pkg / "MD5.txt").read_text(encoding="utf-8").splitlines():
        digest, rel = line.split("  ", 1)
        listed[rel] = digest
    actual = {p.relative_to(pkg).as_posix() for p in pkg.rglob("*") if p.is_file()} - {"MD5.txt"}
    bad = sorted(actual ^ set(listed))
    bad += [r for r in actual & set(listed)
            if hashlib.md5((pkg / r).read_bytes()).hexdigest() != listed[r]]
    return bad


def package_checks(modality: str, label: str, pkg: Path, sup: str = "0.SupFile",
                   report: str = "6.Report") -> None:
    problems = md5_problems(pkg)
    check(modality, f"{label}: MD5 全包一致", not problems, str(problems[:3]) if problems else "")
    record = json.loads((pkg / sup / "crosscheck_run.json").read_text(encoding="utf-8"))
    summary = (record.get("verify") or {}).get("summary") or {}
    check(modality, f"{label}: 数值核对无不符",
          bool(summary.get("total")) and summary.get("refuted") == 0,
          f"{summary.get('verified', 0)}/{summary.get('total', 0)}")
    missing = [f for f in ("README.md", "METHODS.md", "QC_SUMMARY.md", f"{report}/report.html",
                           "repro/run.sh", "SOFTWARE_VERSIONS.tsv") if not (pkg / f).is_file()]
    check(modality, f"{label}: 交付文件齐全", not missing, ", ".join(missing))


def rerun_checks(modality: str, pkg: Path, rerun: Path, tables: list[str], log: Path) -> None:
    ok = run(["bash", str(pkg / "repro" / "run.sh")], log)
    check(modality, "包内 repro/run.sh 重跑成功", ok, "" if ok else str(log))
    if ok:
        diff = [t for t in tables if (pkg / t).read_bytes() != (rerun / t).read_bytes()]
        check(modality, "重跑结果表逐字节一致", not diff, ", ".join(diff))


def rnaseq(work: Path) -> None:
    counts = ROOT / ".cache/o19/data/rnaseq_featurecounts_merged_gene_counts.tsv"
    sheet = ROOT / ".cache/o19/inputs/samplesheet.csv"
    if not counts.is_file() or not sheet.is_file():
        check("rnaseq", "公开输入存在", False, "缺 .cache/o19（见 datasets/gate_registry.json rnaseq_o19）")
        return
    base = ["deliver", "--matrix", str(counts), "--metadata", str(sheet), "--group-column", "treatment"]
    first, swapped = work / "rna", work / "rna_swapped"
    for label, out, ref in (("首次", first, "Control"), ("返工", swapped, "Treated")):
        if not run(cli(*base, "--reference", ref, "--out", str(out)), work / f"{out.name}.log"):
            check("rnaseq", f"{label}: 出包命令", False, str(work / f"{out.name}.log"))
            return
    package_checks("rnaseq", "首次", first)
    a_name = "4.Differential/differential/treatment_Control_Treated.tsv"
    rerun_checks("rnaseq", first, work / "rna_rerun", [a_name, "4.Differential/normalised_counts.tsv"],
                 work / "rna_rerun.log")
    package_checks("rnaseq", "返工", swapped)
    b_path = swapped / "4.Differential/differential/treatment_Treated_Control.tsv"
    check("rnaseq", "返工: 比较标签更新", b_path.is_file(), b_path.name)
    if b_path.is_file():
        merged = pd.read_csv(first / a_name, sep="\t").merge(
            pd.read_csv(b_path, sep="\t"), on="gene_id", suffixes=("_a", "_b")).dropna(
            subset=["log2FoldChange_a", "log2FoldChange_b"])
        worst = float(np.abs(merged.log2FoldChange_a + merged.log2FoldChange_b).max())
        check("rnaseq", "返工: log2FC 方向取反", len(merged) > 0 and worst < 1e-4,
              f"{len(merged)} 基因，最大残差 {worst:.1e}")
    check("rnaseq", "返工后原包未改动", not md5_problems(first))


def amplicon(work: Path) -> None:
    inputs = work / "amp_inputs"
    if not run(["Rscript", "--vanilla", "scripts/gate/export_r_datasets.R", "dietswap", str(inputs)],
               work / "amp_export.log"):
        check("16S", "公开数据导出", False, str(work / "amp_export.log"))
        return
    base = ["amplicon", "--deliver", "--table", str(inputs / "table.tsv"), "--observations",
            str(inputs / "observations.tsv"), "--taxonomy", str(inputs / "taxonomy.tsv")]
    first, swapped = work / "amp", work / "amp_swapped"
    for label, out, ref, target in (("首次", first, "AFR", "AAM"), ("返工", swapped, "AAM", "AFR")):
        if not run(cli(*base, "--reference", ref, "--target", target, "--out", str(out)),
                   work / f"{out.name}.log"):
            check("16S", f"{label}: 出包命令", False, str(work / f"{out.name}.log"))
            return
    package_checks("16S", "首次", first)
    table = "4.Differential/analysis/differential_consensus.tsv"
    rerun_checks("16S", first, work / "amp_rerun",
                 [table, "4.Differential/analysis/permanova.tsv",
                  "4.Differential/analysis/alpha_diversity.tsv"], work / "amp_rerun.log")
    package_checks("16S", "返工", swapped)
    report = (swapped / "6.Report/report.html").read_text(encoding="utf-8")
    first_report = (first / "6.Report/report.html").read_text(encoding="utf-8")
    check("16S", "返工: 比较标签更新",
          "PERMANOVA（AAM vs AFR）" in first_report and "PERMANOVA（AFR vs AAM）" in report
          and "PERMANOVA（AAM vs AFR）" not in report)
    a = pd.read_csv(first / table, sep="\t").set_index("feature_id")
    b = pd.read_csv(swapped / table, sep="\t").set_index("feature_id")
    hit = a.index[a.consensus_significant & b.reindex(a.index).consensus_significant.fillna(False)]
    flipped = int((a.loc[hit, "direction"] != b.loc[hit, "direction"]).sum())
    total = int(a.consensus_significant.sum())
    check("16S", "返工: 共识特征方向取反", len(hit) > 0 and flipped == len(hit),
          f"共识 {total}→{int(b.consensus_significant.sum())}，共有 {len(hit)}，取反 {flipped}")
    check("16S", "返工后原包未改动", not md5_problems(first))


def joint(work: Path) -> None:
    python = ROOT / ".venv-sc/bin/python"
    raw = Path(os.environ.get("OMICSFLOW_JOINT_RAW",
                              (ROOT / ".cache").resolve().parent / "work/joint_data"))
    if not python.is_file() or not (raw / "GSE50244bulkeset.rds").is_file():
        check("joint", "公开输入与 .venv-sc 存在", False, f"缺 {python} 或 {raw}（OMICSFLOW_JOINT_RAW 可指定）")
        return
    first, swapped = work / "joint", work / "joint_swapped"
    for label, out, ref in (("首次", first, "Normal"), ("返工", swapped, "T2D")):
        log = work / f"{out.name}.log"
        if not run([str(python), "-m", "omicsflow", "joint", "--raw-dir", str(raw), "--out", str(out),
                    "--reference", ref], log):
            check("joint", f"{label}: 出包命令", False, str(log))
            return
        check("joint", f"{label}: 出包命令", True)
    package_checks("joint", "首次", first, sup="98.SupFile", report="99.Report")
    tables = ["02.Deconvolution/music_proportions.tsv", "02.Deconvolution/group_differences.tsv",
              "03.KnownTruth/known_truth_metrics.tsv", "04.BulkCellMapping/bulk_de_limma_voom.tsv",
              "04.BulkCellMapping/decoupler_celltype_activity.tsv", "05.PseudobulkDE/muscat_de_all.tsv"]
    ok = run(["env", f"OMICSFLOW_PYTHON={python}", "bash", str(first / "repro/run.sh"), str(raw)],
             work / "joint_rerun.log")
    check("joint", "包内 repro/run.sh 重跑成功", ok, "" if ok else str(work / "joint_rerun.log"))
    if ok:
        diff = [t for t in tables if (first / t).read_bytes() != (work / "joint_rerun" / t).read_bytes()]
        check("joint", "重跑结果表逐字节一致", not diff, ", ".join(diff))
    package_checks("joint", "返工", swapped, sup="98.SupFile", report="99.Report")
    a_text = (first / "99.Report/report.html").read_text(encoding="utf-8")
    b_text = (swapped / "99.Report/report.html").read_text(encoding="utf-8")
    check("joint", "返工: 比较标签更新",
          "T2D_vs_Normal" in (first / tables[4]).read_text() and "Normal_vs_T2D" in (swapped / tables[4]).read_text()
          and "T2D − Normal" in a_text and "Normal − T2D" in b_text and "T2D − Normal" not in b_text)
    for name, rel, keys, column in (
            ("bulk log2FC", tables[3], ["gene"], "logFC"),
            ("pseudobulk logFC", tables[5], ["cell_type", "gene"], "logFC"),
            ("marker 活性得分", tables[4], ["source"], "score")):
        a = pd.read_csv(first / rel, sep="\t")
        b = pd.read_csv(swapped / rel, sep="\t")
        merged = a.merge(b, on=keys, suffixes=("_a", "_b")).dropna(subset=[f"{column}_a", f"{column}_b"])
        worst = float(np.abs(merged[f"{column}_a"] + merged[f"{column}_b"]).max()) if len(merged) else 1.0
        check("joint", f"返工: {name}方向取反", len(merged) == len(a) == len(b) and worst < 1e-4,
              f"{len(merged)} 行，最大残差 {worst:.1e}")
    a = pd.read_csv(first / tables[1], sep="\t")
    b = pd.read_csv(swapped / tables[1], sep="\t")
    worst = float(np.abs(a.mean_diff_t2d_minus_normal + b.mean_diff_normal_minus_t2d).max())
    check("joint", "返工: 比例组间差方向取反", worst < 1e-12, f"最大残差 {worst:.1e}")
    check("joint", "返工后原包未改动", not md5_problems(first))


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--only", choices=["rnaseq", "amplicon", "joint"], help="只验一个模态")
    parser.add_argument("--out", type=Path, help="工作目录（默认临时目录，保留供检查）")
    args = parser.parse_args()
    work = (args.out or Path(tempfile.mkdtemp(prefix="omicsflow-t1-"))).resolve()
    work.mkdir(parents=True, exist_ok=True)
    if any(work.iterdir()):
        parser.error(f"--out 须为空目录：{work}")
    for name, func in (("rnaseq", rnaseq), ("amplicon", amplicon), ("joint", joint)):
        if args.only in (None, name):
            func(work)
    failed = [c for c in CHECKS if not c[2]]
    print(f"\n{len(CHECKS) - len(failed)}/{len(CHECKS)} 通过；工作目录 {work}")
    return 1 if failed or not CHECKS else 0


if __name__ == "__main__":
    raise SystemExit(main())
