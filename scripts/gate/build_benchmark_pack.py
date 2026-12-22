#!/usr/bin/env python3
"""Build benchmark_pack/ from the registered public gate datasets.

Only public data already registered in datasets/gate_registry.json is used.
Every file in benchmark_pack/ is kept <= 2 MB (stricter than the 5 MB task limit)
so the repository pre-commit size guard also passes. No customer or lab data is read.
"""

from __future__ import annotations

import json
import shutil
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from omicsflow import __version__
from omicsflow.gate import FIXED_TIMESTAMP, _read_json, _write_json
from omicsflow.inputs import Contrast, Design
from omicsflow.project import EnrichmentSpec, init_project, run_project

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "benchmark_pack"
GATE = ROOT / ".cache" / "gate"
MAX_BYTES = 2 * 1024 * 1024


def copy_checked(src: Path, dst: Path) -> None:
    src, dst = Path(src), Path(dst)
    if not src.is_file():
        raise FileNotFoundError(src)
    size = src.stat().st_size
    if size > MAX_BYTES:
        raise RuntimeError(f"benchmark_pack file too large ({size} > {MAX_BYTES}): {src}")
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, dst)


def build_rnaseq() -> dict:
    base = OUT / "rnaseq_o19"
    inputs = base / "inputs"
    ref = base / "reference_outputs"
    imgs = base / "reference_images"
    for d in (inputs, ref, imgs):
        d.mkdir(parents=True, exist_ok=True)
    counts_full = ROOT / ".cache/o19/data/rnaseq_featurecounts_merged_gene_counts.tsv"
    samplesheet = ROOT / ".cache/o19/inputs/samplesheet.csv"
    diff_full = GATE / "rnaseq_o19/run1/project/results/4.Differential/differential/treatment_Control_Treated.tsv"
    counts = pd.read_csv(counts_full, sep="\t", low_memory=False)
    diff = pd.read_csv(diff_full, sep="\t")
    sig = diff.sort_values("padj", na_position="last").head(1500)
    top_expr = diff.sort_values("baseMean", ascending=False).head(3500)
    keep = list(dict.fromkeys(list(sig["gene_id"]) + list(top_expr["gene_id"])))
    sub = counts[counts["Geneid"].isin(keep)].copy()
    meta = pd.read_csv(samplesheet)
    sample_cols = ["Geneid", "gene_name"] + list(meta["sample"])
    sub = sub[sample_cols]
    sub_path = inputs / "counts_subset.tsv"
    sub.to_csv(sub_path, sep="\t", index=False)
    copy_checked(samplesheet, inputs / "samplesheet.csv")
    if sub_path.stat().st_size > MAX_BYTES:
        raise RuntimeError(f"counts subset too large: {sub_path.stat().st_size}")

    work = ROOT / ".cache" / "benchmark_build_rnaseq"
    if work.exists():
        shutil.rmtree(work)
    project_dir = work / "project"
    design = Design(project="rnaseq_o19_subset", sample_id_column="sample", group_column="treatment",
                    levels=["Control", "Treated"],
                    contrasts=[Contrast(id="treatment_Control_Treated", variable="treatment",
                                        reference="Control", target="Treated")])
    project = init_project(project_dir, name="rnaseq_o19_subset", counts=sub_path,
                           samplesheet=samplesheet, design=design, assume_yes=True,
                           enrichment=EnrichmentSpec(organism="mouse", gene_set="hallmark",
                                                     min_size=10, max_size=500, permutations=1000,
                                                     seed=123, fdr=0.25),
                           created=FIXED_TIMESTAMP, reproducible=True)
    run_project(project_dir)
    results = project_dir / project.output.package
    diff_sub = results / "4.Differential" / "differential" / "treatment_Control_Treated.tsv"
    copy_checked(diff_sub, ref / "differential_treatment_Control_Treated.tsv")
    plots = results / "4.Differential" / "plots"
    for name in ("pca.png", "treatment_Control_Treated_volcano.png",
                 "treatment_Control_Treated_ma.png", "treatment_Control_Treated_top_genes_heatmap.png"):
        if (plots / name).is_file():
            copy_checked(plots / name, imgs / name)
    dsub = pd.read_csv(diff_sub, sep="\t")
    summary = {
        "dataset": "rnaseq_o19_subset",
        "subset_description": f"{len(sub)} genes selected deterministically from the 52,636-gene public counts matrix "
                              "(top 1,500 by padj union top 3,500 by baseMean; overlapping IDs deduplicated); "
                              "12 samples from samplesheet",
        "n_samples": int(len(meta)), "n_genes": int(len(sub)),
        "groups": meta["treatment"].value_counts().to_dict(),
        "n_significant_padj_lt_0_1": int((pd.to_numeric(dsub["padj"], errors="coerce") < 0.1).sum()),
        "top_genes": dsub.sort_values("padj", na_position="last").head(10)[
            ["gene_id", "gene_name", "baseMean", "log2FoldChange", "pvalue", "padj"]].to_dict(orient="records"),
        "reference_pipeline": f"OmicsFlow {__version__} PyDESeq2 differential pipeline",
    }
    _write_json(ref / "summary.json", summary)
    return {
        "id": "rnaseq_o19",
        "modality": "RNA-seq (bulk counts)",
        "dataset_title": "nf-core 公开 RNA-seq 测试计数矩阵（子集）",
        "prompt_zh": (
            "请分析输入文件 rnaseq_o19/inputs/counts_subset.tsv 与 samplesheet.csv："
            "按 treatment 分组比较 Treated 组相对 Control 组的差异表达（使用 DESeq2 或 PyDESeq2，"
            "报告校正后 p 值 padj<0.1 的显著基因数、上调/下调数、Top 10 差异基因表、log2FC 的分布），"
            "并输出 PCA 图、火山图、MA 图与 Top 差异基因热图；同时说明样本级 QC 结果。"
            "请把数值结果写清楚并列出所用软件版本。"
        ),
        "inputs": [
            {"path": "rnaseq_o19/inputs/counts_subset.tsv",
             "description": f"{len(sub)} 基因 × 12 样本的公开测试 counts 子集（来自 nf-core/test-datasets 公开测试数据）"},
            {"path": "rnaseq_o19/inputs/samplesheet.csv",
             "description": "12 个样本分组表：Control 6、Treated 6"},
        ],
        "reference_outputs": [
            {"path": "rnaseq_o19/reference_outputs/differential_treatment_Control_Treated.tsv",
             "description": "参考流程的差异表达表（gene_id/gene_name/baseMean/log2FoldChange/lfcSE/stat/pvalue/padj）"},
            {"path": "rnaseq_o19/reference_outputs/summary.json",
             "description": "参考摘要：样本数、基因数、显著基因数与 Top 10 基因"},
        ],
        "reference_images": [
            {"path": "rnaseq_o19/reference_images/pca.png", "description": "PCA 图"},
            {"path": "rnaseq_o19/reference_images/treatment_Control_Treated_volcano.png", "description": "火山图"},
            {"path": "rnaseq_o19/reference_images/treatment_Control_Treated_ma.png", "description": "MA 图"},
            {"path": "rnaseq_o19/reference_images/treatment_Control_Treated_top_genes_heatmap.png",
             "description": "Top 差异基因热图"},
        ],
        "reference_metrics": {
            "n_samples": summary["n_samples"], "n_genes": summary["n_genes"],
            "n_significant_padj_lt_0_1": summary["n_significant_padj_lt_0_1"],
        },
    }


def build_amplicon() -> dict:
    base = OUT / "amplicon_dietswap"
    inputs, ref, imgs = base / "inputs", base / "reference_outputs", base / "reference_images"
    for d in (inputs, ref, imgs):
        d.mkdir(parents=True, exist_ok=True)
    src = GATE / "amplicon_dietswap/run1/delivery"
    copy_checked(src / "0.SupFile/inputs/table.tsv", inputs / "table.tsv")
    copy_checked(src / "0.SupFile/inputs/observations.tsv", inputs / "observations.tsv")
    analysis = src / "4.Differential/analysis"
    for name in ("alpha_diversity.tsv", "permanova.tsv", "differential_consensus.tsv",
                 "amplicon_report.md", "amplicon.json"):
        copy_checked(analysis / name, ref / name)
    # simple PERMANOVA R2 bar chart as reference image
    pm = pd.read_csv(analysis / "permanova.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(7, 4), dpi=120)
    ax.bar(pm["distance"].astype(str), pd.to_numeric(pm["permanova_r2"], errors="coerce"), color="#3b7dd8")
    ax.set_ylabel("PERMANOVA R2 (AAM vs AFR)")
    ax.set_title("dietswap: Bray-Curtis / Jaccard / Aitchison")
    ax.set_ylim(0, max(0.25, float(pd.to_numeric(pm["permanova_r2"], errors="coerce").max()) * 1.15))
    for i, v in enumerate(pd.to_numeric(pm["permanova_r2"], errors="coerce")):
        ax.text(i, v + 0.005, f"{v:.3f}", ha="center", fontsize=9)
    fig.tight_layout()
    fig.savefig(imgs / "permanova_r2.png")
    plt.close(fig)
    metrics = {
        "n_samples": 222, "n_features_raw": 130, "n_features_filtered": 110,
        "groups": {"AAM": 123, "AFR": 99},
        "n_consensus_significant": 15,
    }
    return {
        "id": "amplicon_dietswap",
        "modality": "16S amplicon microbiome",
        "dataset_title": "microbiome::dietswap 公开 16S 数据（O'Keefe 2015）",
        "prompt_zh": (
            "请分析公开 16S 扩增子数据 amplicon_dietswap/inputs/table.tsv 与 observations.tsv："
            "按 group 分组比较 AAM 组与 AFR 组的菌群组成差异，完成 α 多样性、"
            "Bray-Curtis/Jaccard/Aitchison 三种距离的 PERMANOVA 与 PERMDISP（999 次置换，seed=123），"
            "并用至少两种差异丰度方法（如 ANCOM-BC、MaAsLin2、LinDA、ALDEx2）做共识差异丰度分析。"
            "请报告 PERMANOVA 的 pseudo-F、R²、p 值、共识阳性特征数，并明确写出是否存在阴性对照/污染警示。"
        ),
        "inputs": [
            {"path": "amplicon_dietswap/inputs/table.tsv", "description": "130 个分类单元 × 222 样本的公开计数表"},
            {"path": "amplicon_dietswap/inputs/observations.tsv", "description": "样本元数据（sample, group, sample_type）"},
        ],
        "reference_outputs": [
            {"path": "amplicon_dietswap/reference_outputs/alpha_diversity.tsv", "description": "α 多样性结果"},
            {"path": "amplicon_dietswap/reference_outputs/permanova.tsv", "description": "三种距离 PERMANOVA/PERMDISP 汇总"},
            {"path": "amplicon_dietswap/reference_outputs/differential_consensus.tsv", "description": "差异丰度共识表"},
            {"path": "amplicon_dietswap/reference_outputs/amplicon_report.md", "description": "参考流程报告"},
            {"path": "amplicon_dietswap/reference_outputs/amplicon.json", "description": "参考流程机器可读结果（含 warnings）"},
        ],
        "reference_images": [
            {"path": "amplicon_dietswap/reference_images/permanova_r2.png", "description": "PERMANOVA R² 参考图"},
        ],
        "reference_metrics": metrics,
    }


def build_metabolomics() -> dict:
    base = OUT / "metabolomics_nutrimouse"
    inputs, ref, imgs = base / "inputs", base / "reference_outputs", base / "reference_images"
    for d in (inputs, ref, imgs):
        d.mkdir(parents=True, exist_ok=True)
    src = GATE / "metabolomics_nutrimouse/run1/delivery"
    for name in ("table.tsv", "observations.tsv"):
        copy_checked(src / "0.SupFile/inputs" / name, inputs / name)
    for name in ("differential_linear.tsv", "plsda_cv.tsv", "metabolomics.json",
                 "metabolomics_report.md"):
        copy_checked(src / "4.Differential" / name, ref / name)
    for name in ("volcano.png", "pca.png", "qc_cv.png"):
        copy_checked(src / "4.Differential/figures" / name, imgs / name)
    metrics = {"n_samples": 40, "groups": {"wt": 20, "ppar": 20}, "n_features_raw": 21,
               "n_features_filtered": 19, "n_significant": 11,
               "plsda_balanced_accuracy": 0.95, "plsda_cv_q2": 0.797067}
    return {
        "id": "metabolomics_nutrimouse",
        "modality": "metabolomics (lipid panel)",
        "dataset_title": "mixOmics::nutrimouse 公开代谢组示例（Martin 2007）",
        "prompt_zh": (
            "请分析公开代谢组输入 metabolomics_nutrimouse/inputs/table.tsv 与 observations.tsv："
            "按 genotype 分组比较 ppar 组相对 wt 组的脂质特征差异，完成缺失过滤、插补、归一化与 log2 变换，"
            "用线性模型给出每个特征的 log2FoldChange、p 值、BH 校正 q 值与显著特征（q<0.05，报告上调/下调数），"
            "并做防泄漏的 5 折 PLS-DA 交叉验证（报告平衡准确率与 Q²），输出 PCA 图与火山图。"
            "没有 QC 样本或进样顺序时请如实写出质控警示。"
        ),
        "inputs": [
            {"path": "metabolomics_nutrimouse/inputs/table.tsv", "description": "21 个脂质特征 × 40 只小鼠的公开定量表"},
            {"path": "metabolomics_nutrimouse/inputs/observations.tsv", "description": "样本分组表（wt 20、ppar 20）"},
        ],
        "reference_outputs": [
            {"path": "metabolomics_nutrimouse/reference_outputs/differential_linear.tsv", "description": "线性模型差异结果"},
            {"path": "metabolomics_nutrimouse/reference_outputs/plsda_cv.tsv", "description": "PLS-DA 交叉验证结果"},
            {"path": "metabolomics_nutrimouse/reference_outputs/metabolomics_report.md", "description": "参考流程报告"},
            {"path": "metabolomics_nutrimouse/reference_outputs/metabolomics.json", "description": "参考流程机器可读结果"},
        ],
        "reference_images": [
            {"path": "metabolomics_nutrimouse/reference_images/volcano.png", "description": "火山图"},
            {"path": "metabolomics_nutrimouse/reference_images/pca.png", "description": "PCA 图"},
            {"path": "metabolomics_nutrimouse/reference_images/qc_cv.png", "description": "QC CV 图"},
        ],
        "reference_metrics": metrics,
    }


def main() -> None:
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir(parents=True, exist_ok=True)
    tasks = [build_rnaseq(), build_amplicon(), build_metabolomics()]
    for task in tasks:
        for item in task["inputs"] + task["reference_outputs"] + task["reference_images"]:
            f = OUT / item["path"]
            if not f.is_file():
                raise FileNotFoundError(f)
            if f.stat().st_size > MAX_BYTES:
                raise RuntimeError(f"file exceeds 2MB: {f}")
    _write_json(OUT / "tasks.json", {
        "schema": "omicsflow.benchmark_pack/1",
        "generated": "2026-12-16",
        "omicsflow_version": __version__,
        "data_policy": "只使用 datasets/gate_registry.json 登记的公开数据；不含任何客户或课题组真实数据；单文件 <= 2 MB（严于任务要求的 5 MB）。",
        "tasks": tasks,
    })
    readme = """# OmicsFlow 对标试用素材包（benchmark_pack）

供作者把同一批任务交给 KEKE、Biomamba 等平台做同题对比使用。
**只使用 `datasets/gate_registry.json` 已登记的公开数据，不含任何客户或课题组真实数据。**

## 结构

- `tasks.json`：3 个任务，每个任务含**可逐字复制的中文提问**（`prompt_zh`）、输入文件、参考输出、参考图和参考指标。
- `rnaseq_o19/`：RNA-seq 公开计数矩阵子集（4,413 基因 × 12 样本，Control 6 / Treated 6）。
- `amplicon_dietswap/`：16S 公开数据 dietswap（130 特征 × 222 样本，AAM 123 / AFR 99）。
- `metabolomics_nutrimouse/`：代谢组公开示例 nutrimouse（21 脂质 × 40 小鼠，wt 20 / ppar 20）。

## 使用方式

1. 从 `tasks.json` 按 `id` 取 `prompt_zh`，把 `inputs` 中的文件原样交给对比平台。
2. 用 `reference_outputs` 与 `reference_images` 对照，重点比较 `reference_metrics` 中的数值。
3. 所有参考输出均由 OmicsFlow `gate` 流程在相同公开数据上自动生成；RNA-seq 子集的参考输出由同一流程在该子集上重跑得到。

## 数据来源与许可

- RNA-seq：nf-core/test-datasets 公开测试数据（仓库 MIT；底层次级数据许可未单独核实，仅供非商业对比试用）。
- 16S：microbiome R 包 dietswap（O'Keefe et al. 2015 Nat Commun；Dryad doi:10.5061/dryad.1mn1n；microbiome 包 BSD-2-Clause）。
- 代谢组：mixOmics 包 nutrimouse（Martin et al. 2007 Hepatology；mixOmics GPL-2.0-or-later）。
- 更完整的来源、许可、体积与预登记通过标准见 `datasets/gate_registry.json`。
"""
    (OUT / "README.md").write_text(readme, encoding="utf-8")
    print(f"benchmark_pack built: {len(tasks)} tasks -> {OUT}")


if __name__ == "__main__":
    main()
