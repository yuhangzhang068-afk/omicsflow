"""Orchestration for the scrna modality (CLI entry: ``omicsflow scrna``).

The public entry points are :func:`run_scrna` and :func:`cmd_scrna`.
"""

from __future__ import annotations

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp

from . import __version__ as _scrna_version  # noqa: F401  (set in __init__.py)
from .annotation import MARKER_PANELS, annotate_cells, evaluate_annotation
from .common import (CORE_LEVELS, LEVEL_META, MODALITY, PACKAGE_ROOT, ScrnaError,
                     pkg_version, r_version, sanitize_paths, set_seeds, software_versions,
                     write_json, write_tsv_gz)
from .composition import run_composition
from .crosscheck import build_claims_pack, verify_pack
from .de import run_pseudobulk_de
from .delivery import (make_dirs, write_delivery_json, write_md5, write_module_readme,
                       write_result_tree, write_top_readme)
from .enrichment import run_enrichment
from .io import load_input
from .markers import compute_markers
from .plots import (FigureBook, plot_annotation, plot_clustering, plot_composition, plot_de,
                    plot_enrichment, plot_hvg_pca, plot_integration, plot_markers, plot_qc,
                    plot_trajectory)
from .preprocess import DEFAULT_RESOLUTIONS, PRIMARY_RESOLUTION, run_preprocess
from .qc import run_qc
from .report import write_reports
from .trajectory import run_trajectory


def _tsv(df: pd.DataFrame, path: Path, index: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=index)


def _dedup_warnings(warnings: list[dict]) -> list[dict]:
    seen = set()
    out = []
    for w in warnings:
        key = (w.get("code"), w.get("zh"))
        if key in seen:
            continue
        seen.add(key)
        out.append(w)
    return out


def _sanitize_meta(meta: dict) -> dict:
    return sanitize_paths(meta, PACKAGE_ROOT.parent)


def run_scrna(
    input: str,
    out: str,
    *,
    name: str | None = None,
    observations: str | None = None,
    group_column: str | None = None,
    sample_column: str | None = None,
    batch_column: str | None = None,
    reference: str | None = None,
    target: str | None = None,
    seed: int = 123,
    subsample: int | None = None,
    organism: str = "human",
    n_top_genes: int = 2000,
    n_pcs: int = 30,
    resolution: float = PRIMARY_RESOLUTION,
    resolutions: tuple[float, ...] = DEFAULT_RESOLUTIONS,
    do_tsne: bool = True,
    do_enrichment: bool = True,
    gsea_perms: int = 1000,
    skip_export_html: bool = False,
    expected_doublet_rate: float = 0.06,
    stability_repeats: int = 3,
) -> dict:
    """Run the complete scrna pipeline and write the delivery package to ``out``."""
    started = time.time()
    timings: dict[str, float] = {}
    out_root = Path(out).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    name = name or out_root.name
    set_seeds(seed)

    # ---------- 1. input ----------
    t0 = time.time()
    if organism not in ("human", "mouse"):
        raise ScrnaError(f"organism 必须是 human 或 mouse，得到 {organism!r}", code="E_SCRNA_INPUT")
    adata, info_io = load_input(
        input, observations=observations, group_column=group_column,
        sample_column=sample_column, batch_column=batch_column,
        seed=seed, subsample=subsample, organism=organism,
    )
    sample_col = info_io.get("sample_column")
    group_col = info_io.get("group_column")
    batch_col = info_io.get("batch_column")
    if info_io.get("input_format") == "h5ad" and group_col is None and sample_col is None:
        raise ScrnaError(
            "h5ad 输入未发现样本/分组候选列；请用 --group-column/--sample-column/--batch-column 指定",
            code="E_SCRNA_DESIGN",
            hint="adata.obs 中应有 sample/group/batch 等列，或提供 --observations 表",
        )
    # if a sample contains more than one group (e.g. pooled design), split sample into sample x group
    extra_warnings: list[dict] = []
    if group_col:
        sg = adata.obs.groupby(adata.obs["sample"].astype(str))[group_col].nunique()
        if (sg > 1).any():
            adata.obs["sample_original"] = adata.obs["sample"].astype(str)
            adata.obs["sample"] = (adata.obs["sample"].astype(str) + "__" + adata.obs[group_col].astype(str))
            extra_warnings.append({
                "code": "W_SAMPLE_COMBINED", "level": "blue",
                "zh": "检测到同一样本包含多个分组水平，已按 样本×分组 拆分 sample 列用于伪批量聚合。",
                "en": "Some samples contain multiple group levels; the sample column was split by sample x group for pseudobulk aggregation.",
            })
            info_io["n_samples"] = int(adata.obs["sample"].nunique())
    if batch_col == "sample":
        batch_col = None
    info_io["sample_column_used"] = "sample"
    timings["import"] = time.time() - t0

    # ---------- 2. QC + doublets ----------
    t0 = time.time()
    adata, qc, qc_tables = run_qc(
        adata, organism=organism, seed=seed,
        batch_key=batch_col if batch_col and batch_col in adata.obs.columns
        and adata.obs[batch_col].nunique() > 1 else None,
        expected_doublet_rate=expected_doublet_rate,
    )
    timings["qc_doublets"] = time.time() - t0
    if adata.n_obs < 20 or adata.n_vars < 20:
        raise ScrnaError(f"QC 后数据过小（{adata.n_obs} 细胞 × {adata.n_vars} 基因），无法继续分析",
                         code="E_SCRNA_QC", hint="检查输入矩阵方向、阈值或减少过滤")

    # ---------- 3. normalization / HVG / PCA / integration / clustering ----------
    t0 = time.time()
    adata, pre = run_preprocess(
        adata, sample_col="sample", group_col=group_col, batch_col=batch_col,
        seed=seed, n_top_genes=n_top_genes, n_pcs=n_pcs, resolutions=tuple(resolutions),
        primary_resolution=resolution, do_tsne=do_tsne, stability_repeats=stability_repeats,
    )
    adata.uns["scrna_use_rep"] = pre["use_rep"]
    timings["preprocess"] = time.time() - t0

    # ---------- 4. markers ----------
    t0 = time.time()
    markers, top5 = compute_markers(adata, cluster_key="cluster", seed=seed, n_genes=200)
    timings["markers"] = time.time() - t0

    # ---------- 5. annotation ----------
    t0 = time.time()
    ann_tables, ann_info = annotate_cells(adata, marker_table=markers, seed=seed)
    cell_types = pd.Series(ann_tables["cell_types"]["cell_type"].to_numpy(),
                           index=ann_tables["cell_types"]["cell"].to_numpy()).reindex(adata.obs_names)
    timings["annotation"] = time.time() - t0

    # ---------- 6. pseudobulk DE ----------
    t0 = time.time()
    # When no cell passes the annotation gate (e.g. simulated / non-PBMC data without marker
    # panels), pseudobulk DE falls back to clusters as the cell-group factor and says so.
    if float(ann_info.get("assigned_fraction", 0.0)) == 0.0:
        de_cell_types = pd.Series(
            "cluster_" + adata.obs["cluster"].astype(str).to_numpy(),
            index=adata.obs_names).reindex(adata.obs_names)
    else:
        de_cell_types = cell_types.astype(str).replace({"未注释": "未注释", "Unannotated": "未注释"})
    de_tables, de_info = run_pseudobulk_de(
        adata, de_cell_types, group_col=group_col, batch_col=batch_col,
        reference=reference, target=target, seed=seed,
    )
    de_info["cell_group_source"] = (
        "cluster (annotation gate assigned 0 cells)" if float(ann_info.get("assigned_fraction", 0.0)) == 0.0
        else "annotated cell_type")
    if float(ann_info.get("assigned_fraction", 0.0)) == 0.0:
        extra_warnings.append({
            "code": "W_DE_CLUSTER_PROXY", "level": "yellow",
            "zh": "注释门禁未赋值任何细胞：伪批量差异表达以聚类簇作为细胞群代理（cluster_0, cluster_1, ...），结果按簇解读。",
            "en": "Annotation gate assigned no cells: pseudobulk DE uses clusters as cell-group proxies (cluster_0, cluster_1, ...); interpret results per cluster.",
        })
    timings["pseudobulk_de"] = time.time() - t0
    timings["pseudobulk_de"] = time.time() - t0

    # ---------- 7. composition ----------
    t0 = time.time()
    comp_tables, comp_info = run_composition(adata, cell_types, group_col=group_col,
                                             reference=reference, target=target)
    timings["composition"] = time.time() - t0

    # ---------- 8. enrichment ----------
    t0 = time.time()
    if do_enrichment:
        enr_info, enr_tables = run_enrichment(
            de_tables.get("pseudobulk_de"), markers, organism,
            out_root / "10.Enrichment", seed=seed, permutation_num=gsea_perms,
        )
    else:
        enr_info = {"ran": False, "reason": "disabled by --no-enrichment", "gsea_tables": [],
                    "ora_tables": [], "n_gsea_sets": 0, "n_ora_terms": 0}
        enr_tables = {"enrichment_summary": pd.DataFrame(
            columns=["analysis", "unit", "contrast", "gene_set", "n_tested", "n_sig_fdr25",
                     "n_sig_fdr5", "top_terms", "table", "note"])}
    timings["enrichment"] = time.time() - t0

    # ---------- 9. exploratory trajectory ----------
    t0 = time.time()
    adata, trj_info, trj_tables = run_trajectory(adata, seed=seed)
    timings["trajectory"] = time.time() - t0

    # ---------- 10. collect warnings ----------
    warnings: list[dict] = []
    warnings += qc.get("warnings", [])
    warnings += pre.get("warnings", [])
    warnings += extra_warnings
    warnings += de_info.get("warnings", [])
    warnings += comp_info.get("warnings", [])
    if group_col is None:
        warnings.append({
            "code": "W_NO_GROUP_COLUMN", "level": "yellow",
            "zh": "未发现分组列：差异表达与细胞比例检验仅作描述。",
            "en": "No group column found; differential expression and composition are descriptive only.",
        })
    if ann_info.get("missing_all_markers"):
        warnings.append({
            "code": "W_ANNOTATION_NO_MARKERS", "level": "yellow",
            "zh": "数据基因名与内置人 PBMC 标志面板无交集，所有细胞标为未注释（不强行注释）。",
            "en": "No gene symbols overlap the built-in human PBMC marker panels; all cells are unannotated (no hard assignment).",
        })
    elif ann_info.get("assigned_fraction", 0) < 0.3:
        warnings.append({
            "code": "W_LOW_ANNOTATION_RATE", "level": "yellow",
            "zh": f"注释赋值比例仅 {ann_info['assigned_fraction'] * 100:.1f}%（<30%）：可能不是人 PBMC 数据或标志面板不适配，请人工复核。",
            "en": f"Only {ann_info['assigned_fraction'] * 100:.1f}% of cells were assigned (<30%): the data may not be human PBMC or the marker panels may not fit; manual review is needed.",
        })
    if trj_info.get("ran"):
        pass
    warnings = _dedup_warnings(warnings)
    qc["warnings"] = warnings

    # ---------- 11. write tables into numbered directories ----------
    levels = [lv for lv in CORE_LEVELS]
    if trj_info.get("ran"):
        levels.append("11.Trajectory")
    # keep canonical order
    levels = [lv for lv in LEVEL_META.keys() if lv in levels]
    make_dirs(out_root, levels)

    # 01.RawData
    input_manifest = {
        "input_format": info_io.get("input_format"),
        "source_pointer": str(input),
        "observations_pointer": str(observations) if observations else None,
        "n_cells_input": info_io.get("n_cells_input"),
        "n_genes_input": info_io.get("n_genes_input"),
        "obs_columns": info_io.get("obs_columns"),
        "sample_column": sample_col, "group_column": group_col, "batch_column": batch_col,
        "subsample": info_io.get("subsample"),
        "files": info_io.get("files", []),
    }
    write_json(out_root / "01.RawData" / "input_manifest.json", input_manifest)
    write_module_readme(
        out_root / "01.RawData", "01.RawData",
        [("input_manifest.json", "输入格式、维度、哈希与列映射清单（不复制大矩阵）",
          "Input format, dimensions, hashes and column mapping (large matrix not copied)")],
        "先看 input_manifest.json 确认输入文件哈希、细胞/基因数和自动识别的样本/分组/批次列。",
        "Check input_manifest.json for file hashes, dimensions and the auto-detected sample/group/batch columns.",
        "输入路径仅作指向记录；矩阵不复制进交付包。文件哈希为 sha256。",
        "The source path is a pointer only; the matrix is not duplicated in the package. Hashes are sha256.",
    )

    # 02.QC
    _tsv(qc_tables["cell_qc"], out_root / "02.QC" / "cell_qc.tsv")
    _tsv(qc_tables["thresholds"], out_root / "02.QC" / "thresholds.tsv")
    _tsv(qc_tables["doublets"], out_root / "02.QC" / "doublets.tsv")
    write_json(out_root / "02.QC" / "qc.json", qc)
    write_json(out_root / "qc.json", qc)
    write_module_readme(
        out_root / "02.QC", "02.QC",
        [("cell_qc.tsv", "每个细胞的 nFeature/nCount/线粒体比例/核糖体比例与过滤标记", "Per-cell QC metrics and filter flags"),
         ("thresholds.tsv", "各指标的 MAD 自适应阈值与剔除数量", "MAD adaptive thresholds and counts removed"),
         ("doublets.tsv", "scrublet 双细胞得分与预测标记", "scrublet doublet score and prediction"),
         ("qc.json", "质控汇总、阈值、双细胞与全部警示 / summary, thresholds, doublet stats and warnings", "QC summary, thresholds, doublet stats and warnings")],
        "cell_qc.tsv 中 pass_qc=true 且 pass_doublet=true 的细胞进入后续分析；阈值含义见 thresholds.tsv。",
        "Cells with pass_qc=true and pass_doublet=true enter downstream analysis; see thresholds.tsv for bounds.",
        "nFeature/nCount 取原始尺度 median−3×MAD 为下界；线粒体比例取 median+3×MAD 为上界；MAD 为正态一致尺度 1.4826×median(|x−median|)；MAD=0 时回退 IQR 规则并在 qc.json 标记 fallback_iqr。核糖体比例仅记录不剔除。",
        "Lower bounds for nFeature/nCount = median-3*MAD on the raw scale; upper bound for mitochondrial fraction = median+3*MAD; MAD is normal-consistent (1.4826*median(|x-median|)); MAD=0 falls back to IQR and is flagged fallback_iqr in qc.json. Ribosomal fraction is recorded only.",
    )

    # 03.Normalization_HVG
    _tsv(pre["hvg_table"], out_root / "03.Normalization_HVG" / "hvg.tsv")
    norm_info = {
        "normalization": "library-size target_sum=1e4 + log1p",
        "hvg": pre["hvg"],
        "pca": pre["pca"],
        "embedding_used_for_clustering": pre["use_rep"],
    }
    write_json(out_root / "03.Normalization_HVG" / "normalization.json", norm_info)
    write_module_readme(
        out_root / "03.Normalization_HVG", "03.Normalization_HVG",
        [("hvg.tsv", "高变基因排序表（rank=1 最可变）", "HVG ranking table (rank 1 = most variable)"),
         ("normalization.json", "标准化、HVG 与 PCA 参数/解释方差", "Normalization, HVG and PCA parameters/variance")],
        "按 rank 从小到大查看前 2000 个高变基因；normalization.json 记录 PCA 各主成分解释方差。",
        "Inspect the top 2000 genes by rank; normalization.json records PCA explained variance.",
        f"标准化 target_sum=10000 + log1p；HVG flavor={pre['hvg']['params']['flavor']}，n_top_genes={pre['hvg']['n_hvg']}；PCA 在 HVG 的 scale(max_value=10) 表达上做 {pre['pca']['n_comps']} 个成分。",
        f"Normalization target_sum=10000 + log1p; HVG flavor={pre['hvg']['params']['flavor']}, n_top_genes={pre['hvg']['n_hvg']}; PCA on scaled (max_value=10) HVG expression with {pre['pca']['n_comps']} components.",
    )

    # 04.Integration
    integ = pre["integration"]
    integ_metrics = {
        "performed": bool(integ.get("performed")), "method": "harmony",
        "batch_column": integ.get("batch_column"), "reason": integ.get("reason"),
        "n_batches": integ.get("n_batches"), "before": integ.get("before"),
        "after": integ.get("after"), "delta_mixing": integ.get("delta"),
        "metric_definition": "batch_mixing_score = 1 - |mean batch silhouette| on <=5000 deterministic subsample; iLISI = normalized mean inverse Simpson over k=15 neighbours (self excluded)",
    }
    write_json(out_root / "04.Integration" / "integration_metrics.json", integ_metrics)
    integ_files = [("integration_metrics.json", "Harmony 整合前后混合度指标与是否执行说明", "Harmony mixing metrics before/after and reason if skipped")]
    write_module_readme(
        out_root / "04.Integration", "04.Integration", integ_files,
        ("比较 before 与 after 的 batch_mixing_score 与 iLISI（0–1，越大越混合）；若 performed=false 请看 reason。"
         if integ.get("performed") else f"本例未做整合：{integ.get('reason')}。"),
        ("Compare before/after batch_mixing_score and iLISI (0-1, higher = better mixing); if performed=false see reason."
         if integ.get("performed") else f"No integration in this run: {integ.get('reason')}."),
        "只有存在 ≥2 个批次且批次与分组不完全混杂时才做 Harmony；混合度定义见 integration_metrics.json 的 metric_definition。",
        "Harmony runs only with >=2 batches not perfectly confounded with group; metric definitions are in integration_metrics.json.",
    )

    # 05.DimReduction_Clustering
    obs = adata.obs
    clusters_df = pd.DataFrame({
        "cell": adata.obs_names.astype(str),
        "barcode": obs["barcode"].astype(str).to_numpy() if "barcode" in obs.columns else adata.obs_names.astype(str),
        "sample": obs["sample"].astype(str).to_numpy(),
        "cluster": obs["cluster"].astype(str).to_numpy(),
        "leiden_resolution": float(pre["clustering"]["resolution_primary"]),
        "umap_1": adata.obsm["X_umap"][:, 0], "umap_2": adata.obsm["X_umap"][:, 1],
        "pca_1": adata.obsm["X_pca"][:, 0], "pca_2": adata.obsm["X_pca"][:, 1],
    })
    if group_col and group_col in obs.columns:
        clusters_df["group"] = obs[group_col].astype(str).to_numpy()
    if batch_col and batch_col in obs.columns:
        clusters_df["batch"] = obs[batch_col].astype(str).to_numpy()
    if "X_pca_harmony" in adata.obsm:
        clusters_df["harmony_1"] = adata.obsm["X_pca_harmony"][:, 0]
        clusters_df["harmony_2"] = adata.obsm["X_pca_harmony"][:, 1]
    if "X_tsne" in adata.obsm:
        clusters_df["tsne_1"] = adata.obsm["X_tsne"][:, 0]
        clusters_df["tsne_2"] = adata.obsm["X_tsne"][:, 1]
    _tsv(clusters_df, out_root / "05.DimReduction_Clustering" / "clusters.tsv")
    _tsv(pre["resolution_scan"], out_root / "05.DimReduction_Clustering" / "resolution_scan.tsv")
    _tsv(pre["pca_variance_table"], out_root / "05.DimReduction_Clustering" / "pca_variance.tsv")
    write_module_readme(
        out_root / "05.DimReduction_Clustering", "05.DimReduction_Clustering",
        [("clusters.tsv", "每个细胞的簇归属、分辨率与 PCA/UMAP/t-SNE/Harmony 坐标", "Per-cell cluster assignment, resolution and PCA/UMAP/t-SNE/Harmony coordinates"),
         ("resolution_scan.tsv", "各分辨率簇数与 80% 子采样稳定性 ARI", "Cluster count and 80% subsampling stability ARI per resolution"),
         ("pca_variance.tsv", "每个主成分解释方差比例", "Variance explained per PC")],
        "按 cluster 列分组统计细胞数；resolution_scan.tsv 用于判断簇数对分辨率的敏感性与稳定性。",
        "Group cells by the cluster column; use resolution_scan.tsv to judge resolution sensitivity and stability.",
        f"Leiden（leidenalg），主分辨率 {pre['clustering']['resolution_primary']}；kNN k=15；稳定性为 80% 子采样重复 {stability_repeats} 次的 ARI 中位数/最小值。",
        f"Leiden (leidenalg), primary resolution {pre['clustering']['resolution_primary']}; kNN k=15; stability = ARI median/min over {stability_repeats} 80% subsampling repeats.",
    )

    # 06.MarkerGenes
    _tsv(markers, out_root / "06.MarkerGenes" / "markers.tsv")
    write_json(out_root / "06.MarkerGenes" / "top_markers.json", top5)
    write_module_readme(
        out_root / "06.MarkerGenes", "06.MarkerGenes",
        [("markers.tsv", "各簇 Wilcoxon 标志基因（每簇前 200）", "Wilcoxon markers per cluster (top 200 each)"),
         ("top_markers.json", "各簇前 5 标志基因摘要", "Top-5 marker summary per cluster")],
        "按 cluster 筛选后按 score 降序阅读；pct_in_group 为簇内检出比例，pct_in_rest 为其余细胞检出比例。",
        "Filter by cluster and sort by score; pct_in_group/pct_in_rest are detection fractions inside/outside the cluster.",
        "Wilcoxon rank-sum（tie_correct=True），Benjamini-Hochberg 校正；仅用于簇内描述与候选标志，不等同于组间生物学差异检验。",
        "Wilcoxon rank-sum (tie_correct=True) with Benjamini-Hochberg correction; descriptive cluster markers, not a between-group biological test.",
    )

    # 07.CellAnnotation
    _tsv(ann_tables["cell_types"], out_root / "07.CellAnnotation" / "cell_types.tsv")
    _tsv(ann_tables["cluster_annotation"], out_root / "07.CellAnnotation" / "cluster_annotation.tsv")
    _tsv(ann_tables["cell_type_scores"], out_root / "07.CellAnnotation" / "celltype_scores.tsv")
    write_tsv_gz(ann_tables["cell_scores"], out_root / "07.CellAnnotation" / "cell_scores.tsv.gz")
    write_json(out_root / "07.CellAnnotation" / "annotation_info.json",
               {k: v for k, v in ann_info.items() if k not in ("cluster_summary",)})
    write_module_readme(
        out_root / "07.CellAnnotation", "07.CellAnnotation",
        [("cell_types.tsv", "逐细胞注释：cell,cluster,cell_type,confidence,method,notes", "Per-cell annotation: cell,cluster,cell_type,confidence,method,notes"),
         ("cluster_annotation.tsv", "簇水平注释依据、置信度、备选类型、参考标签与支持标志", "Cluster-level label basis, confidence, runner-up, reference label and supporting markers"),
         ("celltype_scores.tsv", "各簇在各细胞类型标志面板上的平均 z 分数", "Mean marker-panel z-scores per cluster and cell type"),
         ("cell_scores.tsv.gz", "逐细胞各类型打分", "Per-cell scores for every cell type"),
         ("annotation_info.json", "注释参数、面板与阈值", "Annotation parameters, panels and thresholds")],
        "cell_type 为最终注释（含“未注释”）；confidence 与 margin 越高越可信；reference_label 为内置参考标志表结果，可用于对照。",
        "cell_type is the final label (including unannotated); higher confidence and margin mean stronger evidence; reference_label is the built-in reference table result.",
        f"标志基因逐基因 z 标准化后取面板均值，簇水平相对置信度 top/(top+runner-up)；置信度 ≥{ann_info['confidence_min']} 且 margin ≥{ann_info['margin_min']} 才赋值，否则“未注释”（禁止硬注释）。面板为人 PBMC 8 类经典标志。",
        f"Per-gene z-scores averaged per panel, cluster-level relative confidence top/(top+runner-up); assigned only if confidence >= {ann_info['confidence_min']} and margin >= {ann_info['margin_min']}, else unannotated (no hard assignment). Panels are 8 canonical human PBMC cell types.",
    )

    # 08.DifferentialExpression
    de_cols_order = ["cell_type", "gene", "log2FoldChange", "pvalue", "padj", "direction", "contrast",
                     "baseMean", "stat"]
    de_table = de_tables["pseudobulk_de"]
    if de_table is not None and len(de_table):
        de_table = de_table[[c for c in de_cols_order if c in de_table.columns]]
    _tsv(de_table if de_table is not None else pd.DataFrame(columns=de_cols_order),
         out_root / "08.DifferentialExpression" / "pseudobulk_de.tsv")
    _tsv(de_tables["pseudobulk_summary"], out_root / "08.DifferentialExpression" / "pseudobulk_summary.tsv")
    if de_tables.get("pseudobulk_counts") is not None and len(de_tables["pseudobulk_counts"]):
        write_tsv_gz(de_tables["pseudobulk_counts"],
                     out_root / "08.DifferentialExpression" / "pseudobulk_counts.tsv.gz",
                     index_label="gene")
    write_module_readme(
        out_root / "08.DifferentialExpression", "08.DifferentialExpression",
        [("pseudobulk_de.tsv", "伪批量差异检验结果：cell_type,gene,log2FoldChange,pvalue,padj,direction,contrast", "Pseudobulk DE results"),
         ("pseudobulk_summary.tsv", "每个细胞类型×对比的样本数、是否检验、显著基因数", "Samples, tested flag and significant counts per cell type x contrast"),
         ("pseudobulk_counts.tsv.gz", "样本×细胞类型聚合的原始计数矩阵（可复算）", "Aggregated raw counts per sample x cell type (reproducible)")],
        "direction 为 up/down/ns（up=目标组较高，padj<0.05）；rows 以 cell_type 与 contrast 分组；显著基因需结合 pseudobulk_summary.tsv 的样本数阅读。",
        "direction is up/down/ns (up = higher in target, padj<0.05); group rows by cell_type and contrast; read together with sample counts in pseudobulk_summary.tsv.",
        "有重复时：按样本×细胞类型求原始计数和（每伪样本≥10 细胞）→ PyDESeq2（design=~group，配对设计加批次协变量）→ BH；每组重复<3 不检验并写警示。无重复时不做显著性检验，仅描述性 marker。",
        "With replicates: raw counts summed per sample x cell type (>=10 cells per pseudosample) -> PyDESeq2 (~group, plus batch covariate in paired designs) -> BH; <3 replicates/group is not tested and flagged. No replicates: descriptive markers only.",
    )

    # 09.Composition
    _tsv(comp_tables["composition"], out_root / "09.Composition" / "composition.tsv")
    _tsv(comp_tables["composition_test"], out_root / "09.Composition" / "composition_test.tsv")
    write_json(out_root / "09.Composition" / "composition_info.json", comp_info)
    write_module_readme(
        out_root / "09.Composition", "09.Composition",
        [("composition.tsv", "样本×细胞类型细胞数与比例：sample,group,cell_type,n_cells,proportion", "Sample x cell type counts and proportions"),
         ("composition_test.tsv", "Beta-Binomial 样本级检验结果（或仅描述说明）", "Beta-Binomial sample-level test results (or descriptive note)"),
         ("composition_info.json", "检验参数与显著项计数", "Test parameters and significant counts")],
        "先看 composition.tsv 各样本组成，再看 composition_test.tsv 的 padj（仅每组样本≥3 时给出）；比例是相对组成，不是绝对丰度。",
        "Inspect composition.tsv per sample, then padj in composition_test.tsv (only with >=3 samples/group); proportions are relative composition, not absolute abundance.",
        "检验：Beta-Binomial GLM（样本为观测单位，组别固定效应，估计超离散），似然比检验 1 df，BH；每组样本<3 时只描述不检验。",
        "Test: Beta-Binomial GLM (sample-level observations, group fixed effect, estimated overdispersion), 1-df LRT, BH; <3 samples/group is descriptive only.",
    )

    # 10.Enrichment
    write_module_readme(
        out_root / "10.Enrichment", "10.Enrichment",
        [("enrichment_summary.tsv", "所有富集分析摘要（分析类型、细胞类型、基因集、显著数、top terms）", "Summary of all enrichment analyses"),
         ("gsea_*.tsv", "各细胞类型×对比的 Hallmark GSEA 结果（gseapy prerank）", "Hallmark GSEA per cell type x contrast"),
         ("go_ora_*.tsv", "GO CC/MF 超几何过表达结果", "GO CC/MF hypergeometric ORA results")],
        "GSEA 表按 padj 升序；NES>0 表示在目标组方向富集。富集为关联性提示，不构成生物学结论。",
        "GSEA tables sorted by padj; NES>0 means enriched in the target direction. Enrichment is associative, not a biological conclusion.",
        f"仅用本地 GMT（{enr_info.get('gene_sets')}）；GSEA prerank permutation_num={gsea_perms}；GO ORA 对 padj<0.05 的上/下调基因做超几何检验并 BH 校正。无交集时如实写未运行（{enr_info.get('reason') or '已运行'}）。",
        f"Local GMTs only ({enr_info.get('gene_sets')}); GSEA prerank permutation_num={gsea_perms}; GO ORA hypergeometric on padj<0.05 up/down genes with BH. No overlap is recorded as not run ({enr_info.get('reason') or 'ran'}).",
    )

    # 11.Trajectory
    if trj_info.get("ran"):
        _tsv(trj_tables["paga_connectivities"], out_root / "11.Trajectory" / "paga_connectivities.tsv")
        _tsv(trj_tables["pseudotime"], out_root / "11.Trajectory" / "pseudotime.tsv")
        write_module_readme(
            out_root / "11.Trajectory", "11.Trajectory",
            [("paga_connectivities.tsv", "PAGA 簇间连通性矩阵（探索性）", "PAGA cluster connectivity matrix (exploratory)"),
             ("pseudotime.tsv", "逐细胞扩散拟时序 DPT（探索性，根为任意选取）", "Per-cell diffusion pseudotime (exploratory, arbitrary root)")],
            "连通性数值越高表示簇间转录组连续性越强；DPT 颜色只表示相对顺序，不代表真实时间。全部为探索性输出。",
            "Higher connectivity means stronger transcriptional continuity between clusters; DPT colour is relative order only, not real time. All exploratory.",
            f"scanpy PAGA + DPT；仅在 3–10 簇且细胞数≤10000 时运行；根细胞取簇 {trj_info.get('root_cluster')} 距质心最近者（探索性、任意根）。",
            f"scanpy PAGA + DPT; only with 3-10 clusters and <=10000 cells; root cell is nearest the centroid of cluster {trj_info.get('root_cluster')} (exploratory, arbitrary root).",
        )
    # when trajectory is not run the 11.Trajectory directory is not created (optional module)

    # 12.CellCellCommunication
    write_module_readme(
        out_root / "12.CellCellCommunication", "12.CellCellCommunication", [],
        "本轮依赖（LIANA/decoupler）未安装验证，未执行任何细胞通讯分析，标 [~] 未完成，不伪造结果。",
        "Not executed in this round (LIANA/decoupler dependency not validated); marked [~], no fabricated output.",
        "探索性分析，需在依赖与参考数据库许可证核实后实现。",
        "Exploratory; to be implemented after dependency and reference-database licences are verified.",
    )

    # ---------- 12. figures ----------
    t0 = time.time()
    qb = FigureBook(out_root)
    plot_qc(qb, qc_tables, qc)
    plot_hvg_pca(qb, adata, pre)
    plot_integration(qb, adata, pre)
    plot_clustering(qb, adata, pre)
    plot_markers(qb, adata, markers, ann_tables)
    plot_annotation(qb, adata, ann_tables, ann_info)
    plot_composition(qb, comp_tables)
    plot_de(qb, de_tables, de_info)
    plot_enrichment(qb, enr_tables)
    plot_trajectory(qb, adata, trj_tables, trj_info)
    qb.write_manifest()
    figures = qb.entries
    timings["figures"] = time.time() - t0

    # ---------- 13. SupFile ----------
    versions = software_versions()
    versions["r"] = r_version()
    write_json(out_root / "98.SupFile" / "software_versions.json", versions)
    params = {
        "modality": MODALITY, "name": name, "seed": int(seed), "organism": organism,
        "n_top_genes": int(n_top_genes), "n_pcs": int(n_pcs), "resolution": float(resolution),
        "resolutions": [float(r) for r in resolutions], "subsample": subsample,
        "reference": reference, "target": target,
        "group_column": group_col, "sample_column": sample_col, "batch_column": batch_col,
        "doublet": {"method": "scrublet", "expected_doublet_rate": expected_doublet_rate},
        "qc": {"mad_k": 3.0, "min_cells": int(qc["gene_filter_min_cells"]),
               "thresholds": qc["mad_thresholds"]},
        "annotation": {"marker_panels": MARKER_PANELS, "confidence_min": ann_info["confidence_min"],
                       "margin_min": ann_info["margin_min"],
                       "confidence_definition": ann_info["confidence_definition"]},
        "de": {"min_cells_per_sample": de_info["min_cells_per_sample"],
               "min_replicates_per_group": de_info["min_replicates_per_group"],
               "alpha": de_info["alpha"], "method": de_info["method"]},
        "composition": {"min_samples_per_group": 3, "method": comp_info.get("method")},
        "enrichment": {"gsea_perms": gsea_perms,
                       "gene_sets": enr_info.get("gene_sets")},
        "figure_dpi": 170,
    }
    write_json(out_root / "98.SupFile" / "params.json", params)
    engine_ref_placeholder = {
        "status": "not_run_in_cli",
        "note": "Run scripts/scrna/reference_compare.py --delivery <dir> --input <input> ... to populate the R reference comparison (scran/scater HVG + clustering, scDblFinder, optional SingleR).",
        "thresholds": {"hvg_overlap": 0.80, "cluster_ari": 0.70, "marker_jaccard_median": 0.50},
        "metrics": [],
    }
    write_json(out_root / "98.SupFile" / "engine_reference.json", engine_ref_placeholder)

    # ---------- 14. crosscheck pack ----------
    cluster_counts = (clusters_df.groupby("cluster").size().reset_index(name="n_cells")
                      .rename(columns={"index": "cluster"}))
    ctx = {
        "name": name, "params": params, "io": info_io, "qc": qc, "qc_tables": qc_tables,
        "preprocess": pre, "markers": markers, "annotation_tables": ann_tables,
        "annotation_info": ann_info, "de_tables": de_tables, "de_info": de_info,
        "comp_tables": comp_tables, "comp_info": comp_info, "enr_tables": enr_tables,
        "enr_info": enr_info, "trj_tables": trj_tables, "trj_info": trj_info, "traj_info": trj_info,
        "figures": figures, "warnings": warnings, "versions": versions,
        "cluster_counts": cluster_counts,
    }
    pack_dir = out_root / "98.SupFile" / "crosscheck_pack"
    cross_summary = build_claims_pack(pack_dir, ctx)
    record = verify_pack(pack_dir, out_root / "98.SupFile")
    verify_summary = record.get("verify", {}).get("summary") if record else None
    ctx["cross_summary"] = cross_summary
    ctx["verify_summary"] = verify_summary
    # engine reference may already exist from an external run; preserve if present
    ref_path = out_root / "98.SupFile" / "engine_reference.json"
    from .common import read_json
    try:
        r_ref = read_json(ref_path)
        if r_ref.get("status") == "not_run_in_cli":
            r_ref = None
    except Exception:  # noqa: BLE001
        r_ref = None
    ctx["r_reference"] = r_ref

    # ---------- 14b. SupFile README ----------
    write_module_readme(
        out_root / "98.SupFile", "98.SupFile", [
            ("software_versions.json", "Python/关键依赖与 R 版本记录", "Python/key dependency and R versions"),
            ("params.json", "全部运行参数（seed、阈值、注释面板、DE/整合设置）", "All run parameters (seed, thresholds, marker panels, DE/integration settings)"),
            ("engine_reference.json", "R 参考实现对照与 SingleR 参考注释一致性（由 scripts/scrna/reference_compare.py 写入）",
             "R reference comparison and SingleR concordance (written by scripts/scrna/reference_compare.py)"),
            ("crosscheck_pack/", "可独立复核的数值主张包（claims.json、数据表、验证报告）",
             "Independent numeric claim pack (claims.json, data tables, verification report)"),
            ("crosscheck_run.json", "crosscheck 工具运行记录与 VERIFIED/REFUTED 统计", "crosscheck runner record and VERIFIED/REFUTED summary"),
            ("crosscheck_pack/verify_report.json", "逐条主张核验结果", "Per-claim verification results"),
            ("timing.json", "各步骤耗时与总耗时（不参与复现哈希）", "Per-step and total runtime (excluded from reproducibility hash)"),
            ("r_reference/", "可选：R 参考脚本原始输出（HVG/聚类/marker/scDblFinder/SingleR）", "Optional: raw outputs of the R reference scripts"),
        ],
        "回答方法学可追溯性与数值核对问题：记录环境、参数、跨引擎对照与可复核主张。",
        "Answers methodological traceability and numeric verification: records environment, parameters, cross-engine comparison and verifiable claims.",
        "引擎对照阈值预登记见 docs/SC_SPATIAL_RULES.md（HVG top-2000 重叠 ≥0.80、聚类 ARI ≥0.70、top-20 marker Jaccard 中位数 ≥0.50）；不达标如实标记 deviation，不调阈值。",
        "Pre-registered reference thresholds (docs/SC_SPATIAL_RULES.md): HVG top-2000 overlap >=0.80, clustering ARI >=0.70, median top-20 marker Jaccard >=0.50; deviations are reported as-is and thresholds are never lowered.",
    )

    # ---------- 15. reports ----------
    report_info = {}
    if not skip_export_html:
        t0 = time.time()
        report_info = write_reports(out_root, ctx)
        timings["report"] = time.time() - t0
        write_module_readme(
            out_root / "99.Report", "99.Report", [
                ("report.html", "中英双语主报告（含内嵌图与图注）", "Bilingual main report with embedded figures and captions"),
                ("methods_zh.md", "中文方法学与阈值说明", "Chinese methods and thresholds"),
                ("methods_en.md", "English methods and thresholds", "English methods and thresholds"),
                ("figures.html", "图件汇总页（图注与如何阅读）", "Figure gallery with captions and how-to-read notes"),
            ],
            "回答“整体结果是什么、方法怎么做的”：汇总 QC、聚类、注释、差异表达、比例与探索性分析。",
            "Answers what the overall results are and how they were produced: QC, clustering, annotation, DE, composition and exploratory modules.",
            "只复述计算输出，不宣称生物学结论；探索性分析（轨迹/细胞通讯）在图注与目录名中标注。",
            "Reports computational outputs only, no biological claims; exploratory analyses are labelled.",
        )

    # ---------- 16. summary / manifest / readmes / md5 ----------
    summary = {
        "modality": MODALITY, "name": name,
        "n_cells_input": int(info_io["n_cells_input"]), "n_genes_input": int(info_io["n_genes_input"]),
        "n_cells_filtered": int(qc["n_cells_filtered"]), "n_genes_filtered": int(qc["n_genes_filtered"]),
        "n_clusters": int(pre["clustering"]["n_clusters"]),
        "n_hvg": int(pre["hvg"]["n_hvg"]),
        "annotation": {"n_assigned": ann_info["n_assigned"], "n_unannotated": ann_info["n_unannotated"],
                       "assigned_fraction": ann_info["assigned_fraction"],
                       "cluster_summary": ann_info["cluster_summary"]},
        "integration": {"performed": bool(integ.get("performed")),
                        "batch_column": integ.get("batch_column"),
                        "before": integ.get("before"), "after": integ.get("after")},
        "de": {"tested": bool(de_info.get("tested")), "contrasts": de_info.get("contrasts"),
               "tested_cell_types": de_info.get("tested_cell_types", 0),
               "n_significant_total": de_info.get("n_significant_total", 0),
               "design": de_info.get("design"), "reason": de_info.get("reason")},
        "composition": {"tested": bool(comp_info.get("tested")),
                        "n_significant": comp_info.get("n_significant", 0),
                        "reason": comp_info.get("reason")},
        "enrichment": {"ran": bool(enr_info.get("ran")),
                       "n_gsea_tables": len(enr_info.get("gsea_tables", [])),
                       "n_ora_tables": len(enr_info.get("ora_tables", [])),
                       "reason": enr_info.get("reason")},
        "trajectory": {"ran": bool(trj_info.get("ran")), "exploratory": True,
                       "reason": trj_info.get("reason")},
        "not_executed": ["12.CellCellCommunication (exploratory) [~]: LIANA/decoupler not validated"],
        "figures": len(figures),
        "report_embedded_figures": int(report_info.get("n_embedded_figures", len(figures)) if report_info else 0),
        "warnings": [{"code": w.get("code"), "level": w.get("level")} for w in warnings],
        "crosscheck": {"claims": cross_summary.get("claims"), "verify_summary": verify_summary},
    }
    write_json(out_root / "summary.json", summary)

    run_manifest = {
        "modality": MODALITY, "name": name, "pipeline": "omicsflow.scrna",
        "version": _scrna_version, "params": {k: v for k, v in params.items() if k != "annotation"},
        "input": _sanitize_meta({"format": info_io.get("input_format"),
                                  "n_cells_input": info_io.get("n_cells_input"),
                                  "n_genes_input": info_io.get("n_genes_input"),
                                  "sample_column": sample_col, "group_column": group_col,
                                  "batch_column": batch_col}),
        "steps": [
            {"name": "import", "status": "ok"},
            {"name": "qc_doublets", "status": "ok", "n_cells_raw": qc["n_cells_raw"],
             "n_cells_filtered": qc["n_cells_filtered"], "n_genes_filtered": qc["n_genes_filtered"]},
            {"name": "normalize_hvg_pca", "status": "ok", "n_hvg": pre["hvg"]["n_hvg"]},
            {"name": "integration", "status": "performed" if integ.get("performed") else "skipped",
             "reason": integ.get("reason")},
            {"name": "clustering", "status": "ok", "n_clusters": pre["clustering"]["n_clusters"]},
            {"name": "markers", "status": "ok", "n_rows": int(len(markers))},
            {"name": "annotation", "status": "ok", "assigned_fraction": ann_info["assigned_fraction"]},
            {"name": "pseudobulk_de", "status": "tested" if de_info.get("tested") else "descriptive_only"},
            {"name": "composition", "status": "tested" if comp_info.get("tested") else "descriptive_only"},
            {"name": "enrichment", "status": "ran" if enr_info.get("ran") else "skipped"},
            {"name": "trajectory", "status": "ran_exploratory" if trj_info.get("ran") else "skipped"},
            {"name": "cell_cell_communication", "status": "not_executed_[~]"},
        ],
    }
    write_json(out_root / "run_manifest.json", run_manifest)

    # top-level ReadMe
    top_sections = [
        {"title_zh": "数据来源与范围", "title_en": "Data scope",
         "text_zh": f"{info_io.get('n_cells_input')} 个输入细胞 × {info_io.get('n_genes_input')} 个基因；起点为计数矩阵，上游 FASTQ→矩阵不在范围内。",
         "text_en": f"{info_io.get('n_cells_input')} input cells x {info_io.get('n_genes_input')} genes; input starts from a count matrix (upstream FASTQ-to-matrix is out of scope)."},
        {"title_zh": "结果性质", "title_en": "Nature of results",
         "text_zh": "本交付只复述计算输出，不构成生物学结论；所有探索性分析均已在图注与模块 README 中标明“探索性”。",
         "text_en": "This delivery reports computational outputs only and makes no biological claims; exploratory analyses are labelled in figure captions and module READMEs."},
        {"title_zh": "数据安全", "title_en": "Data safety",
         "text_zh": "数据全程在本机离线处理，未上传到任何外部模型或网络服务。",
         "text_en": "All processing was local and offline; no data were uploaded to any external model or network service."},
        {"title_zh": "数值核对", "title_en": "Numeric crosscheck",
         "text_zh": f"共 {cross_summary.get('claims')} 条主张，结果见 98.SupFile/crosscheck_pack/verify_report.json。",
         "text_en": f"{cross_summary.get('claims')} claims; see 98.SupFile/crosscheck_pack/verify_report.json."},
    ]
    if not skip_export_html:
        write_top_readme(out_root, name, top_sections, figures, warnings)
        write_result_tree(out_root)

    # timing (excluded from reproducibility hash)
    timings["total"] = round(time.time() - started, 3)
    write_json(out_root / "98.SupFile" / "timing.json",
               {"timings_seconds": {k: round(v, 3) for k, v in timings.items()},
                "note": "timing.json is intentionally excluded from the reproducibility hash comparison"})

    # delivery.json + MD5
    all_files = sorted(p.relative_to(out_root).as_posix() for p in out_root.rglob("*") if p.is_file())
    all_files = [f for f in all_files if f not in ("MD5.txt",)]
    write_delivery_json(out_root, name, [lv for lv in levels if (out_root / lv).is_dir()],
                        all_files + ["MD5.txt"],
                        extra={"n_cells_filtered": int(qc["n_cells_filtered"]),
                               "n_clusters": int(pre["clustering"]["n_clusters"]),
                               "figures": len(figures)})
    write_md5(out_root)
    return {"out": str(out_root), "summary": summary, "timings": timings,
            "figures": len(figures), "claims": cross_summary.get("claims"),
            "verify_summary": verify_summary}


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="omicsflow scrna", description="Single-cell RNA-seq analysis (scrna modality)")
    parser.add_argument("--input", required=True, help="10x mtx dir, 10x .h5, .h5ad or .loom")
    parser.add_argument("--observations", default=None, help="cell-level or sample-level TSV/CSV")
    parser.add_argument("--out", required=True, help="delivery directory")
    parser.add_argument("--name", default=None)
    parser.add_argument("--group-column", default=None)
    parser.add_argument("--sample-column", default=None)
    parser.add_argument("--batch-column", default=None)
    parser.add_argument("--reference", default=None, help="reference group level (e.g. ctrl)")
    parser.add_argument("--target", default=None, help="target group level (e.g. stim)")
    parser.add_argument("--seed", type=int, default=123)
    parser.add_argument("--subsample", type=int, default=None)
    parser.add_argument("--organism", choices=["human", "mouse"], default="human")
    parser.add_argument("--resolution", type=float, default=PRIMARY_RESOLUTION)
    parser.add_argument("--no-tsne", action="store_true")
    parser.add_argument("--no-enrichment", action="store_true")
    parser.add_argument("--gsea-perms", type=int, default=1000)
    parser.add_argument("--skip-export-html", action="store_true")
    return parser


def cmd_scrna(args) -> int:
    """CLI handler compatible with ``omicsflow scrna`` (argparse Namespace)."""
    result = run_scrna(
        input=args.input,
        out=args.out,
        name=getattr(args, "name", None),
        observations=getattr(args, "observations", None),
        group_column=getattr(args, "group_column", None),
        sample_column=getattr(args, "sample_column", None),
        batch_column=getattr(args, "batch_column", None),
        reference=getattr(args, "reference", None),
        target=getattr(args, "target", None),
        seed=getattr(args, "seed", 123) or 123,
        subsample=getattr(args, "subsample", None),
        organism=getattr(args, "organism", "human") or "human",
        resolution=getattr(args, "resolution", PRIMARY_RESOLUTION) or PRIMARY_RESOLUTION,
        do_tsne=not getattr(args, "no_tsne", False),
        do_enrichment=not getattr(args, "no_enrichment", False),
        gsea_perms=getattr(args, "gsea_perms", 1000) or 1000,
        skip_export_html=bool(getattr(args, "skip_export_html", False)),
    )
    s = result["summary"]
    vs = result.get("verify_summary") or {}
    print(f"[scrna] delivery: {result['out']}")
    print(f"[scrna] cells={s['n_cells_filtered']} genes={s['n_genes_filtered']} clusters={s['n_clusters']} "
          f"figures={s['figures']} claims={result['claims']} verified={vs.get('verified')} refuted={vs.get('refuted')} "
          f"seconds={result['timings'].get('total')}")
    return 0


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return cmd_scrna(args)


if __name__ == "__main__":
    raise SystemExit(main())