"""Delivery skeleton, bilingual READMEs, 00.ReadMe.html, MD5.txt and result_tree for spatial."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
from typing import Any

from .pipeline import VERSION as _VERSION


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _readme(title_zh: str, title_en: str, question_zh: str, question_en: str,
            files: list[tuple[str, str, str]], how_zh: str, how_en: str,
            method_zh: str, method_en: str) -> str:
    lines = [f"# {title_zh} / {title_en}", "",
             "## 这个模块回答什么问题 / What this module answers", "",
             f"- 中文：{question_zh}", f"- English: {question_en}", "",
             "## 文件说明 / Files", "",
             "| 文件 / File | 是什么 / What it is | 怎么读 / How to read |",
             "|---|---|---|"]
    for name, what, how in files:
        lines.append(f"| `{name}` | {what} | {how} |")
    lines += ["", "## 怎么读 / How to read", "", f"- 中文：{how_zh}", f"- English: {how_en}", "",
              "## 方法与阈值 / Methods and thresholds", "", f"- 中文：{method_zh}", f"- English: {method_en}", ""]
    return "\n".join(lines)


def _input_manifest(input_meta: dict) -> dict:
    files = []
    for item in input_meta.get("input_files", []) or []:
        files.append({"name": item.get("name"), "bytes": item.get("bytes")})
    return {
        "input_path": input_meta.get("input_path"),
        "input_format": input_meta.get("input_format"),
        "input_bytes": input_meta.get("input_bytes"),
        "files": files,
        "note": "大文件不复制进交付包；输入清单与大小来自运行记录。校验请对原始输入文件计算 sha256。",
    }


def write_delivery(out: Path, summary: dict, manifest: list[dict], meta: dict,
                   run_manifest: dict, reference: str | Path | None = None) -> None:
    out = Path(out)
    name = summary.get("name", "spatial")
    n_spots = summary.get("n_spots_filtered")
    n_spots_raw = summary.get("n_spots_raw")
    n_genes = summary.get("n_genes_filtered")
    n_domains = summary.get("n_spatial_domains")
    thresholds = summary.get("qc_thresholds", {})
    figs_count = len(manifest)
    warnings = summary.get("warnings", [])
    lig_status = summary.get("ligrec_status", "not_run")
    params = json.loads((out / "98.SupFile" / "params.json").read_text(encoding="utf-8")) if (out / "98.SupFile" / "params.json").is_file() else {}

    # 01 RawData
    (out / "01.RawData" / "input_manifest.json").write_text(
        json.dumps(_input_manifest(meta), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    (out / "01.RawData" / "README.md").write_text(_readme(
        "01.RawData｜输入清单与校验", "01.RawData | Input manifest and verification",
        "记录客户提供的输入文件是什么、有多大、在哪里；不复制大文件。",
        "Records what input files were supplied, their sizes and location; large files are not duplicated.",
        [("input_manifest.json", "输入文件清单、格式与字节数", "核对文件名与大小是否与客户提交一致")],
        "本目录仅用于溯源；原始数据不应在交付包内被修改。",
        "This folder is for provenance only; original data are never modified inside the delivery.",
        "不涉及算法阈值；输入文件与实际运行记录一致。",
        "No algorithmic thresholds; reflects the run-recorded input."), encoding="utf-8")

    # 02 QC
    (out / "02.QC" / "README.md").write_text(_readme(
        "02.QC｜spot 质控", "02.QC | Spot quality control",
        "有多少 spot/基因被保留，依据什么阈值过滤。",
        "How many spots/genes were retained and under which thresholds.",
        [("spot_qc.tsv", "每个 spot 的总 counts、检出基因数、线粒体比例、in_tissue 与 qc_pass", "按 qc_pass=1 查看保留 spot；检查阈值两侧是否有异常截断"),
         ("../qc.json", "QC 汇总、MAD 阈值与警示代码", "先看 thresholds 与 warnings")],
        "对比过滤前后 spot 数与阈值是否合理；警示代码必须在报告中处理。",
        "Compare raw vs retained spots against thresholds; warning codes are reported.",
        f"MAD 自适应阈值：{json.dumps(thresholds, ensure_ascii=False)}；过滤后 {n_spots}/{n_spots_raw} spot。",
        f"Adaptive MAD thresholds: {json.dumps(thresholds, ensure_ascii=False)}; retained {n_spots}/{n_spots_raw} spots."), encoding="utf-8")

    # 03 Normalization
    (out / "03.Normalization" / "README.md").write_text(_readme(
        "03.Normalization｜标准化与高变基因", "03.Normalization | Normalization and HVGs",
        "表达矩阵如何标准化、哪些高变基因用于降维。",
        "How expression was normalized and which HVGs drove dimensionality reduction.",
        [("hvg.tsv", "每个基因的均值、方差、高变标记与排名", "按 highly_variable 与 highly_variable_rank 查看"),
         ("../05_pca_variance_explained.png", "PCA 碎石图", "观察前若干主成分解释的方差比例")],
        "先看 hvg.tsv 中 highly_variable=TRUE 的基因数，再读 PCA 碎石图。",
        "Check the number of highly_variable=TRUE genes, then the PCA scree plot.",
        f"library-size 1e4 + log1p；HVG seurat flavor，n_top_genes={params.get('n_top_genes')}。",
        f"Library-size 1e4 + log1p; HVG seurat flavor, n_top_genes={params.get('n_top_genes')}."), encoding="utf-8")

    # 04 domains
    (out / "04.Clustering_SpatialDomains" / "README.md").write_text(_readme(
        "04.Clustering_SpatialDomains｜空间域与聚类", "04.Clustering_SpatialDomains | Spatial domains and clustering",
        "spot 被分到哪些空间域；与仅表达聚类有何差异；分辨率是否敏感。",
        "Which spatial domains spots fall into, how they compare with expression-only clusters, and resolution sensitivity.",
        [("spatial_domains.tsv", "每个 spot 的空间域、仅表达簇、UMAP 坐标与空间坐标", "按 spatial_cluster 着色画空间图；按 layer 列（若有）与人工标注对照"),
         ("resolution_scan.tsv", "Leiden 分辨率与簇数", "观察簇数是否随分辨率平稳变化"),
         ("domain_mean_expression.tsv", "各空间域的平均表达", "比较域间差异基因概况")],
        "空间域图与仅表达聚类图必须联读；不得仅凭聚类图宣称生物学区域。",
        "Read spatial-domain and expression-only maps together; never claim biological regions from clusters alone.",
        f"主结果：空间近邻平滑 PCA + KMeans（K={n_domains}，n_init=20）；对照：Leiden 仅表达聚类；阈值见 params.json。",
        f"Primary: spatial-neighbour smoothed PCA + KMeans (K={n_domains}, n_init=20); comparison: expression-only Leiden; see params.json."), encoding="utf-8")

    # 05 SVG
    (out / "05.SpatiallyVariableGenes" / "README.md").write_text(_readme(
        "05.SpatiallyVariableGenes｜空间可变基因", "05.SpatiallyVariableGenes | Spatially variable genes",
        "哪些基因在组织坐标上呈非随机的空间聚集；经典解剖 marker 是否空间可变。",
        "Which genes show non-random spatial clustering and whether canonical markers are spatially variable.",
        [("svg_moran.tsv", "基因、Moran's I、p 值、BH FDR", "按 padj<0.05 且 Moran's I 排序筛选；结合空间表达图"),
         ("canonical_markers_moran.tsv", "Prox1/Satb2/Mbp/Plp1 等经典 marker 的 Moran's I 与 FDR", "查看 present 与 padj 列")],
        "Moran's I 越大空间聚集越强；显著不等于因果或功能。",
        "Larger Moran's I means stronger spatial clustering; significance is not causality.",
        "squidpy Moran's I，解析 p 值，BH FDR 校正；基因集为 top HVG 加经典 marker。",
        "squidpy Moran's I with analytic p-values and BH FDR; gene set = top HVGs plus canonical markers."), encoding="utf-8")

    # 06 neighborhood
    (out / "06.Neighborhood_CoOccurrence" / "README.md").write_text(_readme(
        "06.Neighborhood_CoOccurrence｜邻域富集与共现", "06.Neighborhood_CoOccurrence | Neighbourhood enrichment and co-occurrence",
        "哪些空间域倾向相邻；不同距离上的共现概率如何。",
        "Which spatial domains tend to neighbour each other and how co-occurrence decays with distance.",
        [("nhood_enrichment.tsv", "空间域两两邻域富集 z-score 与计数", "z>0 表示相邻次数高于置换期望"),
         ("co_occurrence.tsv", "空间域在不同距离的条件共现概率", "看曲线随距离衰减快慢")],
        "邻域富集为描述性空间统计，不代表细胞间通讯。",
        "Neighbourhood enrichment is descriptive spatial statistics, not cell communication.",
        "squidpy nhood_enrichment（100 次置换）与 co_occurrence（interval=50）。",
        "squidpy nhood_enrichment (100 permutations) and co_occurrence (interval=50)."), encoding="utf-8")

    # 07 markers
    (out / "07.Markers_Overlay" / "README.md").write_text(_readme(
        "07.Markers_Overlay｜标志基因与空间叠图", "07.Markers_Overlay | Markers and spatial overlay",
        "各空间域高表达哪些基因；这些域在组织上落在哪里；是否与经典解剖标志一致。",
        "Which genes are high in each domain, where domains sit on tissue, and whether canonical markers agree.",
        [("markers.tsv", "每个空间域 top 50 Wilcoxon marker（score、logFC、p、padj、rank）", "按 cluster 与 rank 筛选"),
         ("markers_top20_per_domain.tsv", "每个空间域 top 20 marker", "用于快速核对 marker 与文献"),
         ("../figures/10_marker_heatmap.png 等", "marker 热图/点图与空间叠图", "先看热图块对角，再看空间图")],
        "marker 表达与空间图须一致；空间图仅展示计算输出。",
        "Markers should agree with spatial maps; maps only display computational output.",
        "scanpy Wilcoxon rank-sum，use_raw=False（log-normalized）；各域 top 50。",
        "scanpy Wilcoxon rank-sum on log-normalized data; top 50 per domain."), encoding="utf-8")

    # 08 ligrec
    lig_files = [("ligrec_exploratory.tsv", "探索性配体受体候选（若运行）", "仅作假设生成，必须看探索性标注")]
    if not str(lig_status).startswith("ran"):
        lig_files = [("README.md", "未运行说明", "本模块未生成配体受体结果")]
    (out / "08.LigandReceptor" / "README.md").write_text(_readme(
        "08.LigandReceptor｜配体受体（探索性）", "08.LigandReceptor | Ligand-receptor (exploratory)",
        "探索性检查空间域之间可能的配体-受体表达组合（不构成细胞通讯结论）。",
        "Exploratory look at possible ligand-receptor expression pairs across domains (not a cell-communication conclusion).",
        lig_files,
        "只能作为假设生成；图注与报告中均标‘探索性’。",
        "Hypothesis generation only; marked exploratory in captions and report.",
        f"状态：{lig_status}。使用 squidpy ligrec + OmniPath 时，阈值/置换次数见 params.json；不可达时不伪造结果。",
        f"Status: {lig_status}. When squidpy ligrec + OmniPath runs, see params.json; results are not fabricated when unreachable."), encoding="utf-8")

    # 09 deconvolution
    (out / "09.Deconvolution" / "README.md").write_text(_readme(
        "09.Deconvolution｜去卷积说明", "09.Deconvolution | Deconvolution note",
        "是否使用单细胞参考估计 spot 的细胞类型比例。",
        "Whether a single-cell reference was used to estimate spot cell-type proportions.",
        [("README.md", "去卷积范围与原因说明", "确认是否提供参考及本轮是否实现")],
        "未提供参考或未实现时不展示去卷积结果，也不用玩具参考替代。",
        "When no reference is supplied or method is not implemented, no deconvolution result is shown and no toy reference is used.",
        f"本轮实现状态：仅预留接口，未实现 cell2location/RCTD；reference={'provided (not run)' if reference else 'not provided'}。",
        f"This round: interface reserved, cell2location/RCTD not implemented; reference={'provided (not run)' if reference else 'not provided'}."), encoding="utf-8")

    # 98 SupFile
    (out / "98.SupFile" / "README.md").write_text(_readme(
        "98.SupFile｜方法学、版本与核对", "98.SupFile | Methods, versions and crosscheck",
        "本次运行为何可复现、用了什么版本、数值核对覆盖哪些主张。",
        "Why this run is reproducible, which versions were used, and which numeric claims were checked.",
        [("params.json", "完整参数与阈值", "复现时以此为准"),
         ("software_versions.json", "工具与版本", "核对版本差异"),
         ("crosscheck_pack/", "crosscheck 0.1 数值核对包（report.md/claims.json/manifest.json/data）", "运行 crosscheck verify 查看 VERIFIED/REFUTED"),
         ("engine_reference.json（由验收生成）", "Python 引擎与 R 参考实现对照记录", "只写实际数字与偏差")],
        "先读 params.json 与 crosscheck_pack/verify_report.json。",
        "Start with params.json and crosscheck_pack/verify_report.json.",
        "跨引擎对照与重复运行一致性由 gate 验收生成，不在交付时手工填写。",
        "Cross-engine comparison and reproducibility records are produced by gate validation, not hand-filled."), encoding="utf-8")

    # 99 Report
    (out / "99.Report" / "README.md").write_text(_readme(
        "99.Report｜报告与方法", "99.Report | Report and methods",
        "一份可直接阅读的主报告、方法学与图件汇总页。",
        "A readable main report, methods files and a figure gallery.",
        [("report.html", "中英双语主报告（内嵌全部图）", "浏览器直接打开；从‘数据与分析流程’读到结果与局限"),
         ("methods_zh.md / methods_en.md", "中英文方法细节", "核对参数与阈值"),
         ("figures.html", "图件汇总页", "按图注和‘如何阅读’核对每张图")],
        "先读主报告的警示与评估指标，再看图。",
        "Read warnings and evaluation metrics first, then figures.",
        "报告由运行记录自动生成；探索性图件带‘探索性’徽章。",
        "Report is generated from run records; exploratory figures carry an exploratory badge."), encoding="utf-8")

    # figures manifest to top-level figures/
    (out / "figures").mkdir(exist_ok=True)
    (out / "figures" / "figures_manifest.json").write_text(
        json.dumps(manifest, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    # compat symlinks for older gate paths
    for alias, target in (("0.SupFile", "98.SupFile"), ("6.Report", "99.Report")):
        alias_p = out / alias
        if alias_p.is_symlink() or alias_p.exists():
            if alias_p.is_symlink() or alias_p.is_file():
                try:
                    alias_p.unlink()
                except OSError:
                    pass
        if not alias_p.exists():
            try:
                os.symlink(target, alias_p)
            except OSError:
                pass

    # scan files for 00.ReadMe / MD5 / result tree
    all_files = []
    for root, dirs, files in os.walk(out):
        dirs.sort()
        for fn in sorted(files):
            p = Path(root) / fn
            if p.is_symlink() or fn == "MD5.txt":
                continue
            rel = p.relative_to(out).as_posix()
            if rel in ("00.ReadMe.html", "result_tree.html", "MD5.txt"):
                continue
            all_files.append((rel, p.stat().st_size))
    all_files.sort()

    # Offline delivery browser (shared renderer): both 00.ReadMe.html and result_tree.html.
    from ..deliver import render_delivery_browser
    glossary = [
        ["spot", "Visium 空间芯片上的一个检测点，包含若干细胞；不是单细胞。", "A Visium capture spot containing multiple cells; not a single cell."],
        ["UMI", "唯一分子标识符，用于计数转录本。", "Unique molecular identifier used for transcript counting."],
        ["HVG", "高变基因，用于降维与聚类。", "Highly variable gene used for dimensionality reduction."],
        ["Moran's I", "空间自相关统计量，越大表示该基因在空间上越聚集。", "Spatial autocorrelation statistic; larger means more spatially clustered."],
        ["ARI", "调整兰德指数，衡量两套标签的一致性（1 为完全一致，0 近似随机）。", "Adjusted Rand Index measuring agreement between two label sets."],
        ["FDR / padj", "多重检验校正后的错误发现率。", "False discovery rate adjusted p-value."],
        ["探索性", "仅用于假设生成，不构成生物学或功能结论。", "Hypothesis-generating only; not a biological or functional conclusion."],
    ]
    render_delivery_browser(
        out, title=name, modality="spatial", figures=manifest,
        notes=[{"title_zh": "交付内容", "title_en": "Delivery contents",
                "text_zh": (f"图件 {figs_count} 张（manifest 条数），报告内嵌 {figs_count} 张；空间域 {n_domains} 个；"
                            f"QC 保留 spot {n_spots}/{n_spots_raw}。探索性分析：{lig_status}。"),
                "text_en": (f"Figures {figs_count} (manifest); embedded {figs_count}; spatial domains {n_domains}; "
                            f"retained spots {n_spots}/{n_spots_raw}. Exploratory: {lig_status}.")}],
        warnings=[{"code": w.get("code", ""), "zh": w.get("message_zh", ""), "en": w.get("message_en", "")}
                  for w in warnings],
        glossary=glossary)

    # MD5.txt (sha256)
    md5_lines = []
    for root, dirs, files in os.walk(out):
        dirs.sort()
        for fn in sorted(files):
            p = Path(root) / fn
            if p.is_symlink() or fn == "MD5.txt":
                continue
            rel = p.relative_to(out).as_posix()
            if rel in ("00.ReadMe.html", "result_tree.html"):
                continue
            md5_lines.append(f"{_sha256(p)}  {rel}")
    # final MD5 including readme and result_tree
    for extra in ("00.ReadMe.html", "result_tree.html"):
        p = out / extra
        if p.exists():
            md5_lines.append(f"{_sha256(p)}  {extra}")
    md5_lines = sorted(set(md5_lines), key=lambda s: s.split("  ", 1)[1])
    (out / "MD5.txt").write_text("\n".join(md5_lines) + "\n", encoding="utf-8")

    # delivery.json
    delivery = {
        "modality": "spatial",
        "name": name,
        "version": _VERSION,
        "created": run_manifest.get("created"),
        "levels": sorted([p.name for p in out.iterdir() if p.is_dir() and not p.is_symlink()]),
        "files": [rel for rel, _ in all_files] + ["00.ReadMe.html", "result_tree.html", "MD5.txt", "report.html", "summary.json", "qc.json", "run_manifest.json", "figures/figures_manifest.json"],
        "figures_manifest": "figures/figures_manifest.json",
        "report": "99.Report/report.html",
        "report_top": "report.html",
        "md5": "MD5.txt",
        "compat_aliases": {"0.SupFile": "98.SupFile", "6.Report": "99.Report"},
        "figures_count": figs_count,
        "report_embedded_figures": figs_count,
        "summary": {k: summary.get(k) for k in ("dataset_id", "n_spots_raw", "n_spots_filtered", "n_genes_raw", "n_genes_filtered", "n_spatial_domains", "metrics", "ligrec_status", "warnings")},
    }
    (out / "delivery.json").write_text(json.dumps(delivery, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

def refresh_integrity(out: Path) -> None:
    """Recompute MD5.txt and the delivery.json file list after post-delivery additions
    (e.g. crosscheck verify_report.json written by gate validation)."""
    out = Path(out)
    files = []
    for root, dirs, names in os.walk(out):
        dirs.sort()
        for fn in sorted(names):
            p = Path(root) / fn
            if p.is_symlink() or fn == "MD5.txt":
                continue
            files.append(p.relative_to(out).as_posix())
    files = sorted(set(files))
    lines = [f"{_sha256(out / rel)}  {rel}" for rel in files]
    (out / "MD5.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    dj = out / "delivery.json"
    if dj.is_file():
        data = json.loads(dj.read_text(encoding="utf-8"))
        data["files"] = files
        dj.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
        # delivery.json changed after MD5 computation; update its own line
        lines = []
        for root, dirs, names in os.walk(out):
            dirs.sort()
            for fn in sorted(names):
                p = Path(root) / fn
                if p.is_symlink() or fn == "MD5.txt":
                    continue
                lines.append(f"{_sha256(p)}  {p.relative_to(out).as_posix()}")
        (out / "MD5.txt").write_text("\n".join(sorted(lines, key=lambda s: s.split("  ", 1)[1])) + "\n", encoding="utf-8")
