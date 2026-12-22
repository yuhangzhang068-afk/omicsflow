"""Bilingual report generation for scrna deliveries.

Writes:
  report.html (root) and 99.Report/report.html (copy)
  99.Report/methods_zh.md and 99.Report/methods_en.md (auto-generated from run parameters)
  99.Report/figures.html (figure gallery)
All figures in figures_manifest.json are embedded as base64 data URIs in report.html.
"""

from __future__ import annotations

import base64
import datetime
import html
from pathlib import Path

import pandas as pd

from .common import MODALITY, write_json
from ..report_shell import check_bar, module_check, render_shell, toc_entry

REPORT_DATE = datetime.date.today().isoformat()


def _esc(x) -> str:
    return html.escape(str(x))


def _df_table(df: pd.DataFrame, max_rows: int = 30) -> str:
    if df is None or df.empty:
        return "<p class=\"muted\">—</p>"
    sub = df.head(max_rows)
    head = "".join(f"<th>{_esc(c)}</th>" for c in sub.columns)
    rows = []
    for _, r in sub.iterrows():
        rows.append("<tr>" + "".join(f"<td>{_esc(r[c])}</td>" for c in sub.columns) + "</tr>")
    more = "" if len(df) <= max_rows else f"<p class=\"muted\">显示前 {max_rows} 行 / showing first {max_rows} of {len(df)} rows</p>"
    return f"<table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table>{more}"


def _img(path: Path, alt: str) -> str:
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"<img src=\"data:image/png;base64,{data}\" alt=\"{_esc(alt)}\">"


def _warning_html(warnings: list[dict]) -> str:
    if not warnings:
        return "<p class=\"muted\">无质控警示 / no QC warnings.</p>"
    out = []
    for w in warnings:
        lvl = w.get("level", "yellow")
        out.append(f"<div class=\"warn {lvl}\"><strong>{_esc(w.get('code'))}</strong> · {_esc(w.get('zh'))}<br><span class=\"muted\">{_esc(w.get('en'))}</span></div>")
    return "".join(out)


def write_reports(out_root: Path, ctx: dict) -> dict:
    out_root = Path(out_root)
    name = ctx["name"]
    qc = ctx["qc"]
    info_pre = ctx["preprocess"]
    info_io = ctx["io"]
    info_ann = ctx["annotation_info"]
    de_info = ctx["de_info"]
    comp_info = ctx["comp_info"]
    enr_info = ctx["enr_info"]
    trj_info = ctx["traj_info"]
    params = ctx["params"]
    figures = ctx["figures"]
    warnings = ctx["warnings"]
    versions = ctx["versions"]
    cross_summary = ctx["cross_summary"]
    verify_summary = ctx["verify_summary"]
    r_ref = ctx.get("r_reference")
    markers = ctx["markers"]
    cluster_counts = ctx["cluster_counts"]

    figmap = {e["id"]: e for e in figures}
    panel_counter = {"n": 0}
    method_by_type = {
        "qc": "细胞与基因质控（MAD 自适应阈值 + 双细胞检测）/ QC (MAD adaptive thresholds + doublet detection)",
        "hvg": "HVG 选择（library-size 标准化 + log1p）/ HVG selection",
        "pca": "PCA 降维（HVG 表达 scale 后）/ PCA on scaled HVG expression",
        "clustering": "kNN 图 + Leiden 聚类（主分辨率）/ kNN graph + Leiden clustering",
        "integration": "Harmony 批次整合后降维 / Harmony batch integration",
        "markers": "Wilcoxon 秩和检验（BH 校正）/ Wilcoxon rank-sum, BH adjusted",
        "annotation": "标志基因打分法 + 内置参考面板 / Marker-score annotation + reference panel",
        "de": "伪批量聚合 + PyDESeq2 负二项模型 / Pseudobulk + PyDESeq2 NB model",
        "composition": "Beta-Binomial 样本级模型（LRT，BH）/ Beta-Binomial sample-level model",
        "enrichment": "本地基因集 GSEA / GO 过表达 / Local-GMT GSEA / GO ORA",
        "trajectory": "PAGA + 扩散拟时序（探索性）/ PAGA + DPT (exploratory)",
    }

    def figure_html(fid: str, order: int) -> str:
        e = figmap.get(fid)
        if not e:
            return ""
        rel = e.get("file_png") or e.get("path")
        img = _img(out_root / rel, e["id"])
        panel = chr(ord("A") + order)
        method = method_by_type.get(e.get("type", ""), e.get("caption_zh", ""))
        return (f"<figure id=\"fig-{_esc(fid)}\">"
                f"<div class=\"plate-head\"><span class=\"panel\">{panel}</span>"
                f"<span class=\"fig-no\">图 {order + 1}</span><strong>{_esc(e['title_zh'])} / {_esc(e['title_en'])}</strong></div>"
                f"{img}<figcaption>"
                f"<div class=\"cap-row\"><span class=\"cap-label\">标题 / Title</span>{_esc(e['title_zh'])}；{_esc(e['title_en'])}</div>"
                f"<div class=\"cap-row\"><span class=\"cap-label\">方法 / Method</span>{_esc(method)}</div>"
                f"<div class=\"cap-row\"><span class=\"cap-label\">如何阅读 / How to read</span>{_esc(e['how_to_read_zh'])} / {_esc(e['how_to_read_en'])}</div>"
                f"<div class=\"source\">数据文件 / Data file: {_esc(rel)}</div>"
                f"<div class=\"cap-en\">{_esc(e['caption_zh'])} / {_esc(e['caption_en'])}</div>"
                f"</figcaption></figure>")

    # ---- methods markdown ----
    methods_zh = _methods_md_zh(ctx)
    methods_en = _methods_md_en(ctx)
    (out_root / "99.Report").mkdir(parents=True, exist_ok=True)
    (out_root / "99.Report" / "methods_zh.md").write_text(methods_zh, encoding="utf-8")
    (out_root / "99.Report" / "methods_en.md").write_text(methods_en, encoding="utf-8")

    # ---- cluster annotation table ----
    ann_cl = ctx["annotation_tables"]["cluster_annotation"]
    de_sum = ctx["de_tables"].get("pseudobulk_summary", pd.DataFrame())
    comp_test = ctx["comp_tables"].get("composition_test", pd.DataFrame())
    enr_sum = ctx.get("enr_tables", {}).get("enrichment_summary", pd.DataFrame())

    # ---- workflow steps ----
    steps = [
        ("1. 读入与格式检查 / Import and format check",
         f"格式 {info_io.get('input_format')}，原始 {info_io.get('n_cells_input')} 细胞 × {info_io.get('n_genes_input')} 基因；"
         f"样本列 {info_io.get('sample_column')}，分组列 {info_io.get('group_column')}，批次列 {info_io.get('batch_column')}。",
         f"Format {info_io.get('input_format')}, {info_io.get('n_cells_input')} cells x {info_io.get('n_genes_input')} genes; sample={info_io.get('sample_column')}, group={info_io.get('group_column')}, batch={info_io.get('batch_column')}."),
        ("2. 细胞与基因质控 / Cell and gene QC",
         f"nFeature/nCount 下界、线粒体比例上界使用 MAD 自适应阈值（原始指标尺度 median ± 3×MAD，MAD 采用正态一致尺度 1.4826×median(|x−median|)；MAD=0 回退 IQR）；"
         f"原始 {qc['n_cells_raw']} 细胞 → QC 后 {qc['n_cells_after_qc_filter']} → 去双细胞后 {qc['n_cells_filtered']}；基因 {qc['n_genes_raw']} → {qc['n_genes_filtered']}。",
         f"MAD adaptive thresholds (raw metric scale median +/- 3*MAD, normal-consistent MAD = 1.4826*median(|x-median|); IQR fallback when MAD=0) for nFeature/nCount lower and mitochondrial upper bounds; "
         f"cells {qc['n_cells_raw']} -> {qc['n_cells_after_qc_filter']} (QC) -> {qc['n_cells_filtered']} (doublets removed); genes {qc['n_genes_raw']} -> {qc['n_genes_filtered']}."),
        ("3. 双细胞检测 / Doublet detection",
         f"方法：{qc['doublet_method']}；预测双细胞 {qc['doublet_count']} 个（{qc['doublet_rate'] * 100:.2f}%）。",
         f"Method: {qc['doublet_method']}; {qc['doublet_count']} predicted doublets ({qc['doublet_rate'] * 100:.2f}%)."),
        ("4. 标准化与高变基因 / Normalization and HVG",
         f"library-size 标准化（target_sum=1e4）+ log1p；HVG flavor={info_pre['hvg']['params']['flavor']}，n={info_pre['hvg']['n_hvg']}。",
         f"Library-size normalization (target_sum=1e4) + log1p; HVG flavor={info_pre['hvg']['params']['flavor']}, n={info_pre['hvg']['n_hvg']}."),
        ("5. 批次整合 / Batch integration",
         (f"Harmony（批次列 {info_pre['integration']['batch_column']}）：混合度 {info_pre['integration']['before']['batch_mixing_score']} → "
          f"{info_pre['integration']['after']['batch_mixing_score']}；iLISI {info_pre['integration']['before']['iLISI']} → {info_pre['integration']['after']['iLISI']}。")
         if info_pre["integration"].get("performed") else f"未整合：{info_pre['integration'].get('reason')}",
         (f"Harmony on batch column {info_pre['integration']['batch_column']}: mixing {info_pre['integration']['before']['batch_mixing_score']} -> "
          f"{info_pre['integration']['after']['batch_mixing_score']}; iLISI {info_pre['integration']['before']['iLISI']} -> {info_pre['integration']['after']['iLISI']}.")
         if info_pre["integration"].get("performed") else f"Not integrated: {info_pre['integration'].get('reason')}"),
        ("6. 降维与聚类 / Dim. reduction and clustering",
         f"PCA {info_pre['pca']['n_comps']} 主成分 → kNN(k=15) → UMAP / t-SNE → Leiden（flavor=leidenalg），主分辨率 {info_pre['clustering']['resolution_primary']}，"
         f"分辨率扫描 {info_pre['clustering']['resolutions']}，共 {info_pre['clustering']['n_clusters']} 簇；80% 子采样重复 {int(info_pre['resolution_scan']['stability_repeats'].iloc[0]) if len(info_pre['resolution_scan']) else 0} 次估计稳定性。",
         f"PCA {info_pre['pca']['n_comps']} PCs -> kNN(k=15) -> UMAP / t-SNE -> Leiden (leidenalg), primary resolution {info_pre['clustering']['resolution_primary']}, "
         f"resolution scan {info_pre['clustering']['resolutions']}, {info_pre['clustering']['n_clusters']} clusters; stability from 80% subsampling repeats."),
        ("7. 标志基因 / Marker genes",
         f"Wilcoxon 检验（Benjamini-Hochberg 校正），每簇输出前 {int(markers['rank'].max()) if len(markers) else 0} 个标志基因。",
         f"Wilcoxon test with Benjamini-Hochberg correction; top {int(markers['rank'].max()) if len(markers) else 0} markers per cluster."),
        ("8. 细胞类型注释 / Cell type annotation",
         f"标志基因打分（簇水平相对置信度 top/(top+runner-up)，置信度≥{info_ann['confidence_min']} 且 margin≥{info_ann['margin_min']} 才赋值，否则标未注释），"
         f"共 {info_ann['n_assigned']} 个细胞赋值（{info_ann['assigned_fraction'] * 100:.1f}%），{info_ann['n_unannotated']} 个未注释；同时给出内置参考标志表结果。",
         f"Marker-score annotation (cluster-level relative confidence top/(top+runner-up); assigned only if confidence >= {info_ann['confidence_min']} and margin >= {info_ann['margin_min']}, else unannotated); "
         f"{info_ann['n_assigned']} cells assigned ({info_ann['assigned_fraction'] * 100:.1f}%), {info_ann['n_unannotated']} unannotated; built-in reference marker table also reported."),
        ("9. 组间差异表达 / Between-group DE",
         (f"伪批量（样本×细胞类型聚合，每伪样本≥{de_info['min_cells_per_sample']} 个细胞）→ DESeq2（PyDESeq2，design {de_info.get('design')}），"
          f"对比 {de_info.get('contrasts')}；可检验细胞类型 {de_info.get('tested_cell_types')} 个，显著基因合计 {de_info.get('n_significant_total')} 个。")
         if de_info.get("tested") else f"未做组间显著性检验：{de_info.get('reason', 'no replicates')}（仅描述性 marker/差异排序）。",
         (f"Pseudobulk (sample x cell type sums, >= {de_info['min_cells_per_sample']} cells per pseudosample) -> DESeq2 (PyDESeq2, design {de_info.get('design')}); "
          f"contrasts {de_info.get('contrasts')}; tested cell types {de_info.get('tested_cell_types')}; total significant genes {de_info.get('n_significant_total')}.")
         if de_info.get("tested") else f"No significance test: {de_info.get('reason', 'no replicates')} (descriptive markers only)."),
        ("10. 细胞比例 / Cell composition",
         (f"Beta-Binomial 样本级模型（LRT，BH）：reported tested={comp_info.get('tested')}, 对照={comp_info.get('reference')}, 目标={comp_info.get('target')}, 显著={comp_info.get('n_significant', 0)}。")
         if comp_info.get("tested") else f"仅描述，不做检验：{comp_info.get('reason', 'insufficient samples')}",
         (f"Beta-Binomial sample-level model (LRT, BH): tested={comp_info.get('tested')}, reference={comp_info.get('reference')}, target={comp_info.get('target')}, significant={comp_info.get('n_significant', 0)}.")
         if comp_info.get("tested") else f"Descriptive only: {comp_info.get('reason', 'insufficient samples')}"),
        ("11. 富集分析 / Enrichment",
         (f"本地基因集 GSEA（Hallmark）+ GO 过表达；生成 {len(enr_info.get('gsea_tables', []))} 个 GSEA 表、{len(enr_info.get('ora_tables', []))} 个 GO 表。"
          if enr_info.get("ran") else f"未运行：{enr_info.get('reason')}"),
         (f"Local-GMT GSEA (Hallmark) + GO ORA; {len(enr_info.get('gsea_tables', []))} GSEA tables, {len(enr_info.get('ora_tables', []))} GO tables."
          if enr_info.get("ran") else f"Not run: {enr_info.get('reason')}")),
        ("12. 探索性分析 / Exploratory analyses",
         (f"轨迹（PAGA + DPT，探索性）：已运行，根簇 {trj_info.get('root_cluster')}。"
          if trj_info.get("ran") else f"轨迹未运行：{trj_info.get('reason')}")
         + " 细胞通讯（探索性）：[~] 本轮未执行（依赖未验证）。",
         (f"Trajectory (PAGA + DPT, exploratory): run, root cluster {trj_info.get('root_cluster')}."
          if trj_info.get("ran") else f"Trajectory not run: {trj_info.get('reason')}")
         + " Cell-cell communication (exploratory): [~] not executed in this round."),
    ]

    # ---- crosscheck section ----
    cs_total = (verify_summary or {}).get("total") or cross_summary.get("claims")
    cs_verified = (verify_summary or {}).get("verified")
    cs_refuted = (verify_summary or {}).get("refuted")
    cs_partial = (verify_summary or {}).get("partial")
    badge = "核对徽章 / Verification badge"
    if cs_verified is not None and cs_refuted == 0:
        badge_text = f"数值核对通过：{cs_verified}/{cs_total} VERIFIED，0 REFUTED（partial={cs_partial}）"
        badge_en = f"Numeric crosscheck passed: {cs_verified}/{cs_total} VERIFIED, 0 REFUTED (partial={cs_partial})"
    else:
        badge_text = f"数值核对：共 {cs_total} 条主张；verify 结果见 98.SupFile/crosscheck_pack/verify_report.json"
        badge_en = f"Crosscheck: {cs_total} claims; see verify_report.json"

    ref_section = ""
    if r_ref:
        ref_section = f"""
<h2 id="ref">参考实现对照 / Independent reference comparison (R)</h2>
<p><span class="muted">中文：R 独立实现（SingleCellExperiment + scran/scater）与 Python 引擎在同一份过滤后计数矩阵上比较；偏差如实列出，不调整阈值。</span><br>
<span class="muted">English: independent R implementation (SingleCellExperiment + scran/scater) compared on the same filtered count matrix; deviations are reported as-is.</span></p>
{_df_table(pd.DataFrame(r_ref.get("metrics", [])) if isinstance(r_ref.get("metrics"), list) else pd.DataFrame())}
<p class="muted">{_esc(r_ref.get('notes_zh', ''))}</p>
"""

    # ---- figures sections by type ----
    def figs_of(*types):
        parts = []
        for e in figures:
            if e["type"] in types:
                n = panel_counter["n"]
                panel_counter["n"] += 1
                parts.append(figure_html(e["id"], n))
        return "".join(parts)

    toc_items = [
        ("sec-data", "数据与分析流程 / Data and analysis workflow"), ("sec-qc", "质控 / QC"),
        ("sec-norm", "标准化与降维 / Normalization and HVG"), ("sec-cluster", "聚类 / Clustering"),
        ("sec-markers", "标志基因 / Marker genes"), ("sec-ann", "细胞注释 / Annotation"),
        ("sec-de", "差异表达 / Differential expression"), ("sec-comp", "细胞比例 / Composition"),
        ("sec-enr", "富集 / Enrichment"), ("sec-explore", "探索性分析 / Exploratory"),
        ("sec-cross", "数值核对 / Crosscheck"), ("sec-method", "方法与版本 / Methods and versions"),
        ("sec-limits", "局限与声明 / Limitations"), ("sec-client", "客户填写区 / Client interpretation"),
    ]
    toc = "".join(f"<li><a href=\"#{k}\">{_esc(v)}</a></li>" for k, v in toc_items)

    # ---- report v2: counts from real content, module checklist, check bar ----
    n_figures = len(figures)
    n_pages = 2 + len(toc_items)
    modules = [
        {"key": "qc", "label_zh": "质控", "label_en": "QC", "present": True, "state": "ok"},
        {"key": "norm", "label_zh": "标准化与降维", "label_en": "Normalization", "present": True, "state": "ok"},
        {"key": "cluster", "label_zh": "聚类与注释", "label_en": "Clustering / annotation", "present": True, "state": "ok"},
        {"key": "de", "label_zh": "差异表达", "label_en": "Differential", "present": bool(de_info.get("tested")),
         "state": "ok" if de_info.get("tested") else "skip"},
        {"key": "enr", "label_zh": "富集", "label_en": "Enrichment", "present": bool(enr_info.get("ran")),
         "state": "ok" if enr_info.get("ran") else "skip"},
        {"key": "explore", "label_zh": "探索性分析", "label_en": "Exploratory", "present": bool(trj_info.get("ran")),
         "state": "warn" if trj_info.get("ran") else "skip"},
    ]
    mod_check = "".join(
        f'<li class="{m["state"]}"><span class="lamp" aria-hidden="true">●</span>'
        f'<span class="mod-label">{_esc(m["label_zh"])} / {_esc(m["label_en"])}</span>'
        f'<span class="mod-state">{"已运行" if m["present"] and m["state"] != "fail" else "未运行"}</span></li>'
        for m in modules)

    if cs_refuted is not None and cs_refuted == 0 and cs_verified is not None:
        cs_state = "warn" if cs_partial else "ok"
    elif cs_refuted is not None and cs_refuted > 0:
        cs_state = "fail"
    else:
        cs_state = "skip"
    cs_label = {"ok": "通过", "warn": "待核", "fail": "未通过", "skip": "未运行"}[cs_state]
    cs_bar = (f'<div class="check-bar {cs_state}"><span class="lamp" aria-hidden="true">●</span>'
              f'<span class="lamp-label">{cs_label}</span>'
              f'<span class="check-text">{_esc(badge_text)} / {_esc(badge_en)}</span></div>')

    body_html = f"""<h2 id="sec-data">数据与分析流程 / Data and analysis workflow</h2>
<ul class="steps">
{''.join(f"<li><strong>{_esc(t)}</strong><br>{_esc(zh)}<br><span class='muted'>{_esc(en)}</span></li>" for t, zh, en in steps)}
</ul>
<p class="muted">参数与随机种子 / parameters and seed: <code>seed={params.get('seed')}</code>, <code>n_top_genes={params.get('n_top_genes')}</code>, <code>resolution={params.get('resolution', info_pre['clustering']['resolution_primary'])}</code>, <code>subsample={params.get('subsample')}</code>. 客户数据与课题真实数据从未被读取或外传 / customer/private data were never uploaded or read by external models.</p>

<h2 id="sec-qc">质控 / Quality control</h2>
{_warning_html(warnings)}
<h3>MAD 自适应阈值 / MAD adaptive thresholds</h3>
{_df_table(ctx['qc_tables']['thresholds'])}
{figs_of('qc')}
<div class="client-zone"><p><strong>解读留白 / Interpretation:</strong> 质控结果对细胞取舍与分组解释的影响。</p><div class="write-lines" aria-hidden="true"></div></div>

<h2 id="sec-norm">标准化与降维 / Normalization and dimensionality reduction</h2>
{figs_of('hvg', 'pca')}

<h2 id="sec-cluster">聚类 / Clustering</h2>
{_df_table(info_pre['resolution_scan'])}
<p class="muted">主聚类使用分辨率 {info_pre['clustering']['resolution_primary']}（{info_pre['clustering']['n_clusters']} 簇）；完整簇成员见 05.DimReduction_Clustering/clusters.tsv。</p>
{figs_of('clustering', 'integration')}

<h2 id="sec-markers">标志基因 / Marker genes</h2>
{figs_of('markers')}
<h3>各簇细胞数 / Cells per cluster</h3>
{_df_table(cluster_counts)}

<h2 id="sec-ann">细胞类型注释 / Cell type annotation</h2>
<p class="muted">注释方法：标志基因打分法（簇水平相对置信度 top/(top+runner-up)，置信度阈值 {info_ann['confidence_min']}，margin 阈值 {info_ann['margin_min']}）+ 内置公开 PBMC 参考标志表；低置信度标为“未注释”，未做硬注释。标志基因覆盖 {info_ann['marker_genes_present']} 个（缺失 {info_ann['marker_genes_missing']} 个）。<br>
Annotation: marker-score method + built-in public PBMC reference marker table; low-confidence cells are labelled unannotated (no hard assignment).</p>
{_df_table(ann_cl)}
{figs_of('annotation')}

<h2 id="sec-de">组间差异表达 / Between-group differential expression</h2>
{_warning_html([w for w in warnings if w.get('code') in ('W_NO_BIOLOGICAL_REPLICATES', 'W_LOW_REPLICATES', 'W_DE_FAILED', 'W_PYDESEQ2_FALLBACK')])}
<p class="muted">规则：有生物重复时只允许伪批量（样本×细胞类型聚合后用 DESeq2）；每组重复 &lt;3 或仅单样本时不做显著性检验，仅展示描述性 marker/差异排序。<br>
Rule: pseudobulk only when replicates exist; no significance test with &lt;3 replicates per group or single sample.</p>
{_df_table(de_sum)}
{figs_of('de')}
<div class="client-zone"><p><strong>解读留白 / Interpretation:</strong> 差异基因与分组效应的生物学解释、后续验证建议。</p><div class="write-lines" aria-hidden="true"></div></div>

<h2 id="sec-comp">细胞比例 / Cell composition</h2>
{_df_table(comp_test)}
{figs_of('composition')}

<h2 id="sec-enr">富集分析 / Enrichment</h2>
<p class="muted">仅使用本机已有的本地基因集（Hallmark / GO CC·MF GMT），无网络请求。富集结果为关联性提示，不是生物学结论。<br>Local GMTs only; enrichment is associative, not a biological conclusion.</p>
{_df_table(enr_sum)}
{figs_of('enrichment')}
<div class="client-zone"><p><strong>解读留白 / Interpretation:</strong> 富集通路与生物学主题的解释。</p><div class="write-lines" aria-hidden="true"></div></div>

<h2 id="sec-explore">探索性分析 / Exploratory analyses</h2>
<p><span class="muted">轨迹/拟时序与细胞通讯为探索性分析，必须结合实验背景解读。细胞通讯本轮标 [~] 未执行（依赖未验证，不伪造结果）。<br>Trajectory/pseudotime and cell communication are exploratory; cell communication is marked [~] not executed in this round.</span></p>
{figs_of('trajectory')}
<div class="client-zone"><p><strong>解读留白 / Interpretation:</strong> 探索性轨迹/拟时序结果的谨慎解读。</p><div class="write-lines" aria-hidden="true"></div></div>

<h2 id="sec-cross">数值核对 / Numeric crosscheck</h2>
<p class="muted">主张包位于 98.SupFile/crosscheck_pack/（claims.json、report.md、data/*.csv、verify_report.json）；共 {cross_summary.get('claims', 0)} 条主张。核对工具仅比对数值，不代替方法学审查。</p>
{ref_section}

<h2 id="sec-method">方法与软件版本 / Methods and software versions</h2>
<p>完整中英文方法学见 <code>99.Report/methods_zh.md</code> 与 <code>99.Report/methods_en.md</code>；软件版本见 <code>98.SupFile/software_versions.json</code>。</p>
<ul class="meta">{''.join(f"<li>{_esc(k)}: {_esc(v)}</li>" for k, v in versions.get('packages', {}).items())}</ul>

<h2 id="sec-limits">局限与声明 / Limitations and disclaimers</h2>
<ul>
<li>本报告只复述计算输出，不宣称任何生物学结论；差异表达、比例差异与富集均为统计关联。 / This report only reports computational outputs and makes no biological claims.</li>
<li>上游 FASTQ→计数矩阵（CellRanger/STARsolo/nf-core）不在本流程范围内，起点为计数矩阵。 / Upstream FASTQ-to-matrix quantification is out of scope; input starts from a count matrix.</li>
<li>细胞类型注释依赖标志基因面板的适用性；非 PBMC/人源数据可能大量标为未注释，应提供参考标签或人工复核。 / Annotation depends on marker-panel applicability; non-PBMC/non-human data may be largely unannotated and need manual review.</li>
<li>低置信度细胞标“未注释”，未做硬注释；伪批量差异检验仅在每组重复≥3 时执行。 / Low-confidence cells are unannotated; pseudobulk DE only runs with >=3 replicates per group.</li>
<li>探索性分析（轨迹、拟时序、细胞通讯）不作结论。 / Exploratory analyses are not conclusions.</li>
</ul>

<h2 id="sec-client">客户填写区 / Client interpretation</h2>
<div class="grid2">
<div><p class="muted">生物学解读（项目负责人填写）：</p><p style="min-height:110px;border:1px dashed var(--rule);background:#fff;padding:.6rem"></p></div>
<div><p class="muted">Biological interpretation (to be completed by project lead):</p><p style="min-height:110px;border:1px dashed var(--rule);background:#fff;padding:.6rem"></p></div>
</div>
<p class="muted">— 报告结束 / End of report —</p>
"""
    report = render_shell(
        lang="zh",
        modality="scrna",
        project=name,
        doc_title=f"{name} · OmicsFlow 单细胞报告 / Single-cell report",
        subtitle="单细胞转录组分析报告 / Single-cell transcriptomics report",
        date=REPORT_DATE,
        facts=[("细胞数 cells", qc["n_cells_filtered"]), ("基因数 genes", qc["n_genes_filtered"]),
               ("簇数 clusters", info_pre["clustering"]["n_clusters"]), ("报告日期 date", REPORT_DATE)],
        checks_html=cs_bar,
        modules_html=module_check(modules, "zh"),
        pages_meta=f"版面 <b>{n_pages}</b> 页 · 图件 <b>{n_figures}</b> 幅 · Pages {n_pages} · Figures {n_figures}",
        toc_items=toc_items,
        body_html=body_html,
        footer_extra=f"报告 {REPORT_DATE} · {name}",
    )

    (out_root / "report.html").write_text(report, encoding="utf-8")
    (out_root / "99.Report" / "report.html").write_text(report, encoding="utf-8")

    # figures gallery page (uses relative image paths)
    gal = ["<!DOCTYPE html><html lang=\"zh-CN\"><head><meta charset=\"utf-8\"><title>Figures</title>",
           "<style>body{font-family:-apple-system,sans-serif;max-width:920px;margin:2rem auto;padding:0 1rem}figure{margin:1.4rem 0;border-bottom:1px solid #ddd;padding-bottom:1rem}img{max-width:100%}.muted{color:#666;font-size:.85rem}</style></head><body>",
           "<h1>图件汇总 / Figure gallery</h1>"]
    for e in figures:
        rel = e.get("file_png") or e.get("path")
        gal.append(f"<figure id=\"{_esc(e['id'])}\"><img src=\"../{_esc(rel)}\" alt=\"{_esc(e['id'])}\"><figcaption><strong>{_esc(e['title_zh'])}</strong> / {_esc(e['title_en'])}<br><span class=\"muted\">{_esc(e['caption_zh'])} / {_esc(e['caption_en'])}</span></figcaption></figure>")
    gal.append("</body></html>")
    (out_root / "99.Report" / "figures.html").write_text("\n".join(gal), encoding="utf-8")
    return {"report_html": str(out_root / "report.html"), "n_embedded_figures": len(figures),
            "methods_zh": str(out_root / "99.Report" / "methods_zh.md"),
            "methods_en": str(out_root / "99.Report" / "methods_en.md")}


def _methods_common(ctx) -> dict:
    qc = ctx["qc"]
    info_pre = ctx["preprocess"]
    info_ann = ctx["annotation_info"]
    de_info = ctx["de_info"]
    comp_info = ctx["comp_info"]
    params = ctx["params"]
    return {"qc": qc, "info_pre": info_pre, "info_ann": info_ann, "de_info": de_info,
            "comp_info": comp_info, "params": params}


def _methods_md_zh(ctx) -> str:
    c = _methods_common(ctx)
    qc, ip, ia, dp, cp, p = c["qc"], c["info_pre"], c["info_ann"], c["de_info"], c["comp_info"], c["params"]
    th = qc["mad_thresholds"]
    rows = "\n".join(
        f"| {k} | {v.get('direction')} | {v.get('lower_value')} | {v.get('upper_value')} | {v.get('applied')} | {v.get('n_failed')} |"
        for k, v in th.items())
    return f"""# 单细胞转录组（scrna）方法学（中文）

## 1. 数据起点与范围
- 输入为整数计数矩阵（10x mtx/h5、h5ad、loom），上游 FASTQ→矩阵（CellRanger/STARsolo/nf-core）不在本流程范围内。
- 数据全程在本机处理，不联网、不上传；客户真实数据与课题真实数据不被读取或外传。
- 本流程输出仅为计算描述，不构成生物学结论。

## 2. 质控与双细胞
- 指标：每个细胞的检出基因数 nFeature、总 UMI 数 nCount、线粒体基因比例 pct_mt（MT-/mt-）、核糖体基因比例 pct_ribo（RPS/RPL）。
- 阈值：在原始指标尺度取中位数 median 与正态一致 MAD = 1.4826×median(|x − median|)（未缩放值记录为 mad_raw），阈值为 median ± {th.get('n_feature', {}).get('k', 3)}×MAD；nFeature/nCount 取低值剔除，线粒体比例取高值剔除；核糖体比例仅记录不用于剔除。MAD=0 时回退为 Q1−1.5×IQR / Q3+1.5×IQR 并在 qc.json 记录 fallback_iqr=true。阈值写入 02.QC/qc.json。
- 基因过滤：保留在 ≥{qc['gene_filter_min_cells']} 个细胞中检出的基因。
- 双细胞：scrublet（expected_doublet_rate=0.06，随机种子 {p.get('seed')}），预测双细胞被剔除；失败或细胞数<50 时记录警告并继续。方法状态：{qc['doublet_method']}。

## 3. 标准化、HVG 与降维
- library-size 标准化（target_sum=1e4）+ log1p。
- 高变基因：flavor={ip['hvg']['params']['flavor']}，n_top_genes={ip['hvg']['n_top_genes'] if 'n_top_genes' in ip['hvg'] else ip['hvg']['params']['n_top_genes']}（实际选出 {ip['hvg']['n_hvg']} 个）；失败时回退 seurat flavor 并记录 W_HVG_FALLBACK。
- 对 HVG 的 log-normalized 表达做 scale(max_value=10)，PCA 取 {ip['pca']['n_comps']} 个主成分（arpack，随机种子 {p.get('seed')}）。
- 邻接图：kNN k=15；UMAP（min_dist=0.5）；t-SNE（perplexity=min(30, max(5, (n−1)/3))）。

## 4. 批次整合
- 仅当存在 ≥2 个批次水平且批次与分组不n完全混杂时执行 Harmony（random_state={p.get('seed')}）；单样本或批次与分组完全混杂时不整合并写入警示（W_CONFOUNDED_BATCH）。
- 混合度定义：在确定性抽样的至多 5000 个细胞上计算批次标签的 silhouette，batch_mixing_score = 1 − |mean silhouette|（0–1，越大越混合）；辅助指标 iLISI = 平均逆 Simpson 指数归一化到 0–1（k=15 邻居，剔除自身）。结果记录在 04.Integration/integration_metrics.json。

## 5. 聚类
- Leiden（flavor=leidenalg），主分析分辨率 {p.get('resolution', 1.0)}；同时对分辨率 {list(ip['clustering']['resolutions'])} 做扫描。
- 稳定性：固定种子抽取 80% 细胞（最多 {p.get('max_stability_cells', 20000)} 个细胞的池）重复 {p.get('stability_repeats', 3)} 次，重建 kNN 图并重新 Leiden，与全量聚类比较 ARI（中位数/最小值）。

## 6. 标志基因
- 以 cluster 为组的 Wilcoxon 秩和检验（tie_correct=True），Benjamini-Hochberg 校正；每簇输出前 200 个（markers.tsv），同时输出 log2 fold change、检出比例。

## 7. 细胞类型注释
- 方法①（主）：对 8 类 PBMC 经典标志基因面板（CD4 T、CD8 T、NK、B、CD14 Mono、FCGR3A Mono、DC、Platelet）在全体细胞上做逐基因 z 标准化，取面板均值作为细胞得分；按簇取均值后用相对置信度 top/(top+runner-up) 作为置信度、margin=top−runner-up 占比。只有置信度 ≥{ia['confidence_min']} 且 margin ≥{ia['margin_min']} 的簇才赋值（簇内细胞继承该标签与置信度），否则整簇标为“未注释”。禁止硬注释。
- 方法②（参考表）：同一公开 PBMC 标志面板在簇水平 z 标准化后取最高分作为参考标签，写在 cluster_annotation.tsv 的 reference_label 列。
- 局限性：面板针对人 PBMC；其他组织/物种应人工复核或提供参考；本轮未内嵌 CellTypist/SingleR（外部参考迁移在门禁校验脚本中单独评估）。

## 8. 组间差异表达（伪批量）
- 仅当存在分组列、样本列且每组生物重复 ≥3 时执行显著性检验。
- 先把原始计数按 样本×细胞类型 求和（每个伪样本至少 {dp['min_cells_per_sample']} 个细胞），再用 PyDESeq2 拟合负二项模型；对比为 {dp.get('contrasts')}（target vs reference），design={dp.get('design')}（配对设计时纳入批次/供体协变量），padj<{dp['alpha']} 且 |log2FC|>0 记为显著（up/down）。样本数不足的细胞类型只做描述、写警示，不检验。无重复时不做显著性检验，只展示描述性 marker/差异排序。
- 严禁把每个细胞当作重复做 Wilcoxon 后宣称显著。

## 9. 细胞比例
- 组成表：每个样本×细胞类型的细胞数与比例（分母为该样本总细胞数）。
- 检验：每组样本数 ≥3 时，对每个细胞类型拟合 Beta-Binomial GLM（以样本为观测单位，组别为固定效应，估计超离散参数），用似然比检验（1 df）比较全模型与无组别模型，BH 校正；每组 <3 时仅描述、不检验（W_SMALL_GROUP_N）。

## 10. 富集
- 仅使用本机已有基因集：Hallmark 与 GO CC/MF GMT（基因集文件记录在 10.Enrichment/enrichment_summary.tsv 与 98.SupFile/params.json）。
- 有伪批量 DE 时：按 stat 排序对每个细胞类型×对比做 GSEA prerank（gseapy，permutation_num={p.get('gsea_perms', 1000)}），并对 padj<0.05 的上调/下调基因做 GO 超几何过表达（BH）。
- 无 DE 时：对各簇前 50 标志基因做 GO 过表达（描述性）。基因符号与本地基因集无交集时如实记录“未运行”。

## 11. 探索性分析
- 仅当 3≤簇数≤10 且细胞数≤10000 时运行 PAGA 与扩散拟时序（DPT，根细胞取簇 0 距质心最近者，探索性、任意根）；图注与目录 README 均标“探索性”。细胞通讯（LIANA/decouvler）本轮未执行，标 [~]。

## 12. 数值核对与参考实现
- 数值核对包：98.SupFile/crosscheck_pack/，主张≥24 条，含 csv_cell、text_number、file_hash 三类，全部由同一运行的数据表生成；门禁要求 0 REFUTED。
- 参考实现对照：scripts/scrna/reference_compare.py 调用 R（SingleCellExperiment/scran/scater + scDblFinder）在同一过滤矩阵上比较 HVG 前 2000 重叠、聚类 ARI、各簇 top-20 标志基因 Jaccard 中位数；结果写入 98.SupFile/engine_reference.json，偏差如实记录。
- 复现：固定随机种子；核心表与图在两次运行中哈希一致（PNG 使用 metadata Software=omicsflow，JSON 不含时间戳；98.SupFile/timing.json 除外）。

## 13. 软件版本
见 98.SupFile/software_versions.json。
"""


def _methods_md_en(ctx) -> str:
    c = _methods_common(ctx)
    qc, ip, ia, dp, cp, p = c["qc"], c["info_pre"], c["info_ann"], c["de_info"], c["comp_info"], c["params"]
    th = qc["mad_thresholds"]
    rows = "\n".join(
        f"| {k} | {v.get('direction')} | {v.get('lower_value')} | {v.get('upper_value')} | {v.get('applied')} | {v.get('n_failed')} |"
        for k, v in th.items())
    return f"""# Single-cell RNA-seq (scrna) methods (English)

## 1. Scope
- Input is an integer count matrix (10x mtx/h5, h5ad, loom). Upstream FASTQ-to-matrix quantification (CellRanger/STARsolo/nf-core) is out of scope.
- Everything runs locally and offline; customer/private data are never uploaded.
- Outputs are computational descriptions, not biological conclusions.

## 2. QC and doublets
- Metrics: detected genes (nFeature), total UMI (nCount), mitochondrial fraction (MT-/mt-), ribosomal fraction (RPS/RPL).
- Thresholds: on the raw metric scale, median and normal-consistent MAD = 1.4826*median(|x - median|) (unscaled value recorded as mad_raw), bounds = median +/- {th.get('n_feature', {}).get('k', 3)}*MAD; lower bounds for nFeature/nCount, upper bound for mitochondrial fraction; ribosomal fraction recorded only. MAD=0 falls back to Q1-1.5*IQR / Q3+1.5*IQR (recorded as fallback_iqr=true). Thresholds are written to 02.QC/qc.json.
- Gene filter: expressed in >= {qc['gene_filter_min_cells']} cells.
- Doublets: scrublet (expected_doublet_rate=0.06, seed {p.get('seed')}); predicted doublets removed; failure or <50 cells is recorded as a warning. Status: {qc['doublet_method']}.

## 3. Normalization, HVG and dimensionality reduction
- Library-size normalization (target_sum=1e4) + log1p.
- HVG: flavor={ip['hvg']['params']['flavor']}, n_top_genes={ip['hvg']['params']['n_top_genes']} ({ip['hvg']['n_hvg']} selected); falls back to seurat flavor with W_HVG_FALLBACK.
- HVG log-normalized expression scaled (max_value=10), PCA with {ip['pca']['n_comps']} components (arpack, seed {p.get('seed')}).
- kNN graph k=15; UMAP (min_dist=0.5); t-SNE (perplexity=min(30, max(5, (n-1)/3))).

## 4. Batch integration
- Harmony (random_state={p.get('seed')}) only when >=2 batches exist and batch is not perfectly confounded with group; otherwise skipped with a warning (W_CONFOUNDED_BATCH).
- Mixing score: batch silhouette on a deterministic subsample of at most 5000 cells, batch_mixing_score = 1 - |mean silhouette| (0-1, higher = better mixing); auxiliary normalized iLISI (mean inverse Simpson of k=15 neighbour batches, self excluded), 0-1. Reported in 04.Integration/integration_metrics.json.

## 5. Clustering
- Leiden (flavor=leidenalg), primary resolution {p.get('resolution', 1.0)}; resolution scan over {list(ip['clustering']['resolutions'])}.
- Stability: 80% subsampling repeats ({p.get('stability_repeats', 3)}, pool capped at {p.get('max_stability_cells', 20000)} cells), kNN graph rebuilt and Leiden rerun; ARI (median/min) against the full clustering.

## 6. Marker genes
- Wilcoxon rank-sum per cluster (tie_correct=True) with Benjamini-Hochberg correction; top 200 markers per cluster (markers.tsv) with log2 fold change and detection fractions.

## 7. Cell type annotation
- Method 1 (primary): 8 canonical PBMC panels (CD4 T, CD8 T, NK, B, CD14 Mono, FCGR3A Mono, DC, Platelet); per-gene z-scores across cells, panel mean = cell score; cluster means are converted with relative confidence top/(top+runner-up) and margin = (top−runner-up)/(top+runner-up). A cluster is assigned only if confidence >= {ia['confidence_min']} and margin >= {ia['margin_min']}, and its cells inherit the label and confidence; otherwise the whole cluster is "Unannotated" (no hard assignment).
- Method 2 (reference table): the same public marker panels z-scored across clusters; argmax label written as reference_label in cluster_annotation.tsv.
- Limitation: panels target human PBMC; other tissues/species require manual review or a reference. CellTypist/SingleR are not embedded in this CLI round; external reference transfer (SingleR) is evaluated separately by the gate validation script.

## 8. Between-group DE (pseudobulk)
- Runs only with a group column, sample column and >=3 biological replicates per group.
- Raw counts are summed per sample x cell type (>= {dp['min_cells_per_sample']} cells per pseudosample), then fitted with PyDESeq2 negative-binomial model; contrasts {dp.get('contrasts')} (target vs reference), design={dp.get('design')} (paired designs include the batch/donor covariate); significant = padj < {dp['alpha']} and non-zero log2FC (up/down). Cell types with fewer replicates are descriptive only with a warning. Without replicates no significance test is run; only descriptive markers/rankings are shown.
- Single cells are never treated as replicates for Wilcoxon significance claims.

## 9. Cell composition
- Composition table: cells and proportion per sample x cell type (denominator = total cells in the sample).
- Test: with >=3 samples per group, each cell type is modelled with a Beta-Binomial GLM (sample-level observations, group fixed effect, estimated overdispersion); likelihood-ratio test (1 df) vs no-group model, BH adjusted; <3 samples per group is descriptive only (W_SMALL_GROUP_N).

## 10. Enrichment
- Local GMTs only: Hallmark and GO CC/MF (paths recorded in 10.Enrichment/enrichment_summary.tsv and 98.SupFile/params.json).
- With pseudobulk DE: GSEA prerank by stat per cell type x contrast (gseapy, permutation_num={p.get('gsea_perms', 1000)}), plus GO hypergeometric ORA on padj<0.05 up/down genes (BH).
- Without DE: GO ORA on the top 50 markers per cluster (descriptive). No gene-symbol overlap with local sets is recorded as "not run".

## 11. Exploratory analyses
- PAGA + diffusion pseudotime (DPT; root = cell nearest the cluster 0 centroid, arbitrary; exploratory) only when 3<=clusters<=10 and cells<=10000; labelled exploratory in captions and README. Cell communication (LIANA/decoupler) is marked [~] not executed in this round.

## 12. Numeric crosscheck and reference implementation
- Crosscheck pack: 98.SupFile/crosscheck_pack/ (>=24 claims; csv_cell, text_number, file_hash), generated from the same run tables; gate requires 0 REFUTED.
- Reference comparison: scripts/scrna/reference_compare.py calls R (SingleCellExperiment/scran/scater + scDblFinder) on the same filtered matrix and reports top-2000 HVG overlap, clustering ARI, median per-cluster top-20 marker Jaccard in 98.SupFile/engine_reference.json; deviations are reported as-is.
- Reproducibility: fixed seeds; core tables and figures hash-identical across two runs (PNG metadata Software=omicsflow, no timestamps in JSON; 98.SupFile/timing.json excluded).

## 13. Software versions
See 98.SupFile/software_versions.json.
"""