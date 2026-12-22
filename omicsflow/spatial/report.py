"""Bilingual HTML report + methods files for spatial deliveries."""
from __future__ import annotations

import base64
import html
import json
import time
from pathlib import Path
from typing import Any
from ..report_shell import module_check, render_shell

CSS = """
:root{--ink:#1d1d1b;--muted:#66635c;--paper:#f6f3ec;--rule:#c9c3b6;--accent:#8c2f1b;--soft:#f1ede3;--panel:#fff;--line:#e2ddd2;--ok:#2f6f4e;--warn:#a56a16;--fail:#a32d28;--skip:#777}
*{box-sizing:border-box}
body{margin:0;background:var(--paper);color:var(--ink);font-family:-apple-system,BlinkMacSystemFont,"Helvetica Neue",Arial,"PingFang SC","Hiragino Sans GB","Microsoft YaHei",sans-serif;line-height:1.7;font-size:15px}
main{max-width:72rem;margin:0 auto;padding:3rem 3.2rem 5rem}
header.cover{border-top:4px double var(--ink);border-bottom:1px solid var(--ink);padding:2rem 0 1.6rem;margin-bottom:2.2rem}
a{color:var(--accent)}
h1,h2,h3{font-family:Georgia,"Songti SC","Noto Serif CJK SC",serif;font-weight:700;line-height:1.3;color:#111}
h1{font-size:2.4rem;margin:.3rem 0 .3rem}
h2{font-size:1.5rem;margin:2.5rem 0 .7rem;border-top:1px solid var(--rule);padding-top:.55rem}
h3{font-size:1.08rem;margin:1.3rem 0 .4rem}
.kicker{color:var(--accent);font-size:.78rem;letter-spacing:.18em;text-transform:uppercase;font-weight:700}
.sub{color:var(--muted);font-size:.95rem;margin:0}
.meta{display:flex;gap:22px;flex-wrap:wrap;margin-top:16px;color:var(--muted);font-size:13px}
.meta b{color:var(--ink);font-weight:600}
.cover-grid{display:grid;grid-template-columns:1.3fr 1fr;gap:1.5rem;align-items:end;margin-top:.8rem}
.cover-grid dl{display:grid;grid-template-columns:auto 1fr;gap:.18rem 1rem;margin:0;font-size:.93rem}
.cover-grid dt{color:var(--muted)}
.cover-grid dd{margin:0}
.module-check{list-style:none;margin:1.1rem 0 0;padding:0}
.module-check li{display:flex;align-items:center;gap:.6rem;padding:.32rem 0;border-bottom:1px solid var(--line);font-size:.93rem}
.module-check .mod-label{flex:1}
.module-check .mod-state{color:var(--muted);font-size:.85rem}
nav.toc{background:#fff;border:1px solid var(--rule);padding:.9rem 1.2rem;margin:0 0 2rem}
nav.toc strong{font-family:Georgia,"Songti SC",serif}
nav.toc ol{margin:.2rem 0;padding-left:1.3rem;columns:2;column-gap:2rem}
table{width:100%;border-collapse:collapse;margin:14px 0 18px;font-size:13.5px}
th,td{text-align:left;padding:8px 10px;border-bottom:1px solid var(--line);vertical-align:top}
th{font-weight:600;color:var(--muted);font-size:12px;letter-spacing:.04em}
.note{border-left:3px solid var(--accent);padding:10px 14px;background:#fff;margin:14px 0;font-size:14px}
.warn{border-left:3px solid #b07a4a;background:#fff;padding:10px 14px;margin:10px 0;font-size:13.5px}
.small{font-size:12.5px;color:var(--muted)}
figure{margin:26px 0 30px;background:#fff;border:1px solid var(--line);padding:.9rem}
figure .plate-head{display:flex;align-items:baseline;gap:.55rem;margin-bottom:.4rem}
figure .panel{font-family:Georgia,serif;font-weight:700;color:var(--accent);border:1px solid var(--accent);border-radius:3px;padding:0 .35rem;font-size:.85rem}
figure .fig-no{color:var(--accent);font-weight:700}
figure img{max-width:100%;border:1px solid var(--line);background:#fff}
figcaption{font-size:.86rem;margin-top:.55rem}
.cap-row{margin:.15rem 0}
.cap-label{color:var(--accent);font-weight:600;margin-right:.35rem}
figure .source{color:var(--muted);font-size:.82rem}
.check-bar{display:flex;align-items:center;gap:.6rem;flex-wrap:wrap;padding:.55rem .8rem;border:1px solid var(--rule);background:#fff;margin:.9rem 0 1.1rem}
.check-bar .lamp{font-size:1.05rem;line-height:1}
.check-bar .lamp-label{font-weight:700;font-size:.85rem}
.check-bar .check-text{font-size:.92rem}
.check-bar.ok .lamp,.check-bar.ok .lamp-label{color:var(--ok)}
.check-bar.warn .lamp,.check-bar.warn .lamp-label{color:var(--warn)}
.check-bar.fail .lamp,.check-bar.fail .lamp-label{color:var(--fail)}
.check-bar.skip .lamp,.check-bar.skip .lamp-label{color:var(--skip)}
.deviations{margin:.3rem 0 0;padding-left:1.2rem;color:var(--muted);font-size:.85rem}
.badge{display:inline-block;font-size:11px;letter-spacing:.06em;color:#fff;background:var(--accent);padding:2px 7px;border-radius:2px;margin-left:6px;vertical-align:1px}
.badge.explore{background:#8a7b4f}
ol,ul{padding-left:1.4em}
li{margin:4px 0}
code{background:var(--soft);padding:1px 4px;border-radius:2px;font-size:12.5px}
.flow{font-size:13.5px;background:#fff;border:1px solid var(--line);padding:12px 14px}
.client-zone{border:1px dashed #9b9486;background:#fff;padding:1.1rem 1.25rem;margin:1rem 0}
.client-zone .write-lines{height:5.5rem;background:repeating-linear-gradient(to bottom,transparent 0,transparent 1.9rem,#e7e2d6 1.9rem,#e7e2d6 calc(1.9rem + 1px))}
footer{margin-top:50px;padding-top:18px;border-top:1px solid var(--rule);color:var(--muted);font-size:12.5px}
@media(max-width:620px){h1{font-size:27px}main{padding:0 16px 48px}.cover-grid{grid-template-columns:1fr}nav.toc ol{columns:1}}
@media print{
  @page{size:A4;margin:16mm 15mm}
  body{background:#fff}main{max-width:none;padding:0}
  h2{break-before:page}
  main h2:first-of-type{break-before:auto}
  figure,table,details{break-inside:avoid}
  a{color:inherit;text-decoration:none}
}
"""


def _img_b64(path: Path) -> str:
    return "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode("ascii")


METHOD_BY_PREFIX = {
    "01": "spot QC 分布与检出指标 / spot QC distributions and detection metrics",
    "02": "QC counts 与检出基因数对照 / QC counts vs detected genes",
    "03": "组织覆盖空间图 / spatial coverage map",
    "04": "HVG 选择（scanpy seurat flavor）/ HVG selection",
    "05": "PCA 方差解释碎石图 / PCA variance explained",
    "06": "UMAP 空间域嵌入 / UMAP by spatial domains",
    "07": "空间邻域平滑 PCA + KMeans 空间域 / spatial-neighbour smoothed PCA + KMeans domains",
    "08": "仅表达 Leiden 聚类对照 / expression-only Leiden comparison",
    "09": "Leiden 分辨率扫描 / Leiden resolution scan",
    "10": "marker 热图（Wilcoxon）/ marker heatmap (Wilcoxon)",
    "11": "marker 点图 / marker dotplot",
    "12": "SVG Moran's I 条形排序 / SVG Moran's I ranked bar",
    "13": "SVG 空间表达图 / SVG spatial expression maps",
    "14": "邻域富集 z-score / neighbourhood enrichment z-score",
    "15": "共现概率随距离衰减 / co-occurrence by distance",
    "16": "经典 marker 空间叠图 / canonical marker spatial maps",
    "17": "top SVG 网格 / top SVG grid",
    "18": "域组成 / domain composition",
    "19": "空间指标汇总 / spatial metrics summary",
    "20": "H&E 叠图 / H&E overlay",
    "21": "配体受体探索性结果 / exploratory ligand-receptor",
}


def _figure_html(out: Path, item: dict, index: int) -> str:
    rel = item.get("file_png") or item.get("path")
    p = out / rel
    if not p.exists():
        return ""
    panel = chr(ord("A") + index)
    badge = '<span class="badge explore">探索性 / exploratory</span>' if item.get("exploratory") else ""
    method = METHOD_BY_PREFIX.get(item["id"][:2], item.get("caption_zh", ""))
    b64 = _img_b64(p)
    return f"""
<figure id="{html.escape(item['id'])}">
  <div class="plate-head"><span class="panel">{panel}</span><span class="fig-no">图 {index + 1}</span><strong>{html.escape(item['title_zh'])} / {html.escape(item['title_en'])}</strong>{badge}</div>
  <img src="{b64}" alt="{html.escape(item['title_en'])}">
  <figcaption>
  <div class="cap-row"><span class="cap-label">标题 / Title</span>{html.escape(item['title_zh'])}；{html.escape(item['title_en'])}</div>
  <div class="cap-row"><span class="cap-label">方法 / Method</span>{html.escape(method)}</div>
  <div class="cap-row"><span class="cap-label">如何阅读 / How to read</span>{html.escape(item['how_to_read_zh'])} <span class="small">{html.escape(item['how_to_read_en'])}</span></div>
  <div class="source">数据文件 / Data file: {html.escape(rel)}</div>
  <div class="small">{html.escape(item['caption_zh'])} / {html.escape(item['caption_en'])}</div>
  </figcaption>
</figure>"""


def _read_json_if(path: Path) -> dict | None:
    if path.is_file():
        try:
            return json.loads(path.read_text(encoding="utf-8"))
        except Exception:
            return None
    return None


def write_spatial_report(out: Path, summary: dict, qc: dict, manifest: list[dict],
                         meta: dict, run_manifest: dict, params: dict) -> None:
    out = Path(out)
    rep_dir = out / "99.Report"
    rep_dir.mkdir(parents=True, exist_ok=True)
    engine_ref = _read_json_if(out / "98.SupFile" / "engine_reference.json")
    repro = _read_json_if(out / "98.SupFile" / "reproducibility.json")
    verify_report = _read_json_if(out / "98.SupFile" / "crosscheck_pack" / "verify_report.json")
    verify_summary = (verify_report or {}).get("summary") or {}

    # ---- report v2: counts, checklist, check bar ----
    n_figures = len(manifest)
    n_pages = None  # filled after body assembly: 2 (cover + TOC) + rendered h2 sections
    modules = [
        {"key": "qc", "label_zh": "质控与空间覆盖", "label_en": "QC / coverage", "present": True, "state": "ok"},
        {"key": "domain", "label_zh": "标准化与空间域", "label_en": "Normalization / domains", "present": True, "state": "ok"},
        {"key": "svg", "label_zh": "空间可变基因", "label_en": "SVG", "present": True, "state": "ok"},
        {"key": "nhood", "label_zh": "邻域富集与共现", "label_en": "Neighbourhood", "present": True, "state": "ok"},
        {"key": "markers", "label_zh": "标志基因与叠图", "label_en": "Markers / overlay", "present": True, "state": "ok"},
        {"key": "ligrec", "label_zh": "配体受体（探索性）", "label_en": "Ligand-receptor (explor.)",
         "present": str(summary.get("ligrec_status", "")).startswith("ran"),
         "state": "warn" if str(summary.get("ligrec_status", "")).startswith("ran") else "skip"},
    ]
    mod_check = "".join(
        f'<li class="{m["state"]}"><span class="lamp" aria-hidden="true">●</span>'
        f'<span class="mod-label">{m["label_zh"]} / {m["label_en"]}</span>'
        f'<span class="mod-state">{"已运行" if m["present"] and m["state"] != "fail" else "未运行"}</span></li>'
        for m in modules)

    v_refuted = verify_summary.get("refuted")
    v_verified = verify_summary.get("verified")
    v_partial = verify_summary.get("partial")
    if v_refuted is not None and v_refuted == 0 and v_verified is not None:
        cs_state = "warn" if v_partial else "ok"
    elif v_refuted is not None and v_refuted > 0:
        cs_state = "fail"
    else:
        cs_state = "skip"
    cs_label = {"ok": "通过", "warn": "待核", "fail": "未通过", "skip": "未运行"}[cs_state]
    cs_total = verify_summary.get("total")
    cs_text = (f"数值核对 {v_verified}/{cs_total} VERIFIED，0 REFUTED" if cs_state == "ok"
               else f"数值核对：{v_refuted} REFUTED" if cs_state == "fail"
               else f"数值核对：{cs_total} 条主张，待核" if cs_state == "warn"
               else "数值核对：未运行")
    cs_bar = (f'<div class="check-bar {cs_state}"><span class="lamp" aria-hidden="true">●</span>'
              f'<span class="lamp-label">{cs_label}</span><span class="check-text">{cs_text}</span></div>')
    dataset_label = summary.get("dataset_id") or summary.get("name", "spatial")
    source_parts = []
    if summary.get("dataset_source"):
        source_parts.append(str(summary["dataset_source"]))
    if summary.get("dataset_license"):
        source_parts.append("许可 / license: " + str(summary["dataset_license"]))
    source_line = "；".join(source_parts) if source_parts else "运行记录未提供外部来源字段（仅本地输入文件）"
    input_files = meta.get("input_files", []) or []
    input_desc = f"`{meta.get('input_format', 'unknown')}`，{meta.get('input_bytes', 0)} bytes"
    if input_files:
        preview = "；".join(f"{f.get('name')} ({f.get('bytes')} B)" for f in input_files[:8])
        input_desc += "；文件：" + preview + (" 等" if len(input_files) > 8 else "")
    n_spots_raw = qc.get("n_spots_raw")
    n_spots = qc.get("n_spots_filtered")
    n_genes = qc.get("n_genes_filtered")
    n_genes_raw = qc.get("n_genes_raw")
    thresholds = qc.get("thresholds", {})
    groups = summary.get("metrics", {}).get("n_labels", 0)
    flow_steps = (
        "数据导入与格式检查（scanpy 读取 Visium outs/h5ad，校验 obsm['spatial']）→ "
        "02.QC（spot 总 UMI、检出基因数、线粒体比例、in_tissue；MAD 自适应阈值）→ "
        "03.Normalization（library-size 标准化 + log1p + HVG，scanpy）→ "
        "04.Clustering_SpatialDomains（PCA + UMAP + 仅表达 Leiden 对照 + 空间邻域平滑 KMeans 空间域）→ "
        "05.SpatiallyVariableGenes（Moran's I，squidpy，BH FDR）→ "
        "06.Neighborhood_CoOccurrence（邻域富集、共现，squidpy）→ "
        "07.Markers_Overlay（Wilcoxon marker、空间叠图与经典 marker）→ "
        "08.LigandReceptor（探索性；若无外网数据库则明确标未运行）→ "
        "98.SupFile 数值核对（crosscheck 0.1 主张包）→ 99.Report 与交付包。"
    )
    versions = run_manifest.get("versions", {})
    ver_line = "；".join(f"{k} {v}" for k, v in versions.items() if v)

    verified_lines = []
    if engine_ref:
        for k, v in engine_ref.items():
            if isinstance(v, (int, float, str)):
                verified_lines.append(f"{k}: {v}")
        if not verified_lines:
            verified_lines.append("engine_reference.json 已生成，详见该文件。")
    else:
        verified_lines.append("本次报告生成时未找到 98.SupFile/engine_reference.json（R 参考实现对照由 gate 验收另行记录，不在此处编造数字）。")
    if repro:
        verified_lines.append(
            f"重复运行：{repro.get('status', 'unknown')}；核心输出哈希一致={repro.get('identical', 'unknown')}；最大数值差={repro.get('max_abs_diff', 'n/a')}。"
        )
    else:
        verified_lines.append("重复运行一致性：见 gate 验收记录（本报告生成时未写入 reproducibility.json）。")

    by_id = {m["id"]: m for m in manifest}
    panel_counter = {"n": 0}
    def add_figs(ids: list[str]) -> str:
        parts = []
        for i in ids:
            if i in by_id:
                n = panel_counter["n"]
                panel_counter["n"] += 1
                parts.append(_figure_html(out, by_id[i], n))
        return "\n".join(parts)

    warnings_html = ""
    if qc.get("warnings"):
        items = []
        for w in qc["warnings"]:
            items.append(f"<div class=\"warn\"><b>{html.escape(w.get('code', ''))}</b> · {html.escape(w.get('message_zh', ''))}<br><span class=\"small\">{html.escape(w.get('message_en', ''))}</span></div>")
        warnings_html = "<h2>质控与适用性警示 / Warnings</h2>" + "\n".join(items)

    exploratory_note = ""
    if summary.get("ligrec_status") and not str(summary["ligrec_status"]).startswith("ran"):
        exploratory_note = f"<div class=\"note\"><b>探索性分析说明：</b>配体受体分析未运行（{html.escape(str(summary['ligrec_status']))}）；该模块接口保留，但本报告不展示任何未生成的配体受体结果。</div>"

    metrics = summary.get("metrics", {})
    metric_rows = "\n".join(
        f"<tr><td>{html.escape(str(k))}</td><td>{html.escape(str(v))}</td></tr>" for k, v in metrics.items()
    )
    canonical = summary.get("canonical_markers", {})
    canon_rows = "\n".join(
        f"<tr><td>{html.escape(str(k))}</td><td>{html.escape(str(v.get('present')))}</td><td>{html.escape(str(v.get('moran_i', '—')))}</td><td>{html.escape(str(v.get('padj', '—')))}</td></tr>"
        for k, v in canonical.items()
    )

    body_html = f"""<div class="note"><b>本报告由运行记录自动生成，不手写数字。</b> 单细胞与空间结果只复述计算输出；解读栏留给项目负责人；探索性分析已在图注中标注。</div>

<h2 id="sec-data">数据与分析流程 / Data and analysis pipeline</h2>
<h3>1. 数据来源 / Data source</h3>
<p><b>数据集：</b>{html.escape(str(dataset_label))}；<b>来源：</b>{html.escape(source_line)}；<b>样本/切片数：</b>{html.escape(str(meta.get('n_samples', '未提供 / not provided')))}；<b>spot 数（原始 → 过滤后）：</b>{n_spots_raw} → {n_spots}；<b>基因数（原始 → 过滤后）：</b>{n_genes_raw} → {n_genes}；<b>分组/人工标注类别数：</b>{groups if groups else '未提供 / not provided'}。</p>
<h3>2. 输入文件 / Input files</h3>
<p><b>{html.escape(meta.get('input_name',''))}</b>：{html.escape(input_desc)}</p>
<h3>3. 一行流程 / Pipeline</h3>
<div class="flow">{html.escape(flow_steps)}</div>
<p class="small"><b>工具与版本：</b>{html.escape(ver_line)}。<b>产出目录：</b>01.RawData、02.QC、03.Normalization、04.Clustering_SpatialDomains、05.SpatiallyVariableGenes、06.Neighborhood_CoOccurrence、07.Markers_Overlay、08.LigandReceptor、09.Deconvolution、98.SupFile、99.Report。</p>
<h3>4. 已验证项 / Verified items</h3>
<ul>{''.join(f'<li>{html.escape(x)}</li>' for x in verified_lines)}</ul>

<h2 id="sec-summary">结论摘要 / Summary</h2>
<p>本次运行在 <b>{n_spots}</b> 个通过 QC 的 spot、<b>{n_genes}</b> 个基因上得到 <b>{summary.get('n_spatial_domains')}</b> 个空间域；空间可变基因检验（Moran's I）共检验 <b>{summary.get('metrics',{}).get('n_svg_tested', '')}</b> 个基因见 <code>05.SpatiallyVariableGenes/svg_moran.tsv</code>。以下仅陈述计算输出，不作生物学结论。</p>
<table>
<tr><th>指标 / Metric</th><th>值 / Value</th></tr>
<tr><td>spots（原始 / 过滤后）</td><td>{n_spots_raw} / {n_spots}</td></tr>
<tr><td>genes（原始 / 过滤后）</td><td>{n_genes_raw} / {n_genes}</td></tr>
<tr><td>空间域数（空间感知聚类）</td><td>{summary.get('n_spatial_domains')}</td></tr>
<tr><td>仅表达聚类数（Leiden 对照）</td><td>{summary.get('n_expression_clusters')}</td></tr>
<tr><td>图件数量（manifest）</td><td>{len(manifest)}</td></tr>
<tr><td>运行耗时 / 峰值内存</td><td>{summary.get('runtime_seconds') if summary.get('runtime_seconds') is not None else '由 gate/运行清单记录'} s / {summary.get('peak_rss_mb') if summary.get('peak_rss_mb') is not None else '见运行清单'} MB</td></tr>
</table>
{"<h3>已知评估指标 / Evaluation metrics</h3><table><tr><th>metric</th><th>value</th></tr>" + metric_rows + "</table>" if metric_rows else ""}
{"<h3>经典标志基因 Moran's I / Canonical marker Moran's I</h3><table><tr><th>marker</th><th>present</th><th>Moran's I</th><th>FDR</th></tr>" + canon_rows + "</table>" if canon_rows else ""}

{warnings_html}

<h2 id="sec-qc">质控与空间覆盖 / QC and spatial coverage</h2>
<p>MAD 自适应阈值：<code>{html.escape(json.dumps(thresholds, ensure_ascii=False))}</code>。阈值由本次数据的 median ± 3×MAD 自动计算并写入 <code>qc.json</code>，未使用硬编码截断。</p>
{add_figs(['01_qc_distributions','02_qc_counts_vs_genes','03_spatial_coverage'])}
<div class="client-zone"><p><strong>解读留白 / Interpretation:</strong> 质控结果对 spot 取舍与空间覆盖解释的影响。</p><div class="write-lines" aria-hidden="true"></div></div>

<h2 id="sec-domain">标准化、降维与空间域 / Normalization, embedding and spatial domains</h2>
{add_figs(['04_hvg_selection','05_pca_variance_explained','06_umap_domains','07_spatial_domains','08_expression_clusters','09_resolution_scan'])}

<h2 id="sec-svg">空间可变基因 / Spatially variable genes</h2>
<p>Moran's I 由 <code>squidpy.gr.spatial_autocorr</code> 计算，BH FDR 校正；完整表见 <code>05.SpatiallyVariableGenes/svg_moran.tsv</code>。显著阈值为 FDR &lt; 0.05。</p>
{add_figs(['12_svg_moran_bar','13_svg_spatial_maps','17_top_svg_grid'])}
<div class="client-zone"><p><strong>解读留白 / Interpretation:</strong> 空间可变基因与组织解剖结构的解释。</p><div class="write-lines" aria-hidden="true"></div></div>

<h2 id="sec-nhood">邻域富集与共现 / Neighborhood enrichment and co-occurrence</h2>
{add_figs(['14_nhood_enrichment','15_co_occurrence'])}

<h2 id="sec-markers">标志基因与空间叠图 / Markers and spatial overlay</h2>
{add_figs(['10_marker_heatmap','11_marker_dotplot','16_canonical_marker_maps','18_domain_composition','20_hne_overlay'])}
<div class="client-zone"><p><strong>解读留白 / Interpretation:</strong> 各空间域标志基因与组织定位的生物学解释。</p><div class="write-lines" aria-hidden="true"></div></div>

<h2 id="sec-ligrec">配体受体（探索性） / Ligand-receptor (exploratory)</h2>
<div class="note"><b>探索性分析：</b>本模块不构成细胞通讯的生物学结论，仅用于假设生成；状态：{html.escape(str(summary.get('ligrec_status', 'not_run')))}。</div>
{exploratory_note}
{add_figs(['21_ligand_receptor_exploratory'])}

<h2>去卷积 / Deconvolution</h2>
<p>{'已提供单细胞参考，但本轮实现只保留模块接口，未运行 cell2location/RCTD（详见 09.Deconvolution/README.md）。' if params.get('reference') else '未提供单细胞参考：按要求未做去卷积，也不使用玩具参考冒充结果。详见 <code>09.Deconvolution/README.md</code>。'}</p>

<h2 id="sec-limits">评估与局限 / Evaluation and limitations</h2>
{add_figs(['19_spatial_metrics'])}
<ul>
<li>本报告只陈述计算结果，不宣称生物学结论；所有解读栏留给项目负责人。</li>
<li>空间域由空间邻域平滑 PCA + KMeans 得到，与 R BayesSpace 等空间先验模型存在方法学差异；对照结果见 gate 验收记录。</li>
<li>未做 Visium HD / Slide-seq / 单分子分辨率平台（本轮范围外，见路线图）。</li>
<li>配体受体与（若有）去卷积属于探索性分析，不能作为功能结论。</li>
</ul>

<h2>输出文件索引 / Output index</h2>
<ul>
<li><code>00.ReadMe.html</code>：交付说明、文件索引、术语表</li>
<li><code>01.RawData/</code>：输入清单、哈希与校验说明</li>
<li><code>02.QC/</code>：spot QC 表、QC 警示</li>
<li><code>03.Normalization/</code>：标准化与 HVG 说明</li>
<li><code>04.Clustering_SpatialDomains/</code>：空间域表、分辨率扫描、域平均表达</li>
<li><code>05.SpatiallyVariableGenes/</code>：Moran's I 表与经典 marker 检验</li>
<li><code>06.Neighborhood_CoOccurrence/</code>：邻域富集与共现表</li>
<li><code>07.Markers_Overlay/</code>：marker 表与空间图</li>
<li><code>08.LigandReceptor/</code>：探索性配体受体结果（或未运行说明）</li>
<li><code>09.Deconvolution/</code>：去卷积说明</li>
<li><code>98.SupFile/</code>：参数、软件版本、crosscheck 主张包、参考实现对照</li>
<li><code>99.Report/</code>：本报告、methods_zh.md、methods_en.md、figures.html</li>
<li><code>MD5.txt</code>：全部文件 sha256；<code>result_tree.html</code>：文件树</li>
</ul>

<h2 id="sec-method">方法与免责声明 / Methods and disclaimer</h2>
<p>标准化：library-size 1e4 + log1p；HVG 使用 scanpy seurat flavor；PCA 30 维；表达聚类 Leiden（分辨率 0.6，n_iterations=2）；空间邻域图使用 squidpy（Visium grid 6 邻域或 generic Delaunay）；空间域采用 0.5×PCA + 0.5×6 个最近空间邻域平均后 KMeans（K={summary.get('n_spatial_domains')}，n_init=20，seed={params.get('seed')}）。Moran's I 使用 squidpy，BH FDR；邻域富集为 100 次置换 z-score。详见 <code>99.Report/methods_zh.md</code> 与 <code>methods_en.md</code>。</p>
<p class="small">免责声明：本交付物为计算分析结果，不构成临床诊断或治疗建议；样本量不足、缺少重复、批次与条件混杂等限制已在警示中给出。客户数据全程留在本机，不传给任何外部模型。</p>
"""
    n_pages = 2 + body_html.count("<h2 ")
    toc_items = [
        ("sec-data", "数据与分析流程", "Data and pipeline"),
        ("sec-summary", "结论摘要", "Summary"),
        ("sec-qc", "质控与空间覆盖", "QC and coverage"),
        ("sec-domain", "标准化与空间域", "Normalization and domains"),
        ("sec-svg", "空间可变基因", "SVG"),
        ("sec-nhood", "邻域富集与共现", "Neighbourhood"),
        ("sec-markers", "标志基因与叠图", "Markers and overlay"),
        ("sec-ligrec", "配体受体（探索性）", "Ligand-receptor"),
        ("sec-limits", "评估与局限", "Evaluation and limitations"),
        ("sec-method", "方法与免责声明", "Methods and disclaimer"),
    ]
    body = render_shell(
        lang="zh", modality="spatial", project=str(summary.get('name', 'spatial')),
        doc_title=f"{summary.get('name','spatial')} · Spatial transcriptomics report",
        subtitle="空间转录组分析报告 / Spatial transcriptomics report",
        date=str(run_manifest.get('created', '')),
        facts=[("spots（过滤/原始）", f"{n_spots} / {n_spots_raw}"),
               ("genes（过滤/原始）", f"{n_genes} / {n_genes_raw}"),
               ("空间域 domains", summary.get('n_spatial_domains')),
               ("报告日期 date", run_manifest.get('created', ''))],
        checks_html=cs_bar,
        modules_html=module_check(modules, "zh"),
        pages_meta=f"版面 <b>{n_pages}</b> 页 · 图件 <b>{n_figures}</b> 幅 · Pages {n_pages} · Figures {n_figures}",
        toc_items=toc_items,
        body_html=body_html,
        footer_extra=f"spatial {html.escape(str(run_manifest.get('created', '')))}",
    )

    (rep_dir / "report.html").write_text(body, encoding="utf-8")
    (out / "report.html").write_text(body, encoding="utf-8")
    # figures gallery page
    figs_html = ["<!doctype html><html lang='zh-CN'><head><meta charset='utf-8'><title>Figure gallery</title><style>", CSS, "</style></head><body><main><header><div class='kicker'>OmicsFlow · spatial</div><h1>图件汇总 / Figure gallery</h1></header>"]
    for idx, m in enumerate(manifest):
        figs_html.append(_figure_html(out, m, idx))
    figs_html.append("</main></body></html>")
    (rep_dir / "figures.html").write_text("\n".join(figs_html), encoding="utf-8")

    # methods zh/en
    methods_zh = f"""# 空间转录组分析方法（中文）

## 数据与分析流程
1. **数据来源**：{dataset_label}；{source_line}；spot 数 {n_spots_raw} → {n_spots}；基因数 {n_genes_raw} → {n_genes}；人工标注类别数 {groups}。
2. **输入文件**：{meta.get('input_name','')}（{meta.get('input_format','')}，{meta.get('input_bytes',0)} bytes）。
3. **一行流程**：{flow_steps}
4. **工具与版本**：{ver_line}

## 方法细节
- QC：由本次数据自动用 median ± 3×MAD 计算 spot 总 counts、检出基因数阈值；线粒体比例上界为 max(median+3×MAD, 0.20)。阈值见 `qc.json`。不做单细胞悬液双细胞检测。
- 标准化：library-size 标准化至 1e4，log1p；HVG 使用 scanpy seurat flavor（n_top_genes={params.get('n_top_genes')}）。PCA 使用缩放后的 HVG，主成分数最多 {params.get('n_pcs')}。
- 聚类：仅表达 Leiden（扫描分辨率 0.2–1.0，对照取分辨率 0.6）；空间感知聚类先构建空间 kNN（k=6），将 PCA 与其空间近邻平均以 0.5/0.5 平滑，再用 KMeans（K={summary.get('n_spatial_domains')}，n_init=20，seed={params.get('seed')}）。空间域标签按空间质心 y 降序、x 升序稳定排序。
- 空间可变基因：对 top HVG 与经典 marker 基因使用 squidpy Moran's I（`n_perms=None`，解析 p 值）并做 BH FDR 校正；完整表见 `05.SpatiallyVariableGenes/svg_moran.tsv`。
- 邻域：squidpy `nhood_enrichment`（100 次置换，z-score）与 `co_occurrence`（interval=50）；仅陈述输出。
- Marker：scanpy Wilcoxon rank-sum，各空间域 top 50 输出。
- 配体受体：如外网 OmniPath 可达，则 squidpy `ligrec`（50 次置换，n_perms=50）探索性运行；否则明确记为未运行，不伪造结果。
- 去卷积：仅当提供单细胞参考时预留接口；本轮未实现 cell2location/RCTD，未提供参考时不做。
- 探索性声明：配体受体（及任何未来轨迹/去卷积）只用于假设生成，报告和图注均标注“探索性”。

## 已验证项
{chr(10).join('- ' + x for x in verified_lines)}

## 局限
- 仅支持 spot 级 Visium 或带空间坐标的 h5ad；Visium HD、Slide-seq、单分子分辨率平台不在本轮范围。
- 空间域方法为轻量空间平滑 + KMeans，不等同于 BayesSpace 的 Potts 空间先验模型；与 R BayesSpace 对照见 gate 记录。
- 不宣称生物学结论；解读留给项目负责人。
"""
    methods_en = f"""# Spatial transcriptomics methods (English)

## Data and analysis pipeline
1. **Data source**: {dataset_label}; {source_line}; spots {n_spots_raw} → {n_spots}; genes {n_genes_raw} → {n_genes}; label categories {groups}.
2. **Input file**: {meta.get('input_name','')} ({meta.get('input_format','')}, {meta.get('input_bytes',0)} bytes).
3. **Pipeline**: Data import and format check → QC (spot UMI, detected genes, mitochondrial fraction, in-tissue; adaptive MAD thresholds) → Normalization (library-size + log1p + HVG) → PCA/UMAP + expression-only Leiden + spatial-neighbourhood-smoothed KMeans domains → Moran's I SVG (squidpy, BH FDR) → neighbourhood enrichment / co-occurrence → Wilcoxon markers and spatial overlay → exploratory ligand-receptor → crosscheck numeric pack → delivery and report.
4. **Tools and versions**: {ver_line}

## Method details
- QC thresholds: median ± 3×MAD computed from this dataset for total counts and detected genes; mitochondrial upper bound max(median+3×MAD, 0.20). Not a single-cell doublet assay (spot-level data).
- Normalization: library-size to 1e4, log1p; HVG with scanpy seurat flavor (n_top_genes={params.get('n_top_genes')}); PCA on scaled HVGs (max {params.get('n_pcs')} components).
- Clustering: expression-only Leiden (resolution scan 0.2–1.0; comparison at 0.6); spatial-aware domains use 0.5×PCA + 0.5×mean of 6 spatial nearest neighbours followed by KMeans (K={summary.get('n_spatial_domains')}, n_init=20, seed={params.get('seed')}); domain labels ordered by spatial centroid.
- SVG: squidpy Moran's I for top HVGs and canonical markers (analytic p-values), BH FDR; see `05.SpatiallyVariableGenes/svg_moran.tsv`.
- Neighbourhood: squidpy `nhood_enrichment` (100 permutations, z-score) and `co_occurrence` (interval=50).
- Markers: scanpy Wilcoxon rank-sum, top 50 per domain.
- Ligand-receptor: exploratory squidpy `ligrec` (50 permutations) only when OmniPath is reachable; otherwise explicitly recorded as not run.
- Deconvolution: reserved for a supplied single-cell reference; cell2location/RCTD are not implemented in this round; no toy reference is used.

## Verified items
{chr(10).join('- ' + x for x in verified_lines)}

## Limitations
- Spot-level Visium or h5ad with spatial coordinates only; Visium HD, Slide-seq and single-molecule platforms are out of scope for this round.
- Domain calling uses lightweight spatial smoothing + KMeans, not a Potts prior model such as BayesSpace; see gate record for the R reference comparison.
- Reports describe computational output only and make no biological claims; interpretation is left to the project lead.
"""
    (rep_dir / "methods_zh.md").write_text(methods_zh, encoding="utf-8")
    (rep_dir / "methods_en.md").write_text(methods_en, encoding="utf-8")