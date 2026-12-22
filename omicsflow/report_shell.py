"""Unified report shell shared by all six modality HTML reports.

Every modality report (bulk RNA-seq, 16S amplicon, metabolomics, scRNA, spatial,
multi-omics) is composed from the same document shell: margin/palette variables,
cover kicker, title/subtitle hierarchy, cover fact grid, module checklist,
unified check bar, bilingual contents block, chapter heading rule (`h2`),
figure/table/callout components and footer/disclaimer.  Modalities only provide
their own content blocks via ``render_shell``.
"""
from __future__ import annotations

import html
from typing import Iterable, Sequence

from . import __version__

# Canonical kicker / report title per modality (single source of truth).
MODALITY_LABELS: dict[str, tuple[str, str]] = {
    "rnaseq": ("RNA-seq 分析报告", "RNA-seq analysis report"),
    "amplicon": ("16S 扩增子分析报告", "16S amplicon analysis report"),
    "metabolomics": ("代谢组分析报告", "Metabolomics analysis report"),
    "scrna": ("单细胞转录组分析报告", "Single-cell transcriptomics report"),
    "spatial": ("空间转录组分析报告", "Spatial transcriptomics report"),
    "multi_omics": ("多组学整合分析报告", "Multi-omics integration report"),
    "joint": ("bulk + 单细胞联合分析报告", "Bulk + single-cell joint analysis report"),
}

# English chapter names by stable section id (used for bilingual zh TOC / h2).
SECTION_EN: dict[str, str] = {
    "process": "Data and analysis workflow",
    "summary": "Summary",
    "design": "Input and design",
    "qc": "Quality control",
    "differential": "Differential analysis",
    "enrichment": "Gene-set enrichment",
    "deep": "Deep analysis",
    "methods": "Methods and software versions",
    "reproducibility": "Reproducibility",
    "results": "Results summary",
    "figures": "Figure plates",
    "crosscheck": "Numeric check (crosscheck)",
    "client-notes": "Client notes",
    "limitations": "Limitations and disclaimers",
    "disclaimer": "Disclaimer",
    "data": "Data and analysis workflow",
    "norm": "Normalization and dimensionality reduction",
    "cluster": "Clustering",
    "markers": "Marker genes",
    "ann": "Cell type annotation",
    "de": "Between-group differential expression",
    "comp": "Cell composition",
    "enr": "Enrichment",
    "explore": "Exploratory analyses",
    "method": "Methods and software versions",
    "limits": "Limitations and disclaimers",
    "client": "Client interpretation",
    "sec-data": "Data and pipeline",
    "sec-summary": "Summary",
    "sec-qc": "QC and spatial coverage",
    "sec-domain": "Normalization and domains",
    "sec-svg": "Spatially variable genes",
    "sec-nhood": "Neighbourhood and co-occurrence",
    "sec-markers": "Markers and overlay",
    "sec-ligrec": "Ligand-receptor (exploratory)",
    "sec-limits": "Evaluation and limitations",
    "sec-method": "Methods and disclaimer",
    "sec-cross": "Numeric check",
    "sec-client": "Client interpretation",
}

SHELL_CSS = """
:root{--ink:#1d1d1b;--muted:#66635c;--paper:#f6f3ec;--rule:#c9c3b6;--accent:#8c2f1b;--soft:#f1ede3;--panel:#fff;--line:#e2ddd2;--ok:#2f6f4e;--warn:#a56a16;--fail:#a32d28;--skip:#777}
*{box-sizing:border-box}
html{background:#e9e5da}
body{margin:0;color:var(--ink);background:var(--paper);font-family:-apple-system,"Helvetica Neue","PingFang SC","Noto Sans SC","Microsoft YaHei",sans-serif;font-size:15px;line-height:1.75}
.page,.sheet,main.page,main{max-width:72rem;margin:0 auto;padding:3rem 3.2rem 5rem;background:var(--paper)}
.prose{max-width:65em}
a{color:var(--accent)}
h1,h2,h3{font-family:Georgia,"Songti SC","Noto Serif CJK SC","Source Han Serif SC",serif;font-weight:700;line-height:1.3;color:#111;text-wrap:balance}
h1{font-size:2.35rem;margin:.35rem 0 .25rem;letter-spacing:.01em;word-break:keep-all;overflow-wrap:break-word}
h2{font-size:1.5rem;margin:2.5rem 0 .7rem;padding-top:.55rem;border-top:1px solid var(--rule)}
h3{font-size:1.08rem;margin:1.3rem 0 .4rem}
p{margin:.55rem 0}
ul,ol{padding-left:1.4em}
li{margin:.28rem 0}

/* ---- canonical cover shell ---- */
header.cover-page,header.cover{border-top:4px double var(--ink);border-bottom:1px solid var(--ink);padding:2rem 0 1.6rem;margin-bottom:2.2rem}
.cover-page .kicker,header.cover .kicker,.kicker{letter-spacing:.18em;text-transform:uppercase;font-size:.78rem;color:var(--accent);font-weight:700}
.cover-page h1,header.cover h1{margin:.35rem 0 .25rem}
.subtitle,.sub{color:var(--muted);font-size:1.05rem;margin:0 0 1rem}
.cover-grid{display:grid;grid-template-columns:1.3fr 1fr;gap:1.5rem;align-items:end;margin-top:.8rem}
.cover-grid dl,.cover-facts{display:grid;grid-template-columns:auto 1fr;gap:.18rem 1rem;margin:.4rem 0 0;font-size:.93rem}
.cover-grid dt{color:var(--muted)}
.cover-grid dd{margin:0}
.cover-badges{display:grid;grid-template-columns:1fr;gap:.55rem}
.cover-checks{margin-top:1rem;display:grid;gap:.45rem}
.module-check{list-style:none;margin:1.1rem 0 0;padding:0}
.module-check li{display:flex;align-items:center;gap:.6rem;padding:.32rem 0;border-bottom:1px solid var(--line);font-size:.93rem}
.module-check .mod-label{flex:1}
.module-check .mod-state{color:var(--muted);font-size:.85rem}
.module-check .lamp{font-size:.9rem;line-height:1}
.module-check .ok .lamp,.module-check li.ok .lamp{color:var(--ok)}
.module-check li.warn .lamp{color:var(--warn)}
.module-check li.fail .lamp{color:var(--fail)}
.module-check li.skip .lamp{color:var(--skip)}
.badge{display:block;padding:.48rem .75rem;font-size:.92rem;line-height:1.5;border:1px solid var(--rule);border-left:4px solid var(--rule);background:var(--panel);color:var(--ink);text-decoration:none}
.badge.ok{border-left-color:var(--ok);color:var(--ok)}
.badge.warn{border-left-color:var(--warn);color:var(--warn)}
.badge.fail{border-left-color:var(--fail);color:var(--fail)}
.badge.skip{border-left-color:var(--skip);color:var(--muted)}
.badge.explore{background:#8a7b4f;color:#fff;border-color:#8a7b4f}
.cover-page .badge,header.cover .badge{display:inline-block;margin:.2rem .3rem .2rem 0}


.cover-checks .badge{display:flex;align-items:center;gap:.6rem;padding:.55rem .8rem;border:1px solid var(--rule);border-left:4px solid var(--rule);background:#fff;margin:.35rem 0;font-size:.92rem;text-decoration:none;color:var(--ink)}
.cover-checks .badge.ok{border-left-color:var(--ok);color:var(--ok)}
.cover-checks .badge.warn{border-left-color:var(--warn);color:var(--warn)}
.cover-checks .badge.fail{border-left-color:var(--fail);color:var(--fail)}
.cover-checks .badge.skip{border-left-color:var(--skip);color:var(--muted)}

/* ---- check bar: lamp + text, never colour-only ---- */
.check-bar{display:flex;align-items:center;gap:.6rem;flex-wrap:wrap;padding:.55rem .8rem;border:1px solid var(--rule);background:#fff;margin:.9rem 0 1.1rem}
.check-bar .lamp{font-size:1.05rem;line-height:1}
.check-bar .lamp-label{font-weight:700;font-size:.85rem}
.check-bar .check-text{font-size:.92rem}
.check-bar.ok .lamp,.check-bar.ok .lamp-label{color:var(--ok)}
.check-bar.warn .lamp,.check-bar.warn .lamp-label{color:var(--warn)}
.check-bar.fail .lamp,.check-bar.fail .lamp-label{color:var(--fail)}
.check-bar.skip .lamp,.check-bar.skip .lamp-label{color:var(--skip)}
.deviations{margin:.3rem 0 0;padding-left:1.2rem;color:var(--muted);font-size:.85rem}

/* ---- contents ---- */
nav.toc{background:#fff;border:1px solid var(--rule);padding:.9rem 1.2rem;margin:0 0 2rem;font-size:.88rem}
nav.toc strong{font-family:Georgia,"Songti SC",serif}
nav.toc ol{margin:.3rem 0;padding-left:1.4em;columns:2;column-gap:2rem}
nav.toc li{margin:.25rem 0}

/* ---- figures / tables ---- */
.plate{margin:1.4rem 0 1.8rem}
figure{margin:1.5rem 0 1.8rem;background:#fff;border:1px solid var(--line);padding:.9rem}
.plate-head{display:flex;align-items:baseline;gap:.55rem;margin-bottom:.4rem;flex-wrap:wrap}
.plate-head .panel,figure .panel{font-family:Georgia,serif;font-weight:700;color:var(--accent);border:1px solid var(--accent);border-radius:3px;padding:0 .35rem;font-size:.85rem}
.plate-head .fig-no,figure .fig-no{color:var(--accent);font-weight:700}
.plate-head strong{font-family:Georgia,"Songti SC",serif}
.plate .zoom{display:block;cursor:zoom-in}
.plate img,.plate .zoom img,figure img{display:block;width:100%;max-width:100%;height:auto;background:#fff;border:1px solid var(--line)}
figure img{margin:0 auto}
.plate figcaption,figcaption{margin-top:.55rem;font-size:.88rem;line-height:1.7;color:#3c3a35}
.plate figcaption strong{font-family:Georgia,"Songti SC","Noto Serif CJK SC",serif}
.cap-row{margin:.15rem 0}
.cap-label{color:var(--accent);font-weight:600;margin-right:.35rem}
.cap-en{color:var(--muted);margin-top:.25rem}
.how{margin-top:.3rem;color:#3c3c3c;border-left:2px solid var(--accent);padding-left:.55rem}
.plate .source,figure .source{color:var(--muted);font-size:.82rem}
.table-wrap{overflow-x:auto;width:100%;max-width:100%;min-width:0;margin:.8rem 0 1.2rem;padding-right:2px}
table{border-collapse:collapse;width:100%;font-size:.88rem;line-height:1.55;border-top:1.5px solid var(--ink);border-bottom:1.5px solid var(--ink);background:#fff}
thead th{border-bottom:1px solid var(--ink);text-align:left;padding:.42rem .5rem;font-weight:700;background:transparent}
td,th{padding:.38rem .5rem;vertical-align:top;text-align:left}
th{font-weight:600}
tbody tr+tr td{border-top:1px solid var(--line)}
details.fold{border-top:1px solid var(--rule);border-bottom:1px solid var(--rule);padding:.45rem 0;margin:.9rem 0 1.3rem}
details.fold>summary{cursor:pointer;color:var(--accent);font-size:.92rem}
code{font-family:ui-monospace,"SFMono-Regular",Menlo,Consolas,monospace;font-size:.86em;background:var(--soft);padding:.05rem .28rem;border-radius:2px}
pre{background:#f2eee2;padding:.85rem;overflow-x:auto;font-size:.8rem;line-height:1.55;border-left:3px solid var(--rule);white-space:pre-wrap;word-break:break-word}
.note,.meta,.muted,.small{color:var(--muted);font-size:.88rem}
.warn{border-left:3px solid #b07a4a;background:#fff;padding:.55rem .8rem;margin:.55rem 0;font-size:.86rem}
.warn.red{border-left-color:#a11c1c;background:#fdeeee}
.warn.blue{border-left-color:#2f5d8a;background:#eef4fa}
.note.callout{border-left:3px solid var(--accent);padding:10px 14px;background:#fff;margin:14px 0}
.qc-callout{border-left:5px solid var(--rule);padding:.65rem 1rem .7rem;background:#fff;margin:1rem 0 1.2rem}
.qc-callout.ok{border-left-color:var(--ok)}
.qc-callout.warn{border-left-color:var(--warn)}
.qc-callout.fail{border-left-color:var(--fail)}
.qc-callout strong{display:block;font-size:1.02rem;margin-bottom:.2rem}
.qc-callout ul{margin:.35rem 0}
.client-zone{border:1px dashed #9b9486;background:#fff;padding:1.1rem 1.25rem;margin:1rem 0}
.client-zone .write-lines{height:7.5rem;background:repeating-linear-gradient(to bottom,transparent 0,transparent 1.9rem,#e7e2d6 1.9rem,#e7e2d6 calc(1.9rem + 1px))}
.limitations li{margin:.4rem 0}
ul.steps{list-style:none;padding-left:0}
ul.steps li{margin:.5rem 0}
.grid2{display:grid;grid-template-columns:1fr 1fr;gap:.9rem}
.flow{font-size:13.5px;background:#fff;border:1px solid var(--line);padding:12px 14px}
.meta b{color:var(--ink);font-weight:600}
footer{margin-top:2.6rem;padding-top:.8rem;border-top:1px solid var(--rule);color:var(--muted);font-size:.8rem}

@media (max-width:760px){
  .page,.sheet,main.page,main{padding:1.4rem}
  .cover-grid{grid-template-columns:1fr}
  .cover-page h1,header.cover h1{font-size:1.9rem}
  nav.toc ol{columns:1}
  .grid2{grid-template-columns:1fr}
}
@media print{
  @page{size: A4;margin:16mm 15mm}
  html,body{background:#fff}
  .page,.sheet,main.page,main{max-width:none;padding:0}
  section.module,section.appendix{break-before:page}
  h2{break-before:page}
  h2:first-of-type{break-before:auto}
  .plate,figure,.qc-callout,.table-wrap,details,table{break-inside:avoid}
  details.fold{display:block}
  a{color:inherit;text-decoration:none}
  .plate .zoom img{max-height:150mm;width:auto;max-width:100%;margin:0 auto}
}
"""


def esc(value: object) -> str:
    """HTML-escape a value (single canonical helper)."""
    return html.escape(str(value))


def modality_key(raw: str | None) -> str:
    text = str(raw or "").strip().lower()
    if "joint" in text or "联合" in text:
        return "joint"
    if "ampli" in text or "16s" in text:
        return "amplicon"
    if "metab" in text:
        return "metabolomics"
    if "multi" in text or "omt" in text:
        return "multi_omics"
    if "spatial" in text:
        return "spatial"
    if "scrna" in text or "single" in text or "cell" in text:
        return "scrna"
    return "rnaseq"


def modality_title(modality: str, lang: str = "zh") -> str:
    modality = modality_key(modality)
    zh, en = MODALITY_LABELS.get(modality, (modality, modality))
    return en if lang == "en" else f"{zh} / {en}"


def modality_kicker(modality: str, lang: str = "zh") -> str:
    return f"OmicsFlow · {modality_title(modality, lang)}"


def section_title(zh: str, en: str | None, lang: str = "zh") -> str:
    """Canonical chapter heading text: bilingual in zh report, English in en report."""
    if lang == "en":
        return en or zh
    return f"{zh} / {en}" if en and en != zh else zh


def toc_entry(sid: str, zh: str, en: str | None, lang: str = "zh") -> tuple[str, str]:
    return sid, section_title(zh, en, lang)


def module_check(modules: Sequence[dict], lang: str = "zh") -> str:
    """Consistent run-state checklist for all modalities."""
    rows = []
    for m in modules or []:
        state = str(m.get("state", "skip"))
        label = m.get("label_en") if lang == "en" else m.get("label_zh")
        if not label:
            label = m.get("label_zh") or m.get("label_en") or ""
        if lang == "en":
            state_txt = {"ok": "Ran", "warn": "Ran (warn)", "fail": "Failed", "skip": "Not run"}.get(state, "Not run")
        else:
            zh_lbl, en_lbl = m.get("label_zh") or label, m.get("label_en") or ""
            label = f"{zh_lbl} / {en_lbl}" if en_lbl and en_lbl != zh_lbl else zh_lbl
            state_txt = {"ok": "已运行 / Ran", "warn": "已运行（提示）/ Ran (warn)",
                         "fail": "未通过 / Failed", "skip": "未运行 / Not run"}.get(state, "未运行 / Not run")
        rows.append(
            f'<li class="{esc(state)}"><span class="lamp" aria-hidden="true">●</span>'
            f'<span class="mod-label">{esc(label)}</span>'
            f'<span class="mod-state">{esc(state_txt)}</span></li>'
        )
    return "".join(rows)


def check_bar(state: str, label: str, text: str) -> str:
    """Canonical lamp + text check bar (never colour-only)."""
    return (f'<div class="check-bar {esc(state)}"><span class="lamp" aria-hidden="true">●</span>'
            f'<span class="lamp-label">{esc(label)}</span>'
            f'<span class="check-text">{esc(text)}</span></div>')


def _toc_html(items: Iterable[tuple], lang: str) -> str:
    out = []
    for item in items:
        if len(item) == 2:
            sid, label = item[0], item[1]
        else:
            sid, zh, en = item[0], item[1], item[2]
            label = section_title(str(zh), str(en) if en else None, lang)
        out.append(f'<li><a href="#{esc(sid)}">{esc(label)}</a></li>')
    return "".join(out)


def render_shell(*, lang: str = "zh", modality: str = "rnaseq", project: str,
                 doc_title: str | None = None, subtitle: str = "", date: str = "", facts: Sequence[tuple] | None = None,
                 checks_html: str = "", modules_html: str = "", pages_meta: str = "",
                 toc_items: Sequence | Iterable | None = None, body_html: str = "",
                 footer_extra: str = "", extra_css: str = "", main_id: str | None = None) -> str:
    """Render the common report shell; modalities only replace content blocks.

    Parameters mirror the shared components: cover kicker, h1/subtitle hierarchy,
    right-hand fact grid, check summaries, module checklist, bilingual TOC,
    body sections and the unified footer/disclaimer.
    """
    en = lang == "en"
    lang_attr = "en" if en else "zh-CN"
    title_text = doc_title or f"{project} · {MODALITY_LABELS.get(modality, (modality, modality))[0 if not en else 1]}"
    fact_rows = "".join(f"<dt>{esc(k)}</dt><dd>{esc(v)}</dd>" for k, v in (facts or []))
    facts_html = f"<dl class=\"cover-facts\">{fact_rows}</dl>" if fact_rows else ""
    toc = _toc_html(toc_items or [], lang)
    checks = f'<div class="cover-checks">{checks_html}</div>' if checks_html else ""
    modules = f'<ul class="module-check">{modules_html}</ul>' if modules_html else ""
    meta_html = pages_meta or ""
    footer_note = (
        "Generated by OmicsFlow " + esc(__version__) +
        " · self-contained static HTML · no external assets · "
        "Disclaimer: outputs restate computed results and are not biological conclusions."
        if en else
        "由 OmicsFlow " + esc(__version__) + " 自动生成 · 单文件自包含静态 HTML · 无外部资源 · "
        "免责声明 / Disclaimer：全部结果仅复述计算输出，不构成生物学结论；解读须由项目负责人结合实验背景完成。"
    )
    if footer_extra:
        footer_note = f"{footer_extra} · {footer_note}"
    main_open = f'<main class="page" id="{esc(main_id)}">' if main_id else '<main class="page">'
    return f"""<!doctype html>
<html lang="{lang_attr}"><head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title_text)}</title>
<style>{SHELL_CSS}
{extra_css}</style>
</head>
<body>
{main_open}
<header class="cover-page">
<div class="kicker">{esc(modality_kicker(modality, lang))}</div>
<div class="cover-grid">
<div>
<h1>{esc(project)}</h1>
<p class="subtitle">{subtitle}</p>
<p class="meta">{("Modality" if en else "模态 modality")}: <code>{esc(modality)}</code>{(" · Report date: " + esc(date)) if (en and date) else ((" · 报告日期 date: " + esc(date)) if date else "")}<br>{("Auto-generated by OmicsFlow; all processing is local and offline. Outputs are reported as computed, not as biological conclusions." if en else "由 OmicsFlow 自动生成；全部处理在本机离线完成。结果仅复述计算输出，不构成生物学结论。")}</p>
</div>
{facts_html}
</div>
{checks}
{modules}
<p class="meta" style="margin-top:1rem">{meta_html}</p>
</header>
<nav class="toc"><strong>{"Contents" if en else "目录 / Contents"}</strong><ol>{toc}</ol></nav>
{body_html}
<footer>{footer_note}</footer>
</main>
</body></html>
"""
