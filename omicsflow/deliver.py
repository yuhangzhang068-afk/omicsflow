"""Delivery layer: engine and (optional) nf-core/rnaseq outputs -> a numbered delivery package.

The package is deliberately boring and self-describing:

    0.SupFile/ 1.QC/ 2.Mapping/ 3.Quant/ 4.Differential/ 5.Enrichment/ 6.Report/

Every level carries a ``readme.txt`` (what it is, where it came from, with which parameters,
file list with sha256), and the package root carries ``result_tree.html`` (a single static
file, collapsible, no JavaScript library) plus ``delivery.json`` (the machine-readable record
the readmes are rendered from).

Files are copied, never linked, so the package can be handed over as-is.
"""

from __future__ import annotations
from .errors import OmicsFlowError, Severity

import hashlib
import html
import json
import re
import shutil
import time
from pathlib import Path

from . import __version__

LEVELS = [
    ("0.SupFile", "补充文件", "上游流程信息、输入清单、深度分析清单与未归类文件"),
    ("1.QC", "质控", "FastQC（原始 / 去接头 / 过滤后）、TrimGalore 报告、fq_lint、BBSplit 统计、MultiQC 汇总、样本级 QC"),
    ("2.Mapping", "比对", "比对 BAM 与索引、RSeQC 与 Qualimap 指标"),
    ("3.Quant", "定量", "Salmon 定量（每样本 quant.sf、合并矩阵、tx2gene、DESeq2 QC）与计数/表达 QC 深度图组"),
    ("4.Differential", "差异分析", "每个对比标准列结果表、PCA/样本距离/火山图/MA 图，以及差异表达深度图组与多对比汇总"),
    ("5.Enrichment", "富集", "GO 三分类、Reactome、WikiPathways、Hallmark 的 ORA/GSEA 表、逐通路图与跨对比汇总"),
    ("6.Report", "报告", "单文件中文报告 report.html（图片以 base64 内嵌）与英文 report_en.html"),
    ("8.WGCNA", "共表达网络", "软阈值、模块划分、模块-性状关联、模块特征基因、hub 基因与调控网络（R WGCNA）"),
    ("9.Advanced", "高级分析族", "通路活性（ssGSEA/GSVA）、转录因子活性、免疫浸润、临床关联、机器学习标志物与多组学整合"),
]
# present only when the run aligned the reads (omicsflow deliver --align); other packages do not carry them
OPTIONAL_LEVELS = [
    ("6.AS", "可变剪切", "rMATS 逐比较的五类可变剪切事件全表、显著事件、ΔPSI 火山图与事件类型统计"),
    ("7.SNP", "变异", "逐样本 RNA 变异检测（bcftools）、合并变异表、变异统计与样本间一致性"),
]
LEVEL_NAMES = [name for name, _, _ in LEVELS]
LEVEL_TITLES = {name: title for name, title, _ in LEVELS + OPTIONAL_LEVELS}
LEVEL_DESCRIPTIONS = {name: desc for name, _, desc in LEVELS + OPTIONAL_LEVELS}
OPTIONAL_NAMES = [name for name, _, _ in OPTIONAL_LEVELS]


def present_levels(package: str | Path) -> list[str]:
    """The nine standard levels plus the optional ones that exist in ``package``."""
    return LEVEL_NAMES + [n for n in OPTIONAL_NAMES if (Path(package) / n).is_dir()]

# nf-core/rnaseq 3.28.0 `pipeline_out` -> delivery level. Patterns are matched against the path
# relative to pipeline_out, in order; the first match wins. Paths are taken from the real Day-1
# run (.omicsflow/spike_day1/runs/rnaseq_arm64_run3/pipeline_out).
RNASEQ_RULES = [
    (r"^pipeline_info/", "0.SupFile"),
    (r"^fastqc/", "1.QC"),
    (r"^trimgalore/", "1.QC"),
    (r"^fq_lint/", "1.QC"),
    (r"^bbsplit/", "1.QC"),
    (r"^multiqc/", "1.QC"),
    (r"^star_salmon/(rseqc|qualimap)/", "2.Mapping"),
    (r"^star_salmon/[^/]+\.(bam|bai|bw|bigWig|cram|crai)$", "2.Mapping"),
    (r"^star_salmon/salmon\.merged\.", "3.Quant"),
    (r"^star_salmon/[^/]+/", "3.Quant"),
    (r"^salmon/", "3.Quant"),
]
SKIP_DIRS = {".nextflow", "work", "tmp", "__pycache__", ".DS_Store"}
MANIFEST = "delivery.json"
TREE = "result_tree.html"
README_BROWSER = "00.ReadMe.html"
# Files the browser itself writes; excluded from its own inventory.
BROWSER_SELF = {"00.ReadMe.html", "result_tree.html", "MD5.txt", "delivery.json"}
BROWSER_SKIP_DIRS = {".nextflow", "work", "tmp", "__pycache__", ".git", ".DS_Store"}

_IMAGE_EXT = {".png", ".jpg", ".jpeg", ".gif", ".svg", ".webp"}
_TABLE_EXT = {".tsv", ".csv", ".tsv.gz", ".csv.gz"}
_TEXT_EXT = {".md", ".txt", ".json", ".yaml", ".yml"}


def _kind_of(name: str) -> str:
    lower = name.lower()
    if lower.endswith(".gz"):
        lower = lower[:-3]
    ext = "." + lower.rsplit(".", 1)[-1] if "." in lower else ""
    if ext in _IMAGE_EXT:
        return "image"
    if ext in _TABLE_EXT:
        return "table"
    if ext in _TEXT_EXT:
        return "text"
    if ext == ".html":
        return "html"
    return "file"


class DeliveryError(OmicsFlowError, RuntimeError):
    """Raised when the package cannot be built safely."""

    code = "E_DELIVERY"
    severity = Severity.NEEDS_HUMAN
    hint = "换一个空目录，或先清空目标目录里的旧交付包"


# ----------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------
def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _human_bytes(size: int) -> str:
    value = float(size)
    for unit in ("B", "KB", "MB", "GB"):
        if value < 1024 or unit == "GB":
            return f"{value:.0f} {unit}" if unit == "B" else f"{value:.1f} {unit}"
        value /= 1024
    return f"{value:.1f} GB"


def scan_level(level_dir: Path) -> list[dict]:
    """Files inside one level, sorted by path, with size and sha256."""
    entries = []
    for path in sorted(level_dir.rglob("*")):
        if path.is_file() and path.name != "readme.txt":
            entries.append({
                "path": path.relative_to(level_dir).as_posix(),
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
            })
    return entries


def _copy(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def map_rnaseq(pipeline_out: Path) -> tuple[list[tuple[Path, str]], list[str]]:
    """Return ``([(source_file, level)], [unmapped_relative_paths])`` for a pipeline_out tree."""
    mapped, unmapped = [], []
    for path in sorted(pipeline_out.rglob("*")):
        if not path.is_file():
            continue
        relative = path.relative_to(pipeline_out).as_posix()
        if any(part in SKIP_DIRS for part in path.relative_to(pipeline_out).parts):
            continue
        level = next((name for pattern, name in RNASEQ_RULES if re.search(pattern, relative)), None)
        if level is None:
            unmapped.append(relative)
        else:
            mapped.append((path, level))
    return mapped, unmapped


# ----------------------------------------------------------------------
# build
# ----------------------------------------------------------------------
def deliver(out: str | Path, differential: str | Path | None = None, enrichment: str | Path | None = None,
            rnaseq: str | Path | None = None, inputs: str | Path | None = None,
            project: str = "study", created: str | None = None) -> dict:
    """Assemble the package in ``out`` and write readmes, manifest and tree.

    ``created`` fixes the timestamp written into ``delivery.json``/readmes (``omsflow project\n    run`` passes the project's ``created`` so reruns are byte-identical); default is now.
    """
    out = Path(out)
    if out.exists() and any(out.iterdir()) and not (out / MANIFEST).is_file():
        raise DeliveryError(f"{out} 不是空目录，也不是本工具生成的交付包；为避免覆盖别人的文件，已停止。"
                            "请换一个空目录，或先自行清空。")
    out.mkdir(parents=True, exist_ok=True)
    # a package we generated before may be rebuilt: only the paths we own are removed
    for name in LEVEL_NAMES + OPTIONAL_NAMES + [MANIFEST, TREE]:
        target = out / name
        if target.is_dir():
            shutil.rmtree(target)
        elif target.is_file():
            target.unlink()
    for name in LEVEL_NAMES:
        (out / name).mkdir(parents=True, exist_ok=True)

    meta: dict = {"project": project,
                  "created": created or time.strftime("%Y-%m-%d %H:%M:%S %z"),
                  "omicsflow_version": __version__, "levels": {}, "rnaseq": None}

    # ---- 0.SupFile: inputs -----------------------------------------
    if inputs:
        inputs = Path(inputs)
        for name in ("design.yaml", "observations.tsv", "contrasts.yaml", "samplesheet.csv"):
            source = inputs / name
            if source.is_file():
                _copy(source, out / "0.SupFile" / "inputs" / name)
        meta["levels"]["0.SupFile"] = {
            "source": inputs.name,
            "lines": [f"输入层目录 {inputs.name} 下的 design.yaml / observations.tsv / contrasts.yaml / samplesheet.csv"],
        }
        qc_source = inputs / "qc.json"
        if qc_source.is_file():
            _copy(qc_source, out / "1.QC" / "qc.json")
            qc_data = json.loads(qc_source.read_text(encoding="utf-8"))
            meta["levels"]["1.QC"] = {
                "source": inputs.name,
                "lines": [f"样本级质控（计数矩阵，规则见 docs/QC_RULES.md）：状态 {qc_data['status']}；"
                          f"{qc_data['verdict']}（{len(qc_data['issues'])} 条提示）"],
                "params": {"qc_status": qc_data["status"], "recommend_delivery": qc_data["recommend_delivery"]},
            }

    # ---- 1.QC / 2.Mapping / 3.Quant: nf-core/rnaseq -----------------
    if rnaseq:
        pipeline_out = Path(rnaseq)
        if not pipeline_out.is_dir():
            raise DeliveryError(f"找不到 rnaseq 输出目录：{pipeline_out}")
        mapped, unmapped = map_rnaseq(pipeline_out)
        counts: dict[str, int] = {}
        for source, level in mapped:
            relative = source.relative_to(pipeline_out).as_posix()
            _copy(source, out / level / relative)
            counts[level] = counts.get(level, 0) + 1
        for relative in unmapped:
            _copy(pipeline_out / relative, out / "0.SupFile" / "unmapped" / relative)
        meta["rnaseq"] = {"source": pipeline_out.name, "pipeline": "nf-core/rnaseq 3.28.0",
                          "mapped_files": counts, "unmapped_files": unmapped}
        for level, title in (("1.QC", "质控"), ("2.Mapping", "比对"), ("3.Quant", "定量")):
            entry = meta["levels"].setdefault(level, {"source": pipeline_out.name, "lines": []})
            entry.setdefault("lines", []).append(
                f"nf-core/rnaseq 3.28.0 的 pipeline_out（{pipeline_out.name}），按路径规则映射；"
                f"本级 {counts.get(level, 0)} 个文件")
        if unmapped:
            meta["levels"].setdefault("0.SupFile", {"source": pipeline_out.name, "lines": []})
            meta["levels"]["0.SupFile"].setdefault("lines", []).append(
                f"上游有 {len(unmapped)} 个文件没有匹配到映射规则，原样放在 0.SupFile/unmapped/ 下")

    # ---- 4.Differential --------------------------------------------
    if differential:
        differential = Path(differential)
        engine = json.loads((differential / "engine.json").read_text(encoding="utf-8"))
        target = out / "4.Differential"
        for name in ("engine.json", "normalised_counts.tsv", "vst_counts.tsv"):
            if (differential / name).is_file():
                _copy(differential / name, target / name)
        for subdir in ("differential", "plots"):
            if (differential / subdir).is_dir():
                shutil.copytree(differential / subdir, target / subdir)
        meta["levels"]["4.Differential"] = {
            "source": str(differential),
            "lines": [f"引擎 {engine['engine']} {engine['engine_version']}（Python {engine.get('python', '?')}）",
                      f"输入：counts={engine['inputs']['counts']}，observations={engine['inputs']['observations']}，"
                      f"contrasts={engine['inputs']['contrasts']}"],
            "params": {
                "alpha": engine["alpha"],
                "counts_rounded": engine.get("counts_rounded"),
                "non_integer_cells": engine.get("non_integer_cells"),
                "n_genes": engine["n_genes"],
                "n_samples": engine["n_samples"],
                "design": {c["id"]: c["design"] for c in engine["contrasts"]},
                "standard_columns": "gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj",
            },
            "contrasts": [{k: c[k] for k in ("id", "target", "reference", "n_significant", "n_up", "n_down")}
                          for c in engine["contrasts"]],
        }

    # ---- 5.Enrichment ----------------------------------------------
    if enrichment:
        enrichment = Path(enrichment)
        info = json.loads((enrichment / "enrichment.json").read_text(encoding="utf-8"))
        target = out / "5.Enrichment"
        _copy(enrichment / "enrichment.json", target / "enrichment.json")
        for subdir in ("enrichment", "plots"):
            if (enrichment / subdir).is_dir():
                shutil.copytree(enrichment / subdir, target / subdir)
        meta["levels"]["5.Enrichment"] = {
            "source": str(enrichment),
            "lines": [f"{info['method']}（gseapy {info['gseapy_version']}），本地 GMT {info['gmt']}"
                      f"（{info['n_gene_sets_in_gmt']} 个基因集），离线运行"],
            "params": info["parameters"],
            "contrasts": [{k: c[k] for k in ("id", "n_ranked_genes", "n_gene_sets_tested", "n_significant")}
                          for c in info["contrasts"]],
        }

    meta["levels"].setdefault("6.Report", {
        "source": "omicsflow report",
        "lines": ["单文件中文报告 report.html，由 `omicsflow report --package <包目录>` 生成"],
    })
    return refresh(out, meta)


# ----------------------------------------------------------------------
# readmes, manifest, tree
# ----------------------------------------------------------------------
def refresh(package: str | Path, meta: dict | None = None, timestamp: str | None = None) -> dict:
    """Rewrite ``delivery.json``, every ``readme.txt`` and ``result_tree.html`` from disk.

    ``timestamp`` pins ``refreshed`` (reproducible project runs pass the project's ``created``).
    """
    package = Path(package)
    if meta is None:
        meta = json.loads((package / MANIFEST).read_text(encoding="utf-8"))
    meta["refreshed"] = timestamp or time.strftime("%Y-%m-%d %H:%M:%S %z")

    manifest = {}
    for name in present_levels(package):
        level_dir = package / name
        level_dir.mkdir(parents=True, exist_ok=True)
        entries = scan_level(level_dir)
        manifest[name] = entries
        (level_dir / "readme.txt").write_text(
            _render_readme(name, meta, entries), encoding="utf-8")
    meta["files"] = {name: len(entries) for name, entries in manifest.items()}
    meta["bytes"] = {name: sum(e["bytes"] for e in entries) for name, entries in manifest.items()}
    (package / MANIFEST).write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    render_delivery_browser(package, meta=meta, figures=_read_figures_manifest(package))
    return meta


def _render_readme(level: str, meta: dict, entries: list[dict]) -> str:
    info = meta.get("levels", {}).get(level, {})
    lines = [
        f"OmicsFlow 交付包 · {level} {LEVEL_TITLES[level]}",
        "=" * 60,
        f"项目：{meta.get('project', 'study')}",
        f"生成时间：{meta.get('created', '')}（最近刷新：{meta.get('refreshed', '')}）",
        f"目录：{level}/",
        "",
        "【内容】",
        LEVEL_DESCRIPTIONS[level],
    ]
    for line in info.get("lines", []):
        lines.append(f"- {line}")

    lines += ["", "【来源】", f"- {info.get('source', '未提供')}"]

    params = info.get("params") or {}
    lines += ["", "【生成参数】"]
    if params:
        for key, value in params.items():
            lines.append(f"- {key} = {json.dumps(value, ensure_ascii=False) if not isinstance(value, str) else value}")
    else:
        lines.append("- （本级没有额外参数）")

    for contrast in info.get("contrasts", []):
        lines.append(f"- 对比 {contrast['id']}："
                     + "，".join(f"{k}={v}" for k, v in contrast.items() if k != "id"))

    total = sum(e["bytes"] for e in entries)
    lines += ["", f"【文件清单】共 {len(entries)} 个文件，合计 {total} 字节（{_human_bytes(total)}）"]
    for entry in entries:
        lines.append(f"  {entry['path']}  {entry['bytes']} B  sha256 {entry['sha256']}")
    if not entries:
        lines.append("  （本目录暂无文件：对应步骤未运行或没有产出）")
    lines.append("")
    return "\n".join(lines)


def _read_figures_manifest(package: Path) -> list[dict]:
    """Read ``figures/figures_manifest.json`` when present (new modalities); [] otherwise."""
    path = package / "figures" / "figures_manifest.json"
    if not path.is_file():
        return []
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, list) else []
    except (OSError, ValueError):
        return []


def _scan_browser(package: Path) -> dict:
    """Scan the real delivery directory on disk; return inventory grouped by top-level directory."""
    dirs: dict[str, list[dict]] = {}
    for path in sorted(package.rglob("*")):
        if not path.is_file():
            continue
        rel = path.relative_to(package).as_posix()
        parts = rel.split("/")
        if parts[0] in BROWSER_SELF or any(part in BROWSER_SKIP_DIRS for part in parts):
            continue
        if path.name == ".DS_Store":
            continue
        top = parts[0] if len(parts) > 1 else "(root)"
        entry = {
            "path": rel,
            "name": path.name,
            "bytes": path.stat().st_size,
            "kind": _kind_of(path.name),
        }
        dirs.setdefault(top, []).append(entry)

    def _order(name: str) -> tuple[int, str]:
        return (0, name) if name[:2].isdigit() else (1, name)

    ordered_dirs = [{"name": name, "files": files} for name, files in
                    sorted(dirs.items(), key=lambda kv: _order(kv[0]))]
    total_files = sum(len(files) for files in dirs.values())
    total_bytes = sum(e["bytes"] for files in dirs.values() for e in files)
    return {"dirs": ordered_dirs, "total_files": total_files, "total_bytes": total_bytes}


def render_delivery_browser(package: str | Path, *, meta: dict | None = None,
                            figures: list[dict] | None = None, title: str | None = None,
                            modality: str = "", notes: list[dict] | None = None,
                            glossary: list[list[str]] | None = None,
                            warnings: list[dict] | None = None,
                            guide_html: str | None = None) -> dict:
    """Write the offline delivery browser as both ``00.ReadMe.html`` and ``result_tree.html``.

    The browser reads the real files of the package on disk (inventory is snapshotted at
    generation time); images are referenced by relative path, tables/text are fetched on
    demand. There is no server-side dependency, no CDN and no external request, so the
    package can be opened by double-clicking ``result_tree.html`` (``file://``).
    """
    package = Path(package)
    meta = meta or {}
    scan = _scan_browser(package)
    figures = figures if figures is not None else _read_figures_manifest(package)

    inventory = {
        "title": title or str(meta.get("project", meta.get("name", "delivery"))),
        "modality": modality or meta.get("modality", ""),
        "generated": str(meta.get("created", meta.get("refreshed", ""))),
        "omicsflow": __version__,
        "dirs": scan["dirs"],
        "figures": [
            {**{k: f.get(k) for k in ("id", "type", "title_zh", "title_en",
                                      "caption_zh", "caption_en", "how_to_read_zh", "how_to_read_en")},
             "path": f.get("file_png") or f.get("path"),
             "pdf": f.get("file_pdf") or f.get("pdf")}
            for f in figures
        ],
        "stats": {"files": scan["total_files"], "bytes": scan["total_bytes"],
                  "figures": len(figures)},
        "guide": {"notes": notes or [], "glossary": glossary or [], "warnings": warnings or []},
    }
    html = _browser_html(inventory, guide_html=guide_html)
    (package / README_BROWSER).write_text(html, encoding="utf-8")
    (package / TREE).write_text(html, encoding="utf-8")
    return {"total_files": scan["total_files"], "total_bytes": scan["total_bytes"],
            "figures": len(figures)}


_BROWSER_CSS = """
:root{--ink:#1d1d1b;--muted:#66635c;--paper:#f6f3ec;--rule:#c9c3b6;--accent:#8c2f1b;
--soft:#f1ede3;--panel:#fff;--line:#e2ddd2;--ok:#2f6f4e;--warn:#a56a16;--fail:#a32d28;--skip:#777;}
*{box-sizing:border-box}
html,body{margin:0;height:100%}
body{background:var(--paper);color:var(--ink);font-family:-apple-system,"Helvetica Neue","PingFang SC","Noto Sans SC",sans-serif;font-size:14px;line-height:1.6}
.wrap{display:flex;min-height:100vh;flex-direction:column}
header.top{padding:1.1rem 1.6rem;border-bottom:1px solid var(--rule);background:var(--soft)}
header.top h1{font-family:Georgia,"Songti SC","Noto Serif CJK SC",serif;font-size:1.35rem;margin:0 0 .15rem}
header.top .sub{color:var(--muted);font-size:.85rem}
.stats{margin-top:.35rem;color:var(--muted);font-size:.82rem}
.stats b{color:var(--ink)}
.body{display:flex;flex:1;min-height:0}
nav.tree{width:300px;flex:0 0 300px;border-right:1px solid var(--rule);background:var(--panel);overflow-y:auto;padding:.6rem .4rem}
nav.tree .dir{margin:.1rem 0}
nav.tree .dir-row{display:flex;justify-content:space-between;gap:.5rem;padding:.38rem .55rem;cursor:pointer;border-radius:4px}
nav.tree .dir-row:hover{background:var(--soft)}
nav.tree .dir-row.active{background:var(--soft);color:var(--accent);font-weight:600}
nav.tree .dir-row .count{color:var(--muted);font-size:.75rem}
nav.tree .files{margin:.1rem 0 .3rem 1.1rem}
nav.tree .file{display:flex;justify-content:space-between;gap:.4rem;padding:.22rem .45rem;font-size:.83rem;cursor:pointer;border-radius:3px}
nav.tree .file:hover{background:var(--soft)}
nav.tree .file.active{background:var(--soft);color:var(--accent)}
nav.tree .file .size{color:var(--muted);font-size:.72rem}
nav.tree .kind{font-size:.72rem;color:var(--muted);width:1.4em;display:inline-block}
main.panel{flex:1;overflow-y:auto;padding:1.4rem 1.8rem}
.crumb{color:var(--muted);font-size:.82rem;margin-bottom:.8rem}
h2.ptitle{font-family:Georgia,"Songti SC","Noto Serif CJK SC",serif;font-size:1.15rem;margin:0 0 .5rem}
figure.plate{margin:1rem 0}
figure.plate img{max-width:100%;height:auto;background:#fff;border:1px solid var(--line)}
figcaption{margin-top:.55rem;font-size:.85rem;line-height:1.7}
figcaption .cap-row{margin:.15rem 0}
figcaption .cap-label{color:var(--accent);font-weight:600;margin-right:.35rem}
figcaption .source{color:var(--muted);font-size:.78rem}
.panel img.preview{max-width:100%;height:auto;background:#fff;border:1px solid var(--line)}
table.data{border-collapse:collapse;width:100%;font-size:.82rem;margin:.6rem 0}
table.data th,table.data td{border-bottom:1px solid var(--line);padding:.35rem .55rem;text-align:left;vertical-align:top}
table.data th{font-weight:600;color:var(--muted)}
pre.text{background:#fff;border:1px solid var(--line);padding:.8rem;overflow:auto;font-size:.82rem;line-height:1.55}
.note{border-left:3px solid var(--warn);background:#fff;padding:.7rem 1rem;font-size:.85rem;margin:.8rem 0}
.grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(180px,1fr));gap:.9rem;margin-top:.8rem}
.grid .card{border:1px solid var(--line);background:#fff;padding:.55rem;cursor:pointer;border-radius:4px}
.grid .card:hover{border-color:var(--accent)}
.grid .card img{width:100%;height:120px;object-fit:contain;background:#fff}
.grid .card .ct{font-size:.8rem;margin-top:.4rem}
.guide{background:#fff;border:1px solid var(--line);padding:1rem 1.2rem;margin-bottom:1.2rem}
.guide h2{font-family:Georgia,"Songti SC",serif;font-size:1.05rem;margin:.6rem 0 .3rem}
.guide ul{margin:.3rem 0;padding-left:1.3rem}
.guide li{margin:.25rem 0;font-size:.88rem}
.glossary{width:100%;border-collapse:collapse;font-size:.84rem}
.glossary td{border-bottom:1px solid var(--line);padding:.4rem .6rem;vertical-align:top}
button{font:inherit;border:1px solid var(--rule);background:#fff;border-radius:4px;padding:.25rem .6rem;cursor:pointer}
button:hover{background:var(--soft)}
@media (max-width:720px){.body{flex-direction:column}nav.tree{width:100%;flex:none;border-right:0;border-bottom:1px solid var(--rule)}}
@media print{nav.tree{display:none}body{background:#fff}}
"""

_BROWSER_JS = r"""
const INV = JSON.parse(document.getElementById('inventory').textContent);
const state = { dir: null, file: null, figure: null, tab: 'files' };
const $ = (sel) => document.querySelector(sel);
const esc = (s) => String(s == null ? '' : s).replace(/[&<>"']/g, c => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#39;'}[c]));

function kindIcon(k){return {image:'▣',table:'▤',text:'≡',html:'◈',file:'·'}[k]||'·';}

function renderTree(){
  const nav = $('#tree');
  let html = '';
  INV.dirs.forEach((d, di) => {
    const active = state.dir === d.name;
    html += `<div class="dir"><div class="dir-row ${active?'active':''}" data-dir="${esc(d.name)}"><span>${esc(d.name)}</span><span class="count">${d.files.length}</span></div>`;
    if (active) {
      html += '<div class="files">';
      d.files.forEach(f => {
        const fa = state.file === f.path;
        html += `<div class="file ${fa?'active':''}" data-file="${esc(f.path)}"><span><span class="kind">${kindIcon(f.kind)}</span>${esc(f.name)}</span><span class="size">${f.bytes}</span></div>`;
      });
      html += '</div>';
    }
    html += '</div>';
  });
  if (INV.figures.length) {
    html += `<div class="dir"><div class="dir-row ${state.tab==='figures'?'active':''}" data-tab="figures"><span>图集 / Figures</span><span class="count">${INV.figures.length}</span></div></div>`;
  }
  nav.innerHTML = html;
  nav.querySelectorAll('[data-dir]').forEach(el => el.onclick = () => { state.dir = el.dataset.dir; state.file = null; state.tab='files'; renderAll(); });
  nav.querySelectorAll('[data-file]').forEach(el => el.onclick = () => { state.file = el.dataset.file; state.figure = null; renderAll(); });
  nav.querySelectorAll('[data-tab]').forEach(el => el.onclick = () => { state.tab = 'figures'; state.file = null; state.figure = null; renderAll(); });
}

function renderMain(){
  const main = $('#panel');
  if (state.tab === 'figures') { renderFigures(main); return; }
  if (state.figure) { renderFigure(main, state.figure); return; }
  if (state.file) { renderFile(main, state.file); return; }
  main.innerHTML = `<div class="crumb">${esc(INV.title)}</div><h2 class="ptitle">交付目录 / Delivery contents</h2>
    <p class="note">左侧选择编号目录或文件；图件在「图集 / Figures」中预览。所有文件均为相对路径，离线可用。</p>`;
}

function renderFigures(main){
  let cards = INV.figures.map((f,i)=>`<div class="card" data-fig="${i}">
    <img src="${esc(f.path)}" alt="${esc(f.id||'figure')}" loading="lazy">
    <div class="ct">${esc(f.title_zh||f.title_en||f.id)}</div></div>`).join('');
  main.innerHTML = `<h2 class="ptitle">图集 / Figure gallery（${INV.figures.length}）</h2><div class="grid">${cards}</div>`;
  main.querySelectorAll('[data-fig]').forEach(el => el.onclick = () => { state.figure = INV.figures[+el.dataset.fig]; renderAll(); });
}

function renderFigure(main, f){
  const img = f.path ? `<img src="${esc(f.path)}" alt="${esc(f.id||'figure')}">` : '';
  main.innerHTML = `<figure class="plate"><h2 class="ptitle">${esc(f.title_zh||f.title_en||f.id)}</h2>${img}
    <figcaption>
      ${f.title_en?`<div class="cap-row"><span class="cap-label">标题 / Title</span>${esc(f.title_en)}</div>`:''}
      ${f.caption_zh?`<div class="cap-row"><span class="cap-label">方法 / Method</span>${esc(f.caption_zh)}</div>`:''}
      ${f.how_to_read_zh?`<div class="cap-row"><span class="cap-label">如何阅读 / How to read</span>${esc(f.how_to_read_zh)}</div>`:''}
      <div class="source">数据文件 / Data file: ${esc(f.path||'')}</div>
    </figcaption></figure>`;
}

function renderFile(main, rel){
  const file = _find(rel);
  if (!file) { main.innerHTML = '<p class="note">文件未找到。</p>'; return; }
  let body = '';
  if (file.kind === 'image') {
    body = `<img class="preview" src="${esc(rel)}" alt="${esc(file.name)}">`;
  } else if (file.kind === 'html') {
    body = `<p><a href="${esc(rel)}" target="_blank" rel="noopener">在新窗口打开 ${esc(file.name)}</a></p><iframe src="${esc(rel)}" style="width:100%;height:60vh;border:1px solid var(--line)"></iframe>`;
  } else {
    fetch(rel).then(r => { if(!r.ok) throw new Error(r.status); return r.text(); }).then(txt => {
      if (file.kind === 'table') { main.innerHTML = tableHtml(txt); }
      else { main.innerHTML = `<pre class="text">${esc(txt)}</pre>`; }
    }).catch(() => {
      main.innerHTML = `<p class="note">浏览器限制了 file:// 下的直接读取（离线安全策略）。请用 Excel / pandas / 文本编辑器打开：<br><a href="${esc(rel)}">${esc(file.name)}</a>（${file.bytes} B）</p>`;
    });
    return;
  }
  main.innerHTML = `<div class="crumb">${esc(rel)}</div>${body}<p class="source" style="color:var(--muted);font-size:.78rem">${file.bytes} B</p>`;
}

function _find(rel){
  for (const d of INV.dirs) for (const f of d.files) if (f.path === rel) return f;
  return null;
}

function tableHtml(txt){
  const lines = txt.trim().split(/\r?\n/).filter(Boolean);
  if (!lines.length) return '<p class="note">空表。</p>';
  const rows = lines.map(l => l.split(/\t|,/));
  const head = rows[0].map(c => `<th>${esc(c)}</th>`).join('');
  const body = rows.slice(1).map(r => `<tr>${r.map(c => `<td>${esc(c)}</td>`).join('')}</tr>`).join('');
  return `<table class="data"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
}

function renderAll(){ renderTree(); renderMain(); }
renderAll();
"""


def _browser_html(inventory: dict, guide_html: str | None = None) -> str:
    notes = inventory["guide"]["notes"]
    glossary = inventory["guide"]["glossary"]
    warnings = inventory["guide"]["warnings"]

    guide_parts: list[str] = []
    if guide_html:
        guide_parts.append(guide_html)
    if notes:
        guide_parts.append("<h2>交付说明 / Delivery notes</h2><ul>")
        for n in notes:
            if isinstance(n, dict):
                guide_parts.append(f"<li><strong>{html.escape(str(n.get('title_zh', '')))}</strong> / "
                                   f"{html.escape(str(n.get('title_en', '')))}："
                                   f"{html.escape(str(n.get('text_zh', '')))}<br>"
                                   f"<span class='note' style='border:0;padding:0'>"
                                   f"{html.escape(str(n.get('text_en', '')))}</span></li>")
            else:
                guide_parts.append(f"<li>{html.escape(str(n))}</li>")
        guide_parts.append("</ul>")
    if warnings:
        guide_parts.append("<h2>警示 / Warnings</h2><ul>")
        for w in warnings:
            if isinstance(w, dict):
                guide_parts.append(f"<li><code>{html.escape(str(w.get('code', '')))}</code> "
                                   f"({html.escape(str(w.get('level', w.get('status', ''))))}): "
                                   f"{html.escape(str(w.get('zh', w.get('message_zh', ''))))}<br>"
                                   f"<span class='note' style='border:0;padding:0'>"
                                   f"{html.escape(str(w.get('en', w.get('message_en', ''))))}</span></li>")
            else:
                guide_parts.append(f"<li>{html.escape(str(w))}</li>")
        guide_parts.append("</ul>")
    if glossary:
        guide_parts.append("<h2>术语表 / Glossary</h2><table class='glossary'>")
        for row in glossary:
            guide_parts.append("<tr>" + "".join(f"<td>{html.escape(str(c))}</td>" for c in row) + "</tr>")
        guide_parts.append("</table>")
    guide_block = f"<div class='guide'>{''.join(guide_parts)}</div>" if guide_parts else ""

    # JSON embedded in a script block; `<`/`>` escaped to avoid closing the tag.
    inventory_json = json.dumps(inventory, ensure_ascii=False).replace("<", "\\u003c").replace(">", "\\u003e")
    return f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(str(inventory['title']))} · 交付浏览器</title>
<style>{_BROWSER_CSS}</style>
</head>
<body>
<div class="wrap">
<header class="top">
  <h1>{html.escape(str(inventory['title']))}</h1>
  <div class="sub">OmicsFlow 交付目录浏览器 · offline delivery browser{(' · modality: ' + html.escape(str(inventory['modality']))) if inventory['modality'] else ''}</div>
  <div class="stats">文件 <b>{inventory['stats']['files']}</b> · 图件 <b>{inventory['stats']['figures']}</b> ·
     生成 {html.escape(str(inventory['generated']))} · OmicsFlow {html.escape(inventory['omicsflow'])}</div>
</header>
<div class="body">
<nav class="tree" id="tree"></nav>
<main class="panel" id="panel"></main>
</div>
</div>
{guide_block}
<script type="application/json" id="inventory">{inventory_json}</script>
<script>{_BROWSER_JS}</script>
</body>
</html>
"""


def format_tree(package: str | Path, max_files_per_dir: int = 3) -> str:
    """Plain-text tree for the terminal (used by ``omicsflow deliver`` and ``omicsflow demo``)."""
    package = Path(package)
    lines = [f"{package.name}/"]
    for level in present_levels(package):
        entries = scan_level(package / level)
        size = sum(e["bytes"] for e in entries)
        lines.append(f"├── {level}/  {LEVEL_TITLES[level]}（{len(entries)} 个文件，{_human_bytes(size)}）")
        shown = entries[:max_files_per_dir]
        for entry in shown:
            lines.append(f"│     {entry['path']}")
        if len(entries) > len(shown):
            lines.append(f"│     … 还有 {len(entries) - len(shown)} 个文件")
        lines.append(f"│     readme.txt")
    lines.append(f"├── {TREE}")
    lines.append(f"└── {MANIFEST}")
    return "\n".join(lines)


def cmd_deliver(args) -> int:
    upstream = None
    if getattr(args, "fastq_dir", None):
        from .fastq import FastqError, run_upstream
        if getattr(args, "matrix", None) or not getattr(args, "metadata", None):
            print("[deliver] FASTQ 模式需要 --metadata 样本表，且不能同时给 --matrix")
            return 2
        try:
            args.matrix, args.metadata, upstream = run_upstream(
                fastq_dir=args.fastq_dir, sheet=args.metadata,
                work=args.work_dir or f"{str(args.out).rstrip('/')}_work",
                reference_dir=args.reference_dir, transcripts=args.transcripts, genome=args.genome,
                gtf=args.gtf, decoy=not args.no_decoy, threads=args.threads, ram_gb=args.index_ram,
                align=bool(getattr(args, "align", False)), star_index=getattr(args, "star_index", None),
                star_sparse=int(getattr(args, "star_sparse", 2)), star_ram_gb=int(getattr(args, "star_ram", 12)),
                design={"group_column": getattr(args, "group_column", None), "reference": getattr(args, "reference", None),
                        "target": getattr(args, "target", None), "contrasts": getattr(args, "contrasts", None)},
                organism=getattr(args, "organism", "mouse"))
        except FastqError as exc:
            print(f"[deliver] FASTQ 处理失败：{exc.hint}")
            return 2
    if getattr(args, "matrix", None):
        from .oneclick import OneClickError, run_oneclick
        try:
            summary = run_oneclick(
                args.matrix, metadata=getattr(args, "metadata", None), out=args.out,
                group_column=getattr(args, "group_column", None),
                reference=getattr(args, "reference", None), target=getattr(args, "target", None),
                contrasts=getattr(args, "contrasts", None), organism=getattr(args, "organism", "mouse"),
                alpha=float(getattr(args, "alpha", 0.1)), name=getattr(args, "name", None),
                upstream=upstream, batch_column=getattr(args, "batch_column", None), gmt=getattr(args, "gmt", None), geo=getattr(args, "geo", None), keep_work=bool(getattr(args, "keep_work", False)),
                reproducible=not bool(getattr(args, "non_reproducible", False)),
                palette=getattr(args, "palette", "default") or "default",
                gene_sets=[x.strip() for x in str(getattr(args, "gene_sets", "") or "").split(",") if x.strip()] or None,
            )
        except OneClickError as exc:
            print(f"[deliver] 一键交付失败：{exc.hint or exc}")
            return 2
        print(f"[deliver] 一键交付完成：{summary['out']}（{summary['files']} 个文件，"
              f"{summary['seconds']} 秒）")
        for level in LEVEL_NAMES:
            n = summary["levels"].get(level, 0)
            if n:
                print(f"  {level}：{n} 个条目")
        deep = summary["provenance"].get("deep") or {}
        if deep:
            figs = sum(int(v.get("n_figures", 0)) for v in deep.values() if isinstance(v, dict))
            tabs = sum(int(v.get("n_tables", 0)) for v in deep.values() if isinstance(v, dict))
            print(f"  深度分析：{len(deep)} 个分析族，{figs} 张图，{tabs} 张表")
        return 0
    meta = deliver(args.out, differential=args.differential, enrichment=args.enrichment,
                   rnaseq=args.rnaseq, inputs=args.inputs, project=getattr(args, "project", None) or "study")
    print(f"[deliver] 交付包：{args.out}")
    for level in LEVEL_NAMES:
        print(f"  {level}：{meta['files'][level]} 个文件，{_human_bytes(meta['bytes'][level])}")
    if meta.get("rnaseq"):
        print(f"  上游未归类文件：{len(meta['rnaseq']['unmapped_files'])} 个（放在 0.SupFile/unmapped/）")
    print()
    print(format_tree(args.out))
    return 0
