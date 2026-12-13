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

import hashlib
import html
import json
import re
import shutil
import time
from pathlib import Path

from . import __version__

LEVELS = [
    ("0.SupFile", "补充文件", "上游流程信息、输入清单与未归类文件"),
    ("1.QC", "质控", "FastQC（原始 / 去接头 / 过滤后）、TrimGalore 报告、fq_lint、BBSplit 统计、MultiQC 汇总"),
    ("2.Mapping", "比对", "比对 BAM 与索引、RSeQC 与 Qualimap 指标"),
    ("3.Quant", "定量", "Salmon 定量（每样本 quant.sf、合并矩阵、tx2gene、DESeq2 QC）"),
    ("4.Differential", "差异分析", "每个对比一张标准列结果表，以及 PCA、样本距离、火山图、MA 图"),
    ("5.Enrichment", "富集", "每个对比的 GSEA 结果表与条形图"),
    ("6.Report", "报告", "单文件中文报告 report.html（图片以 base64 内嵌）"),
]
LEVEL_NAMES = [name for name, _, _ in LEVELS]
LEVEL_TITLES = {name: title for name, title, _ in LEVELS}
LEVEL_DESCRIPTIONS = {name: desc for name, _, desc in LEVELS}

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


class DeliveryError(RuntimeError):
    """Raised when the package cannot be built safely."""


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
            project: str = "study") -> dict:
    """Assemble the package in ``out`` and write readmes, manifest and tree."""
    out = Path(out)
    if out.exists() and any(out.iterdir()) and not (out / MANIFEST).is_file():
        raise DeliveryError(f"{out} 不是空目录，也不是本工具生成的交付包；为避免覆盖别人的文件，已停止。"
                            "请换一个空目录，或先自行清空。")
    out.mkdir(parents=True, exist_ok=True)
    # a package we generated before may be rebuilt: only the paths we own are removed
    for name in LEVEL_NAMES + [MANIFEST, TREE]:
        target = out / name
        if target.is_dir():
            shutil.rmtree(target)
        elif target.is_file():
            target.unlink()
    for name in LEVEL_NAMES:
        (out / name).mkdir(parents=True, exist_ok=True)

    meta: dict = {"project": project, "created": time.strftime("%Y-%m-%d %H:%M:%S %z"),
                  "omicsflow_version": __version__, "levels": {}, "rnaseq": None}

    # ---- 0.SupFile: inputs -----------------------------------------
    if inputs:
        inputs = Path(inputs)
        for name in ("design.yaml", "observations.tsv", "contrasts.yaml", "samplesheet.csv"):
            source = inputs / name
            if source.is_file():
                _copy(source, out / "0.SupFile" / "inputs" / name)
        meta["levels"]["0.SupFile"] = {
            "source": str(inputs),
            "lines": [f"输入层目录 {inputs} 下的 design.yaml / observations.tsv / contrasts.yaml / samplesheet.csv"],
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
        meta["rnaseq"] = {"source": str(pipeline_out), "pipeline": "nf-core/rnaseq 3.28.0",
                          "mapped_files": counts, "unmapped_files": unmapped}
        for level, title in (("1.QC", "质控"), ("2.Mapping", "比对"), ("3.Quant", "定量")):
            meta["levels"].setdefault(level, {
                "source": str(pipeline_out),
                "lines": [f"nf-core/rnaseq 3.28.0 的 pipeline_out（{pipeline_out}），按路径规则映射；"
                          f"本级 {counts.get(level, 0)} 个文件"],
            })
        if unmapped:
            meta["levels"].setdefault("0.SupFile", {"source": str(pipeline_out), "lines": []})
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
def refresh(package: str | Path, meta: dict | None = None) -> dict:
    """Rewrite ``delivery.json``, every ``readme.txt`` and ``result_tree.html`` from disk."""
    package = Path(package)
    if meta is None:
        meta = json.loads((package / MANIFEST).read_text(encoding="utf-8"))
    meta["refreshed"] = time.strftime("%Y-%m-%d %H:%M:%S %z")

    manifest = {}
    for name in LEVEL_NAMES:
        level_dir = package / name
        level_dir.mkdir(parents=True, exist_ok=True)
        entries = scan_level(level_dir)
        manifest[name] = entries
        (level_dir / "readme.txt").write_text(
            _render_readme(name, meta, entries), encoding="utf-8")
    meta["files"] = {name: len(entries) for name, entries in manifest.items()}
    meta["bytes"] = {name: sum(e["bytes"] for e in entries) for name, entries in manifest.items()}
    (package / MANIFEST).write_text(json.dumps(meta, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (package / TREE).write_text(_render_tree(meta, manifest), encoding="utf-8")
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


def _render_tree(meta: dict, manifest: dict) -> str:
    total_files = sum(len(entries) for entries in manifest.values())
    total_bytes = sum(e["bytes"] for entries in manifest.values() for e in entries)

    def file_row(level: str, entry: dict) -> str:
        href = f"{level}/{entry['path']}"
        return (f'<li class="file"><a href="{html.escape(href)}">{html.escape(entry["path"])}</a>'
                f'<span class="size">{_human_bytes(entry["bytes"])}</span>'
                f'<span class="hash">{entry["sha256"][:12]}</span></li>')

    def _count_files(node: dict) -> int:
        total = len(node.get("__files__", []))
        for name, child in node.items():
            if name != "__files__":
                total += _count_files(child)
        return total

    def directory_rows(level: str, entries: list[dict]) -> str:
        tree: dict = {}
        for entry in entries:
            parts = entry["path"].split("/")
            node = tree
            for part in parts[:-1]:
                node = node.setdefault(part, {})
            node.setdefault("__files__", []).append(entry)

        def render(node: dict) -> str:
            rows = []
            for name in sorted(k for k in node if k != "__files__"):
                children = node[name]
                rows.append(f'<li><details><summary>{html.escape(name)}/'
                            f'<span class="count">{_count_files(children)}</span></summary><ul>'
                            f'{render(children)}</ul></details></li>')
            for entry in sorted(node.get("__files__", []), key=lambda e: e["path"]):
                rows.append(file_row(level, entry))
            return "".join(rows)

        return render(tree)

    levels_html = []
    for level in LEVEL_NAMES:
        entries = manifest[level]
        size = sum(e["bytes"] for e in entries)
        levels_html.append(
            f'<li><details open><summary><strong>{level}</strong> {html.escape(LEVEL_TITLES[level])}'
            f'<span class="count">{len(entries)} 个文件 · {_human_bytes(size)}</span></summary>'
            f'<p class="desc">{html.escape(LEVEL_DESCRIPTIONS[level])}</p>'
            f'<ul>{directory_rows(level, entries)}</ul>'
            f'<p class="readme"><a href="{level}/readme.txt">{level}/readme.txt</a></p>'
            f'</details></li>'
        )

    return f"""<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{html.escape(str(meta.get('project', 'study')))} · 交付目录树</title>
<style>
  :root {{ color-scheme: light dark; }}
  body {{ margin: 0; padding: 2rem 1.25rem; font-family: "PingFang SC", "Noto Sans SC", "Microsoft YaHei", sans-serif;
         line-height: 1.6; color: #1f2933; background: #f7f8fa; }}
  main {{ max-width: 60rem; margin: 0 auto; background: #fff; border: 1px solid #e4e7eb;
          border-radius: 10px; padding: 1.75rem 2rem; }}
  h1 {{ font-size: 1.35rem; margin: 0 0 .25rem; }}
  .meta {{ color: #52606d; font-size: .9rem; margin-bottom: 1.25rem; }}
  ul {{ list-style: none; margin: 0; padding-left: 1.1rem; }}
  li {{ margin: .15rem 0; }}
  summary {{ cursor: pointer; }}
  .count {{ color: #7b8794; font-size: .8rem; margin-left: .6rem; }}
  .desc {{ color: #52606d; font-size: .85rem; margin: .2rem 0 .4rem 1.1rem; }}
  .readme {{ margin: .3rem 0 0 1.1rem; font-size: .85rem; }}
  .file a {{ color: #0b6bcb; text-decoration: none; }}
  .file a:hover {{ text-decoration: underline; }}
  .size {{ color: #7b8794; font-size: .8rem; margin-left: .6rem; }}
  .hash {{ color: #9aa5b1; font-size: .75rem; margin-left: .6rem; font-family: ui-monospace, monospace; }}
  @media print {{ body {{ background: #fff; }} main {{ border: none; padding: 0; }} }}
</style>
</head>
<body>
<main>
  <h1>{html.escape(str(meta.get('project', 'study')))} · 交付目录树</h1>
  <p class="meta">生成时间 {html.escape(str(meta.get('created', '')))} · OmicsFlow {html.escape(__version__)} ·
     共 {total_files} 个文件，{_human_bytes(total_bytes)}</p>
  <ul>{''.join(levels_html)}</ul>
  <p class="meta">每个目录的 readme.txt 里有内容说明、来源、生成参数与逐文件 sha256；
     机器可读版本见 delivery.json。</p>
</main>
</body>
</html>
"""


def format_tree(package: str | Path, max_files_per_dir: int = 3) -> str:
    """Plain-text tree for the terminal (used by ``omicsflow deliver`` and ``omicsflow demo``)."""
    package = Path(package)
    lines = [f"{package.name}/"]
    for level in LEVEL_NAMES:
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
