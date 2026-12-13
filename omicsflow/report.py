"""Chinese report: one self-contained ``report.html`` (Jinja2 template, images inlined as base64).

The report states computed results only. The interpretation section is an explicit placeholder:
no biological conclusion is generated.
"""

from __future__ import annotations

import base64
import importlib.metadata
import json
import math
import platform
import unicodedata
from pathlib import Path

import pandas as pd
import yaml
from jinja2 import Environment, FileSystemLoader, select_autoescape

from . import __version__

TEMPLATE_DIR = Path(__file__).resolve().parent / "templates"
TOP_GENES = 20


class ReportError(RuntimeError):
    """Raised when the package does not contain what the report needs."""


def _data_uri(path: Path) -> str:
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"data:image/png;base64,{encoded}"


def _number(value, spec: str) -> str:
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return "NA"
    return format(float(value), spec)


def _version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "未安装"


def _load_json(path: Path) -> dict | None:
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else None


def _design(package: Path) -> dict | None:
    path = package / "0.SupFile" / "inputs" / "design.yaml"
    if not path.is_file():
        return None
    data = yaml.safe_load(path.read_text(encoding="utf-8")) or {}
    return {
        "group_column": data.get("group_column", "?"),
        "levels": data.get("levels", []),
        "batch_column": data.get("batch_column"),
        "covariates": data.get("covariates") or [],
        "sample_id_column": data.get("sample_id_column", "sample"),
        "contrasts": data.get("contrasts", []),
    }


def _samples(package: Path) -> tuple[list[str], list[dict]]:
    path = package / "0.SupFile" / "inputs" / "observations.tsv"
    if not path.is_file():
        return [], []
    frame = pd.read_csv(path, sep="\t")
    return list(frame.columns), frame.to_dict(orient="records")


def _qc(package: Path) -> dict:
    level = package / "1.QC"
    files = [p for p in level.rglob("*") if p.is_file() and p.name != "readme.txt"]
    subdirs: dict[str, int] = {}
    for path in files:
        parts = path.relative_to(level).parts
        name = parts[0] if len(parts) > 1 else "（根目录）"
        subdirs[name] = subdirs.get(name, 0) + 1
    multiqc = next((p.relative_to(package).as_posix() for p in files if p.name == "multiqc_report.html"), None)
    total = sum(p.stat().st_size for p in files)
    return {
        "has_files": bool(files),
        "n_files": len(files),
        "bytes": total,
        "human_bytes": f"{total / 1024:.1f} KB" if total < 1024 * 1024 else f"{total / 1048576:.1f} MB",
        "subdirs": sorted(subdirs.items()),
        "multiqc": multiqc,
    }


def _is_significant(padj, alpha: float) -> bool:
    try:
        return not pd.isna(padj) and float(padj) < alpha
    except (TypeError, ValueError):
        return False


def _top_genes(table: pd.DataFrame, alpha: float) -> list[dict]:
    frame = table.head(TOP_GENES)
    rows = []
    for _, row in frame.iterrows():
        padj = row.get("padj")
        rows.append({
            "gene_id": row.get("gene_id", "—"),
            "gene_name": row.get("gene_name", "—"),
            "baseMean": _number(row.get("baseMean"), ".1f"),
            "log2FoldChange": _number(row.get("log2FoldChange"), ".3f"),
            "lfcSE": _number(row.get("lfcSE"), ".3f"),
            "stat": _number(row.get("stat"), ".2f"),
            "pvalue": _number(row.get("pvalue"), ".3e"),
            "padj": _number(padj, ".3e"),
            "significant": _is_significant(padj, alpha),
        })
    return rows


def _hashes(package: Path, patterns: list[str]) -> list[dict]:
    from .deliver import sha256_file

    rows = []
    for pattern in patterns:
        for path in sorted(package.glob(pattern)):
            if path.is_file():
                rows.append({
                    "path": path.relative_to(package).as_posix(),
                    "bytes": path.stat().st_size,
                    "sha256": sha256_file(path)[:16],
                })
    return rows


def _crosscheck(package: Path) -> dict | None:
    """What the numeric self-check did, read back from the package — never assumed."""
    pack = package / "0.SupFile" / "crosscheck_pack"
    if not (pack / "claims.json").is_file():
        return None
    record = _load_json(package / "0.SupFile" / "crosscheck_run.json") or {}
    try:
        claims = json.loads((pack / "claims.json").read_text(encoding="utf-8"))["claims"]
    except (OSError, ValueError, KeyError):
        claims = []
    sentences = record.get("sentences")
    if sentences is None:
        try:
            sentences = max(len((pack / "report.md").read_text(encoding="utf-8").splitlines()) - 3, 0)
        except OSError:
            sentences = None
    verify = record.get("verify") or {}
    summary = verify.get("summary") or {}
    tool = record.get("tool") or {}
    tool_text = (f"{tool['name']} {tool.get('version', '未知')}" if tool.get("name")
                 else "未检测到 agent-crosscheck")
    return {
        "pack": "0.SupFile/crosscheck_pack",
        "n_claims": len(claims),
        "n_sentences": sentences,
        "ran": bool(record.get("ran")),
        "reason": record.get("reason"),
        "tool": tool_text,
        "commit": tool.get("commit") or "—",
        "verified": summary.get("verified"),
        "total": summary.get("total"),
        "refuted": summary.get("refuted"),
        "unverifiable": summary.get("unverifiable"),
        "invalid": summary.get("invalid"),
        "verify_exit": verify.get("exit_code"),
        "findings": (record.get("heuristic") or {}).get("findings"),
    }


def _crosscheck_badge(crosscheck: dict | None) -> dict:
    """Badge for the cover: it must never claim a pass that did not happen."""
    href = "#crosscheck"
    if not crosscheck or not crosscheck.get("ran"):
        return {"state": "skip", "text": "数值核对：未运行", "href": href}
    total = crosscheck.get("total")
    verified = crosscheck.get("verified")
    if total is None or verified is None:
        return {"state": "skip", "text": "数值核对：结果未记录", "href": href}
    if int(verified) >= int(total):
        return {"state": "ok", "text": f"✓ {int(verified)}/{int(total)} 数值核对通过", "href": href}
    return {"state": "fail", "text": f"数值核对：{int(total) - int(verified)} 项未通过", "href": href}


def _heatmap(level: Path, contrast: dict) -> dict | None:
    """Top-gene expression heatmap of one contrast. The caption carries no number on purpose:
    the claims pack has no claim about how many genes the heatmap shows."""
    relative = contrast.get("heatmap")
    path = level / relative if relative else None
    if not path or not path.is_file():
        return None
    return {
        "src": _data_uri(path),
        "caption": f"Top 差异基因标准化表达热图：{contrast['target']} vs {contrast['reference']}"
                   "（行 z 分数，列按分组排序）",
    }


def build_context(package: str | Path) -> dict:
    package = Path(package)
    meta_path = package / "delivery.json"
    if not meta_path.is_file():
        raise ReportError(f"{package} 不是 OmicsFlow 交付包（缺少 delivery.json）")
    meta = json.loads(meta_path.read_text(encoding="utf-8"))

    engine = _load_json(package / "4.Differential" / "engine.json")
    enrichment = _load_json(package / "5.Enrichment" / "enrichment.json")
    sample_columns, samples = _samples(package)

    contrasts = []
    global_figures = []
    if engine:
        level = package / "4.Differential"
        for figure_key, caption in (("pca", "主成分分析（VST 变换后的计数）"),
                                    ("sample_distance", "样本间距离热图（VST 变换后的计数）")):
            relative = (engine.get("figures") or {}).get(figure_key)
            path = level / relative if relative else None
            if path and path.is_file():
                global_figures.append({"src": _data_uri(path), "caption": caption})
        for contrast in engine["contrasts"]:
            table_path = level / contrast["table"]
            table = pd.read_csv(table_path, sep="\t")
            figures = []
            for key, caption in (("volcano", f"火山图：{contrast['target']} vs {contrast['reference']}"),
                                 ("ma", f"MA 图：{contrast['target']} vs {contrast['reference']}")):
                path = level / contrast[key] if contrast.get(key) else None
                if path and path.is_file():
                    figures.append({"src": _data_uri(path), "caption": caption})
            contrasts.append({
                **{k: contrast.get(k, "—") for k in ("id", "target", "reference", "n_significant",
                                                    "n_up", "n_down", "n_tested")},
                "table": f"4.Differential/{contrast['table']}",
                "n_rows": len(table),
                "top_genes": _top_genes(table, engine["alpha"]),
                "figures": figures,
                "heatmap": _heatmap(level, contrast),
            })

    enrichment_context = None
    if enrichment:
        level = package / "5.Enrichment"
        entries = []
        for contrast in enrichment["contrasts"]:
            figure = level / contrast["figure"] if contrast.get("figure") else None
            entries.append({
                "id": contrast["id"],
                "n_ranked_genes": contrast.get("n_ranked_genes", "—"),
                "n_gene_sets_tested": contrast.get("n_gene_sets_tested", "—"),
                "n_significant": contrast.get("n_significant", "—"),
                "fdr_threshold": contrast.get("fdr_threshold", 0.25),
                "table": f"5.Enrichment/{contrast.get('table', '')}",
                "figure": _data_uri(figure) if figure and figure.is_file() else None,
                "top_terms": [{"term": t["term"], "nes": _number(t["nes"], ".2f"),
                               "fdr": _number(t["fdr"], ".3f")} for t in contrast.get("top_terms", [])],
            })
        note = None
        tested = sum(c["n_gene_sets_tested"] for c in enrichment["contrasts"])
        if tested < enrichment["n_gene_sets_in_gmt"]:
            note = (f"GMT 里共有 {enrichment['n_gene_sets_in_gmt']} 个基因集，"
                    f"实际进入检验的只有 {tested} 个：其余基因集与排序基因的交集小于 min_size"
                    f"（{enrichment['parameters']['min_size']}），被 gseapy 过滤掉。"
                    "这是输入矩阵基因数有限造成的，不是流程错误。")
        enrichment_context = {**{k: enrichment[k] for k in ("method", "gseapy_version", "gmt",
                                                            "n_gene_sets_in_gmt")},
                              "organism": enrichment.get("organism"),
                              "gene_set_label": enrichment.get("gene_set_label"),
                              "contrasts": entries, "note": note}

    software = [{"name": "Python", "version": platform.python_version(), "role": "运行环境"},
                {"name": "PyDESeq2", "version": _version("pydeseq2"), "role": "差异分析（Wald 检验）"},
                {"name": "gseapy", "version": _version("gseapy"), "role": "基因集富集（prerank，离线）"},
                {"name": "Jinja2", "version": _version("jinja2"), "role": "报告模板渲染"},
                {"name": "matplotlib", "version": _version("matplotlib"), "role": "绘图"},
                {"name": "adjustText", "version": _version("adjustText"), "role": "火山图基因标签避让"},
                {"name": "seaborn", "version": _version("seaborn"), "role": "Top 差异基因热图"},
                {"name": "pandas", "version": _version("pandas"), "role": "表格处理"},
                {"name": "numpy", "version": _version("numpy"), "role": "数值计算"},
                {"name": "scipy", "version": _version("scipy"), "role": "统计与距离计算"},
                {"name": "PyYAML", "version": _version("pyyaml"), "role": "配置读写"}]
    if _qc(package)["has_files"]:
        software.append({"name": "nf-core/rnaseq", "version": "3.28.0", "role": "上游质控 / 比对 / 定量"})

    parameters = []
    if engine:
        parameters += [("alpha", engine["alpha"]),
                       ("counts_rounded", engine.get("counts_rounded")),
                       ("non_integer_cells", engine.get("non_integer_cells")),
                       ("design", {c["id"]: c["design"] for c in engine["contrasts"]})]
    if enrichment:
        parameters += [(f"enrichment.{k}", v) for k, v in enrichment["parameters"].items()]

    commands = _commands(package, meta, engine, enrichment)
    hashes = _hashes(package, ["4.Differential/differential/*.tsv", "4.Differential/engine.json",
                               "4.Differential/normalised_counts.tsv",
                               "5.Enrichment/enrichment/*.tsv", "5.Enrichment/enrichment.json",
                               "0.SupFile/inputs/*"])

    crosscheck = _crosscheck(package)
    formulas = [{"id": c["id"], "design": c.get("design", "—")} for c in engine["contrasts"]] if engine else []
    return {
        "project": meta.get("project", "study"),
        "package_name": package.name,
        "created": meta.get("created", ""),
        "omicsflow_version": __version__,
        "engine": {"name": engine["engine"] if engine else "未运行",
                   "version": engine["engine_version"] if engine else "",
                   "alpha": engine["alpha"] if engine else "",
                   "standard_columns": "gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj",
                   "counts_rounded": engine.get("counts_rounded") if engine else False,
                   "non_integer_cells": engine.get("non_integer_cells") if engine else 0},
        "n_samples": engine["n_samples"] if engine else len(samples),
        "n_genes": engine["n_genes"] if engine else "—",
        "design": _design(package),
        "formulas": formulas,
        "sample_columns": sample_columns,
        "samples": samples,
        "qc": _qc(package),
        "contrasts": contrasts,
        "global_figures": global_figures,
        "enrichment": enrichment_context,
        "software": software,
        "parameters": parameters,
        "commands": commands,
        "hashes": hashes,
        "crosscheck": crosscheck,
        "crosscheck_badge": _crosscheck_badge(crosscheck),
    }


def _columns(text: str) -> int:
    """Display width in monospace columns: CJK characters take two."""
    return sum(2 if unicodedata.east_asian_width(char) in "WF" else 1 for char in text)


def _wrap_command(tokens: list[str], width: int = 100, indent: str = "    ") -> str:
    """One shell command, wrapped with backslash continuations at option boundaries.

    An option and its value always stay on the same line; a line that is still too long is
    left to the horizontal scrollbar of the code block rather than broken mid-path.
    """
    head, rest = tokens[:2], tokens[2:]
    units: list[str] = []
    index = 0
    while index < len(rest):
        token = rest[index]
        if token.startswith("--") and index + 1 < len(rest) and not rest[index + 1].startswith("--"):
            units.append(f"{token} {rest[index + 1]}")
            index += 2
        else:
            units.append(token)
            index += 1
    lines: list[str] = []
    current = " ".join(head)
    for unit in units:
        if _columns(current) + 1 + _columns(unit) > width:
            lines.append(current + " \\")
            current = indent + unit
        else:
            current = f"{current} {unit}"
    lines.append(current)
    return "\n".join(lines)


def _commands(package: Path, meta: dict, engine: dict | None, enrichment: dict | None) -> str:
    inputs = meta.get("levels", {}).get("0.SupFile", {}).get("source", "<输入层目录>")
    blocks: list[list[str]] = []
    if engine:
        differential = meta.get("levels", {}).get("4.Differential", {}).get("source", "<引擎输出目录>")
        blocks += [
            ["omicsflow", "init", "--samplesheet", "<样本表>", "--yes",
             "--out", f"{inputs}/design.yaml"],
            ["omicsflow", "prepare", "--design", f"{inputs}/design.yaml", "--samplesheet", "<样本表>",
             "--out", inputs],
            ["omicsflow", "differential", "--counts", engine["inputs"]["counts"],
             "--observations", f"{inputs}/observations.tsv", "--contrasts", f"{inputs}/contrasts.yaml",
             "--out", differential],
        ]
    if enrichment:
        source = meta.get("levels", {}).get("5.Enrichment", {}).get("source", "<富集输出目录>")
        differential = meta.get("levels", {}).get("4.Differential", {}).get("source", "<引擎输出目录>")
        blocks.append(["omicsflow", "enrichment", "--differential", differential,
                       "--gmt", enrichment["gmt"], "--out", source])
    rnaseq = meta.get("rnaseq")
    if rnaseq:
        blocks.append(["omicsflow", "deliver", "--rnaseq", rnaseq["source"], "--out", str(package)])
    blocks.append(["omicsflow", "deliver", "--differential", "<引擎输出目录>",
                   "--enrichment", "<富集输出目录>", "--inputs", inputs, "--out", str(package)])
    blocks.append(["omicsflow", "report", "--package", str(package)])
    lines = [_wrap_command(block) for block in blocks]
    lines += ["", "# 或者一条命令：omicsflow demo --out deliverables/demo"]
    return "\n".join(lines)


def render_report(package: str | Path, out: str | Path | None = None) -> Path:
    """Render ``report.html`` for a package and refresh its readmes and tree page."""
    from .deliver import refresh

    package = Path(package)
    context = build_context(package)
    environment = Environment(loader=FileSystemLoader(TEMPLATE_DIR),
                              autoescape=select_autoescape(["html", "j2"]))
    html = environment.get_template("report.html.j2").render(**context)
    target = Path(out) if out else package / "6.Report" / "report.html"
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(html, encoding="utf-8")
    refresh(package)
    return target


def cmd_report(args) -> int:
    target = render_report(args.package, getattr(args, "out", None))
    size = target.stat().st_size
    print(f"[report] 已写出 {target}（{size / 1024:.1f} KB，单文件，图片 base64 内嵌）")
    print("         已同步刷新各目录 readme.txt 与 result_tree.html")
    return 0
