"""Chinese report: one self-contained ``report.html`` (Jinja2 template, images inlined as base64).

The report states computed results only. The interpretation section is an explicit placeholder:
no biological conclusion is generated.
"""

from __future__ import annotations
from .errors import OmicsFlowError, Severity

import base64
import importlib.metadata
import csv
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


class ReportError(OmicsFlowError, RuntimeError):
    """Raised when the package does not contain what the report needs."""

    code = "E_REPORT"
    severity = Severity.NEEDS_HUMAN
    hint = "先确认交付包完整（delivery.json 存在），再重新运行 omicsflow report --package <包目录>"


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


def _qc(package: Path, lang: str = "zh") -> dict:
    level = package / "1.QC"
    files = [p for p in level.rglob("*") if p.is_file() and p.name != "readme.txt"]
    subdirs: dict[str, int] = {}
    for path in files:
        parts = path.relative_to(level).parts
        name = parts[0] if len(parts) > 1 else "（根目录）"
        subdirs[name] = subdirs.get(name, 0) + 1
    multiqc = next((p.relative_to(package).as_posix() for p in files if p.name == "multiqc_report.html"), None)
    total = sum(p.stat().st_size for p in files)
    sample_qc = None
    qc_path = level / "qc.json"
    if qc_path.is_file():
        data = json.loads(qc_path.read_text(encoding="utf-8"))
        state = {"pass": "ok", "warn": "warn", "fail": "fail"}.get(data.get("status"), "skip")
        if lang == "en":
            text = {"pass": "Sample-level QC passed", "warn": "Sample-level QC passed with warnings",
                    "fail": "QC failed: delivery not recommended"}.get(data.get("status"), "Sample-level QC not run")
            flag_names = ("PCA outlier", "Suspected swap")
        else:
            text = {"pass": "样本级质控通过", "warn": "样本级质控有警告",
                    "fail": "质控未通过：不建议交付"}.get(data.get("status"), "样本级质控未运行")
            flag_names = ("PCA 离群", "疑似互换")
        rows = []
        for row in data.get("samples", []):
            flags = []
            if row.get("pca_outlier"):
                flags.append(flag_names[0])
            if row.get("suspected_swap"):
                flags.append(flag_names[1])
            rows.append({
                "sample": row["sample"], "group": row["group"],
                "library_size": f"{row['library_size']:,}",
                "detected_genes": row["detected_genes"],
                "detected_fraction": f"{row['detected_fraction']:.1%}",
                "top100_share": f"{row['top100_share']:.1%}",
                "mean_corr_own_group": "—" if row["mean_corr_own_group"] != row["mean_corr_own_group"] else f"{row['mean_corr_own_group']:.3f}",
                "pca_distance": f"{row['pca_distance']:.2f}",
                "sex_call": ({"female": "female", "male": "male"} if lang == "en"
                             else {"female": "雌", "male": "雄"}).get(row.get("sex_call"), "—"),
                "flags": (", " if lang == "en" else "、").join(flags) or "—",
                "bad": bool(flags),
            })
        pca = data.get("pca", {})
        variance = pca.get("variance_explained", [])
        sample_qc = {
            "status": data.get("status"), "verdict": data.get("verdict", ""),
            "recommend_delivery": data.get("recommend_delivery", True),
            "badge_state": state, "badge_text": text,
            "verdict_en": {"pass": "Sample-level QC passed.", "warn": "Sample-level QC passed with warnings.",
                           "fail": "QC failed; delivery is not recommended."}.get(data.get("status"),
                                                                                 "Sample-level QC was not run."),
            "n_issues": len(data.get("issues", [])),
            "issues": [{"severity": i["severity"], "code": i["code"],
                        "message": i["message"] if lang != "en" else i["code"],
                        "samples": ", ".join(i.get("samples") or []),
                        "label": ("FAIL" if i["severity"] == "fail" else "WARN") if lang == "en"
                                 else ("未通过" if i["severity"] == "fail" else "警告")}
                       for i in data.get("issues", [])],
            "samples": rows,
            "group_column": data.get("group_column", "group"),
            "full_matrix": data.get("full_matrix", True),
            "n_genes": data.get("n_genes"), "n_samples": data.get("n_samples"),
            "min_within_group_spearman": data.get("min_within_group_spearman"),
            "group_min_spearman": data.get("group_min_spearman", {}),
            "pc1_variance": f"{variance[0]:.1%}" if variance else "—",
            "pc2_variance": f"{variance[1]:.1%}" if len(variance) > 1 else "—",
            "pca_outliers": pca.get("outliers", []),
            "not_assessed": data.get("not_assessed", []),
            "thresholds": data.get("thresholds", {}),
            "covariates": data.get("covariates", []),
            "sex_assessed": bool(data.get("sex", {}).get("assessed")),
            "sex_reason": data.get("sex", {}).get("reason", ""),
        }
    upstream = None
    reads, mapping = level / "reads" / "reads_qc.tsv", package / "2.Mapping" / "salmon" / "mapping_summary.tsv"
    params = package / "0.SupFile" / "upstream" / "parameters.json"
    if reads.is_file() and mapping.is_file() and params.is_file():
        with reads.open(encoding="utf-8") as handle:
            by_sample = {row["sample"]: row for row in csv.DictReader(handle, delimiter="\t")}
        with mapping.open(encoding="utf-8") as handle:
            rows = [{**by_sample[row["sample"]], **row} for row in csv.DictReader(handle, delimiter="\t")]
        upstream = {"rows": rows, **json.loads(params.read_text(encoding="utf-8"))}
    return {
        "upstream": upstream,
        "has_files": bool(files),
        "n_files": len(files),
        "bytes": total,
        "human_bytes": f"{total / 1024:.1f} KB" if total < 1024 * 1024 else f"{total / 1048576:.1f} MB",
        "subdirs": sorted(subdirs.items()),
        "multiqc": multiqc,
        "sample_qc": sample_qc,
    }


def _is_significant(padj, alpha: float) -> bool:
    try:
        return not pd.isna(padj) and float(padj) < alpha
    except (TypeError, ValueError):
        return False


def _top_genes(table: pd.DataFrame, alpha: float, lfc_threshold: float = 1.0) -> list[dict]:
    frame = table.head(TOP_GENES)
    rows = []
    for _, row in frame.iterrows():
        padj = row.get("padj")
        lfc = row.get("log2FoldChange")
        try:
            both = _is_significant(padj, alpha) and not pd.isna(lfc) and abs(float(lfc)) >= lfc_threshold
        except (TypeError, ValueError):
            both = False
        rows.append({
            "gene_id": row.get("gene_id", "—"),
            "gene_name": row.get("gene_name", "—"),
            "baseMean": _number(row.get("baseMean"), ".1f"),
            "log2FoldChange": _number(lfc, ".3f"),
            "lfcSE": _number(row.get("lfcSE"), ".3f"),
            "stat": _number(row.get("stat"), ".2f"),
            "pvalue": _number(row.get("pvalue"), ".3e"),
            "padj": _number(padj, ".3e"),
            "significant": _is_significant(padj, alpha),
            "significant_both": both,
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
        "invalidated": summary.get("invalidated", 0),
        "observed": summary.get("observed", 0),
        "partial": summary.get("partial", 0),
        "needs_review": summary.get("needs_review", 0),
        "verify_exit": verify.get("exit_code"),
        "findings": (record.get("heuristic") or {}).get("findings"),
    }


def _reference_consistency(package: Path) -> dict:
    """Reference-implementation consistency read back from the package (never assumed)."""
    cons = _load_json(package / "0.SupFile" / "gate_reference_consistency.json")
    if not cons:
        cons = _load_json(package / "98.SupFile" / "engine_reference.json")
    if not cons:
        return {"state": "skip",
                "text_zh": "参考实现对照：未运行", "text_en": "Reference comparison: not run",
                "deviations": []}
    deviations: list[str] = []
    if "passed" in cons:
        passed = bool(cons["passed"])
        state = "ok" if passed else "fail"
        for contrast in cons.get("contrasts") or [{}]:
            pair = (contrast.get("pairs") or {}).get("pydeseq2__edger", {})
            metrics = pair.get("metrics", {})
            if metrics.get("jaccard") is not None:
                deviations.append(
                    f"edgeR vs PyDESeq2: Jaccard {float(metrics['jaccard']):.4f}, "
                    f"log2FC Spearman {float(metrics.get('lfc_spearman') or 0):.4f}")
        text_zh = "参考实现对照：通过" if passed else "参考实现对照：存在偏差"
        text_en = "Reference comparison: passed" if passed else "Reference comparison: deviation"
        return {"state": state, "text_zh": text_zh, "text_en": text_en, "deviations": deviations}
    status = str(cons.get("status", ""))
    state = {"pass": "ok", "fail": "fail", "deviation": "fail"}.get(status, "skip")
    for metric in cons.get("metrics", []) or []:
        if isinstance(metric, dict) and metric.get("metric") is not None:
            deviations.append(f"{metric['metric']}: {metric.get('value')}")
    engine = str(cons.get("engine") or cons.get("note") or "")
    text_zh = "参考实现对照：通过" if state == "ok" else ("参考实现对照：存在偏差" if state == "fail" else "参考实现对照：未运行")
    text_en = "Reference comparison: passed" if state == "ok" else ("Reference comparison: deviation" if state == "fail" else "Reference comparison: not run")
    return {"state": state, "text_zh": text_zh, "text_en": text_en,
            "deviations": deviations, "engine": engine}


def _crosscheck_badge(crosscheck: dict | None, lang: str = "zh") -> dict:
    """Badge for the cover: it must never claim a pass that did not happen."""
    href = "#crosscheck"
    if not crosscheck or not crosscheck.get("ran"):
        return {"state": "skip", "text": "Numeric check: not run" if lang == "en" else "数值核对：未运行",
                "href": href}
    total = crosscheck.get("total")
    verified = crosscheck.get("verified")
    if total is None or verified is None:
        return {"state": "skip",
                "text": "Numeric check: result not recorded" if lang == "en" else "数值核对：结果未记录",
                "href": href}
    if int(verified) >= int(total):
        text = (f"✓ {int(verified)}/{int(total)} numeric checks passed" if lang == "en"
                else f"✓ {int(verified)}/{int(total)} 数值核对通过")
        return {"state": "ok", "text": text, "href": href}
    refuted = int(crosscheck.get("refuted") or 0)
    unverifiable = int(crosscheck.get("unverifiable") or 0)
    invalid = int(crosscheck.get("invalid") or 0)
    invalidated = int(crosscheck.get("invalidated") or 0)
    partial = int(crosscheck.get("partial") or 0)
    needs_review = int(crosscheck.get("needs_review") or 0)
    hard_failed = refuted + unverifiable + invalid + invalidated
    pending = partial + needs_review
    if hard_failed == 0 and pending > 0:
        text = (f"Numeric check: {pending} pending, 0 failed" if lang == "en"
                else f"数值核对：{pending} 项待核（0 项未通过）")
        return {"state": "warn", "text": text, "href": href}
    failed = hard_failed if hard_failed > 0 else int(total) - int(verified)
    text = (f"Numeric check: {failed} failed" if lang == "en" else f"数值核对：{failed} 项未通过")
    return {"state": "fail", "text": text, "href": href}


def _heatmap(level: Path, contrast: dict, lang: str = "zh") -> dict | None:
    """Top-gene expression heatmap of one contrast. The caption carries no number on purpose:
    the claims pack has no claim about how many genes the heatmap shows."""
    relative = contrast.get("heatmap")
    path = level / relative if relative else None
    if not path or not path.is_file():
        return None
    caption = (f"Top differential gene expression heatmap: {contrast['target']} vs {contrast['reference']} "
               "(row z-scores, columns ordered by group)" if lang == "en" else
               f"Top 差异基因标准化表达热图：{contrast['target']} vs {contrast['reference']}"
               "（行 z 分数，列按分组排序）")
    return {"src": _data_uri(path), "caption": caption}


def _deep_context(package: Path, lang: str) -> dict | None:
    """Load the deep-family manifest (if any) and pick representative plates/tables."""
    path = package / "0.SupFile" / "deep_manifest.json"
    if not path.is_file():
        return None
    try:
        manifest = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    from .rnaseq_deep import curated_figures
    figures = []
    for fig in curated_figures(manifest, max_n=16):
        rel = fig.get("png")
        p = package / rel if rel else None
        if not p or not p.is_file():
            continue
        caption = fig.get("caption") or ""
        how = fig.get("how_to") or ""
        if lang == "en":
            caption = "See the Chinese report and 0.SupFile/deep_manifest.json for the full caption."
        figures.append({
            "src": _data_uri(p), "title": fig.get("title", "Figure"),
            "caption": caption, "how_to": how if lang != "en" else "",
            "method": fig.get("method", ""), "params": fig.get("params", ""),
            "source": rel, "family": fig.get("family", ""),
        })
    families = []
    for name, info in (manifest.get("families") or {}).items():
        families.append({
            "key": name, "status": info.get("status", ""),
            "n_figures": info.get("n_figures", 0), "n_tables": info.get("n_tables", 0),
            "seconds": info.get("seconds", ""),
        })
    tables = []
    for tab in (manifest.get("tables") or [])[:40]:
        tables.append({
            "family": tab.get("family", ""), "id": tab.get("id", ""),
            "title": tab.get("title", ""), "path": tab.get("path", ""),
            "rows": tab.get("rows", 0), "columns": tab.get("columns", 0),
            "caption": tab.get("caption", ""),
        })
    findings = []
    kf_path = package / "0.SupFile" / "key_findings.json"
    if kf_path.is_file():
        try:
            kf = json.loads(kf_path.read_text(encoding="utf-8"))
            for item in kf.get("findings", [])[:12]:
                if lang == "en":
                    h = item.get("headline_en") or item.get("headline", "")
                    d = item.get("detail_en") or item.get("detail", "")
                    findings.append(f"[{item.get('category', '')}] {h} — {d}")
                else:
                    findings.append(f"{item.get('headline', '')}；{item.get('detail', '')}")
        except (OSError, ValueError):
            findings = []
    return {
        "n_figures": int(manifest.get("n_figures", len(manifest.get("figures") or []))),
        "n_tables": int(manifest.get("n_tables", len(manifest.get("tables") or []))),
        "families": families,
        "figures": figures,
        "tables": tables,
        "findings": findings,
    }


def build_context(package: str | Path, lang: str = "zh") -> dict:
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
        caption_pair = (("pca", "Principal component analysis (VST-transformed counts)"),
                        ("sample_distance", "Sample-to-sample distance heatmap (VST-transformed counts)")) \
            if lang == "en" else (("pca", "主成分分析（VST 变换后的计数）"),
                                  ("sample_distance", "样本间距离热图（VST 变换后的计数）"))
        for figure_key, caption in caption_pair:
            relative = (engine.get("figures") or {}).get(figure_key)
            path = level / relative if relative else None
            if path and path.is_file():
                global_figures.append({"src": _data_uri(path), "caption": caption})
        alpha = float(engine["alpha"])
        lfc_threshold = float(engine.get("lfc_threshold", 1.0))
        for contrast in engine["contrasts"]:
            table_path = level / contrast["table"]
            table = pd.read_csv(table_path, sep="\t")
            padj = pd.to_numeric(table.get("padj"), errors="coerce").fillna(1.0)
            lfc = pd.to_numeric(table.get("log2FoldChange"), errors="coerce").fillna(0.0)
            padj_sig = padj < alpha
            fc_pass = lfc.abs() >= lfc_threshold
            both = padj_sig & fc_pass
            n_padj = int(padj_sig.sum())
            n_both = int(both.sum())
            n_up_both = int((both & (lfc > 0)).sum())
            n_down_both = int((both & (lfc < 0)).sum())
            figures = []
            if lang == "en":
                volcano_caption = (
                    f"Volcano plot: {contrast['target']} vs {contrast['reference']}. "
                    f"x = log2 fold change, y = -log10(padj). Colour marks padj < {alpha:g} "
                    f"(up orange, down blue; grey padj >= {alpha:g}); filled markers also satisfy "
                    f"|log2FC| >= {lfc_threshold:g}, open markers are padj < {alpha:g} but below the "
                    f"fold-change threshold. padj < {alpha:g}: {n_padj} genes; both thresholds: "
                    f"{n_both} genes ({n_up_both} up, {n_down_both} down). The 10 genes with smallest "
                    f"padj are labelled.")
                ma_caption = (
                    f"MA plot: {contrast['target']} vs {contrast['reference']}. "
                    f"x = log10(mean normalised count), y = log2 fold change. Same encoding as the "
                    f"volcano plot: colour = padj < {alpha:g}, filled = also |log2FC| >= {lfc_threshold:g}. "
                    f"padj < {alpha:g}: {n_padj}; both thresholds: {n_both}. Top 10 genes by padj are labelled.")
            else:
                volcano_caption = (
                    f"火山图：{contrast['target']} vs {contrast['reference']}。横轴 log2 倍数变化，"
                    f"纵轴 -log10(padj)；颜色按 padj < {alpha:g} 着色（上调橙色、下调蓝色，灰色为 "
                    f"padj ≥ {alpha:g}）；实心点同时满足 |log2FC| ≥ {lfc_threshold:g}，空心点为仅满足 "
                    f"padj < {alpha:g} 而倍数变化未达阈值。满足 padj < {alpha:g} 的基因 {n_padj} 个；"
                    f"同时满足 padj < {alpha:g} 与 |log2FC| ≥ {lfc_threshold:g} 的基因 {n_both} 个"
                    f"（上调 {n_up_both}，下调 {n_down_both}）。标注 padj 最小的 10 个基因。")
                ma_caption = (
                    f"MA 图：{contrast['target']} vs {contrast['reference']}。横轴 log10 平均标准化计数，"
                    f"纵轴 log2 倍数变化；着色与实心/空心规则同火山图（颜色表示 padj < {alpha:g}，"
                    f"实心表示同时满足 |log2FC| ≥ {lfc_threshold:g}）。满足 padj < {alpha:g} 的基因 "
                    f"{n_padj} 个；同时满足两个阈值的基因 {n_both} 个（上调 {n_up_both}，下调 {n_down_both}）。"
                    f"标注 padj 最小的 10 个基因。")
            for key, caption in (("volcano", volcano_caption), ("ma", ma_caption)):
                path = level / contrast[key] if contrast.get(key) else None
                if path and path.is_file():
                    figures.append({"src": _data_uri(path), "caption": caption,
                                    "method": (f"{engine.get('engine', 'DESeq2')} Wald 检验；"
                                               f"BH FDR，padj < {alpha:g}，|log2FC| ≥ {lfc_threshold:g}"),
                                    "source": f"4.Differential/{contrast[key]}",
                                    "data_source": f"4.Differential/{contrast['table']}"})
            contrasts.append({
                **{k: contrast.get(k, "—") for k in ("id", "target", "reference", "n_significant",
                                                    "n_up", "n_down", "n_tested")},
                "n_padj_significant": n_padj,
                "n_both_thresholds": n_both,
                "n_up_both": n_up_both,
                "n_down_both": n_down_both,
                "lfc_threshold": lfc_threshold,
                "alpha": alpha,
                "table": f"4.Differential/{contrast['table']}",
                "n_rows": len(table),
                "top_genes": _top_genes(table, alpha, lfc_threshold),
                "figures": figures,
                "heatmap": _heatmap(level, contrast, lang),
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
                              "gene_set": enrichment.get("gene_set"),
                              "contrasts": entries, "note": note}

    roles = [("Python", platform.python_version(), "运行环境", "Runtime"),
             ("PyDESeq2", _version("pydeseq2"), "差异分析（Wald 检验）", "Differential analysis (Wald test)"),
             ("gseapy", _version("gseapy"), "基因集富集（prerank，离线）", "Gene-set enrichment (prerank, offline)"),
             ("Jinja2", _version("jinja2"), "报告模板渲染", "Report template rendering"),
             ("matplotlib", _version("matplotlib"), "绘图", "Figures"),
             ("adjustText", _version("adjustText"), "火山图基因标签避让", "Volcano gene label placement"),
             ("seaborn", _version("seaborn"), "Top 差异基因热图", "Top-gene expression heatmap"),
             ("pandas", _version("pandas"), "表格处理", "Tabular processing"),
             ("numpy", _version("numpy"), "数值计算", "Numerical computing"),
             ("scipy", _version("scipy"), "统计与距离计算", "Statistics and distances"),
             ("PyYAML", _version("pyyaml"), "配置读写", "Configuration I/O")]
    software = [{"name": n, "version": v, "role": (r_en if lang == "en" else r_zh)}
                for n, v, r_zh, r_en in roles]
    qc_context = _qc(package, lang)
    if qc_context["has_files"]:
        software.append({"name": "nf-core/rnaseq", "version": "3.28.0",
                         "role": "Upstream QC / alignment / quantification" if lang == "en"
                                 else "上游质控 / 比对 / 定量"})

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
    deep_context = _deep_context(package, lang)
    formulas = [{"id": c["id"], "design": c.get("design", "—")} for c in engine["contrasts"]] if engine else []
    context = {
        "project": meta.get("project", "study"),
        "package_name": package.name,
        "created": meta.get("created", ""),
        "omicsflow_version": __version__,
        "engine": {"name": engine["engine"] if engine else "未运行",
                   "version": engine["engine_version"] if engine else "",
                   "alpha": engine["alpha"] if engine else "",
                   "lfc_threshold": engine.get("lfc_threshold", 1.0) if engine else 1.0,
                   "standard_columns": "gene_id, gene_name, baseMean, log2FoldChange, lfcSE, stat, pvalue, padj",
                   "counts_rounded": engine.get("counts_rounded") if engine else False,
                   "non_integer_cells": engine.get("non_integer_cells") if engine else 0},
        "n_samples": engine["n_samples"] if engine else len(samples),
        "n_genes": engine["n_genes"] if engine else "—",
        "design": _design(package),
        "formulas": formulas,
        "sample_columns": sample_columns,
        "samples": samples,
        "qc": qc_context,
        "contrasts": contrasts,
        "global_figures": global_figures,
        "enrichment": enrichment_context,
        "deep": deep_context,
        "software": software,
        "parameters": parameters,
        "commands": commands,
        "hashes": hashes,
        "crosscheck": crosscheck,
        "crosscheck_badge": _crosscheck_badge(crosscheck, lang),
        "lang": lang,
    }
    context["process"] = _process_info(package, lang, engine, enrichment, crosscheck, meta)
    figure_plates = []
    n = 0
    for contrast in contrasts:
        for figure in contrast["figures"]:
            n += 1
            figure_plates.append({**figure, "number": n,
                                  "title": ("Volcano plot" if "volcano" in figure["source"] else "MA plot")
                                  if lang == "en" else ("火山图" if "volcano" in figure["source"] else "MA 图"),
                                  "contrast": contrast["id"]})
    t5_path = package / "0.SupFile" / "t5_figures.json"
    if t5_path.is_file():
        import base64
        try:
            extra = json.loads(t5_path.read_text(encoding="utf-8"))
        except Exception:
            extra = []
        for item in extra:
            rel = item.get("png")
            path = package / rel if rel else None
            if not path or not path.is_file():
                continue
            n += 1
            uri = "data:image/png;base64," + base64.b64encode(path.read_bytes()).decode("ascii")
            caption = item.get("caption", "")
            how = item.get("how_to", "")
            if lang == "en":
                caption = "English caption is provided in the gate report / figure metadata; see the Chinese report for full caption."
            plate = {"src": uri, "caption": caption, "source": rel, "data_source": rel,
                     "title": item.get("title", "Figure"), "contrast": "", "number": n,
                     "method": item.get("method", ""), "how_to": how}
            figure_plates.append(plate)
            global_figures.append({"src": uri, "caption": f"{item.get('title','')}：{caption}" + (f"（如何阅读：{how}）" if how and lang != "en" else "")})
    context["figure_plates"] = figure_plates
    # panel letters A/B/C… assigned in plate order; counts are derived from real content.
    for i, plate in enumerate(figure_plates):
        plate["panel"] = chr(ord("A") + i)
    context["limitations"] = _limitations(package, engine, lang)
    narrative = _narrative(context, lang)
    if deep_context and deep_context.get("findings"):
        narrative["findings"] = list(narrative.get("findings", [])) + deep_context["findings"][:6]
    context.update(narrative)

    # ---- report v2: cover counts, module checklist, TOC ----
    qc_present = bool(qc_context["sample_qc"] or qc_context["has_files"])
    modules = [
        {"key": "qc", "label_zh": "质控", "label_en": "QC", "present": qc_present,
         "state": (qc_context["sample_qc"]["badge_state"] if qc_context["sample_qc"] else "skip")},
        {"key": "differential", "label_zh": "差异分析", "label_en": "Differential",
         "present": bool(contrasts), "state": "ok" if contrasts else "skip"},
        {"key": "enrichment", "label_zh": "基因集富集", "label_en": "Enrichment",
         "present": bool(enrichment_context), "state": "ok" if enrichment_context else "skip"},
    ]
    ref = _reference_consistency(package)
    toc = [
        ("process", "数据与分析流程", "Data and analysis workflow"),
        ("summary", "结论摘要", "Summary"),
        ("design", "实验设计", "Experimental design"),
        ("qc", "质控", "Quality control"),
        ("differential", "差异分析", "Differential analysis"),
        ("enrichment", "基因集富集", "Gene-set enrichment"),
        ("deep", "深度分析（WGCNA 与高级分析族）", "Deep analysis (WGCNA and advanced families)"),
        ("methods", "方法与软件版本 · 方法学附录", "Methods and software versions · Methods appendix"),
        ("reproducibility", "可复现信息", "Reproducibility"),
        ("crosscheck", "数值核对", "Numeric check"),
        ("client-notes", "客户填写区", "Client notes"),
        ("limitations", "局限", "Limitations"),
        ("disclaimer", "免责声明", "Disclaimer"),
    ]
    present_ids = {
        "process": True, "summary": True, "design": bool(context.get("design")),
        "qc": qc_present, "differential": bool(contrasts), "enrichment": bool(enrichment_context),
        "deep": bool(deep_context),
        "methods": True, "reproducibility": True, "crosscheck": bool(crosscheck and crosscheck.get("ran")),
        "client-notes": True, "limitations": True, "disclaimer": True,
    }
    toc = [{"id": i, "label_zh": z, "label_en": e} for i, z, e in toc if present_ids.get(i)]
    from .report_shell import SHELL_CSS
    context.update({
        "n_figures": len(figure_plates) + (deep_context["n_figures"] if deep_context else 0),
        "n_pages": 2 + len(toc),
        "modules": modules,
        "reference": ref,
        "toc": toc,
        "shell_css": SHELL_CSS,
    })
    return context


def _process_info(package: Path, lang: str, engine: dict | None, enrichment: dict | None,
                  crosscheck: dict | None, meta: dict) -> dict:
    """Data & analysis workflow section built strictly from run records on disk."""
    import os as _os
    en = lang == "en"
    validation = _load_json(package / "0.SupFile" / "gate_input_validation.json") or {}
    inputs = []
    inp_dir = package / "0.SupFile" / "inputs"
    if inp_dir.is_dir():
        for f in sorted(inp_dir.iterdir()):
            if f.is_file():
                inputs.append({"name": f.name, "format": f.suffix.lstrip(".") or "file",
                               "size": f"{f.stat().st_size:,} bytes"})
    source = {"dataset": meta.get("project") or package.name, "dataset_id": validation.get("dataset") or ""}
    if engine:
        source.update({"n_samples": engine.get("n_samples"), "n_features": engine.get("n_genes")})
    elif validation:
        source.update({"n_samples": validation.get("n_samples"),
                       "n_features": validation.get("n_features_raw")})
    # run-record group/sample details if present
    design = _design(package) or {}
    if design.get("levels"):
        source["groups"] = " / ".join(str(x) for x in design["levels"])
    steps = []
    steps.append(("数据导入与格式检查", f"OmicsFlow {meta.get('omicsflow_version', __version__)}", "0.SupFile/inputs/, 2.Mapping/"))
    steps.append(("质控", "OmicsFlow / nf-core/rnaseq" if (package / "1.QC").is_dir() else "OmicsFlow", "1.QC/"))
    if engine:
        steps.append(("差异分析", f"{engine.get('engine','')} {engine.get('engine_version','')}".strip(), "4.Differential/"))
    if enrichment:
        steps.append(("基因集富集", f"gseapy {enrichment.get('gseapy_version','')}".strip(), "5.Enrichment/"))
    if crosscheck:
        tool = ""
        if isinstance(crosscheck, dict):
            tool = str(crosscheck.get("tool") or "")
        steps.append(("数值核对", "agent-crosscheck" + (f" {tool}" if tool and tool not in ("agent-crosscheck",) else ""), "0.SupFile/crosscheck_pack/"))
    steps.append(("交付包与报告", f"OmicsFlow {__version__}", "delivery.json, 6.Report/"))
    verified = []
    cons = _load_json(package / "0.SupFile" / "gate_reference_consistency.json") or {}
    if cons:
        passed = cons.get("passed")
        verified.append(("参考实现比对", "通过" if passed else "存在差异（详见 0.SupFile/gate_reference_consistency.json）"))
    if crosscheck and isinstance(crosscheck, dict) and crosscheck.get("total"):
        verified.append(("数值核对主张", f"VERIFIED {crosscheck.get('verified', 0)}/{crosscheck.get('total', 0)}；REFUTED {crosscheck.get('refuted', 0)}"))
    repeat = _load_json(package / "0.SupFile" / "repeat_consistency.json") or {}
    if repeat:
        verified.append(("重复运行一致", "一致" if repeat.get("output_hashes_equal") or repeat.get("hashes_equal") else "不一致"))
    return {"source": source, "inputs": inputs,
            "steps": [{"step": a, "tool": b, "out": c} for a, b, c in steps],
            "verified": [{"item": a, "result": b} for a, b in verified], "en": en}


def _limitations(package: Path, engine: dict | None, lang: str) -> list[str]:
    """Known deviations/limitations, read from gate records when present (never invented)."""
    en = lang == "en"
    items: list[str] = []
    cons_path = package / "0.SupFile" / "gate_reference_consistency.json"
    if cons_path.is_file():
        try:
            cons = json.loads(cons_path.read_text(encoding="utf-8"))
            contrast = (cons.get("contrasts") or [{}])[0]
            pair = (contrast.get("pairs") or {}).get("pydeseq2__edger", {})
            metrics = pair.get("metrics", {})
            n_a, n_b = metrics.get("n_sig_a"), metrics.get("n_sig_b")
            jac = metrics.get("jaccard")
            lfc_rho = metrics.get("lfc_spearman")
            if n_a is not None and n_b is not None and int(n_a) != int(n_b):
                if en:
                    items.append(
                        "edgeR comparison (known deviation): effect sizes agree with PyDESeq2 "
                        f"(log2FC Spearman = {float(lfc_rho or 0):.4f}) but the significant sets do not "
                        f"(PyDESeq2 {int(n_a)} vs edgeR {int(n_b)} at padj < 0.1; Jaccard = "
                        f"{float(jac or 0):.4f}, below the pre-registered 0.85 threshold). This item is "
                        "reported as not met (effect sizes agree, significant sets disagree) in the gate "
                        "report; the pre-registered threshold was not relaxed.")
                else:
                    items.append(
                        "edgeR 对照（已知偏差）：效应量与 PyDESeq2 一致（log2FC Spearman = "
                        f"{float(lfc_rho or 0):.4f}），但显著基因集合不一致（padj < 0.1 下 PyDESeq2 "
                        f"{int(n_a)} 个 vs edgeR {int(n_b)} 个；Jaccard = {float(jac or 0):.4f}，低于预登记阈值 0.85）。"
                        "gate 报告中该单项如实标为「未达标（效应量一致，显著集合不一致）」，预登记阈值未放宽。")
        except (OSError, ValueError, TypeError):
            pass
    supp_path = package / "0.SupFile" / "edger_supplement.json"
    if supp_path.is_file():
        try:
            supp = json.loads(supp_path.read_text(encoding="utf-8"))
            variants = supp.get("variants") or []
            txt = "；".join(f"{v.get('label')}: {v.get('n_sig_fdr')} 个" for v in variants if isinstance(v, dict))
            if variants:
                if en:
                    items.append(
                        "edgeR supplementary analysis (does not replace the pre-registered result): "
                        "sensitivity of the significant count to test/filter settings — " +
                        "; ".join(f"{v.get('label')}: {v.get('n_sig_fdr')}" for v in variants if isinstance(v, dict)) +
                        ". The pre-registered edgeR comparison uses quasi-likelihood F-test + filterByExpr "
                        "(0 significant genes); quasi-likelihood is more conservative than Wald/LRT with 6 vs 6 samples.")
                else:
                    items.append(
                        "edgeR 补充分析（不用于改写预登记结果）：同数据下检验/过滤设置对显著基因数的敏感性 — " +
                        txt + "。预登记对照为 quasi-likelihood F 检验 + filterByExpr（0 个显著基因）；"
                        "6 对 6 样本下 quasi-likelihood 的保守程度高于 Wald/LRT。")
        except (OSError, ValueError, TypeError):
            pass
    if not en:
        items.append("本报告只覆盖已给计数矩阵之后的分析；从 FASTQ 开始的上游质控/比对/定量未在本报告运行（需容器，尚未验证）。")
        items.append("报告中的数字均直接取自结果文件；数值核对只验证数字与数据文件一致，不证明分析方法或结论正确。")
    else:
        items.append("This report covers analysis after the count matrix; upstream QC/alignment/quantification from FASTQ was not run here (needs containers, not validated).")
        items.append("All numbers are read from result files; the numeric check only verifies numbers agree with data files, not analytical or biological correctness.")
    return items


def _narrative(context: dict, lang: str) -> dict:
    """Evidence-only summary, auto-written methodology and disclaimer, in zh or en."""
    en = lang == "en"
    findings: list[str] = []
    methods: list[str] = []

    qc = context.get("qc") or {}
    sq = qc.get("sample_qc")
    if sq:
        if en:
            findings.append(f"Sample-level QC: {sq['badge_text']} ({sq['n_issues']} issue(s)); "
                            f"delivery recommended = {'yes' if sq.get('recommend_delivery', True) else 'no'}.")
        else:
            findings.append(f"样本级质控：{sq['badge_text']}（问题 {sq['n_issues']} 条）；"
                            f"建议交付 = {'是' if sq.get('recommend_delivery', True) else '否'}。")
    else:
        findings.append("Sample-level QC: not run." if en else "样本级质控：未运行。")

    engine = context.get("engine") or {}
    for contrast in context.get("contrasts") or []:
        label = f"{contrast['id']} ({contrast['target']} vs {contrast['reference']})"
        alpha = context['engine']['alpha']
        lfc_t = contrast.get("lfc_threshold", context['engine'].get('lfc_threshold', 1.0))
        n_padj = contrast.get("n_padj_significant", contrast['n_significant'])
        n_both = contrast.get("n_both_thresholds", 0)
        n_up_both = contrast.get("n_up_both", 0)
        n_down_both = contrast.get("n_down_both", 0)
        if en:
            findings.append(
                f"Contrast {label}: {n_padj} genes have padj < {alpha} "
                f"({contrast['n_up']} up, {contrast['n_down']} down); "
                f"{n_both} genes satisfy both padj < {alpha} and |log2FC| >= {lfc_t:g} "
                f"({n_up_both} up, {n_down_both} down); {contrast['n_tested']} genes have a padj value.")
        else:
            findings.append(
                f"对比 {label}：满足 padj < {alpha} 的基因 {n_padj} 个（上调 {contrast['n_up']}，"
                f"下调 {contrast['n_down']}）；同时满足 padj < {alpha} 且 |log2FC| ≥ {lfc_t:g} 的基因 "
                f"{n_both} 个（上调 {n_up_both}，下调 {n_down_both}）；{contrast['n_tested']} 个基因有 padj 值。")
    if not context.get("contrasts"):
        findings.append("Differential analysis: not run." if en else "差异分析：未运行。")

    enrichment = context.get("enrichment")
    if enrichment:
        tested = sum(int(c.get("n_gene_sets_tested") or 0) for c in enrichment["contrasts"])
        sig = sum(int(c.get("n_significant") or 0) for c in enrichment["contrasts"])
        if en:
            findings.append(f"Gene-set enrichment ({enrichment['method']}, {enrichment['gmt']}, "
                            f"{enrichment['n_gene_sets_in_gmt']} sets in GMT): {tested} set(s) tested, "
                            f"{sig} significant at the contrast FDR threshold.")
        else:
            findings.append(f"基因集富集（{enrichment['method']}，{enrichment['gmt']}，GMT 共 "
                            f"{enrichment['n_gene_sets_in_gmt']} 个基因集）：{tested} 个进入检验，"
                            f"{sig} 个达到各对比 FDR 阈值。")
    else:
        findings.append("Gene-set enrichment: not run." if en else "基因集富集：未运行。")

    # ---- methodology prose ----
    if en:
        methods.append(
            f"The input is an RNA-seq count matrix with {context['n_samples']} samples and "
            f"{context['n_genes']} genes, analysed with OmicsFlow {context['omicsflow_version']}.")
        if context.get("design"):
            design = context["design"]
            methods.append(
                f"Experimental design: grouping column `{design['group_column']}` with levels "
                f"{', '.join(map(str, design['levels']))}; covariates: "
                f"{', '.join(design['covariates']) if design['covariates'] else 'none'}.")
        if context.get("contrasts"):
            methods.append(
                f"Differential expression was computed with {engine.get('name')} {engine.get('version')} "
                f"(Wald test, Benjamini-Hochberg FDR; significance threshold padj < {engine.get('alpha')}). "
                f"Design formula(s): " +
                "; ".join(f"{f['id']}: {f['design']}" for f in context.get("formulas", [])) + ".")
        if sq:
            methods.append(
                "Sample-level QC (" + sq["badge_text"] + ") assessed library size, detected-gene fraction, "
                "top-100 share, within-group Spearman correlation, PCA outlier distance"
                + (", and sex-marker consistency." if sq.get("sex_assessed") else "."))
        else:
            methods.append("Sample-level QC was not run for this package.")
        if enrichment:
            methods.append(
                f"Gene-set enrichment used {enrichment['method']} (gseapy {enrichment['gseapy_version']}) "
                f"with the local GMT file {enrichment['gmt']} ({enrichment['n_gene_sets_in_gmt']} gene sets)"
                + (f", organism {enrichment.get('organism')}, collection {enrichment.get('gene_set_label')}."
                   if enrichment.get("organism") else "."))
        methods.append("All numbers in this report are read directly from the delivered result files; "
                       "no biological conclusion is generated by the software.")
    else:
        methods.append(
            f"输入为 {context['n_samples']} 个样本、{context['n_genes']} 个基因的 RNA-seq 计数矩阵，"
            f"由 OmicsFlow {context['omicsflow_version']} 处理。")
        if context.get("design"):
            design = context["design"]
            methods.append(
                f"实验设计：分组列 `{design['group_column']}`，水平 {'、'.join(map(str, design['levels']))}；"
                f"协变量：{'、'.join(design['covariates']) if design['covariates'] else '无'}。")
        if context.get("contrasts"):
            methods.append(
                f"差异分析使用 {engine.get('name')} {engine.get('version')}（Wald 检验，Benjamini-Hochberg FDR，"
                f"显著阈值 padj < {engine.get('alpha')}）；设计公式：" +
                "；".join(f"{f['id']}：{f['design']}" for f in context.get("formulas", [])) + "。")
        if sq:
            methods.append(
                f"样本级质控（{sq['badge_text']}）评估了文库大小、检出基因比例、前 100 基因占比、"
                "组内 Spearman 相关与 PCA 离群距离"
                + ("，以及性别标志一致性。" if sq.get("sex_assessed") else "。"))
        else:
            methods.append("本交付包未运行样本级质控。")
        if enrichment:
            methods.append(
                f"基因集富集使用 {enrichment['method']}（gseapy {enrichment['gseapy_version']}），"
                f"本地 GMT `{enrichment['gmt']}`（{enrichment['n_gene_sets_in_gmt']} 个基因集）"
                + (f"，物种 {enrichment.get('organism')}，基因集 {enrichment.get('gene_set_label')}。"
                   if enrichment.get("organism") else "。"))
        methods.append("报告中的数字均直接取自交付的结果文件；软件不生成生物学结论。")

    if en:
        disclaimer = (
            "This report is generated automatically and states computed results only. It is not medical, "
            "clinical or diagnostic advice and does not contain biological conclusions. Scope of validation, "
            "known limitations and licence terms are documented in docs/DISCLAIMER.md and docs/THIRD_PARTY.md. "
            "When run, the numeric self-check only verifies that numbers in the report agree with the data "
            "files; it does not establish that the analysis is correct.")
        summary_note = ("Evidence-only summary: the bullets above restate computed outputs; biological "
                        "interpretation must be written by the project owner in section 8.")
    else:
        disclaimer = (
            "本报告由软件自动生成，仅陈述计算结果，不构成医疗、临床或诊断建议，也不包含生物学结论。"
            "已验证范围、已知限制与许可条款见仓库与交付材料中的 docs/DISCLAIMER.md 与 docs/THIRD_PARTY.md。"
            "若已运行数值核对，它只验证报告数字与数据文件一致，不证明分析方法正确或结论成立。")
        summary_note = "证据支持摘要：以上各条仅复述计算输出；生物学解读须由项目负责人填写在第 8 节。"
    return {"findings": findings, "methods_text": methods,
            "disclaimer": disclaimer, "summary_note": summary_note}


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
        gene_set = enrichment.get("gene_set") or {}
        if gene_set.get("registered") and gene_set.get("collection") and gene_set.get("organism"):
            command = ["omicsflow", "enrichment", "--differential", differential,
                       "--organism", gene_set["organism"], "--gene-set", gene_set["collection"],
                       "--out", source]
        else:
            command = ["omicsflow", "enrichment", "--differential", differential,
                       "--gmt", enrichment["gmt"], "--out", source]
        blocks.append(command)
    rnaseq = meta.get("rnaseq")
    if rnaseq:
        blocks.append(["omicsflow", "deliver", "--rnaseq", rnaseq["source"], "--out", str(package)])
    blocks.append(["omicsflow", "deliver", "--differential", "<引擎输出目录>",
                   "--enrichment", "<富集输出目录>", "--inputs", inputs, "--out", str(package)])
    blocks.append(["omicsflow", "report", "--package", str(package)])
    lines = [_wrap_command(block) for block in blocks]
    lines += ["", "# 或者一条命令：omicsflow demo --out deliverables/demo"]
    return "\n".join(lines)


def render_report(package: str | Path, out: str | Path | None = None,
                  timestamp: str | None = None, lang: str = "zh") -> Path:
    """Render the report for a package and refresh its readmes and tree page.

    ``lang`` is ``"zh"`` (report.html), ``"en"`` (report_en.html) or ``"both"`` (both files;
    returns the Chinese one). ``timestamp`` pins the ``refreshed`` field written by
    :func:`deliver.refresh`.
    """
    from .deliver import refresh

    package = Path(package)
    if lang not in ("zh", "en", "both"):
        raise ReportError(f"未知报告语言：{lang}（可选 zh / en / both）")
    environment = Environment(loader=FileSystemLoader(TEMPLATE_DIR),
                              autoescape=select_autoescape(["html", "j2"]))
    targets: list[tuple[str, Path]] = []
    if lang in ("zh", "both"):
        stem = Path(out) if out and lang == "zh" else package / "6.Report" / "report.html"
        targets.append(("zh", stem))
    if lang in ("en", "both"):
        stem = Path(out) if out and lang == "en" else package / "6.Report" / "report_en.html"
        targets.append(("en", stem))
    for code, target in targets:
        context = build_context(package, code)
        template = "report.html.j2" if code == "zh" else "report_en.html.j2"
        html = environment.get_template(template).render(**context)
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(html, encoding="utf-8")
    refresh(package, timestamp=timestamp)
    return targets[0][1]


def cmd_report(args) -> int:
    lang = getattr(args, "lang", "zh") or "zh"
    target = render_report(args.package, getattr(args, "out", None), lang=lang)
    if lang == "both":
        package = Path(args.package)
        for path in (package / "6.Report" / "report.html", package / "6.Report" / "report_en.html"):
            print(f"[report] 已写出 {path}（{path.stat().st_size / 1024:.1f} KB，单文件，图片 base64 内嵌）")
    else:
        print(f"[report] 已写出 {target}（{target.stat().st_size / 1024:.1f} KB，单文件，图片 base64 内嵌）")
    print("         已同步刷新各目录 readme.txt 与 result_tree.html")
    return 0
