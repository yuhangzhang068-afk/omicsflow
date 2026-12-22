"""Delivery-contract helpers for the neoantigen module.

Writes the platform-wide contract files on top of a pipeline run directory:

* ``tables/``            canonical TSV copies (candidates / top / predictions)
* ``delivery.json``      machine-readable manifest: file roles + byte size + sha256
* ``module_card.json``   UI card metadata (id/title/summary/inputs/outputs/gate_status/
                         preview_image/data_sources/limits)

The pipeline outputs (report.html, summary.json, qc.json, funnel.json,
run_manifest.json, figures/, predictions.tsv, neoantigen_candidates.tsv,
top_candidates.tsv) are left untouched so existing validation numbers keep working.
"""
from __future__ import annotations

import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

MODULE_ID = "neoantigen"
MODULE_TITLE = "新抗原候选发现（Class-I，NeoAgFlow）"
MODULE_SUMMARY = (
    "透明、可复现的 class-I 新抗原候选发现：输入变异/HLA（可选转录本与表达）→ 突变肽与野生型肽生成 → "
    "MHCflurry 结合/递呈预测 → 透明加权排序 → 候选表 + 7 图 + 自包含报告 + 公开数据验证 gate。"
)

# Files copied into tables/ (source name -> table name). Names are kept identical so
# existing docs/tools that reference the root TSVs stay valid.
TABLE_FILES = {
    "neoantigen_candidates.tsv": "neoantigen_candidates.tsv",
    "top_candidates.tsv": "top_candidates.tsv",
    "predictions.tsv": "predictions.tsv",
}

# Roles for delivery.json. Anything not listed falls back to a suffix-based role.
ROLE_BY_NAME = {
    "report.html": "report",
    "summary.json": "summary",
    "qc.json": "qc",
    "funnel.json": "funnel",
    "run_manifest.json": "run_manifest",
    "delivery.json": "delivery_manifest",
    "module_card.json": "module_card",
    "validation_report.json": "validation_report",
    "validation_report.md": "validation_report_md",
    "figures/figures_manifest.json": "figures_manifest",
}

INPUT_FILES = [
    {"name": "variants.tsv", "format": "tsv", "required": True,
     "note": "标准 TSV / Annovar 注释表 / pVACtools 输入 TSV；需 gene、variant_type、amino_acid_change 与蛋白序列或 transcripts.fa"},
    {"name": "hla.tsv", "format": "tsv", "required": True,
     "note": "宽表（Name/A1/A2…）或长表（sample/allele）"},
    {"name": "transcripts.fa", "format": "fasta", "required": False,
     "note": "含 CDS 的转录本 FASTA；自动选最长 ORF（从 ATG 起翻译）"},
    {"name": "expression.tsv", "format": "tsv", "required": False,
     "note": "gene, expression（TPM）；缺失时表达分量取中性 0.5"},
]

OUTPUT_FILES = [
    {"path": "report.html", "role": "report", "note": "自包含报告（图片 base64 内嵌）"},
    {"path": "summary.json", "role": "summary", "note": "漏斗与核心计数"},
    {"path": "qc.json", "role": "qc", "note": "QC 状态与警告"},
    {"path": "funnel.json", "role": "funnel", "note": "候选漏斗"},
    {"path": "run_manifest.json", "role": "run_manifest", "note": "输入哈希/参数/软件版本/耗时"},
    {"path": "delivery.json", "role": "delivery_manifest", "note": "文件角色与 sha256"},
    {"path": "module_card.json", "role": "module_card", "note": "平台卡片元数据"},
    {"path": "tables/neoantigen_candidates.tsv", "role": "table", "note": "全部肽-HLA 对 + 评分分量"},
    {"path": "tables/top_candidates.tsv", "role": "table", "note": "Top30 候选"},
    {"path": "tables/predictions.tsv", "role": "table", "note": "MHCflurry 原始预测"},
    {"path": "figures/figures_manifest.json", "role": "figures_manifest", "note": "图件清单"},
    {"path": "figures/*.png", "role": "figure_png", "note": "300 dpi PNG"},
    {"path": "figures/*.pdf", "role": "figure_pdf", "note": "矢量 PDF"},
]

DATA_SOURCES = [
    {"id": "neoantimon_dhx15", "name": "Neoantimon DHX15 公开样本",
     "role": "端到端（变异→肽→HLA 预测→排序→图/报告）验证",
     "provenance": "data/public/neoantimon_dhx15/PROVENANCE.json"},
    {"id": "pvactools_test", "name": "pVACtools 公开测试夹具（24 变异）",
     "role": "变异→肽生成等价性基准（非经典 HLA，不做结合预测）",
     "provenance": "data/public/pvactools_test/PROVENANCE.json"},
]

LIMITS = [
    "仅 class-I、8–11mer 短肽；默认不处理 class-II。",
    "非经典 HLA（E/G 等）不被 MHCflurry 覆盖，相关数据集只验证肽生成。",
    "inframe indel 的候选窗口比 pVACtools all_epitopes 更宽（召回 100%、精确率 92.7%）。",
    "综合评分是人工设定权重的启发式排序，不是实验验证概率，也不是临床决策依据。",
    "仅使用公开数据；未接触任何真实患者/课题组数据。",
]


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, default=str) + "\n",
                    encoding="utf-8")


def _role_for(rel: str) -> str:
    if rel in ROLE_BY_NAME:
        return ROLE_BY_NAME[rel]
    if rel.startswith("tables/"):
        return "table"
    if rel.startswith("figures/") and rel.endswith(".png"):
        return "figure_png"
    if rel.startswith("figures/") and rel.endswith(".pdf"):
        return "figure_pdf"
    return "other"


def _collect_files(out: Path) -> list[dict[str, Any]]:
    """All deliverable files under ``out`` (sorted, deterministic) with role/size/sha256."""
    files: list[dict[str, Any]] = []
    for p in sorted(out.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(out).as_posix()
        if rel == "delivery.json":
            continue
        if rel.startswith(".") or "__pycache__" in rel:
            continue
        files.append({"path": rel, "role": _role_for(rel),
                      "bytes": p.stat().st_size, "sha256": _sha256(p)})
    return files


def sync_tables(out: Path) -> list[str]:
    """Copy the canonical TSVs into ``tables/`` (idempotent). Returns copied names."""
    tables = out / "tables"
    tables.mkdir(parents=True, exist_ok=True)
    copied = []
    for src_name, dst_name in TABLE_FILES.items():
        src = out / src_name
        if src.is_file():
            dst = tables / dst_name
            if not dst.exists() or _sha256(dst) != _sha256(src):
                shutil.copyfile(src, dst)
            copied.append(dst_name)
    return copied


def _report_embed_stats(out: Path, fig_manifest: list[dict] | None) -> dict[str, Any]:
    report = out / "report.html"
    embedded = report.read_text(encoding="utf-8").count("data:image/png") if report.is_file() else 0
    n_figs = len(fig_manifest) if fig_manifest is not None else None
    if n_figs is None:
        mp = out / "figures" / "figures_manifest.json"
        if mp.is_file():
            n_figs = len(json.loads(mp.read_text(encoding="utf-8")))
    return {
        "report_exists": report.is_file(),
        "report_bytes": report.stat().st_size if report.is_file() else 0,
        "embedded_png": embedded,
        "manifest_figures": n_figs,
        "embedded_equals_manifest": (n_figs is not None and embedded == n_figs),
    }


def write_delivery(out_dir: str | Path, *, dataset_name: str, summary: dict[str, Any],
                   qc: dict[str, Any], provenance: dict[str, Any],
                   fig_manifest: list[dict] | None = None,
                   gate_status: str = "NOT_EVALUATED",
                   package_version: str | None = None) -> dict[str, Any]:
    """Write tables/, delivery.json and module_card.json for one run directory."""
    out = Path(out_dir)
    sync_tables(out)
    stats = _report_embed_stats(out, fig_manifest)
    files = _collect_files(out)
    by_role: dict[str, int] = {}
    for f in files:
        by_role[f["role"]] = by_role.get(f["role"], 0) + 1
    delivery = {
        "schema": "omicsflow.module.delivery/1",
        "module_id": MODULE_ID,
        "package": "neoagflow",
        "package_version": package_version or provenance.get("version"),
        "dataset": dataset_name,
        "created_utc": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        "files": files,
        "counts": {
            "files": len(files),
            "figures_png": by_role.get("figure_png", 0),
            "figures_pdf": by_role.get("figure_pdf", 0),
            "tables": by_role.get("table", 0),
        },
        "checks": stats,
    }
    _write_json(out / "delivery.json", delivery)
    write_module_card(out, dataset_name=dataset_name, summary=summary, qc=qc,
                      provenance=provenance, gate_status=gate_status,
                      preview_image=_preview_image(fig_manifest) or "figures/F1_candidate_funnel.png")
    # module_card.json was written after the file list was collected: include it and refresh hashes
    return refresh_delivery(out)


def _preview_image(fig_manifest: list[dict] | None) -> str | None:
    if fig_manifest:
        for f in fig_manifest:
            if f.get("id", "").startswith("F1_"):
                return f"figures/{f['file_png']}"
        return f"figures/{fig_manifest[0]['file_png']}"
    return None


def refresh_delivery(out_dir: str | Path) -> dict[str, Any]:
    """Recompute the file list/sha256 of an existing delivery.json in place."""
    out = Path(out_dir)
    dpath = out / "delivery.json"
    delivery = json.loads(dpath.read_text(encoding="utf-8")) if dpath.is_file() else {
        "schema": "omicsflow.module.delivery/1", "module_id": MODULE_ID,
        "package": "neoagflow", "dataset": out.name,
        "created_utc": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
    }
    files = _collect_files(out)
    by_role: dict[str, int] = {}
    for f in files:
        by_role[f["role"]] = by_role.get(f["role"], 0) + 1
    delivery["files"] = files
    delivery["counts"] = {
        "files": len(files),
        "figures_png": by_role.get("figure_png", 0),
        "figures_pdf": by_role.get("figure_pdf", 0),
        "tables": by_role.get("table", 0),
    }
    delivery["checks"] = _report_embed_stats(out, None)
    _write_json(dpath, delivery)
    return delivery


def write_module_card(out_dir: str | Path, *, dataset_name: str,
                      summary: dict[str, Any] | None = None,
                      qc: dict[str, Any] | None = None,
                      provenance: dict[str, Any] | None = None,
                      gate_status: str = "NOT_EVALUATED",
                      preview_image: str | None = None) -> dict[str, Any]:
    """Write module_card.json (UI card metadata) for one run directory."""
    out = Path(out_dir)
    summary = summary or {}
    qc = qc or {}
    provenance = provenance or {}
    card = {
        "schema": "omicsflow.module_card/1",
        "id": MODULE_ID,
        "title": MODULE_TITLE,
        "summary": MODULE_SUMMARY,
        "modality": "neoantigen",
        "version": provenance.get("version"),
        "inputs": INPUT_FILES,
        "outputs": OUTPUT_FILES,
        "gate_status": gate_status,
        "gate_report": "validation_report.json" if (out / "validation_report.json").is_file() else None,
        "preview_image": preview_image or _preview_image(None),
        "data_sources": DATA_SOURCES,
        "limits": LIMITS,
        "run": {
            "dataset": dataset_name,
            "n_variants_input": summary.get("n_variants_input"),
            "n_variants_evaluable": summary.get("n_variants_evaluable"),
            "n_unique_peptides": summary.get("n_unique_peptides"),
            "n_candidates": summary.get("n_candidates"),
            "qc_status": qc.get("status", summary.get("qc_status")),
            "predictor": (summary.get("predictor") or {}).get("tool"),
            "predictor_version": (summary.get("predictor") or {}).get("version"),
            "report": "report.html",
        },
    }
    _write_json(out / "module_card.json", card)
    return card


def update_gate_status(out_dir: str | Path, status: str, gate_report: str = "validation_report.json") -> dict[str, Any]:
    """Update module_card.json gate fields after a gate run and refresh delivery.json hashes."""
    out = Path(out_dir)
    cpath = out / "module_card.json"
    card = json.loads(cpath.read_text(encoding="utf-8")) if cpath.is_file() else write_module_card(
        out, dataset_name=out.name)
    card["gate_status"] = status
    card["gate_report"] = gate_report
    _write_json(cpath, card)
    if (out / "delivery.json").is_file():
        refresh_delivery(out)
    return card
