"""J3 delivery assembly for the joint bulk + single-cell package.

Builds ``figures/`` + manifest, ``98.SupFile/`` metadata/licences/crosscheck,
``99.Report/`` reports, per-level bilingual READMEs, ``00.ReadMe.html`` / ``result_tree.html``,
``delivery.json`` and ``MD5.txt`` from the J1/J2 stage outputs already on disk.
"""

from __future__ import annotations

import importlib.metadata
import platform
import shutil
from pathlib import Path

import pandas as pd

from .. import __version__
from .contrast import target_of
from .handover import write_handover
from .common import (DEFAULT_NAME, JOINT_GLOSSARY, LEVELS, MODALITY, JointError,
                     fmt, read_json, sanitize_paths, sha256_file, write_json)
from .crosscheck import build_claims_pack, verify_pack
from .deconvolution import CELL_TYPES
from .delivery import make_dirs, write_delivery_json, write_md5, write_module_readme, write_top_readme
from .figures import build_figures
from .report import REPORT_DATE, write_reports

REQUIRED_STAGE_FILES = {
    "01.RawData": ["data_sources.json", "rawdata_summary.json", "fetch_data.py", "sha256sums.txt"],
    "02.Deconvolution": [
        "deconvolution_summary.json", "deconvolution_run.json", "music_proportions.tsv",
        "music_proportions_nnls.tsv", "bisque_proportions.tsv", "sample_metadata.tsv",
        "beta_regression.tsv", "tutorial_comparison.tsv", "tutorial_check.json",
        "group_differences.tsv", "method_agreement.tsv", "method_agreement.json",
    ],
    "03.KnownTruth": [
        "known_truth_summary.json", "known_truth_metrics.tsv", "known_truth_proportions.tsv",
        "known_truth_pseudo_bulks.tsv", "known_truth_run.json", "known_truth_thresholds.json",
    ],
    "04.BulkCellMapping": [
        "bulk_marker_summary.json", "bulk_mapping_run.json", "bulk_de_limma_voom.tsv",
        "cell_type_markers.tsv", "decoupler_celltype_activity.tsv",
    ],
    "05.PseudobulkDE": [
        "pseudobulk_summary.json", "pseudobulk_run.json", "muscat_de_all.tsv",
        "pseudobulk_design.tsv", "pseudobulk_design_retained.tsv", "pseudobulk_vs_bulk.tsv",
    ],
}
TABLE_FILES = {
    "sample_metadata": ("02.Deconvolution", "sample_metadata.tsv"),
    "music_proportions": ("02.Deconvolution", "music_proportions.tsv"),
    "music_proportions_nnls": ("02.Deconvolution", "music_proportions_nnls.tsv"),
    "bisque_proportions": ("02.Deconvolution", "bisque_proportions.tsv"),
    "beta_regression": ("02.Deconvolution", "beta_regression.tsv"),
    "tutorial_comparison": ("02.Deconvolution", "tutorial_comparison.tsv"),
    "group_differences": ("02.Deconvolution", "group_differences.tsv"),
    "method_agreement": ("02.Deconvolution", "method_agreement.tsv"),
    "known_truth_proportions": ("03.KnownTruth", "known_truth_proportions.tsv"),
    "known_truth_metrics": ("03.KnownTruth", "known_truth_metrics.tsv"),
    "bulk_de": ("04.BulkCellMapping", "bulk_de_limma_voom.tsv"),
    "markers": ("04.BulkCellMapping", "cell_type_markers.tsv"),
    "decoupler": ("04.BulkCellMapping", "decoupler_celltype_activity.tsv"),
    "muscat_de": ("05.PseudobulkDE", "muscat_de_all.tsv"),
    "pseudobulk_vs_bulk": ("05.PseudobulkDE", "pseudobulk_vs_bulk.tsv"),
}
RUN_FILES = {
    "deconvolution": ("02.Deconvolution", "deconvolution_run.json"),
    "known_truth": ("03.KnownTruth", "known_truth_run.json"),
    "bulk_mapping": ("04.BulkCellMapping", "bulk_mapping_run.json"),
    "pseudobulk": ("05.PseudobulkDE", "pseudobulk_run.json"),
}
SUMMARY_FILES = {
    "deconv": ("02.Deconvolution", "deconvolution_summary.json"),
    "known_truth": ("03.KnownTruth", "known_truth_summary.json"),
    "bulk_mapping": ("04.BulkCellMapping", "bulk_marker_summary.json"),
    "pseudobulk": ("05.PseudobulkDE", "pseudobulk_summary.json"),
}

R_LICENSES = [
    ("MuSiC", "1.0.0", "GPL (>= 3)", "GitHub xuranw/MuSiC commit f21fe67f5670d5e9fca0ad7550abaae3423eb59c", "primary deconvolution (02.Deconvolution)", "used_external_call"),
    ("BisqueRNA", "1.0.5", "GPL-3", "CRAN/Bioconductor 3.23 index", "secondary deconvolution (02.Deconvolution, 03.KnownTruth)", "used_external_call"),
    ("muscat", "1.26.0", "GPL-3", "Bioconductor 3.23", "pseudo-bulk DE (05.PseudobulkDE)", "used_external_call"),
    ("decoupleR", "2.17.0", "GPL-3 + file LICENSE", "Bioconductor 3.23 (local .cache/Rlib)", "bulk DEG -> cell-type marker activity (04.BulkCellMapping)", "used_external_call"),
    ("limma", "3.68.5", "GPL (>=2)", "Bioconductor 3.23", "limma-voom bulk DE (04.BulkCellMapping)", "used_external_call"),
    ("edgeR", "4.10.7", "GPL (>=2)", "Bioconductor 3.23", "TMM/filterByExpr and muscat edgeR backend", "used_external_call"),
    ("scran", "1.40.0", "GPL-3", "Bioconductor 3.23", "scoreMarkers cell-type markers (04.BulkCellMapping)", "used_external_call"),
    ("scuttle", "1.22.0", "GPL-3", "Bioconductor 3.23", "logNormCounts before scoreMarkers", "used_external_call"),
    ("SingleCellExperiment", "1.34.0", "GPL-3", "Bioconductor 3.23", "single-cell reference container", "used_external_call"),
    ("SummarizedExperiment", "1.42.0", "Artistic-2.0", "Bioconductor 3.23", "bulk ExpressionSet / SummarizedExperiment container", "used_external_call"),
    ("Matrix", "1.7-5", "GPL (>= 2) | file LICENCE", "CRAN", "sparse matrix dependency", "used_external_call"),
]

RAW_LICENSE_NOTES = {
    "EMTAB5061_counts": "Public ArrayExpress/BioStudies release (2016-09-22); study IDF declares no explicit data licence; not redistributed",
    "EMTAB5061_sdrf": "Public ArrayExpress/BioStudies release (2016-09-22); no explicit licence declared; not redistributed",
    "EMTAB5061_idf": "Public ArrayExpress/BioStudies release (2016-09-22); no explicit licence declared; not redistributed",
    "GSE50244_bulkeset": "Original GEO series GSE50244 public data (no explicit licence declared); pre-processed ExpressionSet redistributed by MuSiC authors; not redistributed here",
}


def _require_inputs(out_root: Path) -> None:
    missing = []
    for level, files in REQUIRED_STAGE_FILES.items():
        for name in files:
            if not (out_root / level / name).is_file():
                missing.append(f"{level}/{name}")
    if missing:
        raise JointError(
            "deliver stage requires J1/J2 outputs; missing: " + ", ".join(missing[:12])
            + (" ..." if len(missing) > 12 else ""),
            code="E_JOINT_DELIVER_MISSING")


def _read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def _split_timing(obj, timing_acc: dict) -> object:
    """Remove timing fields ("timing", keys ending in _seconds) and collect them."""
    if isinstance(obj, dict):
        out = {}
        for k, v in obj.items():
            if k == "timing":
                if isinstance(v, dict):
                    timing_acc.update(v)
                continue
            if isinstance(k, str) and k.endswith("_seconds") and isinstance(v, (int, float)):
                timing_acc[k[:-8]] = v
                continue
            out[k] = _split_timing(v, timing_acc)
        return out
    if isinstance(obj, list):
        return [_split_timing(x, timing_acc) for x in obj]
    return obj


def _normalize_timing(out_root: Path) -> None:
    """Move all timing fields into 98.SupFile/timing.json; keep core JSONs deterministic."""
    timing_path = out_root / "98.SupFile" / "timing.json"
    stages: dict[str, dict] = {}
    if timing_path.is_file():
        try:
            stages = dict(read_json(timing_path).get("timings_seconds", {}))
        except Exception:  # noqa: BLE001
            stages = {}
    # run JSONs
    for key, (level, fname) in RUN_FILES.items():
        path = out_root / level / fname
        if not path.is_file():
            continue
        data = read_json(path)
        acc: dict = {}
        clean = _split_timing(data, acc)
        write_json(path, clean)
        if acc:
            stages[key] = acc
    # summaries may embed copies of run info (e.g. summary["run"])
    for key, (level, fname) in SUMMARY_FILES.items():
        path = out_root / level / fname
        if not path.is_file():
            continue
        data = read_json(path)
        acc = {}
        clean = _split_timing(data, acc)
        write_json(path, clean)
        if acc:
            stages[f"{key}_summary"] = acc
    write_json(timing_path, {
        "schema": "omicsflow.joint.timing/1",
        "note_zh": "耗时字段集中在此文件并从核心运行 JSON 中移除，保证核心结果、图、报告与 claims 跨运行哈希一致；跨运行确定性哈希比对排除 timing.json、外部 crosscheck verify_report.json（含 generated/replay 元数据）及其派生清单 00.ReadMe.html、result_tree.html、MD5.txt。",
        "note_en": "Timing fields are collected here and removed from core run JSONs so core tables, figures, reports and claims hash identically across runs; cross-run determinism comparison excludes timing.json, the external crosscheck verify_report.json (generated/replay metadata), and derived inventories 00.ReadMe.html, result_tree.html, MD5.txt.",
        "timings_seconds": stages,
    })


def load_context(out_root: Path, name: str | None = None) -> dict:
    out_root = Path(out_root)
    _require_inputs(out_root)
    tables = {}
    for key, (level, fname) in TABLE_FILES.items():
        tables[key] = _read_tsv(out_root / level / fname)
    summaries = {}
    for key, (level, fname) in SUMMARY_FILES.items():
        summaries[key] = read_json(out_root / level / fname)
    runs = {}
    for key, (level, fname) in RUN_FILES.items():
        runs[key] = read_json(out_root / level / fname)
    deconv = summaries["deconv"]
    # extra tables consumed by figures
    tables["deconv_summary"] = deconv
    tables["known_truth_summary"] = summaries["known_truth"]
    tables["bulk_marker_summary"] = summaries["bulk_mapping"]
    tables["pseudobulk_summary"] = summaries["pseudobulk"]
    raw = {
        "data_sources": read_json(out_root / "01.RawData" / "data_sources.json"),
        "rawdata_summary": read_json(out_root / "01.RawData" / "rawdata_summary.json"),
    }
    name = name or DEFAULT_NAME
    reference = (deconv.get("contrast") or {}).get("reference", "Normal")
    tables["reference"] = reference
    return {
        "reference": reference, "name": name, "out_root": out_root, "tables": tables,
        "summaries": summaries, "runs": runs, "raw": raw,
        "figures": [], "warnings": [], "versions": {}, "params": {},
        "cross_summary": {}, "verify_summary": None,
    }


def _software_versions(ctx: dict) -> dict:
    py_pkgs = {}
    for pkg in ("numpy", "pandas", "scipy", "statsmodels", "matplotlib"):
        try:
            py_pkgs[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            py_pkgs[pkg] = "not_installed"
    r_versions = {}
    for pkg, ver, *_ in R_LICENSES:
        r_versions[pkg] = ver
    return {
        "schema": "omicsflow.joint.software_versions/1",
        "python": {"version": platform.python_version(), "packages": py_pkgs},
        "r": {"version": ctx["runs"]["bulk_mapping"].get("versions", {}).get("R", "4.6.1"),
              "packages": r_versions},
        "omicsflow": {"version": __version__, "modality": MODALITY},
        "verification": "R package versions and licences recorded via Rscript --vanilla packageDescription() on 2026-12-21; Python versions via importlib.metadata",
    }


def _params(ctx: dict) -> dict:
    deconv = ctx["summaries"]["deconv"]
    kt = ctx["summaries"]["known_truth"]
    bm = ctx["summaries"]["bulk_mapping"]
    ps = ctx["summaries"]["pseudobulk"]
    dr = ctx["runs"]["deconvolution"]
    kr = ctx["runs"]["known_truth"]
    pr = ctx["runs"]["pseudobulk"]
    ds = ctx["raw"]["data_sources"]
    return {
        "schema": "omicsflow.joint.params/1",
        "name": ctx["name"],
        "report_date": REPORT_DATE,
        "seed": kr.get("seed", 123),
        "rawdata": {
            "retrieved": ds.get("retrieved"),
            "redistribution": ds.get("redistribution"),
            "files": [{"id": f["id"], "dataset": f["dataset"], "file": f["file"],
                       "bytes": f["bytes"], "sha256": f["sha256"],
                       "redistributable": f.get("redistributable", False)}
                      for f in ds.get("files", [])],
        },
        "deconvolution": {
            "primary": "MuSiC 1.0.0 (Est.prop.weighted)",
            "secondary": "BisqueRNA 1.0.5 (bulk.props)",
            "baseline": "MuSiC NNLS (Est.prop.allgene, descriptive)",
            "cell_types": CELL_TYPES,
            "reference": deconv["reference"],
            "bulk": deconv["bulk"],
            "music_arguments": dr.get("params", {}).get("music"),
            "bisque_arguments": dr.get("params", {}).get("bisque"),
            "tutorial_regression": {
                "model": "beta ~ HbA1c + Age + BMI + Gender (OLS)",
                "n_samples": 77,
                "n_normal": deconv["group_differences"]["n_normal"],
                "n_t2d": deconv["group_differences"]["n_t2d"],
                "n_missing_hba1c": deconv["group_differences"]["n_missing_hba1c"],
                "tolerance": deconv["tutorial_check"]["tolerance"],
                "tutorial_reference": deconv["tutorial_check"]["thresholds"],
            },
            "group_difference_test": {
                "method": "Welch t-test and Wilcoxon rank-sum per cell type, BH FDR across 6 types",
                "threshold": "q < 0.05",
                "n_normal": deconv["group_differences"]["n_normal"],
                "n_t2d": deconv["group_differences"]["n_t2d"],
                "n_missing_hba1c": deconv["group_differences"]["n_missing_hba1c"],
            },
            "method_agreement": {
                "thresholds": deconv["method_agreement"]["thresholds"],
                "n_samples": deconv["method_agreement"]["n_samples"],
            },
        },
        "known_truth": {
            "seed": kr.get("seed"),
            "n_pseudo_bulks": kr.get("n_pseudo_bulks"),
            "test_cell_pool": kr.get("test_cell_pool"),
            "n_total_cells_range": [kr.get("n_total_cells_min"), kr.get("n_total_cells_max")],
            "library_size_range": [kr.get("library_size_min"), kr.get("library_size_max")],
            "distribution": "n_total ~ Uniform{40..80}; true proportion ~ Dirichlet(1 x 6); cell counts ~ Multinomial",
            "thresholds": kt.get("thresholds"),
            "verdicts": {
                "music": {"status": kt["methods"]["music"].get("status"),
                          "checks": kt["methods"]["music"].get("checks")},
                "music_nnls": {"status": "descriptive"},
                "bisque": {"status": kt["methods"]["bisque"].get("status"),
                           "checks": kt["methods"]["bisque"].get("checks")},
            },
        },
        "bulk_cell_mapping": {
            "bulk_de": {
                "method": "limma 3.68.5 limma-voom with edgeR 4.10.7 TMM/filterByExpr",
                "design": f"~ group ({target_of(ctx['reference'])} - {ctx['reference']})",
                "reference_group": ctx["reference"],
                "group_rule": "HbA1c > 6.5 -> T2D, else Normal; missing HbA1c excluded",
                "threshold": "adj.P.Val < 0.05 (BH)",
                "counts": bm["bulk_de"],
            },
            "markers": {
                "method": bm["markers"]["method"],
                "reference": bm["markers"]["reference"],
                "n_cells": bm["markers"]["n_cells"], "n_genes": bm["markers"]["n_genes"],
                "per_cell_type": bm["markers"]["per_cell_type"],
            },
            "decoupler": {
                "method": "decoupleR 2.17.0 run_ulm",
                "statistic": bm["decoupler"]["statistic"],
                "network": "source=cell_type, target=gene, mor=1 (top 100 markers per type)",
                "network_edges": bm["decoupler"]["network_edges"],
                "minsize": 5,
                "direction_criterion": "beta marker score < 0",
            },
            "thresholds": bm.get("thresholds"),
            "status": bm.get("status"),
        },
        "pseudobulk": {
            "input": ps["design"],
            "aggregation": pr.get("aggregation"),
            "de": ps["de"],
            "per_cell_type": {ct: {"n_genes_tested": ps["per_cell_type"][ct]["n_genes_tested"],
                                   "n_significant": ps["per_cell_type"][ct]["n_significant"],
                                   "up": ps["per_cell_type"][ct]["up"],
                                   "down": ps["per_cell_type"][ct]["down"],
                                   "n_samples_retained": ps["per_cell_type"][ct]["n_samples_retained"]}
                              for ct in CELL_TYPES},
            "description": "descriptive comparison vs bulk (Spearman rho, significant overlap), no threshold",
        },
        "crosscheck": {"schema": "crosscheck.claims/0.1", "min_claims": 24},
        "not_included": [
            "Scissor-type phenotype subpopulations (out of scope this round)",
            "BayesPrism (optional, skipped in J1; not installed/run/tuned)",
            "CIBERSORT/CIBERSORTx (license-restricted; not included)",
        ],
    }


def _engine_reference(ctx: dict) -> dict:
    deconv = ctx["summaries"]["deconv"]
    kt = ctx["summaries"]["known_truth"]
    bm = ctx["summaries"]["bulk_mapping"]
    ps = ctx["summaries"]["pseudobulk"]
    tut = ctx["tables"]["tutorial_comparison"]
    def _tut(method, metric, col):
        return float(tut[(tut["method"] == method) & (tut["metric"] == metric)][col].iloc[0])
    metrics = [
        {"id": "music_tutorial_hba1c_slope", "value": _tut("music", "hba1c_slope", "ours"),
         "reference": _tut("music", "hba1c_slope", "tutorial"),
         "diff": _tut("music", "hba1c_slope", "difference"), "tolerance": 0.005,
         "status": "pass" if deconv["tutorial_check"]["methods"]["music"]["passed"] else "deviation"},
        {"id": "music_tutorial_r_squared", "value": _tut("music", "r_squared", "ours"),
         "reference": _tut("music", "r_squared", "tutorial"),
         "diff": _tut("music", "r_squared", "difference"), "tolerance": 0.03,
         "status": "pass" if deconv["tutorial_check"]["methods"]["music"]["passed"] else "deviation"},
        {"id": "nnls_tutorial_hba1c_slope", "value": _tut("nnls", "hba1c_slope", "ours"),
         "reference": _tut("nnls", "hba1c_slope", "tutorial"),
         "diff": _tut("nnls", "hba1c_slope", "difference"), "tolerance": 0.005,
         "status": "pass" if deconv["tutorial_check"]["methods"]["nnls"]["passed"] else "deviation"},
        {"id": "nnls_tutorial_r_squared", "value": _tut("nnls", "r_squared", "ours"),
         "reference": _tut("nnls", "r_squared", "tutorial"),
         "diff": _tut("nnls", "r_squared", "difference"), "tolerance": 0.03,
         "status": "pass" if deconv["tutorial_check"]["methods"]["nnls"]["passed"] else "deviation"},
        {"id": "known_truth_music_rmsd", "value": kt["methods"]["music"]["rmsd"], "threshold": 0.10,
         "status": kt["methods"]["music"]["status"]},
        {"id": "known_truth_music_pearson_r", "value": kt["methods"]["music"]["pearson_r"], "threshold": 0.85,
         "status": kt["methods"]["music"]["status"]},
        {"id": "known_truth_music_types_pearson_ge_0_60",
         "value": kt["methods"]["music"]["n_types_pearson_ge_0.60"], "threshold": 5,
         "status": kt["methods"]["music"]["status"]},
        {"id": "known_truth_music_nnls_rmsd", "value": kt["methods"]["music_nnls"]["rmsd"],
         "threshold": None, "status": "descriptive"},
        {"id": "known_truth_bisque_rmsd", "value": kt["methods"]["bisque"]["rmsd"], "threshold": 0.15,
         "status": kt["methods"]["bisque"].get("status", "deviation")},
        {"id": "known_truth_bisque_pearson_r", "value": kt["methods"]["bisque"]["pearson_r"],
         "threshold": 0.70, "status": kt["methods"]["bisque"].get("status", "deviation")},
        {"id": "method_agreement_median_type_pearson_r",
         "value": deconv["method_agreement"]["median_type_pearson_r"], "threshold": 0.70,
         "status": "pass" if deconv["method_agreement"]["checks"]["median_type_pearson"] else "deviation"},
        {"id": "method_agreement_overall_pearson_r",
         "value": deconv["method_agreement"]["overall_pearson_r"], "threshold": 0.75,
         "status": "pass" if deconv["method_agreement"]["checks"]["overall_pearson"] else "deviation"},
        {"id": "decoupler_beta_score", "value": bm["decoupler"]["scores"]["beta"],
         "threshold": "< 0", "status": bm["direction_vs_music_trend"]["beta"].get("status", bm.get("status"))},
        {"id": "muscat_total_significant",
         "value": int(sum(v["n_significant"] for v in ps["per_cell_type"].values())),
         "threshold": None, "status": "computed"},
    ]
    return {
        "schema": "omicsflow.joint.engine_reference/1",
        "status": "computed",
        "description_zh": "联合分析以 R（MuSiC、BisqueRNA、limma-voom、scran、decoupleR、muscat）外部调用完成核心计算，Python 负责汇总、known-truth 评估、绘图与交付打包；本文件汇总预登记对照与偏差，不调整阈值。",
        "description_en": "Core computations use external R calls (MuSiC, BisqueRNA, limma-voom, scran, decoupleR, muscat); Python performs summarisation, known-truth evaluation, figures and packaging. This file reports pre-registered checks and deviations without changing thresholds.",
        "metrics": metrics,
        "not_included": ["Scissor phenotype subpopulations", "BayesPrism", "CIBERSORT/CIBERSORTx"],
        "notes_zh": "MuSiC 教程回归在容差内；MuSiC known-truth 通过预登记阈值；BisqueRNA known-truth 与两方法整体相关未达阈值，按原阈值记 deviation；muscat 显著基因仅 1 个（delta），与 bulk 比较为描述性。",
        "notes_en": "MuSiC tutorial regression is within tolerance; MuSiC known-truth passes pre-registered thresholds; BisqueRNA known-truth and overall two-method correlation fail thresholds and are recorded as deviations; muscat has 1 significant gene (delta), bulk comparison is descriptive.",
    }


def _third_party(ctx: dict) -> dict:
    ds = ctx["raw"]["data_sources"]
    packages = []
    for name, version, lic, source, role, status in R_LICENSES:
        packages.append({
            "name": name, "version": version, "license": lic, "source": source,
            "role": role, "status": status, "bundled": False,
            "invocation": "external Rscript --vanilla subprocess; no R package source bundled in this delivery",
        })
    packages.append({
        "name": "BayesPrism", "version": None,
        "license": "GPL-2 | GPL-3 (upstream DESCRIPTION; not installed)",
        "source": "GitHub Danko-Lab/BayesPrism subdirectory",
        "role": "optional third deconvolution", "status": "skipped_not_installed", "bundled": False,
        "note": "Skipped in J1 to stay within the half-day budget (repository subdirectory install and dependency friction); not installed, not run, not tuned; reported as not included.",
    })
    packages.append({
        "name": "CIBERSORT / CIBERSORTx", "version": None,
        "license": "License-restricted (not included)",
        "source": "—", "role": "—", "status": "not_included", "bundled": False,
        "note": "Not integrated, not run and not redistributed; see docs/LICENSE_DECISIONS.md.",
    })
    data_files = [{
        "id": f["id"], "dataset": f["dataset"], "file": f["file"],
        "license": RAW_LICENSE_NOTES.get(f["id"], f.get("license")),
        "redistributable": False, "in_package": "provenance metadata + download script + sha256 only; raw file not redistributed",
    } for f in ds.get("files", [])]
    return {
        "schema": "omicsflow.joint.third_party/1",
        "checked_at": "2026-12-21",
        "verification_method": "Rscript --vanilla with packageDescription()$License from the local R library (and .cache/Rlib for decoupleR); licence decisions recorded in docs/LICENSE_DECISIONS.md",
        "packages": packages,
        "raw_data": data_files,
        "notes_zh": "所有 R 包均以外部 Rscript 子进程调用，不随交付物分发源码；交付物仅含计算结果（表、图、报告）。MuSiC/BisqueRNA/muscat/decoupleR 等许可逐包核验见 packages；CIBERSORT 许可受限未接入；BayesPrism 本轮跳过并标未包含；原始数据不再分发。",
        "notes_en": "All R packages are invoked externally via Rscript --vanilla; no source is bundled in the delivery, which contains computed results only. Per-package licences are listed in packages; CIBERSORT is license-restricted and not integrated; BayesPrism was skipped and marked not included; raw data are not redistributed.",
    }


def _write_third_party(out_root: Path, third_party: dict) -> None:
    tp = out_root / "98.SupFile" / "THIRD_PARTY"
    tp.mkdir(parents=True, exist_ok=True)
    write_json(tp / "licenses.json", third_party)
    lines = [
        "# 第三方工具与数据许可清单 / Third-party licences", "",
        "核验日 / checked_at: 2026-12-21；许可来源：`Rscript --vanilla` 调用 `packageDescription()$License`；决策记录见 `docs/LICENSE_DECISIONS.md`。", "",
        "| 包 / Package | 版本 / Version | 许可 / License | 状态 / Status | 用途 / Role |", "|---|---|---|---|---|",
    ]
    for p in third_party["packages"]:
        lines.append(f"| {p['name']} | {p['version'] or '—'} | {p['license']} | {p['status']} | {p['role']} |")
    lines += ["", "## 说明 / Notes", "", "- 中文：" + third_party["notes_zh"],
              "- English: " + third_party["notes_en"], "",
              "## 原始数据 / Raw data", ""]
    for d in third_party["raw_data"]:
        lines.append(f"- `{d['file']}` ({d['dataset']}): redistributable={d['redistributable']}; {d['license']}")
    lines.append("")
    (tp / "README.md").write_text("\n".join(lines), encoding="utf-8")


def _warnings(ctx: dict) -> list[dict]:
    kt = ctx["summaries"]["known_truth"]
    deconv = ctx["summaries"]["deconv"]
    gd = ctx["tables"]["group_differences"]
    music_beta = gd[(gd["method"] == "music") & (gd["cell_type"] == "beta")].iloc[0]
    bisque_beta = gd[(gd["method"] == "bisque") & (gd["cell_type"] == "beta")].iloc[0]
    return [
        {"code": "W_KNOWN_TRUTH_BISQUE_DEVIATION", "level": "yellow",
         "zh": f"BisqueRNA known-truth 未达预登记阈值：RMSD {fmt(kt['methods']['bisque']['rmsd'], 4)}（阈值 ≤0.15）、Pearson r {fmt(kt['methods']['bisque']['pearson_r'], 4)}（阈值 ≥0.70），记为 deviation，不调阈值。",
         "en": f"BisqueRNA known-truth fails pre-registered thresholds: RMSD {fmt(kt['methods']['bisque']['rmsd'], 4)} (<=0.15), Pearson r {fmt(kt['methods']['bisque']['pearson_r'], 4)} (>=0.70); recorded as deviation without changing thresholds."},
        {"code": "W_METHOD_AGREEMENT_OVERALL_DEVIATION", "level": "yellow",
         "zh": f"MuSiC 与 BisqueRNA 整体相关 {fmt(deconv['method_agreement']['overall_pearson_r'], 4)} 低于阈值 0.75（逐类中位数 {fmt(deconv['method_agreement']['median_type_pearson_r'], 4)} 通过），记为 deviation。",
         "en": f"MuSiC vs BisqueRNA pooled correlation {fmt(deconv['method_agreement']['overall_pearson_r'], 4)} is below threshold 0.75 (median per-type r {fmt(deconv['method_agreement']['median_type_pearson_r'], 4)} passes); recorded as deviation."},
        {"code": "W_NO_FDR_SIGNIFICANT_GROUP_DIFFERENCE", "level": "blue",
         "zh": f"Normal vs T2D 组间比例差异经 BH 校正后两方法均无 q<0.05；MuSiC beta 名义 Welch p={fmt(music_beta['welch_p'], 4)}、q={fmt(music_beta['welch_q'], 4)}；BisqueRNA beta p={fmt(bisque_beta['welch_p'], 4)}、q={fmt(bisque_beta['welch_q'], 4)}。",
         "en": f"No cell type passes BH q<0.05 in Normal vs T2D proportions for either method; MuSiC beta nominal Welch p={fmt(music_beta['welch_p'], 4)}, q={fmt(music_beta['welch_q'], 4)}; BisqueRNA beta p={fmt(bisque_beta['welch_p'], 4)}, q={fmt(bisque_beta['welch_q'], 4)}."},
        {"code": "W_EXCLUDED_METHODS", "level": "blue",
         "zh": "Scissor 表型亚群、BayesPrism（J1 跳过）、CIBERSORT / CIBERSORTx（许可受限）本轮未包含，未运行、无结果。",
         "en": "Scissor phenotype subpopulations, BayesPrism (skipped in J1) and CIBERSORT / CIBERSORTx (license-restricted) are not included in this round and were not run."},
    ]


def _write_level_readmes(out_root: Path, ctx: dict) -> None:
    write_module_readme(
        out_root / "02.Deconvolution", "02.Deconvolution", [
            ("deconvolution_summary.json", "去卷积、教程对照、组间差异与两方法一致性汇总", "Summary of deconvolution, tutorial check, group differences and method agreement"),
            ("deconvolution_run.json", "运行记录（参数、版本、计数；耗时已移至 98.SupFile/timing.json）", "Run record (parameters, versions, counts; timings moved to 98.SupFile/timing.json)"),
            ("music_proportions.tsv", "MuSiC weighted 比例（89 样本 × 6 类）", "MuSiC weighted proportions (89 samples x 6 types)"),
            ("music_proportions_nnls.tsv", "MuSiC NNLS 比例（基线）", "MuSiC NNLS proportions (baseline)"),
            ("bisque_proportions.tsv", "BisqueRNA 比例（副方法）", "BisqueRNA proportions (secondary)"),
            ("sample_metadata.tsv", "bulk 样本元数据与分组（Normal/T2D/缺失 HbA1c）", "Bulk sample metadata and grouping (Normal/T2D/missing HbA1c)"),
            ("beta_regression.tsv", "教程回归 beta ~ HbA1c + Age + BMI + Gender 系数（n=77）", "Tutorial regression coefficients beta ~ HbA1c + Age + BMI + Gender (n=77)"),
            ("tutorial_comparison.tsv", "复算值与 MuSiC 教程值及容差比较", "Comparison of refit values against MuSiC tutorial values and tolerances"),
            ("tutorial_check.json", "教程回归逐方法预登记检查", "Per-method pre-registered tutorial regression checks"),
            ("music_r_squared.tsv", "MuSiC 各样本回归拟合 R²", "Per-sample regression R² from MuSiC"),
            ("music_variance_prop.tsv", "MuSiC 方差分解输出", "MuSiC variance decomposition output"),
            ("group_differences.tsv", "逐细胞类型 Normal vs T2D 组间检验（Welch t 与 Wilcoxon，BH）", "Per-cell-type Normal vs T2D tests (Welch t and Wilcoxon with BH)"),
            ("method_agreement.tsv", "MuSiC 与 BisqueRNA 逐类 Pearson r 与平均绝对差", "Per-type Pearson r and mean absolute difference between MuSiC and BisqueRNA"),
            ("method_agreement.json", "两方法一致性汇总与预登记阈值判定", "Method agreement summary and pre-registered threshold checks"),
        ],
        "先看 deconvolution_summary.json 的 status；BisqueRNA 与整体相关偏差按预登记记 deviation，不调阈值。数值核对条目见 98.SupFile/crosscheck_pack/。",
        "Start with status in deconvolution_summary.json; BisqueRNA and pooled-correlation deviations are recorded without changing thresholds; crosscheck claims in 98.SupFile/crosscheck_pack/.",
        "MuSiC 1.0.0（weighted NNLS）与 BisqueRNA 1.0.5 同参考同 bulk 运行；教程回归容差斜率 ≤0.005、R² ≤0.03；两方法一致性阈值中位数 ≥0.70、整体 ≥0.75；组间检验 Welch/Wilcoxon BH q<0.05。",
        "MuSiC 1.0.0 (weighted NNLS) and BisqueRNA 1.0.5 on the same reference and bulk; tutorial tolerances slope <=0.005, R2 <=0.03; agreement thresholds median >=0.70, pooled >=0.75; group tests Welch/Wilcoxon BH q<0.05.",
    )
    write_module_readme(
        out_root / "03.KnownTruth", "03.KnownTruth", [
            ("known_truth_summary.json", "known-truth 整体与逐类指标、阈值判定", "Known-truth overall/per-type metrics and threshold verdicts"),
            ("known_truth_metrics.tsv", "逐方法×细胞类型×指标的长表（RMSE/MAE/Pearson r 等）", "Long table of method x cell type x metric (RMSE/MAE/Pearson r etc.)"),
            ("known_truth_proportions.tsv", "50 个 pseudo-bulk 的真值与三种预测比例", "True and predicted proportions for 50 synthetic pseudo-bulks"),
            ("known_truth_pseudo_bulks.tsv", "pseudo-bulk 合成信息（总细胞数、文库大小、真值比例）", "Pseudo-bulk synthesis details (total cells, library size, true proportions)"),
            ("known_truth_run.json", "合成 seed、细胞池与参数（耗时已移至 98.SupFile/timing.json）", "Seed, cell pool and parameters (timings moved to 98.SupFile/timing.json)"),
            ("known_truth_thresholds.json", "预登记阈值（运行前固定，未事后修改）", "Pre-registered thresholds fixed before running"),
        ],
        "MuSiC 达全部阈值（RMSD ≤0.10、r ≥0.85、6/6 类 r ≥0.60）；BisqueRNA 未达阈值（deviation）；NNLS 仅作描述。阈值见 known_truth_thresholds.json。",
        "MuSiC passes all thresholds (RMSD <=0.10, r >=0.85, 6/6 types r >=0.60); BisqueRNA fails (deviation); NNLS is descriptive only. Thresholds in known_truth_thresholds.json.",
        "整体 RMSD sqrt(mean((p_hat-p_true)^2)) 与 300 对 Pearson r；逐类 RMSE/Pearson r；每行比例和与 1 最大偏差；预登记阈值不因结果调整。",
        "Overall RMSD sqrt(mean((p_hat-p_true)^2)) and Pearson r over 300 pairs; per-type RMSE/Pearson r; max row-sum deviation from 1; pre-registered thresholds unchanged.",
    )
    write_module_readme(
        out_root / "04.BulkCellMapping", "04.BulkCellMapping", [
            ("bulk_marker_summary.json", "bulk DE、marker、decoupleR 活性与方向一致性汇总", "Summary of bulk DE, markers, decoupleR activity and direction check"),
            ("bulk_mapping_run.json", "运行参数、版本与计数（耗时已移至 98.SupFile/timing.json）", "Run parameters, versions and counts (timings moved to 98.SupFile/timing.json)"),
            ("bulk_de_limma_voom.tsv", "GSE50244 limma-voom 全部过滤后基因结果（n=77）", "GSE50244 limma-voom results for all filtered genes (n=77)"),
            ("cell_type_markers.tsv", "健康参考 6 类各 100 个 marker（Cohen's d、AUC 等）", "Top 100 markers per type from healthy reference (Cohen's d, AUC etc.)"),
            ("decoupler_celltype_activity.tsv", "decoupleR ULM 对 6 类 marker 的活性得分与 p 值", "decoupleR ULM activity scores and p-values for 6 marker sets"),
        ],
        "核心检查为 beta marker 活性 score<0，与教程 beta 负斜率及 J1 MuSiC beta 组间差方向一致；6/6 类符号一致（不一致类型为空）。",
        "Core check: beta marker score < 0, consistent with tutorial negative beta slope and J1 MuSiC beta difference; 6/6 signs agree (no discordant types).",
        "limma-voom BH adj.P.Val<0.05；scran scoreMarkers mean.logFC.cohen>0 每类前 100；decoupleR run_ulm minsize=5，network edges=600。",
        "limma-voom BH adj.P.Val<0.05; scran scoreMarkers mean.logFC.cohen>0 top 100 per type; decoupleR run_ulm minsize=5, 600 network edges.",
    )
    write_module_readme(
        out_root / "05.PseudobulkDE", "05.PseudobulkDE", [
            ("pseudobulk_summary.json", "设计、逐类检验计数、与 bulk 描述性对照汇总", "Summary of design, per-type test counts and descriptive bulk comparison"),
            ("pseudobulk_run.json", "输入、聚合与 pbDS 参数/版本（耗时已移至 98.SupFile/timing.json）", "Inputs, aggregation and pbDS parameters/versions (timings moved to 98.SupFile/timing.json)"),
            ("muscat_de_all.tsv", "逐类 muscat pbDS 全部基因结果（p_adj.loc 等）", "All per-type muscat pbDS gene results (p_adj.loc etc.)"),
            ("pseudobulk_design.tsv", "供体×细胞类型完整设计表（60 行）", "Full donor x cell-type design table (60 rows)"),
            ("pseudobulk_design_retained.tsv", "min_cells=3 后保留的设计表（56 行）", "Design table after min_cells=3 filter (56 rows retained)"),
            ("pseudobulk_vs_bulk.tsv", "逐类 muscat 与 bulk logFC 的 Spearman 相关与显著重叠（描述性）", "Per-type Spearman correlation and significant overlap between muscat and bulk logFC (descriptive)"),
        ],
        "p_adj.loc<0.05 仅 delta 1 个显著基因（MAST1 上调）；与 bulk logFC 的 Spearman rho 均为弱负相关，描述性报告不设阈值。",
        "Only 1 significant gene at p_adj.loc<0.05 (MAST1 up in delta); Spearman rho vs bulk logFC are weak negative, descriptive only with no threshold.",
        "muscat::aggregateData(by=cluster_id+sample_id, fun=sum) → muscat::pbDS(method=edgeR, design=~group_id, coef=2, min_cells=3, filter=both)；局部 BH p_adj.loc<0.05。",
        "muscat::aggregateData(by=cluster_id+sample_id, fun=sum) -> muscat::pbDS(method=edgeR, design=~group_id, coef=2, min_cells=3, filter=both); local BH p_adj.loc<0.05.",
    )
    write_module_readme(
        out_root / "98.SupFile", "98.SupFile", [
            ("software_versions.json", "Python 依赖、R 及 R 包版本记录", "Python dependencies, R and R package versions"),
            ("params.json", "全部参数、阈值、输入哈希与方法配置（不含耗时）", "All parameters, thresholds, input hashes and method settings (no timings)"),
            ("engine_reference.json", "预登记对照与偏差汇总（教程回归、known-truth、一致性、方向）", "Pre-registered checks and deviations (tutorial, known-truth, agreement, direction)"),
            ("timing.json", "耗时字段（跨运行确定性比较时除外）", "Timing fields (excluded from cross-run determinism comparison)"),
            ("THIRD_PARTY/licenses.json", "逐包许可核验清单（含未包含方法说明）", "Per-package licence record (including excluded methods)"),
            ("THIRD_PARTY/README.md", "许可清单可读版", "Readable licence summary"),
            ("crosscheck_pack/", "可独立复核的数值主张包（claims.json、report.md、data/*.csv、verify_report.json）", "Independent numeric claim pack (claims.json, report.md, data/*.csv, verify_report.json)"),
            ("crosscheck_run.json", "crosscheck 运行记录与 VERIFIED/REFUTED 统计", "Crosscheck run record and VERIFIED/REFUTED summary"),
        ],
        "crosscheck 全部由同一运行的数据表与 report.md 语句生成；门禁要求 0 REFUTED；偏差（BisqueRNA、整体相关）按预登记阈值如实记录。",
        "Crosscheck claims are generated from the same run tables and report.md sentences; gate requires 0 REFUTED; deviations (BisqueRNA, pooled correlation) are recorded against pre-registered thresholds.",
        "许可通过 Rscript --vanilla packageDescription()$License 逐包核验；CIBERSORT 许可受限未接入；BayesPrism 未安装跳过；所有 R 包外部调用、不随包分发源码；原始数据不再分发。",
        "Licences verified via Rscript --vanilla packageDescription()$License; CIBERSORT license-restricted and not included; BayesPrism skipped/not installed; all R packages called externally with no source bundled; raw data not redistributed.",
    )
    write_module_readme(
        out_root / "99.Report", "99.Report", [
            ("report.html", "中英双语主报告（单文件自包含，11 幅图以 base64 内嵌，回答甲方三问并声明未包含项）", "Bilingual main report (self-contained, 11 base64 figures, client follow-ups and exclusions)"),
            ("methods_zh.md", "中文方法学、参数与阈值说明", "Chinese methods, parameters and thresholds"),
            ("methods_en.md", "English methods, parameters and thresholds", "English methods, parameters and thresholds"),
            ("figures.html", "图件汇总页（相对路径引用 figures/）", "Figure gallery referencing figures/ by relative path"),
        ],
        "只复述计算输出，不宣称生物学结论；明确标注 Scissor / BayesPrism / CIBERSORT 未包含；每个数字引用 02–05 或 98 来源文件。",
        "Restates computational outputs only with no biological claims; explicitly marks Scissor / BayesPrism / CIBERSORT as not included; every number cites a 02-05 or 98 source file.",
        "报告日期固定为 2026-12-21；方法与阈值按 docs/JOINT_RULES.md 预登记；图表与 claims 由同一运行生成。",
        "Report date fixed to 2026-12-21; methods and thresholds pre-registered in docs/JOINT_RULES.md; figures and claims generated from the same run.",
    )


def run_deliver(out_root: str | Path, *, name: str | None = None) -> dict:
    out_root = Path(out_root).resolve()
    make_dirs(out_root)
    _normalize_timing(out_root)
    ctx = load_context(out_root, name=name)
    name = ctx["name"]
    out_root = ctx["out_root"]

    # ---------- figures ----------
    figdir = out_root / "figures"
    if figdir.exists():
        shutil.rmtree(figdir)
    figdir.mkdir(parents=True, exist_ok=True)
    figures = build_figures(out_root, ctx)
    ctx["figures"] = figures
    ctx["warnings"] = _warnings(ctx)

    # ---------- SupFile metadata ----------
    versions = _software_versions(ctx)
    params = _params(ctx)
    engine_ref = _engine_reference(ctx)
    third_party = _third_party(ctx)
    write_json(out_root / "98.SupFile" / "software_versions.json", versions)
    write_json(out_root / "98.SupFile" / "params.json", params)
    write_json(out_root / "98.SupFile" / "engine_reference.json", engine_ref)
    _write_third_party(out_root, third_party)

    versions_flat = {
        "Python": versions["python"]["version"],
        **versions["python"]["packages"],
        "R": versions["r"]["version"],
        "MuSiC": versions["r"]["packages"]["MuSiC"],
        "BisqueRNA": versions["r"]["packages"]["BisqueRNA"],
        "muscat": versions["r"]["packages"]["muscat"],
        "decoupleR": versions["r"]["packages"]["decoupleR"],
        "limma": versions["r"]["packages"]["limma"],
        "edgeR": versions["r"]["packages"]["edgeR"],
    }
    ctx["versions"] = versions_flat
    ctx["params"] = params

    # ---------- crosscheck pack ----------
    pack_dir = out_root / "98.SupFile" / "crosscheck_pack"
    cross_summary = build_claims_pack(pack_dir, ctx)
    record = verify_pack(pack_dir, out_root / "98.SupFile")
    verify_summary = record.get("verify", {}).get("summary") if record else None
    ctx["cross_summary"] = cross_summary
    ctx["verify_summary"] = verify_summary
    if not record or not record.get("ran"):
        raise JointError("crosscheck verification did not run (agent-crosscheck unavailable)",
                         code="E_JOINT_CROSSCHECK")
    if not verify_summary or verify_summary.get("refuted", 1) != 0 \
            or verify_summary.get("verified") != verify_summary.get("total"):
        raise JointError(f"crosscheck gate failed: {verify_summary}", code="E_JOINT_CROSSCHECK")

    # ---------- reports ----------
    report_info = write_reports(out_root, ctx)

    # ---------- module READMEs (01.RawData README preserved from J0) ----------
    _write_level_readmes(out_root, ctx)

    # ---------- deterministic stage record ----------
    stage_record = {
        "modality": MODALITY,
        "name": name,
        "out": out_root.name,
        "stage": "deliver",
        "stages": ["raw", "deconvolution", "knowntruth", "mapping", "pseudobulk", "deliver"],
        "report_date": REPORT_DATE,
        "figures": len(figures),
        "claims": cross_summary.get("claims"),
        "verify_summary": verify_summary,
        "not_included": ["Scissor phenotype subpopulations", "BayesPrism", "CIBERSORT/CIBERSORTx"],
    }
    write_json(out_root / "joint_stage.json", stage_record)

    # ---------- top-level ReadMe (00.ReadMe.html + result_tree.html) ----------
    deconv = ctx["summaries"]["deconv"]
    kt = ctx["summaries"]["known_truth"]
    bm = ctx["summaries"]["bulk_mapping"]
    ps = ctx["summaries"]["pseudobulk"]
    gd = ctx["tables"]["group_differences"]
    beta_gd = gd[(gd["method"] == "music") & (gd["cell_type"] == "beta")].iloc[0]
    top_sections = [
        {"title_zh": "数据来源与范围", "title_en": "Data scope",
         "text_zh": f"单细胞参考 E-MTAB-5061（{deconv['reference']['genes']:,} 基因 × {deconv['reference']['cells']} 个健康 6 大类细胞）与 bulk GSE50244（{deconv['bulk']['features']:,} 特征 × {deconv['bulk']['samples']} 样本）；原始数据不随包再分发，仅提供 01.RawData 下载脚本与 SHA-256 哈希。",
         "text_en": f"Single-cell reference E-MTAB-5061 ({deconv['reference']['genes']:,} genes x {deconv['reference']['cells']} healthy 6-major-type cells) and bulk GSE50244 ({deconv['bulk']['features']:,} features x {deconv['bulk']['samples']} samples); raw data are not redistributed, only the 01.RawData download script and SHA-256 hashes are included."},
        {"title_zh": "交付内容", "title_en": "What is delivered",
         "text_zh": "02.Deconvolution（MuSiC + BisqueRNA 比例、教程回归、组间差异、方法一致性）、03.KnownTruth（known-truth 比例还原）、04.BulkCellMapping（limma-voom、scran marker、decoupleR）、05.PseudobulkDE（muscat）、figures/（11 幅图与清单）、99.Report（中文报告与中英文方法）、98.SupFile（版本、参数、许可、crosscheck 主张包）。",
         "text_en": "02.Deconvolution (MuSiC + BisqueRNA proportions, tutorial check, group differences, agreement), 03.KnownTruth (known-truth recovery), 04.BulkCellMapping (limma-voom, scran markers, decoupleR), 05.PseudobulkDE (muscat), figures/ (11 figures + manifest), 99.Report (Chinese report and bilingual methods), 98.SupFile (versions, parameters, licences, crosscheck pack)."},
        {"title_zh": "结果性质与预登记偏差", "title_en": "Nature of results and pre-registered deviations",
         "text_zh": f"只复述计算输出，不构成生物学结论。MuSiC known-truth 通过（RMSD {fmt(kt['methods']['music']['rmsd'], 4)}、r {fmt(kt['methods']['music']['pearson_r'], 4)}）；BisqueRNA known-truth 未达阈值（RMSD {fmt(kt['methods']['bisque']['rmsd'], 4)}、r {fmt(kt['methods']['bisque']['pearson_r'], 4)}，deviation）；MuSiC 与 BisqueRNA 逐类 r 中位数 {fmt(deconv['method_agreement']['median_type_pearson_r'], 4)} 通过、整体 r {fmt(deconv['method_agreement']['overall_pearson_r'], 4)} 未达 0.75（deviation）；组间比例差异两方法 BH q 均无 <0.05。",
         "text_en": f"Computational outputs only, no biological claims. MuSiC known-truth passes (RMSD {fmt(kt['methods']['music']['rmsd'], 4)}, r {fmt(kt['methods']['music']['pearson_r'], 4)}); BisqueRNA known-truth fails thresholds (RMSD {fmt(kt['methods']['bisque']['rmsd'], 4)}, r {fmt(kt['methods']['bisque']['pearson_r'], 4)}, deviation); MuSiC vs BisqueRNA median per-type r {fmt(deconv['method_agreement']['median_type_pearson_r'], 4)} passes while pooled r {fmt(deconv['method_agreement']['overall_pearson_r'], 4)} is below 0.75 (deviation); no cell type has BH q<0.05 for group proportion differences."},
        {"title_zh": "甲方三问", "title_en": "Three client follow-ups",
         "text_zh": f"（1）比例准不准：known-truth MuSiC RMSD {fmt(kt['methods']['music']['rmsd'], 4)}、r {fmt(kt['methods']['music']['pearson_r'], 4)} 达标，副方法偏差如实标注；（2）能否复现：一条命令 --stage all，MD5.txt 覆盖全包，crosscheck {cross_summary.get('claims')} 条全部 VERIFIED、0 REFUTED；（3）为何不用 CIBERSORT：许可受限未接入，详见 99.Report/report.html 与 98.SupFile/THIRD_PARTY/licenses.json。",
         "text_en": f"(1) accuracy: known-truth MuSiC RMSD {fmt(kt['methods']['music']['rmsd'], 4)}, r {fmt(kt['methods']['music']['pearson_r'], 4)} meets thresholds while secondary deviations are recorded; (2) reproducibility: one-command --stage all, MD5.txt covers the package, {cross_summary.get('claims')} crosscheck claims all VERIFIED and 0 REFUTED; (3) CIBERSORT is license-restricted and not included; see 99.Report/report.html and 98.SupFile/THIRD_PARTY/licenses.json."},
        {"title_zh": "数据安全与未包含项", "title_en": "Data safety and exclusions",
         "text_zh": "全部处理在本机离线完成，未上传任何数据。未包含：Scissor 类表型相关亚群、BayesPrism（J1 跳过）、CIBERSORT / CIBERSORTx（许可受限）。",
         "text_en": "All processing was local and offline; no data were uploaded. Not included: Scissor phenotype subpopulations, BayesPrism (skipped in J1), CIBERSORT / CIBERSORTx (license-restricted)."},
    ]
    write_top_readme(out_root, name, top_sections, figures, ctx["warnings"])

    # ---------- package-root handover files (README / METHODS / QC / versions / repro) ----------
    write_handover(out_root, ctx)

    # ---------- delivery.json + MD5 ----------
    all_files = sorted(p.relative_to(out_root).as_posix() for p in out_root.rglob("*") if p.is_file())
    all_files = [f for f in all_files if f not in ("MD5.txt", "delivery.json")]
    write_delivery_json(
        out_root, name, all_files + ["MD5.txt"],
        extra={"report_date": REPORT_DATE, "figures": len(figures),
               "claims": cross_summary.get("claims"), "verify_summary": verify_summary,
               "status": {"deconvolution": deconv.get("status"),
                          "known_truth": kt.get("status"),
                          "bulk_mapping": bm.get("status"),
                          "pseudobulk": ps.get("status")}})
    write_md5(out_root)

    return {"modality": MODALITY, "name": name, "out": out_root.name,
            "figures": len(figures), "claims": cross_summary.get("claims"),
            "verify_summary": verify_summary, "report": report_info,
            "delivery_json": str(out_root / "delivery.json"),
            "md5": str(out_root / "MD5.txt")}
