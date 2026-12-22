"""Deep downstream orchestration for bulk RNA-seq (Epic V2-B).

Plugs the expanded analysis families into the numbered delivery package:

* ``3.Quant`` / ``4.Differential`` — sample/count QC and differential deep figures/tables
* ``5.Enrichment`` — GO CC/MF/BP, Reactome, WikiPathways, Hallmark ORA/GSEA and per-term plots
* ``8.WGCNA`` — co-expression network analysis (R WGCNA)
* ``9.Advanced`` — pathway activity, TF activity, immune infiltration, clinical association,
  machine-learning biomarkers and multi-view integration

Every family returns the same manifest contract (figures/tables with relative paths, Chinese
captions whose numbers come from the tables themselves).  The orchestrator merges them into
``0.SupFile/deep_manifest.json`` plus two index TSVs, updates ``delivery.json`` level notes,
and refreshes readmes/tree.  A failing optional family is recorded with its error and does not
abort the delivery; gate tests exercise the families directly so a silent failure is visible.
"""

from __future__ import annotations

import json
import os
import re
import time
from pathlib import Path

import pandas as pd
import yaml

from . import __version__
from .deliver import refresh

DEEP_MANIFEST = Path("0.SupFile") / "deep_manifest.json"

FAMILY_MODULES = [
    ("qc_diff", "rnaseq_qc_deep", "run_qc_diff_deep"),
    ("enrichment", "rnaseq_enrichment_deep", "run_enrichment_deep"),
    ("wgcna", "rnaseq_wgcna", "run_wgcna"),
    ("pathway_activity", "rnaseq_pathway_activity", "run_pathway_activity"),
    ("tf_activity", "rnaseq_tf_activity", "run_tf_activity"),
    ("immune", "rnaseq_immune", "run_immune"),
    ("clinical", "rnaseq_clinical", "run_clinical"),
    ("ml_biomarkers", "rnaseq_ml", "run_ml_biomarkers"),
    ("integration", "rnaseq_integration", "run_integration"),
]

LEVEL_FOR_FAMILY = {
    "qc_diff": ["3.Quant", "4.Differential"],
    "enrichment": ["5.Enrichment"],
    "wgcna": ["8.WGCNA"],
    "pathway_activity": ["9.Advanced"],
    "tf_activity": ["9.Advanced"],
    "immune": ["9.Advanced"],
    "clinical": ["9.Advanced"],
    "ml_biomarkers": ["9.Advanced"],
    "integration": ["9.Advanced"],
}


# ----------------------------------------------------------------------
# context
# ----------------------------------------------------------------------
def _read_table(path: Path) -> pd.DataFrame:
    if path.suffix.lower() == ".csv":
        return pd.read_csv(path)
    return pd.read_csv(path, sep="\t")


def _gene_set_paths(organism: str) -> dict[str, Path]:
    """Resolve registered collections plus optional extra GMTs in .cache/genesets."""
    out: dict[str, Path] = {}
    try:
        from .genesets import resolve_gene_set
        for collection in ("hallmark", "go:cc", "go:mf", "go:bp"):
            try:
                out[collection] = resolve_gene_set(collection, organism)["path"]
            except Exception:  # noqa: BLE001 - optional collection absent
                continue
    except Exception:  # noqa: BLE001
        pass
    try:
        from .rnaseq_enrichment_deep import default_gene_set_paths  # type: ignore
        for key, path in default_gene_set_paths(organism).items():
            if key not in out and Path(path).is_file():
                out[key] = Path(path)
    except Exception:  # noqa: BLE001 - module or helper absent
        pass
    # directory fallbacks for Reactome / WikiPathways fetched into .cache/genesets
    cache = Path(__file__).resolve().parents[1] / ".cache" / "genesets"
    if cache.is_dir():
        suffix = "symbols.gmt"
        for collection, patterns in {
            "reactome": [f"m2.cp.reactome.*Mm*{suffix}", f"c2.cp.reactome.*Hs*{suffix}"],
            "wikipathways": [f"m2.cp.wikipathways.*Mm*{suffix}", f"c2.cp.wikipathways.*Hs*{suffix}"],
        }.items():
            if collection in out:
                continue
            for pattern in patterns:
                matches = sorted(cache.glob(pattern))
                if matches:
                    out[collection] = matches[0]
                    break
    wanted = {x.strip().lower() for x in os.environ.get("OMICSFLOW_GENE_SETS", "").split(",") if x.strip()}
    if wanted:
        out = {k: v for k, v in out.items() if k.lower() in wanted}
    return out


def build_context(package: Path, project, project_dir: Path, *, work_dir: Path | None = None) -> dict:
    """Read package/work artefacts into the shared context consumed by all deep families."""
    package = Path(package)
    project_dir = Path(project_dir)
    work = Path(work_dir) if work_dir is not None else package.parent
    if not (work / "inputs").is_dir():
        work = project_dir / "work"
    engine = json.loads((package / "4.Differential" / "engine.json").read_text(encoding="utf-8"))
    alpha = float(engine.get("alpha", 0.1))
    lfc_threshold = float(engine.get("lfc_threshold", 1.0))

    counts_path = project.counts_path(project_dir)
    counts = _read_table(counts_path)
    if "gene_id" not in counts.columns:
        counts = counts.rename(columns={counts.columns[0]: "gene_id"})
    raw_gene_names: dict[str, str] = {}
    if "gene_name" in counts.columns:
        raw_gene_names = {
            str(gid): str(gname) for gid, gname in
            zip(counts.iloc[:, 0].astype(str), counts["gene_name"].fillna(""))
            if str(gname).strip()
        }
        counts = counts.drop(columns=["gene_name"])
    counts = counts.set_index(counts.columns[0])
    counts.index = counts.index.astype(str)

    normalised = vst = None
    for name in ("normalised_counts.tsv", "vst_counts.tsv"):
        path = package / "4.Differential" / name
        if path.is_file():
            frame = pd.read_csv(path, sep="\t")
            frame = frame.rename(columns={frame.columns[0]: "gene_id"}).set_index("gene_id")
            frame.index = frame.index.astype(str)
            if name == "normalised_counts.tsv":
                normalised = frame
            else:
                vst = frame
    if normalised is None:
        normalised = counts.astype(float)
    if vst is None:
        vst = normalised
    # The engine may analyse a declared subset of a larger counts matrix; use the
    # actually analysed sample columns from the differential outputs when available.
    engine_samples = [str(x) for x in (engine.get("samples") or [])]
    analysed = list(vst.columns) if len(vst.columns) else engine_samples
    keep_samples = [s for s in analysed if s in counts.columns]
    if keep_samples and len(keep_samples) < len(counts.columns):
        counts = counts[keep_samples]
    if keep_samples:
        normalised = normalised[[s for s in keep_samples if s in normalised.columns]]
        vst = vst[[s for s in keep_samples if s in vst.columns]]

    diff_dir = package / "4.Differential" / "differential"
    differential: dict[str, pd.DataFrame] = {}
    gene_names: dict[str, str] = dict(raw_gene_names)
    contrasts: list[dict] = []
    for item in engine.get("contrasts", []):
        cid = item["id"]
        table_name = str(item.get("table") or f"{cid}.tsv")
        path = diff_dir / table_name
        if not path.is_file():
            path = diff_dir / Path(table_name).name
        if not path.is_file():
            continue
        frame = pd.read_csv(path, sep="\t")
        differential[cid] = frame
        if "gene_name" in frame.columns:
            for gid, gname in zip(frame["gene_id"].astype(str), frame["gene_name"].fillna("")):
                if gname and gid not in gene_names:
                    gene_names[gid] = str(gname)
        contrasts.append({
            "id": cid,
            "reference": item.get("reference"),
            "target": item.get("target"),
            "variable": item.get("variable") or getattr(project.design, "group_column", "group"),
            "n_significant": item.get("n_significant"),
            "n_up": item.get("n_up"),
            "n_down": item.get("n_down"),
        })
    gene_names_series = pd.Series({gid: gene_names.get(gid, gid) for gid in counts.index}, name="gene_name")

    input_dirs = [work / "inputs", package / "0.SupFile" / "inputs"]
    obs_path = next((d / "observations.tsv" for d in input_dirs if (d / "observations.tsv").is_file()), None)
    if obs_path is not None:
        observations = pd.read_csv(obs_path, sep="\t")
    else:
        observations = pd.DataFrame({"sample": list(counts.columns)})
    design_path = next((d / "design.yaml" for d in input_dirs if (d / "design.yaml").is_file()), None)
    design = yaml.safe_load(design_path.read_text(encoding="utf-8")) if design_path else {}
    sheet_path = next((d / "samplesheet.csv" for d in input_dirs if (d / "samplesheet.csv").is_file()), None)
    if sheet_path is not None:
        samplesheet = pd.read_csv(sheet_path)
    else:
        samplesheet = observations.copy()
    sample_col = design.get("sample_id_column", "sample")
    group_col = design.get("group_column", "group")
    groups = None
    for frame in (observations, samplesheet):
        if sample_col in frame.columns and group_col in frame.columns:
            candidate = frame.assign(**{sample_col: frame[sample_col].astype(str)}).set_index(sample_col)[group_col].astype(str)
            candidate = candidate[~candidate.index.duplicated(keep="first")]
            groups = candidate
            break
    if groups is None:
        groups = pd.Series({s: "all" for s in counts.columns})
    groups = pd.Series({s: groups.get(str(s), "all") for s in counts.columns}, dtype=str)
    organism = getattr(getattr(project, "enrichment", None), "organism", None) or "mouse"
    seed = int(getattr(getattr(project, "enrichment", None), "seed", 123) or 123)
    return {
        "counts": counts,
        "gene_names": gene_names_series,
        "normalised": normalised,
        "vst": vst,
        "differential": differential,
        "contrasts": contrasts,
        "groups": groups,
        "samplesheet": samplesheet,
        "observations": observations,
        "design": design,
        "organism": organism,
        "alpha": alpha,
        "lfc_threshold": lfc_threshold,
        "seed": seed,
        "reproducible": bool(getattr(project, "reproducible", True)),
        "gene_sets": _gene_set_paths(organism),
        "out_dir": package,
    }


# ----------------------------------------------------------------------
# orchestration
# ----------------------------------------------------------------------
def _call_family(module_name: str, func_name: str, package: Path, ctx: dict) -> dict:
    import importlib
    module = importlib.import_module(f".{module_name}", __package__)
    func = getattr(module, func_name)
    return func(package, ctx)


def _normalise_pdf_metadata(package: Path) -> None:
    """Pin PDF CreationDate/ModDate so reproducible runs stay byte-identical."""
    for path in package.rglob("*.pdf"):
        try:
            data = path.read_bytes()
            new = re.sub(rb"/(CreationDate|ModDate) \(D:[0-9]+\)",
                         rb"/\1 (D:20260101000000)", data)
            if new != data:
                path.write_bytes(new)
        except OSError:
            continue


def _write_indexes(package: Path, manifest: dict) -> None:
    figures = manifest.get("figures", [])
    tables = manifest.get("tables", [])
    deep_dir = package / "0.SupFile" / "deep"
    deep_dir.mkdir(parents=True, exist_ok=True)
    fig_rows = [{
        "family": f.get("family", ""), "id": f.get("id", ""), "title": f.get("title", ""),
        "png": f.get("png", ""), "pdf": f.get("pdf", ""), "method": f.get("method", ""),
        "caption": f.get("caption", ""), "how_to": f.get("how_to", ""),
    } for f in figures]
    pd.DataFrame(fig_rows, columns=["family", "id", "title", "png", "pdf", "method", "caption", "how_to"]).to_csv(
        deep_dir / "figure_index.tsv", sep="\t", index=False)
    tab_rows = [{
        "family": t.get("family", ""), "id": t.get("id", ""), "title": t.get("title", ""),
        "path": t.get("path", ""), "rows": t.get("rows", 0), "columns": t.get("columns", 0),
        "caption": t.get("caption", ""),
    } for t in tables]
    pd.DataFrame(tab_rows, columns=["family", "id", "title", "path", "rows", "columns", "caption"]).to_csv(
        deep_dir / "table_index.tsv", sep="\t", index=False)
    (package / DEEP_MANIFEST).write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n",
                                         encoding="utf-8")


def _register_in_delivery(package: Path, family_results: dict, timestamp: str | None) -> None:
    meta_path = package / "delivery.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8")) if meta_path.is_file() else {"levels": {}}
    levels = meta.setdefault("levels", {})
    for family, info in family_results.items():
        if info.get("status") != "ok":
            continue
        summary = info.get("summary") or {}
        lines = [f"深度分析族 {family}：{info.get('n_figures', 0)} 张图（PNG+PDF）、"
                 f"{info.get('n_tables', 0)} 张表；{summary.get('note', '见 0.SupFile/deep_manifest.json')}"]
        for level in LEVEL_FOR_FAMILY.get(family, ["9.Advanced"]):
            entry = levels.setdefault(level, {"source": "omicsflow deep", "lines": []})
            entry.setdefault("lines", [])
            entry["lines"] = [ln for ln in entry["lines"] if not ln.startswith(f"深度分析族 {family}")]
            entry["lines"].append(lines[0])
    meta["deep"] = {fam: {k: v for k, v in info.items() if k in
                          ("status", "n_figures", "n_tables", "seconds", "summary", "error")}
                    for fam, info in family_results.items()}
    meta_path.write_text(json.dumps(meta, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    refresh(package, meta=meta, timestamp=timestamp)


def run_deep_rnaseq(package: str | Path, project, project_dir: str | Path, *,
                    work_dir: str | Path | None = None, families: list[str] | None = None,
                    strict: bool = False) -> dict:
    """Run all deep families and register their outputs in the delivery package.

    ``families`` limits execution (tests/probes); ``strict`` re-raises family exceptions
    instead of recording them in the manifest.
    """
    package = Path(package)
    project_dir = Path(project_dir)
    reproducible = bool(getattr(project, "reproducible", True))
    ctx = build_context(package, project, project_dir, work_dir=Path(work_dir) if work_dir else None)
    # Keep the delivery rich while bounding per-pathway curve rendering for interactive runs.
    ctx.setdefault("top_n", {"hallmark": 12, "go:cc": 8, "go:mf": 8,
                             "go:bp": 8, "reactome": 8, "wikipathways": 8})
    wanted = set(families) if families else None
    family_results: dict[str, dict] = {}
    all_figures: list[dict] = []
    all_tables: list[dict] = []
    for family, module_name, func_name in FAMILY_MODULES:
        if wanted is not None and family not in wanted:
            continue
        started = time.time()
        try:
            result = _call_family(module_name, func_name, package, ctx)
        except ModuleNotFoundError as exc:
            info = {"status": "unavailable", "error": f"module not available: {exc}",
                    "seconds": 0.0 if reproducible else round(time.time() - started, 3)}
            if strict:
                raise
            family_results[family] = info
            continue
        except Exception as exc:  # noqa: BLE001 - delivered package keeps going; tests call families directly
            info = {"status": "error", "error": f"{type(exc).__name__}: {exc}",
                    "seconds": 0.0 if reproducible else round(time.time() - started, 3)}
            if strict:
                raise
            family_results[family] = info
            continue
        result = result or {}
        if result.get("skipped") or str(result.get("status", "")).lower() in ("skipped", "error"):
            info = {"status": "skipped" if result.get("skipped") else str(result.get("status")),
                    "n_figures": 0, "n_tables": 0,
                    "seconds": 0.0 if reproducible else round(time.time() - started, 3),
                    "summary": result.get("summary", {}),
                    "error": str(result.get("error", ""))}
            family_results[family] = info
            continue
        figures = [{"family": family, **fig} for fig in result.get("figures", [])]
        tables = [{"family": family, **tab} for tab in result.get("tables", [])]
        # verify every declared file exists and is non-empty
        missing = []
        for item in figures:
            for key in ("png", "pdf"):
                rel = item.get(key)
                if rel and not ((package / rel).is_file() and (package / rel).stat().st_size > 0):
                    missing.append(rel)
        for item in tables:
            rel = item.get("path")
            if rel and not ((package / rel).is_file() and (package / rel).stat().st_size > 0):
                missing.append(rel)
        info = {
            "status": "ok" if not missing else "warning",
            "n_figures": len(figures),
            "n_tables": len(tables),
            "seconds": 0.0 if reproducible else round(time.time() - started, 3),
            "summary": result.get("summary", {}),
            "missing_files": missing,
        }
        if missing:
            info["error"] = f"{len(missing)} declared files missing/empty"
        family_results[family] = info
        all_figures.extend(figures)
        all_tables.extend(tables)
    manifest = {
        "schema": "omicsflow.deep/1",
        "omicsflow_version": __version__,
        "families": family_results,
        "n_figures": len(all_figures),
        "n_tables": len(all_tables),
        "figures": all_figures,
        "tables": all_tables,
    }
    _write_indexes(package, manifest)
    timestamp = getattr(project, "created", None) if getattr(project, "reproducible", True) else None
    if getattr(project, "reproducible", True):
        _normalise_pdf_metadata(package)
    _register_in_delivery(package, family_results, timestamp)
    # write manifest again after refresh (refresh scans all files)
    _write_indexes(package, manifest)
    return manifest


# ----------------------------------------------------------------------
# report helpers & key findings
# ----------------------------------------------------------------------
def load_deep_manifest(package: str | Path) -> dict | None:
    path = Path(package) / DEEP_MANIFEST
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def curated_figures(manifest: dict | None, max_n: int = 16) -> list[dict]:
    """Pick representative figures for the HTML report (full index stays in delivery).

    Every analysis family gets at least one representative plate before priority tokens fill
    the remaining slots, so the report covers each analytical item rather than only the first few.
    """
    if not manifest:
        return []
    figures = manifest.get("figures", [])
    priority_tokens = ("pca", "correlation", "heatmap", "volcano", "gsea_bar", "gsea_curve",
                       "wgcna_module_trait", "pathway_heatmap", "tf_activity", "immune",
                       "roc", "cluster", "integration")
    selected: list[dict] = []
    seen_families: dict[str, int] = {}
    families_order: list[str] = []
    for fig in figures:
        fam = fig.get("family", "")
        if fam not in families_order:
            families_order.append(fam)
    for fam in families_order:
        fam_figs = [f for f in figures if f.get("family", "") == fam]
        if not fam_figs:
            continue
        pick = None
        for token in priority_tokens:
            for f in fam_figs:
                if token in f"{f.get('id', '')} {f.get('title', '')}".lower():
                    pick = f
                    break
            if pick is not None:
                break
        pick = pick or fam_figs[0]
        if pick not in selected:
            selected.append(pick)
            seen_families[fam] = seen_families.get(fam, 0) + 1
    for token in priority_tokens:
        for fig in figures:
            if len(selected) >= max_n:
                return selected
            fid = f"{fig.get('id', '')} {fig.get('title', '')}".lower()
            if token in fid and fig not in selected:
                fam = fig.get("family", "")
                if seen_families.get(fam, 0) < 4:
                    selected.append(fig)
                    seen_families[fam] = seen_families.get(fam, 0) + 1
    for fig in figures:
        if len(selected) >= max_n:
            break
        if fig not in selected:
            selected.append(fig)
    return selected[:max_n]


def _family_finding_en(family: str, summary: dict) -> tuple[str, str]:
    """Template-generated English findings from numeric family summary fields."""
    v = abs(float(summary.get("value", 0.0) or 0.0))
    if family == "pathway_activity":
        return (f"Pathway activity: {summary.get('n_pathways', 0)} pathways scored in "
                f"{summary.get('n_samples', 0)} samples; strongest effect size {v:.3g}.",
                f"See {summary.get('n_tables', 0)} tables for pathway-level statistics.")
    if family == "tf_activity":
        return (f"Transcription-factor activity: {summary.get('n_tfs', 0)} TFs scored in "
                f"{summary.get('n_samples', 0)} samples; strongest effect size {v:.3g}.",
                f"TF-target network edges used: {summary.get('n_network_edges', 0)}.")
    if family == "immune":
        cov = float(summary.get("mean_marker_coverage", 0.0) or 0.0)
        return (f"Immune infiltration: {summary.get('n_cell_types', 0)} cell types scored in "
                f"{summary.get('n_samples', 0)} samples (mean marker coverage {cov:.0%}).",
                f"{summary.get('n_significant_group_differences', 0)} cell types differed by group at FDR<0.05; "
                "marker-based relative scores, not CIBERSORT absolute proportions.")
    if family == "clinical":
        return (f"Clinical/phenotype association: {summary.get('n_significant_total', 0)} genes reached "
                f"FDR<{summary.get('alpha', 0.05)}.",
                f"Grouping variables tested: {summary.get('phenotype_roles', {})}.")
    if family == "ml_biomarkers":
        auc = float(summary.get("best_auc", 0.0) or 0.0)
        return (f"Machine-learning biomarkers: {summary.get('best_model_label', 'best model')} "
                f"out-of-fold AUC={auc:.3f} in {summary.get('n_samples', 0)} samples.",
                "Exploratory small-sample result; not for clinical use.")
    if family == "integration":
        return (f"Multi-view integration: {summary.get('n_views', 0)} views, consensus K="
                f"{summary.get('best_k', '')}, silhouette={float(summary.get('best_silhouette', 0.0) or 0.0):.3f}, "
                f"max cross-view |r|={float(summary.get('max_abs_cross_view_correlation', 0.0) or 0.0):.3f}.",
                f"Views: {summary.get('n_views', 0)}; samples: {summary.get('n_samples', 0)}.")
    return f"{family}: effect size {v:.3g}.", ""


def key_findings(package: str | Path, manifest: dict | None = None) -> list[dict]:
    """Numeric key findings sorted by effect size/consistency; numbers come from tables only."""
    package = Path(package)
    findings: list[dict] = []
    engine_path = package / "4.Differential" / "engine.json"
    if engine_path.is_file():
        engine = json.loads(engine_path.read_text(encoding="utf-8"))
        for item in engine.get("contrasts", []):
            cid = item["id"]
            table_name = str(item.get("table") or f"{cid}.tsv")
            path = package / "4.Differential" / table_name
            if not path.is_file():
                path = package / "4.Differential" / "differential" / table_name
            if not path.is_file():
                path = package / "4.Differential" / "differential" / Path(table_name).name
            if not path.is_file():
                continue
            frame = pd.read_csv(path, sep="\t")
            if "padj" not in frame.columns:
                continue
            sig = frame[(frame["padj"] < float(engine.get("alpha", 0.1)))
                        & (frame["log2FoldChange"].abs() >= float(engine.get("lfc_threshold", 1.0)))]
            sig = sig.sort_values("padj")
            if len(sig):
                top = sig.iloc[0]
                _alpha = engine.get("alpha", 0.1)
                _lfc = engine.get("lfc_threshold", 1.0)
                _gene = top.get("gene_name") or top.get("gene_id")
                findings.append({
                    "category": "differential",
                    "contrast": cid,
                    "headline": f"{cid}: {len(sig)} 个显著基因（padj<{_alpha} 且 |log2FC|≥{_lfc}）",
                    "detail": f"效应量最大/最显著基因 {_gene}："
                              f"log2FC={top['log2FoldChange']:.3f}，padj={top['padj']:.3g}",
                    "headline_en": f"{cid}: {len(sig)} significant genes (padj<{_alpha} and |log2FC|>={_lfc})",
                    "detail_en": f"Top gene by significance {_gene}: log2FC={top['log2FoldChange']:.3f}, padj={top['padj']:.3g}",
                    "value": float(abs(top["log2FoldChange"])),
                    "table": f"4.Differential/differential/{Path(table_name).name}",
                })
    if manifest:
        for fig in manifest.get("figures", []):
            if fig.get("family") == "wgcna" and "module" in f"{fig.get('id','')} {fig.get('title','')}".lower():
                findings.append({"category": "wgcna", "headline": fig.get("title", ""),
                                 "detail": fig.get("caption", ""),
                                 "headline_en": fig.get("title", "WGCNA module summary"),
                                 "detail_en": "See WGCNA module table and figure caption for numeric details.",
                                 "value": 0.0, "figure": fig.get("png", "")})
        for fam in ("pathway_activity", "tf_activity", "immune", "clinical", "ml_biomarkers", "integration"):
            info = manifest.get("families", {}).get(fam) or {}
            summary = info.get("summary") or {}
            headline = summary.get("headline")
            if not headline:
                continue
            en_headline, en_detail = _family_finding_en(fam, summary)
            findings.append({"category": fam, "headline": headline,
                             "detail": summary.get("detail", ""),
                             "headline_en": en_headline,
                             "detail_en": en_detail,
                             "value": float(summary.get("value", 0.0) or 0.0),
                             "figure": summary.get("figure", "")})
    findings.sort(key=lambda item: abs(float(item.get("value", 0.0) or 0.0)), reverse=True)
    out = {"schema": "omicsflow.key_findings/1", "findings": findings[:20]}
    path = package / "0.SupFile" / "key_findings.json"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return findings[:20]
