"""End-to-end neoantigen pipeline: inputs -> peptides -> prediction -> ranking -> report."""
from __future__ import annotations

import hashlib
import json
import math
import platform
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from . import __version__
from .io import load_expression, load_hla, load_transcripts, load_variants
from .peptides import generate_peptides, peptide_properties
from .predict import predict_peptide_hla, predictor_info


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _jsonable(x: Any) -> Any:
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.integer,)):
        return int(x)
    if isinstance(x, (np.floating,)):
        v = float(x)
        return None if math.isnan(v) or math.isinf(v) else v
    if isinstance(x, float) and (math.isnan(x) or math.isinf(x)):
        return None
    if isinstance(x, (pd.Timestamp,)):
        return x.isoformat()
    if pd.isna(x) if not isinstance(x, (list, dict, tuple)) else False:
        return None
    return x


def _write_json(path: Path, data: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(_jsonable(data), ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _clip(x: float, lo: float = 0.0, hi: float = 1.0) -> float:
    return float(max(lo, min(hi, x)))


def _score_candidate(row: dict[str, Any]) -> tuple[float, dict[str, float]]:
    aff = row.get("affinity_nM")
    pct = row.get("affinity_percentile")
    aff = float(aff) if pd.notna(aff) else 50000.0
    pct = float(pct) if pd.notna(pct) else 50.0
    pres_pct = row.get("presentation_percentile")
    if pd.notna(pres_pct):
        pres_score = _clip(1.0 - float(pres_pct) / 10.0)
    else:
        pres_score = _clip(1.0 - pct / 10.0)
    aff_score = _clip(1.0 - pct / 10.0)
    wt_aff = row.get("wt_affinity_nM")
    if pd.notna(wt_aff):
        fold = float(wt_aff) / max(aff, 1.0)
        selectivity = _clip(math.log2(max(fold, 1e-6)) / 3.0)
    else:
        selectivity = 0.0
    expr = row.get("expression_tpm")
    if pd.notna(expr):
        expr_score = _clip(math.log10(1.0 + max(0.0, float(expr))) / math.log10(101.0))
    else:
        expr_score = 0.5
    vaf = row.get("vaf")
    vaf_score = _clip(float(vaf) / 0.5) if pd.notna(vaf) else 0.5
    cys = int(row.get("cysteine_count", 0) or 0)
    gravy = float(row.get("gravy", 0.0) or 0.0)
    arom = float(row.get("aromatic_fraction", 0.0) or 0.0)
    manuf = 1.0 - 0.15 * (1 if cys else 0) - 0.20 * (abs(gravy) > 2.5) - 0.10 * (arom > 0.4)
    manuf = _clip(manuf)
    components = {"affinity": 0.40 * aff_score, "presentation": 0.20 * pres_score,
                  "selectivity": 0.15 * selectivity, "expression": 0.10 * expr_score,
                  "vaf": 0.05 * vaf_score, "manufacturability": 0.10 * manuf}
    return round(sum(components.values()), 4), {k: round(v, 4) for k, v in components.items()}


def build_candidates(variants: pd.DataFrame, hla_map: dict[str, list[str]],
                     transcripts: dict[str, dict[str, Any]],
                     expression_map: dict[str, float],
                     lengths: tuple[int, ...] = (8, 9, 10, 11)) -> tuple[pd.DataFrame, list[dict[str, Any]], dict[str, Any]]:
    """Generate unique mutant/WT peptides per sample and variant."""
    rows: list[dict[str, Any]] = []
    skipped: list[dict[str, Any]] = []
    matched_peptide_rows = 0
    for idx, v in variants.iterrows():
        sample = str(v.get("sample") or "sample")
        gene = str(v.get("gene") or "")
        transcript_id = str(v.get("transcript") or "")
        vtype = str(v.get("variant_type") or "").lower()
        pos = v.get("protein_position")
        change = str(v.get("hgvs_p") or v.get("protein_change") or "")
        row_id = int(v.get("source_row") if pd.notna(v.get("source_row")) else idx + 2)
        if vtype == "synonymous":
            skipped.append({"row": row_id, "gene": gene, "reason": "synonymous_variant"})
            continue
        if vtype not in ("missense", "frameshift", "fs", "inframe_ins", "inframe_del", "inframe"):
            skipped.append({"row": row_id, "gene": gene, "reason": f"unsupported_variant_type:{vtype or 'unknown'}"})
            continue
        wt = str(v.get("wildtype_protein") or "")
        if not wt:
            rec = transcripts.get(transcript_id) or transcripts.get(transcript_id.split(".")[0]) \
                or transcripts.get(transcript_id.split("__")[0])
            if rec is None:
                skipped.append({"row": row_id, "gene": gene,
                                "reason": f"missing_transcript_sequence:{transcript_id or 'NA'}"})
                continue
            wt = rec.get("protein", "")
        if vtype in ("frameshift", "fs") and not str(v.get("frameshift_protein") or "").strip():
            skipped.append({"row": row_id, "gene": gene, "reason": "frameshift_sequence_unavailable"})
            continue
        expr = v.get("expression")
        if (expr is None or (isinstance(expr, float) and math.isnan(expr)) or str(expr) == "") and gene:
            expr = expression_map.get(gene)
        try:
            peps = generate_peptides(wt, vtype, change, pos, lengths=lengths,
                                     frameshift=str(v.get("frameshift_protein") or ""))
        except Exception as exc:
            skipped.append({"row": row_id, "gene": gene, "reason": f"peptide_generation_error:{exc}"})
            continue
        if not peps:
            skipped.append({"row": row_id, "gene": gene, "reason": "no_novel_peptides"})
            continue
        matched_peptide_rows += 1
        for p in peps:
            rows.append({
                "sample": sample, "gene": gene, "transcript": transcript_id,
                "chrom": str(v.get("chrom") or ""), "pos": str(v.get("pos") or ""),
                "ref": str(v.get("ref") or ""), "alt": str(v.get("alt") or ""),
                "hgvs_p": str(v.get("hgvs_p") or ""), "variant_type": vtype,
                "protein_position": str(pos or ""),
                "vaf": float(v["vaf"]) if pd.notna(v.get("vaf")) and str(v.get("vaf")) != "" else np.nan,
                "depth_tumor": v.get("depth_tumor"), "depth_normal": v.get("depth_normal"),
                "expression_tpm": float(expr) if expr is not None and str(expr) != "" and pd.notna(expr) else np.nan,
                "peptide": p["peptide"], "wt_peptide": p["wt_peptide"], "length": p["length"],
                "mut_pos_in_peptide": p["mut_pos_in_peptide"], "mode": p["mode"],
                "variant_id": f"{gene}|{transcript_id}|{pos}|{change}",
            })
    df = pd.DataFrame(rows)
    if not df.empty:
        df = df.drop_duplicates(subset=["sample", "variant_id", "peptide", "length"])
        # sequence descriptors
        props = {p: peptide_properties(p) for p in df["peptide"].unique()}
        for k in ["gravy", "net_charge", "aromatic_fraction", "cysteine_count"]:
            df[k] = df["peptide"].map(lambda p: props[p][k])
    stats = {"n_variants_input": int(len(variants)),
             "n_variants_skipped": int(len(skipped)),
             "n_variants_with_peptides": int(matched_peptide_rows),
             "n_unique_mutant_peptides": int(df["peptide"].nunique()) if not df.empty else 0,
             "n_unique_wt_peptides": int(df["wt_peptide"].replace("", np.nan).nunique()) if not df.empty else 0}
    return df, skipped, stats


def annotate_predictions(cand: pd.DataFrame, pred: pd.DataFrame) -> pd.DataFrame:
    if cand.empty or pred.empty:
        return pd.DataFrame()
    keep = ["peptide", "allele", "affinity_nM", "affinity_percentile",
            "presentation_percentile", "presentation_score", "processing_score", "predictor"]
    keep = [c for c in keep if c in pred.columns]
    pm = pred[keep].copy()
    pm_mut = pm.rename(columns={"peptide": "peptide", "affinity_nM": "affinity_nM",
                                "affinity_percentile": "affinity_percentile",
                                "presentation_percentile": "presentation_percentile"})
    # allele map per sample: each candidate row is expanded across its sample's alleles
    out_rows = []
    for sample, grp in cand.groupby("sample", dropna=False):
        alleles = list(pred["allele"].unique())  # overwritten by caller via candidate hla map
    return out_rows  # replaced by run_pipeline below


def run_pipeline(variants_path: str | Path, hla_path: str | Path, out_dir: str | Path,
                 transcripts_path: str | Path | None = None,
                 expression_path: str | Path | None = None,
                 lengths: tuple[int, ...] = (8, 9, 10, 11),
                 predictor: str = "mhcflurry",
                 dataset_name: str | None = None,
                 sample_filter: str | None = None) -> dict[str, Any]:
    t0 = time.time()
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(exist_ok=True)
    variants = load_variants(variants_path)
    if sample_filter:
        variants = variants[variants["sample"] == sample_filter].copy()
    hla_map = load_hla(hla_path)
    transcripts = load_transcripts(transcripts_path) if transcripts_path else {}
    expr_map = load_expression(expression_path) if expression_path else {}

    cand, skipped, vstats = build_candidates(variants, hla_map, transcripts, expr_map, lengths=lengths)
    if cand.empty:
        _write_json(out / "qc.json", {"status": "FAIL", "reason": "no_candidate_peptides",
                                      "skipped": skipped})
        raise RuntimeError("No neoantigen candidate peptides could be generated; see qc.json")

    samples = sorted(cand["sample"].unique())
    samples_without_hla = [s for s in samples if not hla_map.get(s)]
    # expand candidate peptide table to peptide x HLA pairs
    pair_rows = []
    for sample, grp in cand.groupby("sample"):
        alleles = hla_map.get(sample) or []
        for a in alleles:
            g = grp.copy()
            g["hla"] = a
            pair_rows.append(g)
    pairs = pd.concat(pair_rows, ignore_index=True) if pair_rows else pd.DataFrame()
    if pairs.empty:
        _write_json(out / "qc.json", {"status": "FAIL", "reason": "no_hla_alleles_for_samples",
                                      "samples": samples})
        raise RuntimeError("No HLA alleles available for samples; see qc.json")

    # predict unique mutant + WT peptides
    mut_peps = sorted(pairs["peptide"].unique())
    wt_peps = sorted(p for p in pairs["wt_peptide"].dropna().unique() if p)
    pred_meta = predictor_info()
    if predictor != "mhcflurry":
        raise ValueError("Only predictor='mhcflurry' is implemented")
    pred, pred_meta = predict_peptide_hla(mut_peps + wt_peps, sorted({a for s in samples for a in (hla_map.get(s) or [])}))
    pred.to_csv(out / "predictions.tsv", sep="\t", index=False)

    pred_mut = pred.rename(columns={
        "affinity_nM": "affinity_nM", "affinity_percentile": "affinity_percentile",
        "presentation_percentile": "presentation_percentile",
        "presentation_score": "presentation_score", "processing_score": "processing_score"})
    meta_cols = ["affinity_nM", "affinity_percentile", "presentation_percentile",
                 "presentation_score", "processing_score", "predictor"]
    meta_cols = [c for c in meta_cols if c in pred.columns]
    mut_pred = pred[["peptide", "allele"] + meta_cols].copy()
    pairs = pairs.merge(mut_pred, left_on=["peptide", "hla"], right_on=["peptide", "allele"],
                        how="left").drop(columns=["allele"], errors="ignore")
    if "predictor" in pairs.columns:
        pairs = pairs.drop(columns=["predictor"])
    # WT predictions matched on wt peptide and hla
    wt_pred = pred[["peptide", "allele", "affinity_nM", "affinity_percentile"]].rename(columns={
        "peptide": "wt_peptide", "allele": "hla",
        "affinity_nM": "wt_affinity_nM", "affinity_percentile": "wt_affinity_percentile"})
    pairs = pairs.merge(wt_pred, on=["wt_peptide", "hla"], how="left")

    # binding classification (explicit thresholds, reported in methods)
    pairs["binding_class"] = np.where(
        (pairs["affinity_nM"] <= 50) | (pairs["affinity_percentile"] <= 0.5), "strong",
        np.where((pairs["affinity_nM"] <= 500) | (pairs["affinity_percentile"] <= 2.0), "weak", "non"))
    pairs["binder"] = pairs["binding_class"].isin(["strong", "weak"])
    if "presentation_percentile" in pairs.columns:
        pairs["presentation_positive"] = pd.to_numeric(pairs["presentation_percentile"], errors="coerce") <= 2.0
    else:
        pairs["presentation_positive"] = pd.NA
    pairs["affinity_fold_mutant_vs_wt"] = pairs["wt_affinity_nM"].astype(float) / pairs["affinity_nM"].astype(float).clip(lower=1)
    pairs["affinity_delta_wt_minus_mut"] = pairs["wt_affinity_nM"].astype(float) - pairs["affinity_nM"].astype(float)

    scores = []
    comp_rows = []
    for _, r in pairs.iterrows():
        sc, comp = _score_candidate(r.to_dict())
        scores.append(sc)
        comp_rows.append(comp)
    pairs["score"] = scores
    comp_df = pd.DataFrame(comp_rows, index=pairs.index)
    pairs = pd.concat([pairs, comp_df.add_prefix("score_")], axis=1)

    # rank per sample, tie-break deterministic
    sort_cols = ["sample", "score", "affinity_nM", "presentation_percentile", "peptide", "hla"]
    sort_asc = [True, False, True, True, True, True]
    pairs = pairs.sort_values([c for c in sort_cols if c in pairs.columns],
                              ascending=[a for c, a in zip(sort_cols, sort_asc) if c in pairs.columns]).reset_index(drop=True)
    pairs["rank"] = pairs.groupby("sample").cumcount() + 1

    pairs.to_csv(out / "neoantigen_candidates.tsv", sep="\t", index=False)
    top = pairs.head(30).copy()
    top.to_csv(out / "top_candidates.tsv", sep="\t", index=False)

    # funnel and QC
    binders = pairs[pairs["binder"]]
    strong = pairs[pairs["binding_class"] == "strong"]
    pres_pos = pairs[pairs["presentation_positive"] == True] if pairs["presentation_positive"].dtype != object else pairs[pairs["presentation_positive"].astype(str).str.lower() == "true"]
    expressed = pairs[pd.to_numeric(pairs["expression_tpm"], errors="coerce").fillna(0) >= 1.0]
    funnel = {
        "input_variants": vstats["n_variants_input"],
        "evaluable_variants": vstats["n_variants_with_peptides"],
        "skipped_variants": vstats["n_variants_skipped"],
        "unique_mutant_peptides": vstats["n_unique_mutant_peptides"],
        "peptide_hla_pairs": int(len(pairs)),
        "binders_le_500nM_or_rank2": int(len(binders)),
        "strong_binders_le_50nM_or_rank05": int(len(strong)),
        "presentation_positive": int(len(pres_pos)),
        "expressed_ge_1tpm": int(len(expressed)),
        "high_priority_score_ge_0_75": int((pairs["score"] >= 0.75).sum()),
    }
    qc = {
        "status": "PASS" if len(pairs) > 0 else "FAIL",
        "samples": samples,
        "samples_with_hla": [s for s in samples if hla_map.get(s)],
        "samples_without_hla": samples_without_hla,
        "hla_alleles_by_sample": {s: hla_map.get(s, []) for s in samples},
        "variants_by_type": variants["variant_type"].value_counts(dropna=False).to_dict(),
        "skipped_variants": skipped,
        "expression_coverage": {
            "n_variants_with_expression": int(variants["expression"].notna().sum()) if "expression" in variants else 0,
            "expression_file_supplied": bool(expression_path),
        },
        "warnings": [],
    }
    if samples_without_hla:
        qc["warnings"].append(f"samples without HLA alleles: {samples_without_hla}")
    if skipped:
        qc["warnings"].append(f"{len(skipped)} variants skipped; see qc.json")
    if expression_path is None and "expression" not in variants.columns:
        qc["warnings"].append("no RNA expression supplied; expression component uses neutral 0.5")
    if "presentation_percentile" not in pred.columns:
        qc["warnings"].append("presentation predictor unavailable; presentation score falls back to affinity percentile")

    summary = {
        "dataset_name": dataset_name or Path(variants_path).stem,
        "modality": "neoantigen_class1",
        "n_samples": len(samples),
        "n_variants_input": vstats["n_variants_input"],
        "n_variants_evaluable": vstats["n_variants_with_peptides"],
        "n_unique_peptides": vstats["n_unique_mutant_peptides"],
        "n_hla_alleles": sum(len(hla_map.get(s, [])) for s in samples),
        "n_candidates": int(len(pairs)),
        "funnel": funnel,
        "qc_status": qc["status"],
        "best_candidate": {
            "gene": top.iloc[0]["gene"], "peptide": top.iloc[0]["peptide"],
            "hla": top.iloc[0]["hla"], "affinity_nM": float(top.iloc[0]["affinity_nM"]),
            "presentation_percentile": float(top.iloc[0]["presentation_percentile"]) if pd.notna(top.iloc[0].get("presentation_percentile")) else None,
            "score": float(top.iloc[0]["score"]),
        } if not top.empty else None,
        "predictor": pred_meta,
    }
    _write_json(out / "summary.json", summary)
    _write_json(out / "qc.json", qc)
    _write_json(out / "funnel.json", funnel)

    # provenance
    input_files = [Path(variants_path), Path(hla_path)]
    for p in [transcripts_path, expression_path]:
        if p:
            input_files.append(Path(p))
    provenance = {
        "tool": "NeoAgFlow", "version": __version__,
        "dataset": dataset_name or Path(variants_path).stem,
        "created_utc": datetime.now(timezone.utc).replace(microsecond=0).isoformat(),
        "inputs": [{"name": p.name, "format": p.suffix.lstrip("."),
                    "size_bytes": p.stat().st_size, "sha256": _sha256(p)} for p in input_files],
        "parameters": {"lengths": list(lengths), "predictor": predictor,
                       "binding_strong": "IC50<=50nM or percentile<=0.5",
                       "binding_weak": "IC50<=500nM or percentile<=2.0"},
        "software": {"neoagflow": __version__, "python": platform.python_version(),
                     "pandas": pd.__version__, "numpy": np.__version__,
                     "mhcflurry": pred_meta.get("version"),
                     "mhcflurry_model": pred_meta.get("model")},
        "stages": ["input_validation", "variant_to_peptide", "hla_pairing",
                   "mhcflurry_prediction", "prioritization", "figures", "report"],
        "elapsed_sec_pipeline": round(time.time() - t0, 3),
    }
    _write_json(out / "run_manifest.json", provenance)

    # figures + report are imported lazily to keep CLI startup fast
    from .figures import make_figures
    fig_manifest = make_figures(out)
    from .report import write_report
    report_path = write_report(out, summary, qc, provenance, fig_manifest)
    provenance["elapsed_sec_total"] = round(time.time() - t0, 3)
    provenance["report"] = "report.html"
    _write_json(out / "run_manifest.json", provenance)

    # delivery contract files (tables/, delivery.json, module_card.json)
    from .deliver import write_delivery
    delivery = write_delivery(out, dataset_name=summary["dataset_name"], summary=summary,
                              qc=qc, provenance=provenance, fig_manifest=fig_manifest)
    return {"out_dir": str(out), "summary": summary, "qc": qc,
            "figures": fig_manifest, "report": str(report_path), "delivery": delivery}