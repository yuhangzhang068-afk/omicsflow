"""MHC binding / presentation prediction wrapper (MHCflurry, open source)."""
from __future__ import annotations

import importlib.metadata
import os
from typing import Any

import pandas as pd


def predictor_info() -> dict[str, Any]:
    info: dict[str, Any] = {"tool": "MHCflurry", "installed": False, "version": None,
                            "model": None, "available": False}
    try:
        info["version"] = importlib.metadata.version("mhcflurry")
        info["installed"] = True
    except Exception:
        return info
    try:
        import mhcflurry
        info["available"] = True
        info["module_version"] = getattr(mhcflurry, "__version__", None)
    except Exception as exc:
        info["error"] = str(exc)
    return info


def _normalize_prediction_df(df: pd.DataFrame, source: str) -> pd.DataFrame:
    ren = {}
    for c in df.columns:
        lc = c.lower()
        if lc in ("affinity", "affinity_nm", "predicted_affinity"):
            ren[c] = "affinity_nM"
        elif lc in ("affinity_percentile", "percentile_rank", "rank", "affinity_percentile_rank"):
            ren[c] = "affinity_percentile"
        elif lc == "presentation_percentile":
            ren[c] = "presentation_percentile"
        elif lc == "presentation_score":
            ren[c] = "presentation_score"
        elif lc == "processing_score":
            ren[c] = "processing_score"
        elif lc == "allele":
            ren[c] = "allele"
        elif lc == "peptide":
            ren[c] = "peptide"
    out = df.rename(columns=ren).copy()
    out["predictor"] = source
    for c in ["affinity_nM", "affinity_percentile", "presentation_percentile",
              "presentation_score", "processing_score"]:
        if c in out.columns:
            out[c] = pd.to_numeric(out[c], errors="coerce")
    if "affinity_percentile" not in out.columns and "affinity_nM" in out.columns:
        # fallback: rank-based percentile is NOT equivalent to MHCflurry percentile;
        # leave missing and report the limitation rather than invent a calibrated value.
        out["affinity_percentile"] = pd.NA
    return out


def predict_peptide_hla(peptides: list[str], alleles: list[str],
                        chunk_size: int = 4000) -> tuple[pd.DataFrame, dict[str, Any]]:
    """Predict affinity and, when available, presentation for peptide-HLA pairs.

    MHCflurry's presentation predictor returns a full peptide x allele matrix per chunk;
    we later filter to the pairs actually requested by the pipeline. Missing models raise
    a clear error so the caller can record a failed stage rather than fabricate scores.
    """
    peptides = sorted({str(p).strip().upper() for p in peptides if p})
    alleles = sorted({str(a).strip() for a in alleles if a})
    meta = predictor_info()
    if not peptides or not alleles:
        return pd.DataFrame(), meta
    if not meta["installed"]:
        raise RuntimeError("MHCflurry is not installed; install extras with `pip install mhcflurry`")

    frames = []
    source = ""
    try:
        from mhcflurry import Class1PresentationPredictor
        predictor = Class1PresentationPredictor.load()
        meta["model"] = "models_class1_presentation"
        meta["loader"] = "Class1PresentationPredictor"
        source = f"MHCflurry {meta['version']} Class1PresentationPredictor"
        for i in range(0, len(peptides), chunk_size):
            chunk = peptides[i:i + chunk_size]
            for a in alleles:
                df = predictor.predict(peptides=chunk, alleles=[a], include_affinity_percentile=True,
                                       verbose=0)
                df = df.copy()
                df["allele"] = a
                if "best_allele" in df.columns:
                    df = df[df["best_allele"].astype(str) == a]
                frames.append(df)
    except Exception as pres_err:
        try:
            from mhcflurry import Class1AffinityPredictor
            predictor = Class1AffinityPredictor.load()
            meta["model"] = "models_class1_pan"
            meta["loader"] = "Class1AffinityPredictor"
            source = f"MHCflurry {meta['version']} Class1AffinityPredictor"
            meta["presentation_error"] = str(pres_err)[:300]
            for i in range(0, len(peptides), chunk_size):
                chunk = peptides[i:i + chunk_size]
                df = predictor.predict_to_dataframe(peptides=chunk, alleles=alleles)
                frames.append(df)
        except Exception as aff_err:
            raise RuntimeError(f"MHCflurry models unavailable: presentation={pres_err}; affinity={aff_err}") from aff_err
    out = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    out = _normalize_prediction_df(out, source)
    if "peptide" in out.columns and "allele" in out.columns:
        out = out.drop_duplicates(subset=["peptide", "allele"])
    meta["available"] = True
    meta["n_unique_peptides"] = len(peptides)
    meta["n_alleles"] = len(alleles)
    meta["source"] = source
    return out, meta


def default_models_present() -> bool:
    try:
        from mhcflurry import Class1PresentationPredictor
        p = Class1PresentationPredictor.load()
        return p is not None
    except Exception:
        return False