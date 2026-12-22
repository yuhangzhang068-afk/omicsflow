"""Deep spatial transcriptomics delivery (V2 Epic F).

Extends an existing ``omicsflow.spatial`` delivery package with additional figures, tables and
honest capability modules aligned to the spatial ledger (``docs/parity/spatial.csv``):

* ``02.QC/deep`` — spot QC diagnostics, outliers, threshold sensitivity, tissue coverage/geometry;
* ``03.Normalization/deep`` — normalization diagnostics, HVG mean-variance/rank curves, top HVG maps;
* ``04.Clustering_SpatialDomains/deep`` — domain views, stability/K scan, adjacency, QC association,
  spatial morphology and an exploratory diffusion/spatial pseudotime trajectory;
* ``05.SpatiallyVariableGenes/deep`` — Moran's I diagnostics, permutation controls, SVG-marker overlap;
* ``06.Neighborhood_CoOccurrence/deep`` — neighbourhood enrichment, co-occurrence decay, boundary spots,
  domain contact network, label-permutation controls and descriptive spatial structure metrics;
* ``07.Markers_Overlay/deep`` — marker summaries, spatial overlays, marker-based annotation,
  GO/Reactome/Hallmark ORA+GSEA, MSigDB Hallmark tumour signature scoring and inferCNV-like CNV proxy;
* ``08.LigandReceptor/deep`` — curated literature ligand-receptor pairs, domain-pair scoring with
  label-permutation null and spatial co-localisation (exploratory; no external database/network);
* ``09.Deconvolution/deep`` — marker-based relative cell-type scoring/composition (not absolute
  fractions; no single-cell reference required or fabricated).

All outputs are offline and deterministic: fixed seeds, cleared PDF metadata, relative POSIX paths
in the manifest, in-figure English text and Chinese captions built from the written numbers.
"""

from __future__ import annotations

import json
import math
import os
import re
import shutil
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path
from typing import Any

os.environ.setdefault("SOURCE_DATE_EPOCH", "1765814400")

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial import ConvexHull
from scipy.spatial.distance import cdist
from scipy.sparse.linalg import eigsh

from .. import theme

FAMILY = "spatial_deep"
SCHEMA = "omicsflow.spatial_deep/1"
MANIFEST_REL = Path("0.SupFile") / "spatial_deep_manifest.json"
PDF_METADATA = {"CreationDate": None, "ModDate": None, "Creator": None, "Producer": None}
LEVELS = (
    "02.QC", "03.Normalization", "04.Clustering_SpatialDomains",
    "05.SpatiallyVariableGenes", "06.Neighborhood_CoOccurrence", "07.Markers_Overlay",
    "08.LigandReceptor", "09.Deconvolution",
)
ALPHA_DEFAULT = 0.05
SEED_DEFAULT = 123
TOP_N_DEFAULT = 20
MAX_SPOTS_PLOT_DEFAULT = 4000
N_PERM_SVG = 200
N_PERM_NHOOD = 100
N_PERM_LR = 100
N_PERM_GSEA = 100
BOUNDARY_NEIGHBORS = 6
TUMOR_HALLMARK_CATEGORIES = {
    "proliferation": (
        "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT", "HALLMARK_MYC_TARGETS_V1",
        "HALLMARK_MYC_TARGETS_V2", "HALLMARK_DNA_REPAIR", "HALLMARK_MITOTIC_SPINDLE",
    ),
    "emt": ("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",),
    "hypoxia": ("HALLMARK_HYPOXIA",),
    "angiogenesis": ("HALLMARK_ANGIOGENESIS",),
    "immune": (
        "HALLMARK_INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE",
        "HALLMARK_INFLAMMATORY_RESPONSE", "HALLMARK_COMPLEMENT",
        "HALLMARK_TNFA_SIGNALING_VIA_NFKB", "HALLMARK_IL6_JAK_STAT3_SIGNALING",
        "HALLMARK_ALLOGRAFT_REJECTION", "HALLMARK_IL2_STAT5_SIGNALING",
    ),
    "apoptosis": ("HALLMARK_APOPTOSIS", "HALLMARK_P53_PATHWAY"),
    "metabolism": (
        "HALLMARK_OXIDATIVE_PHOSPHORYLATION", "HALLMARK_GLYCOLYSIS",
        "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
    ),
    "stroma": ("HALLMARK_COAGULATION", "HALLMARK_MYOGENESIS"),
}
# Factual literature-curated ligand-receptor pairs (human symbols, matched case-insensitively).
# Gene-symbol pairs are facts; no third-party database file is copied.
LIGAND_RECEPTOR_PAIRS: list[tuple[str, str, str]] = [
    ("TGFB1", "TGFBR1", "paracrine"), ("TGFB1", "TGFBR2", "paracrine"),
    ("TGFB1", "ACVR1B", "paracrine"), ("TGFB2", "TGFBR1", "paracrine"),
    ("TGFB3", "TGFBR2", "paracrine"), ("IL6", "IL6R", "immune"),
    ("IL6", "IL6ST", "immune"), ("IL10", "IL10RA", "immune"),
    ("IL10", "IL10RB", "immune"), ("TNF", "TNFRSF1A", "immune"),
    ("TNF", "TNFRSF1B", "immune"), ("IFNG", "IFNGR1", "immune"),
    ("IFNG", "IFNGR2", "immune"), ("IL1B", "IL1R1", "immune"),
    ("IL1A", "IL1R1", "immune"), ("CCL2", "CCR2", "chemokine"),
    ("CCL3", "CCR1", "chemokine"), ("CCL3", "CCR5", "chemokine"),
    ("CCL4", "CCR5", "chemokine"), ("CCL5", "CCR5", "chemokine"),
    ("CCL19", "CCR7", "chemokine"), ("CCL21", "CCR7", "chemokine"),
    ("CXCL12", "CXCR4", "chemokine"), ("CXCL12", "ACKR3", "chemokine"),
    ("CXCL8", "CXCR1", "chemokine"), ("CXCL8", "CXCR2", "chemokine"),
    ("CXCL9", "CXCR3", "chemokine"), ("CXCL10", "CXCR3", "chemokine"),
    ("VEGFA", "KDR", "angiogenic"), ("VEGFA", "FLT1", "angiogenic"),
    ("VEGFB", "FLT1", "angiogenic"), ("VEGFC", "FLT4", "angiogenic"),
    ("PGF", "FLT1", "angiogenic"), ("ANGPT1", "TEK", "vascular"),
    ("ANGPT2", "TEK", "vascular"), ("ANGPTL4", "SDC1", "vascular"),
    ("PDGFB", "PDGFRB", "stromal"), ("PDGFA", "PDGFRA", "stromal"),
    ("PDGFC", "PDGFRA", "stromal"), ("EGF", "EGFR", "growth"),
    ("EREG", "EGFR", "growth"), ("AREG", "EGFR", "growth"),
    ("TGFA", "EGFR", "growth"), ("FGF1", "FGFR1", "growth"),
    ("FGF2", "FGFR1", "growth"), ("FGF7", "FGFR2", "growth"),
    ("HGF", "MET", "growth"), ("IGF1", "IGF1R", "growth"),
    ("IGF2", "IGF1R", "growth"), ("INS", "INSR", "metabolic"),
    ("WNT5A", "FZD1", "morphogen"), ("WNT5A", "FZD2", "morphogen"),
    ("WNT3A", "FZD1", "morphogen"), ("WNT3A", "LRP6", "morphogen"),
    ("JAG1", "NOTCH1", "juxtacrine"), ("JAG1", "NOTCH2", "juxtacrine"),
    ("DLL1", "NOTCH1", "juxtacrine"), ("DLL4", "NOTCH1", "juxtacrine"),
    ("BMP4", "BMPR1A", "morphogen"), ("BMP4", "BMPR2", "morphogen"),
    ("BMP2", "BMPR1A", "morphogen"), ("INHBA", "ACVR2A", "morphogen"),
    ("SPP1", "CD44", "matrix"), ("SPP1", "ITGAV", "matrix"),
    ("POSTN", "ITGAV", "matrix"), ("FN1", "ITGA5", "matrix"),
    ("LAMA4", "ITGA6", "matrix"), ("COL1A1", "ITGB1", "matrix"),
    ("APP", "CD74", "neural"), ("CD22", "PTPRC", "immune"),
    ("CD40LG", "CD40", "immune"), ("FASLG", "FAS", "apoptosis"),
    ("TNFSF10", "TNFRSF10B", "apoptosis"), ("APOE", "LRP1", "neural"),
    ("APOE", "TREM2", "neural"), ("NRG1", "ERBB2", "neural"),
    ("NRG1", "ERBB4", "neural"), ("BDNF", "NTRK2", "neural"),
    ("NGF", "NTRK1", "neural"), ("GDNF", "GFRA1", "neural"),
    ("SEMA3A", "NRP1", "neural"), ("SLIT2", "ROBO1", "neural"),
    ("NCAM1", "NCAM1", "adhesion"), ("CDH2", "CDH2", "adhesion"),
    ("ESAM", "ESAM", "adhesion"), ("CDH5", "CDH5", "adhesion"),
    ("SELE", "SELL", "adhesion"), ("ICAM1", "ITGAL", "adhesion"),
    ("VCAM1", "ITGA4", "adhesion"), ("MIF", "CD74", "immune"),
    ("MIF", "CD44", "immune"), ("LGALS9", "HAVCR2", "immune"),
    ("CD47", "SIRPA", "immune"), ("SIRPA", "CD47", "immune"),
    ("TGFB1", "ITGB1", "adhesion"),
]
LR_SOURCE = (
    "Literature-curated factual ligand-receptor gene-symbol pairs authored for OmicsFlow "
    "(concept: CellPhoneDB Vento-Tormo et al. 2018 Nature 563:347-353; Ramilowski et al. 2015 "
    "Genome Biol 16:120; Kirouac et al. 2014 PLoS One 9:e104661); no third-party database file copied."
)
LR_LICENSE = "Factual curated gene-symbol list (OmicsFlow), redistributable with attribution."
CNS_MARKER_PANELS = [
    ("Excitatory_neurons", "Excitatory neurons",
     ["SLC17A7", "CAMK2A", "SATB2", "NRGN", "SNAP25"],
     "Canonical excitatory neuron markers; Tasic et al. 2018 Nature 563:72-78; Lake et al. 2016 Science 352:1586-1590."),
    ("Inhibitory_neurons", "Inhibitory neurons",
     ["GAD1", "GAD2", "SLC32A1", "DLX1", "DLX2"],
     "Canonical GABAergic inhibitory neuron markers; Tasic et al. 2018 Nature 563:72-78."),
    ("Astrocytes", "Astrocytes",
     ["GFAP", "AQP4", "ALDH1L1", "SLC1A2", "SLC1A3"],
     "Astrocyte lineage markers; Lake et al. 2016 Science 352:1586-1590; Zeisel et al. 2018 Cell 174:999-1014."),
    ("Oligodendrocytes", "Oligodendrocytes",
     ["MBP", "PLP1", "MOG", "MAG", "MOBP"],
     "Myelin-forming oligodendrocyte markers; Zeisel et al. 2018 Cell 174:999-1014."),
    ("OPC", "Oligodendrocyte precursor cells",
     ["PDGFRA", "CSPG4", "OLIG1", "OLIG2"],
     "Oligodendrocyte precursor markers; Marques et al. 2016 Science 352:1326-1329."),
    ("Microglia", "Microglia",
     ["C1QA", "C1QB", "CSF1R", "CX3CR1", "AIF1"],
     "Brain-resident myeloid/microglia markers; Zeisel et al. 2018 Cell 174:999-1014."),
    ("Endothelial", "Endothelial cells",
     ["CLDN5", "PECAM1", "VWF", "FLT1"],
     "Vascular endothelial markers; Vanlandewijck et al. 2018 Nature 554:475-480."),
    ("Pericytes_SMC", "Pericytes / smooth muscle",
     ["RGS5", "PDGFRB", "ACTA2", "MYH11"],
     "Mural cell markers; Vanlandewijck et al. 2018 Nature 554:475-480."),
    ("Ependymal", "Ependymal cells",
     ["FOXJ1", "TTR", "CFAP126", "DNAH5"],
     "Ependymal/cilia markers; Zeisel et al. 2018 Cell 174:999-1014."),
]


# --------------------------------------------------------------------------- helpers


@contextmanager
def _plate():
    """Matplotlib pyplot with the canonical omicsflow_plate theme in a fixed rc context."""
    global _RC_CACHE
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if _RC_CACHE is None:
        with plt.rc_context():
            theme.apply_rcparams(plt)
            plt.rcParams["axes.unicode_minus"] = False
            _RC_CACHE = dict(plt.rcParams)
    with plt.rc_context(_RC_CACHE):
        yield plt


_RC_CACHE: dict[str, Any] | None = None


def _r(value: Any, digits: int = 6) -> float | None:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return None
    if not np.isfinite(x):
        return None
    return round(x, digits)


def _fmt(value: Any, digits: int = 3) -> str:
    try:
        x = float(value)
    except (TypeError, ValueError):
        return "NA"
    if not np.isfinite(x):
        return "NA"
    if x != 0 and (abs(x) < 1e-3 or abs(x) >= 1e4):
        return f"{x:.{max(1, digits - 1)}e}"
    return f"{x:.{digits}f}"


def _jsonable_safe(value: Any) -> Any:
    if isinstance(value, dict):
        return {str(k): _jsonable_safe(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_jsonable_safe(v) for v in value]
    if isinstance(value, (np.integer,)):
        return int(value)
    if isinstance(value, (np.floating,)):
        value = float(value)
    if isinstance(value, float):
        return None if (math.isnan(value) or math.isinf(value)) else value
    if isinstance(value, (np.bool_,)):
        return bool(value)
    if isinstance(value, np.ndarray):
        return _jsonable_safe(value.tolist())
    if isinstance(value, Path):
        return value.as_posix()
    return value


def _write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8", newline="\n")


def _sanitize_message(text: str, package: Path, extra_paths: list[Path] | None = None) -> str:
    msg = str(text)
    for path in [package] + list(extra_paths or []):
        try:
            raw = str(Path(path).resolve())
            if raw:
                msg = msg.replace(raw, "<path>")
            msg = msg.replace(str(path), "<path>")
        except Exception:  # noqa: BLE001
            continue
    msg = re.sub(r"/[^\s\"',;:]+", "<path>", msg)
    return msg


def _bh(pvalues: Any) -> np.ndarray:
    vals = np.asarray(pvalues, dtype=float)
    out = np.full(vals.shape, np.nan, dtype=float)
    mask = np.isfinite(vals)
    m = int(mask.sum())
    if m == 0:
        return out
    v = vals[mask]
    order = np.argsort(v, kind="mergesort")
    ranked = v[order] * m / np.arange(1, m + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    tmp = np.empty(m, dtype=float)
    tmp[order] = np.clip(ranked, 0.0, 1.0)
    out[mask] = tmp
    return out


def _status_table(status: str, reason: str, **extra: Any) -> pd.DataFrame:
    row = {"status": status, "reason": reason}
    row.update(extra)
    return pd.DataFrame([row])


def _sanitize_frame(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()
    for col in out.columns:
        if pd.api.types.is_float_dtype(out[col]):
            out[col] = out[col].astype(float).replace([np.inf, -np.inf], np.nan)
        elif pd.api.types.is_object_dtype(out[col]):
            out[col] = out[col].map(
                lambda v: None if (isinstance(v, float) and (math.isnan(v) or math.isinf(v))) else v)
    return out


class _Builder:
    """Writes figures/tables under ``<level>/deep`` and records manifest entries."""

    def __init__(self, package: Path, plt: Any):
        self.package = Path(package)
        self.plt = plt
        self.figures: list[dict[str, Any]] = []
        self.tables: list[dict[str, Any]] = []
        self._figure_ids: set[str] = set()
        self._table_ids: set[str] = set()

    @staticmethod
    def _prefix(level: str) -> str:
        return level.replace("/", ".")

    def save_figure(self, fig, level: str, name: str, *, title: str, caption: str,
                    how_to: str, method: str, params: dict | None = None,
                    exploratory: bool = False) -> str:
        fid = f"{self._prefix(level)}.deep.{name}"
        if fid in self._figure_ids:
            raise ValueError(f"duplicate figure id: {fid}")
        self._figure_ids.add(fid)
        base = self.package / level / "deep" / "figures" / name
        base.parent.mkdir(parents=True, exist_ok=True)
        fig.tight_layout()
        png = base.parent / f"{name}.png"
        pdf = base.parent / f"{name}.pdf"
        dpi = int(theme.figure_spec()["dpi"])
        fig.savefig(png, dpi=dpi, facecolor="white")
        fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
        self.plt.close(fig)
        cap = caption + ("（探索性分析）" if exploratory else "")
        how = how_to + ("（探索性分析）" if exploratory else "")
        self.figures.append({
            "id": fid, "title": title, "caption": cap, "how_to": how,
            "png": png.relative_to(self.package).as_posix(),
            "pdf": pdf.relative_to(self.package).as_posix(),
            "method": method, "params": _jsonable_safe(params or {}),
        })
        return png.relative_to(self.package).as_posix()

    def write_table(self, df: pd.DataFrame, level: str, name: str, *, title: str,
                    caption: str, digits: int | None = None) -> str:
        tid = f"{self._prefix(level)}.deep.tables.{name}"
        if tid in self._table_ids:
            raise ValueError(f"duplicate table id: {tid}")
        self._table_ids.add(tid)
        if df is None:
            df = _status_table("NOT_APPLICABLE", "no data")
        if len(df) == 0:
            raise ValueError(f"refusing to write empty table: {tid}")
        frame = _sanitize_frame(df.copy())
        if digits is not None:
            for col in frame.columns:
                if pd.api.types.is_float_dtype(frame[col]):
                    frame[col] = frame[col].astype(float).round(digits)
        path = self.package / level / "deep" / "tables" / f"{name}.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False, na_rep="NA", lineterminator="\n")
        with open(path, encoding="utf-8") as handle:
            header = handle.readline().rstrip("\n").split("\t")
        columns = [c for c in header if c != ""]
        self.tables.append({
            "id": tid, "path": path.relative_to(self.package).as_posix(),
            "title": title, "caption": caption, "rows": int(len(frame)),
            "columns": columns,
        })
        return path.relative_to(self.package).as_posix()


# --------------------------------------------------------------------------- loading


def _read_tsv(path: Path) -> pd.DataFrame:
    if not path.is_file() or path.stat().st_size == 0:
        return pd.DataFrame()
    try:
        return pd.read_csv(path, sep="\t")
    except Exception:  # noqa: BLE001
        return pd.DataFrame()


def _read_json(path: Path) -> dict:
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except Exception:  # noqa: BLE001
        return {}


def _resolve_input_path(package: Path, params: dict, input_manifest: dict,
                        data_dir: str | Path | None) -> tuple[Path | None, list[Path]]:
    tries: list[Path] = []
    for candidate in (params.get("input"), input_manifest.get("input_path")):
        if candidate:
            tries.append(Path(str(candidate)))
    if data_dir is not None:
        d = Path(data_dir)
        if d.is_file():
            tries.append(d)
        elif d.is_dir():
            if (d / "spatial").is_dir() or (d / "filtered_feature_bc_matrix").exists():
                tries.append(d)
            else:
                tries.append(d)
                for p in sorted(d.glob("*.h5ad")):
                    tries.append(p)
    for base in (package.parent / "inputs", package / "inputs",
                 package.parent / "input", package / "input"):
        if base.exists():
            if (base / "spatial").is_dir():
                tries.append(base)
            for p in sorted(base.glob("*.h5ad")):
                tries.append(p)
    for cand in tries:
        try:
            if cand.exists():
                return cand, tries
        except OSError:
            continue
    return None, tries


def _load_expression(package: Path, params: dict, input_manifest: dict,
                     req_spots: list[str] | None,
                     data_dir: str | Path | None) -> dict[str, Any]:
    """Reconstruct the log-normalized expression matrix (spots × genes) matching the base run."""
    info: dict[str, Any] = {
        "available": False, "source": "unavailable", "reason": "",
        "expr": None, "genes": [], "spots": [], "raw_total": np.array([]),
        "raw_genes": np.array([]), "ribo_frac": np.array([]), "mt_frac": np.array([]),
        "gene_upper": {},
    }
    input_path, tried = _resolve_input_path(package, params, input_manifest, data_dir)
    if input_path is None:
        info["reason"] = "no readable expression input path (params/input manifest/data_dir)"
        return info
    try:
        from .io import load_spatial
        adata, _meta = load_spatial(input_path)
    except Exception as exc:  # noqa: BLE001
        info["reason"] = f"expression input could not be loaded: {type(exc).__name__}"
        return info
    spots_obs = np.asarray(adata.obs_names.astype(str))
    spot_col = None
    if "spot" in adata.obs.columns:
        spot_col = np.asarray(adata.obs["spot"].astype(str))
    if req_spots is not None and len(req_spots) > 0:
        lookup: dict[str, int] = {}
        for i, s in enumerate(spots_obs):
            lookup.setdefault(str(s), i)
        if spot_col is not None:
            for i, s in enumerate(spot_col):
                lookup.setdefault(str(s), i)
        idx = [lookup.get(str(s)) for s in req_spots]
        matched = sum(1 for v in idx if v is not None)
        if matched < max(1, int(0.5 * len(req_spots))):
            if len(req_spots) == adata.n_obs:
                idx = list(range(len(req_spots)))
            else:
                info["reason"] = (
                    f"package spots could not be aligned to expression input "
                    f"({matched}/{len(req_spots)} matched)")
                return info
        if any(v is None for v in idx):
            # keep only matched spots in package order; downstream aligns by intersection
            order = [v for v in idx if v is not None]
            keep_spots = [s for s, v in zip(req_spots, idx) if v is not None]
        else:
            order = [int(v) for v in idx]
            keep_spots = [str(s) for s in req_spots]
        adata = adata[np.asarray(order)]
    else:
        keep_spots = [str(s) for s in spots_obs]
    try:
        X = adata.X
        X = X.tocsr().astype(np.float64) if sp.issparse(X) else sp.csr_matrix(np.asarray(X, dtype=np.float64))
        raw_total = np.asarray(X.sum(axis=1)).ravel()
        raw_genes = np.diff(X.indptr) if X.nnz else np.zeros(X.shape[0])
        raw_genes = np.asarray((X > 0).sum(axis=1)).ravel()
        upper = np.array([str(g).upper() for g in adata.var_names])
        ribo_mask = np.array([u.startswith("RPL") or u.startswith("RPS") for u in upper])
        mt_mask = np.array([u.startswith("MT-") for u in upper])
        ribo_sum = np.asarray(X[:, ribo_mask].sum(axis=1)).ravel() if ribo_mask.any() else np.zeros(X.shape[0])
        mt_sum = np.asarray(X[:, mt_mask].sum(axis=1)).ravel() if mt_mask.any() else np.zeros(X.shape[0])
        ribo_frac = ribo_sum / np.maximum(raw_total, 1e-9)
        mt_frac = mt_sum / np.maximum(raw_total, 1e-9)
        min_cells = 3 if X.shape[0] >= 100 else 1
        cell_counts = np.asarray((X > 0).sum(axis=0)).ravel()
        keep_genes = cell_counts >= min_cells
        if not keep_genes.any():
            keep_genes = cell_counts > 0
        X = X[:, keep_genes].tocsr()
        genes = np.asarray([str(g) for g in adata.var_names])[keep_genes]
        row_sum = np.asarray(X.sum(axis=1)).ravel()
        scale = 1e4 / np.maximum(row_sum, 1e-9)
        X = sp.diags(scale) @ X
        X = X.tocsr()
        X.data = np.log1p(X.data)
        X.sort_indices()
    except Exception as exc:  # noqa: BLE001
        info["reason"] = f"expression normalization failed: {type(exc).__name__}"
        return info
    info.update({
        "available": True,
        "source": "reconstructed_from_input:" + (
            "h5ad" if input_path.is_file() and input_path.suffix.lower() == ".h5ad" else "visium_outs"),
        "reason": "",
        "expr": X.astype(np.float32),
        "genes": genes,
        "spots": keep_spots,
        "raw_total": raw_total,
        "raw_genes": raw_genes,
        "ribo_frac": ribo_frac,
        "mt_frac": mt_frac,
        "gene_upper": {str(g).upper(): i for i, g in enumerate(genes)},
    })
    if len(keep_spots) != (len(req_spots) if req_spots is not None else len(keep_spots)):
        info["note"] = "partial spot alignment"
    return info


def _prepare_context(package: Path, *, seed: int, alpha: float, top_n: int,
                     max_spots_plot: int, data_dir: str | Path | None) -> dict[str, Any]:
    package = Path(package)
    pkg = {
        "package": package,
        "qc": _read_tsv(package / "02.QC" / "spot_qc.tsv"),
        "hvg": _read_tsv(package / "03.Normalization" / "hvg.tsv"),
        "norm_json": _read_json(package / "03.Normalization" / "normalization.json"),
        "domains": _read_tsv(package / "04.Clustering_SpatialDomains" / "spatial_domains.tsv"),
        "res_scan": _read_tsv(package / "04.Clustering_SpatialDomains" / "resolution_scan.tsv"),
        "domain_mean": _read_tsv(package / "04.Clustering_SpatialDomains" / "domain_mean_expression.tsv"),
        "svg": _read_tsv(package / "05.SpatiallyVariableGenes" / "svg_moran.tsv"),
        "canon": _read_tsv(package / "05.SpatiallyVariableGenes" / "canonical_markers_moran.tsv"),
        "nhood": _read_tsv(package / "06.Neighborhood_CoOccurrence" / "nhood_enrichment.tsv"),
        "cooc": _read_tsv(package / "06.Neighborhood_CoOccurrence" / "co_occurrence.tsv"),
        "markers": _read_tsv(package / "07.Markers_Overlay" / "markers.tsv"),
        "markers_top": _read_tsv(package / "07.Markers_Overlay" / "markers_top.tsv"),
        "params": _read_json(package / "98.SupFile" / "params.json")
        or _read_json(package / "0.SupFile" / "params.json"),
        "summary": _read_json(package / "summary.json"),
        "qc_json": _read_json(package / "qc.json"),
        "input_manifest": _read_json(package / "01.RawData" / "input_manifest.json"),
    }
    # domain_mean_expression.tsv is genes x domains with first column as gene name
    dm = pkg["domain_mean"]
    if len(dm) and dm.columns[0] not in ("gene", "index"):
        dm = dm.set_index(dm.columns[0])
    pkg["domain_mean"] = dm
    domains = pkg["domains"]
    spots: list[str] = []
    labels = np.array([], dtype=object)
    coords = None
    has_coords = False
    domain_col = None
    if len(domains):
        for cand in ("spatial_cluster", "cluster", "domain"):
            if cand in domains.columns:
                domain_col = cand
                break
        if domain_col is not None:
            labels = domains[domain_col].astype(str).to_numpy()
        if "spot" in domains.columns:
            spots = domains["spot"].astype(str).tolist()
        elif "barcode" in domains.columns:
            spots = domains["barcode"].astype(str).tolist()
        else:
            spots = [str(i) for i in range(len(domains))]
        if "x" in domains.columns and "y" in domains.columns:
            xy = domains[["x", "y"]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
            if np.isfinite(xy).all() and len(xy):
                coords = xy
                has_coords = True
    if not spots and len(pkg["qc"]) and "spot" in pkg["qc"].columns:
        spots = pkg["qc"]["spot"].astype(str).tolist()
    pkg.update({
        "spots": spots,
        "labels": labels,
        "coords": coords,
        "has_coords": has_coords,
        "domain_col": domain_col,
        "has_domains": bool(len(domains) and domain_col is not None),
        "seed": int(seed),
        "alpha": float(alpha),
        "top_n": int(top_n),
        "max_spots_plot": int(max_spots_plot),
        "modules": {},
        "not_applicable": [],
        "analyses": {},
    })
    # expression matrix aligned to package spot order
    expr_info = _load_expression(package, pkg["params"], pkg["input_manifest"],
                                 spots if spots else None, data_dir)
    # if partial alignment, subset coords/labels/spots to aligned spots
    if expr_info["available"] and spots and list(expr_info["spots"]) != list(spots):
        aligned = list(expr_info["spots"])
        idx_map = {s: i for i, s in enumerate(spots)}
        keep_idx = [idx_map[s] for s in aligned if s in idx_map]
        if len(keep_idx) == len(aligned) and len(aligned) < len(spots):
            pkg["spots"] = aligned
            if len(labels) == len(domains):
                labels = np.asarray([labels[i] for i in keep_idx], dtype=object)
            if has_coords and coords is not None:
                coords = coords[np.asarray(keep_idx)]
            pkg["labels"] = labels
            pkg["coords"] = coords
    pkg["expr_info"] = expr_info
    pkg["has_expr"] = bool(expr_info["available"] and expr_info["expr"] is not None and len(spots) > 0)
    # derived helpers
    n = len(pkg["spots"])
    if pkg["has_expr"] and n == expr_info["expr"].shape[0]:
        req = np.asarray(pkg["spots"])
        # expression info spots are already aligned; raw metrics aligned too
        pkg["raw_total"] = np.asarray(expr_info["raw_total"], dtype=float)
        pkg["raw_genes"] = np.asarray(expr_info["raw_genes"], dtype=float)
        pkg["ribo_frac"] = np.asarray(expr_info["ribo_frac"], dtype=float)
        pkg["mt_frac_expr"] = np.asarray(expr_info["mt_frac"], dtype=float)
    else:
        pkg["has_expr"] = False if expr_info["available"] else pkg["has_expr"]
        pkg["raw_total"] = np.array([])
        pkg["raw_genes"] = np.array([])
        pkg["ribo_frac"] = np.array([])
        pkg["mt_frac_expr"] = np.array([])
    if pkg["has_expr"] and len(pkg["spots"]) != expr_info["expr"].shape[0]:
        pkg["has_expr"] = False
    # spatial graph built later on demand; cache containers
    pkg["cache"] = {}
    return pkg


def _not_applicable(ctx: dict[str, Any], module: str, reason: str, level: str | None = None) -> None:
    ctx["modules"][module] = "NOT_APPLICABLE"
    ctx["analyses"][module] = "NOT_APPLICABLE"
    item = {"analysis": module, "status": "NOT_APPLICABLE", "reason": reason}
    if level:
        item["level"] = level
    ctx["not_applicable"].append(item)


def _module_ok(ctx: dict[str, Any], module: str) -> None:
    ctx["modules"][module] = "ok"
    ctx["analyses"][module] = "ok"


# --------------------------------------------------------------------------- spatial math


def _knn_graph(coords: np.ndarray, k: int = BOUNDARY_NEIGHBORS) -> tuple[np.ndarray, sp.csr_matrix]:
    """Deterministic kNN indices (excluding self, ties broken by index) and row-normalized W."""
    coords = np.asarray(coords, dtype=float)
    n = coords.shape[0]
    k = int(max(1, min(k, max(1, n - 1))))
    if n <= 1:
        return np.zeros((n, 0), dtype=int), sp.csr_matrix((n, n))
    d = cdist(coords, coords)
    np.fill_diagonal(d, np.inf)
    idx = np.argsort(d, axis=1, kind="mergesort")[:, :k]
    rows = np.repeat(np.arange(n), k)
    cols = idx.ravel()
    data = np.ones(rows.shape[0], dtype=float) / float(k)
    W = sp.csr_matrix((data, (rows, cols)), shape=(n, n))
    return idx, W


def _graph_from_neighbors(idx: np.ndarray) -> sp.csr_matrix:
    n = idx.shape[0]
    k = idx.shape[1] if idx.ndim == 2 else 0
    if k == 0:
        return sp.csr_matrix((n, n))
    rows = np.repeat(np.arange(n), k)
    cols = np.asarray(idx, dtype=int).ravel()
    A = sp.csr_matrix((np.ones(rows.shape[0]), (rows, cols)), shape=(n, n))
    return ((A + A.T) > 0).astype(float).tocsr()


def _moran_i_vector(x: np.ndarray, W: sp.csr_matrix) -> float:
    x = np.asarray(x, dtype=float)
    n = x.shape[0]
    z = x - x.mean()
    denom = float(np.dot(z, z))
    if n <= 1 or denom <= 1e-15:
        return float("nan")
    num = float(z @ (W @ z))
    w_sum = float(W.sum())
    if w_sum <= 0:
        return float("nan")
    return float((n / w_sum) * num / denom)


def _nearest_neighbor_distances(coords: np.ndarray, idx: np.ndarray) -> np.ndarray:
    if idx.shape[1] == 0:
        return np.zeros(coords.shape[0])
    return np.linalg.norm(coords - coords[idx[:, 0]], axis=1)


def _convex_hull_area(coords: np.ndarray) -> float:
    if coords.shape[0] < 3:
        return 0.0
    try:
        return float(ConvexHull(coords).volume)
    except Exception:  # noqa: BLE001
        return 0.0


def _weights_subset(n: int, max_points: int, seed: int) -> np.ndarray:
    if n <= max_points:
        return np.arange(n)
    rng = np.random.default_rng(int(seed))
    return np.sort(rng.choice(n, size=int(max_points), replace=False))


def _scatter_xy(ax, xy: np.ndarray, values: np.ndarray | None = None, *,
                labels: np.ndarray | None = None, palette: list[str] | None = None,
                cmap=None, s: float = 8.0, vmin=None, vmax=None, alpha: float = 0.9):
    if labels is not None:
        cats = sorted(set(map(str, labels)))
        pal = palette or theme.categorical_palette()
        for i, c in enumerate(cats):
            m = np.asarray(labels, dtype=object).astype(str) == c
            ax.scatter(xy[m, 0], xy[m, 1], s=s, color=pal[i % len(pal)], linewidths=0,
                       alpha=alpha, label=c)
        return None
    if values is not None:
        sc = ax.scatter(xy[:, 0], xy[:, 1], s=s, c=np.asarray(values, dtype=float), cmap=cmap,
                        vmin=vmin, vmax=vmax, linewidths=0, alpha=alpha)
        return sc
    ax.scatter(xy[:, 0], xy[:, 1], s=s, color=theme.color("accent"), linewidths=0, alpha=alpha)
    return None


def _style_spatial_ax(ax, title: str | None = None) -> None:
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xticks([])
    ax.set_yticks([])
    if title:
        ax.set_title(title, loc="left", fontsize=9)


def _domain_order(labels: np.ndarray) -> list[str]:
    def key(s: str):
        m = re.match(r"^D(\d+)$", str(s))
        return (0, int(m.group(1)), str(s)) if m else (1, 0, str(s))
    return sorted(set(map(str, labels)), key=key)


def _expr_column(ctx: dict[str, Any], gene: str) -> np.ndarray | None:
    info = ctx["expr_info"]
    if not ctx.get("has_expr") or not info.get("available"):
        return None
    idx = info["gene_upper"].get(str(gene).upper())
    if idx is None:
        return None
    col = info["expr"][:, idx]
    return np.asarray(col.todense()).ravel() if sp.issparse(col) else np.asarray(col).ravel()


def _expr_gene_indices(ctx: dict[str, Any], genes: list[str]) -> tuple[list[int], list[str]]:
    info = ctx["expr_info"]
    idxs: list[int] = []
    found: list[str] = []
    for g in genes:
        j = info["gene_upper"].get(str(g).upper())
        if j is not None:
            idxs.append(int(j))
            found.append(str(info["genes"][int(j)]))
    return idxs, found


def _domain_mean_from_expr(ctx: dict[str, Any], gene: str) -> dict[str, float] | None:
    vals = _expr_column(ctx, gene)
    if vals is None:
        dm = ctx.get("domain_mean")
        if dm is not None and len(dm) and gene in dm.index:
            try:
                return {str(c): float(dm.loc[gene, c]) for c in dm.columns}
            except Exception:  # noqa: BLE001
                return None
        return None
    labels = ctx["labels"]
    return {str(d): float(vals[np.asarray(labels).astype(str) == str(d)].mean())
            for d in _domain_order(labels)}


def _compute_hvg_stats(ctx: dict[str, Any]) -> pd.DataFrame:
    hvg = ctx.get("hvg")
    if hvg is None or len(hvg) == 0:
        return pd.DataFrame()
    df = hvg.copy()
    gene_col = "gene" if "gene" in df.columns else df.columns[0]
    if gene_col != "gene":
        df = df.rename(columns={gene_col: "gene"})
    df["gene"] = df["gene"].astype(str)
    for col in ("means", "variances", "variances_norm", "highly_variable_rank", "n_cells_by_counts"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    if "highly_variable" in df.columns:
        df["highly_variable"] = df["highly_variable"].astype(str).str.lower().isin({"true", "1", "yes"})
    else:
        df["highly_variable"] = False
    if ctx.get("has_expr"):
        info = ctx["expr_info"]
        idxs = [info["gene_upper"].get(g.upper()) for g in df["gene"]]
        X = info["expr"]
        means = np.full(len(df), np.nan)
        variances = np.full(len(df), np.nan)
        detect = np.full(len(df), np.nan)
        present = np.array([j is not None for j in idxs])
        if present.any():
            cols = np.array([int(j) for j in idxs if j is not None])
            sub = X[:, cols]
            dense_mean = np.asarray(sub.mean(axis=0)).ravel()
            sq_mean = np.asarray(sub.multiply(sub).mean(axis=0)).ravel()
            means[present] = dense_mean
            variances[present] = np.maximum(sq_mean - dense_mean ** 2, 0.0)
            detect[present] = np.asarray((sub > 0).mean(axis=0)).ravel()
        df["mean_log_expr"] = means
        df["var_log_expr"] = variances
        df["detect_fraction"] = detect
        df["present_in_expr"] = present
    if "variances" in df.columns:
        # keep package variances; add hvg rank based on package descending/rank
        if "highly_variable_rank" not in df.columns:
            pass
    return df


# --------------------------------------------------------------------------- marker panels/genesets


def _load_panels() -> pd.DataFrame:
    rows: list[dict[str, Any]] = []
    immune_path = Path(__file__).resolve().parents[1] / "datasets" / "immune_markers.json"
    if immune_path.is_file():
        try:
            data = json.loads(immune_path.read_text(encoding="utf-8"))
            for p in data.get("panels", []):
                rows.append({
                    "panel_id": str(p.get("id", "immune")),
                    "label": str(p.get("label", p.get("id", "immune"))),
                    "group": "immune",
                    "markers": list(p.get("markers", [])),
                    "source": str(p.get("source", "")),
                    "license": str(p.get("license", "")),
                })
        except Exception:  # noqa: BLE001
            pass
    for pid, label, markers, source in CNS_MARKER_PANELS:
        rows.append({
            "panel_id": pid, "label": label, "group": "cns_vascular",
            "markers": markers, "source": source,
            "license": "Literature-curated factual gene-symbol list (OmicsFlow); no restricted matrix copied.",
        })
    return pd.DataFrame(rows)


def _parse_gmt(path: Path) -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    try:
        with open(path, encoding="utf-8", errors="replace") as handle:
            for line in handle:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 3:
                    continue
                name = parts[0].strip()
                genes = [g.strip() for g in parts[2:] if g.strip()]
                if name and genes:
                    out[name] = genes
    except Exception:  # noqa: BLE001
        return {}
    return out


def _detect_organism(ctx: dict[str, Any]) -> str:
    genes = ctx["expr_info"].get("genes") if ctx.get("has_expr") else None
    if genes is None or len(genes) == 0:
        genes = ctx.get("hvg", {}).get("gene") if ctx.get("hvg") is not None else []
    gs = [str(g) for g in list(genes)[:4000]]
    if not gs:
        return "human"
    repo = Path(__file__).resolve().parents[1] / "datasets"
    human = _parse_gmt(repo / "h.all.v2023.2.Hs.symbols.gmt")
    mouse = _parse_gmt(repo / "demo" / "mh.all.v2022.1.Mm.symbols.gmt")
    hset = set().union(*[set(v) for v in human.values()]) if human else set()
    mset = set().union(*[set(v) for v in mouse.values()]) if mouse else set()
    hs = sum(1 for g in gs if g in hset)
    ms = sum(1 for g in gs if g in mset)
    if hs == ms == 0:
        # fall back on symbol case: mostly uppercase -> human, otherwise mouse
        upper = sum(1 for g in gs if g.isupper())
        return "human" if upper / max(1, len(gs)) >= 0.5 else "mouse"
    return "human" if hs >= ms else "mouse"


def _gene_set_sources(ctx: dict[str, Any], organism: str) -> tuple[dict[str, dict[str, Any]], list[dict[str, Any]]]:
    """Available bundled + optional cache GMTs with source/licence metadata."""
    root = Path(__file__).resolve().parents[1]
    ds = root / "datasets"
    cache = Path(os.environ.get("OMICSFLOW_GENESETS_DIR", str(root.parent / ".cache" / "genesets")))
    if organism == "mouse":
        files = {
            "hallmark": ds / "demo" / "mh.all.v2022.1.Mm.symbols.gmt",
            "go:cc": ds / "m5.go.cc.v2023.2.Mm.symbols.gmt",
            "go:mf": ds / "m5.go.mf.v2023.2.Mm.symbols.gmt",
        }
    else:
        files = {
            "hallmark": ds / "h.all.v2023.2.Hs.symbols.gmt",
            "go:cc": ds / "c5.go.cc.v2023.2.Hs.symbols.gmt",
            "go:mf": ds / "c5.go.mf.v2023.2.Hs.symbols.gmt",
        }
    cache_map = {
        "human": {
            "go:bp": "c5.go.bp.v2023.2.Hs.symbols.gmt",
            "reactome": "c2.cp.reactome.v2023.2.Hs.symbols.gmt",
            "wikipathways": "c2.cp.wikipathways.v2023.2.Hs.symbols.gmt",
        },
        "mouse": {
            "go:bp": "m5.go.bp.v2023.2.Mm.symbols.gmt",
            "reactome": "m2.cp.reactome.v2023.2.Mm.symbols.gmt",
            "wikipathways": "m2.cp.wikipathways.v2023.2.Mm.symbols.gmt",
        },
    }[organism]
    for key, fname in cache_map.items():
        p = cache / fname
        if p.is_file():
            files[key] = p
    loaded: dict[str, dict[str, Any]] = {}
    status_rows: list[dict[str, Any]] = []
    collection_labels = {
        "hallmark": "MSigDB Hallmark (H), CC BY 4.0",
        "go:cc": "MSigDB C5 GO Cellular Component, CC BY 4.0",
        "go:mf": "MSigDB C5 GO Molecular Function, CC BY 4.0",
        "go:bp": "MSigDB C5 GO Biological Process, CC BY 4.0 (cache)",
        "reactome": "MSigDB C2 Reactome pathways, CC BY 4.0 (cache)",
        "wikipathways": "MSigDB C2 WikiPathways, CC BY 4.0 (cache)",
    }
    for key in ("hallmark", "go:cc", "go:mf", "go:bp", "reactome", "wikipathways"):
        p = files.get(key)
        avail = bool(p is not None and p.is_file())
        sets = _parse_gmt(p) if avail else {}
        if avail and sets:
            loaded[key] = {"sets": sets, "path": p}
        status_rows.append({
            "collection": key, "organism": organism, "available": avail,
            "n_gene_sets": len(sets), "source": collection_labels[key],
            "file": p.name if (p is not None and avail) else "",
            "bundled": bool(avail and (root / "datasets") in p.parents),
            "note": "loaded" if sets else ("cache absent on clean clone" if key in ("go:bp", "reactome", "wikipathways") else "unavailable"),
        })
    return loaded, status_rows


def _map_genesets_case(sets: dict[str, list[str]], genes_upper: dict[str, int]) -> dict[str, set[str]]:
    out: dict[str, set[str]] = {}
    for term, members in sets.items():
        hit = {str(g).upper() for g in members if str(g).upper() in genes_upper}
        if hit:
            out[term] = hit
    return out


def _robust_z(values: np.ndarray) -> np.ndarray:
    v = np.asarray(values, dtype=float)
    med = float(np.nanmedian(v))
    mad = float(np.nanmedian(np.abs(v - med))) * 1.4826
    if not np.isfinite(mad) or mad <= 0:
        sd = float(np.nanstd(v))
        mad = sd if sd > 0 else 1.0
    return (v - med) / mad


def _qc_aligned(ctx: dict[str, Any]) -> tuple[pd.DataFrame, int]:
    """Align spot_qc.tsv (saved before subsetting) to the delivery spot order when possible."""
    qc = ctx.get("qc")
    if qc is None or len(qc) == 0:
        return pd.DataFrame(), 0
    if "spot" in qc.columns:
        spot_col = "spot"
    elif "barcode" in qc.columns:
        spot_col = "barcode"
    else:
        spot_col = qc.columns[0]
    raw_n = len(qc)
    spots = ctx.get("spots") or []
    if spots and len(qc) != len(spots):
        mapping = {str(s): i for i, s in enumerate(qc[spot_col].astype(str))}
        idx = [mapping.get(str(s)) for s in spots]
        if sum(v is not None for v in idx) >= max(1, int(0.5 * len(spots))):
            keep = [v for v in idx if v is not None]
            aligned = qc.iloc[keep].reset_index(drop=True)
            return aligned, raw_n
    return qc.reset_index(drop=True), raw_n


# --------------------------------------------------------------------------- 02.QC


def _level_qc(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "02.QC"
    qc, qc_raw_n = _qc_aligned(ctx)
    coords = ctx["coords"]
    has_coords = ctx["has_coords"]
    max_pts = ctx["max_spots_plot"]
    seed = ctx["seed"]
    if qc is None or len(qc) == 0:
        _not_applicable(ctx, "qc", "02.QC/spot_qc.tsv missing or empty", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "spot_qc.tsv missing or empty"),
                      lvl, "qc_status", title="QC 状态", caption="未能读取 02.QC/spot_qc.tsv，QC 深层分析降级。")
        return
    spot_col = "spot" if "spot" in qc.columns else qc.columns[0]
    spots = qc[spot_col].astype(str).to_numpy()
    total = pd.to_numeric(qc.get("total_counts", pd.Series(np.nan, index=qc.index)), errors="coerce").to_numpy(dtype=float)
    ngenes = pd.to_numeric(qc.get("n_genes", qc.get("n_genes_by_counts", pd.Series(np.nan, index=qc.index))), errors="coerce").to_numpy(dtype=float)
    mt = pd.to_numeric(qc.get("mt_frac", pd.Series(np.nan, index=qc.index)), errors="coerce").to_numpy(dtype=float)
    pass_col = "qc_pass" if "qc_pass" in qc.columns else None
    qc_pass = pd.to_numeric(qc[pass_col], errors="coerce").fillna(0).astype(int).to_numpy() if pass_col else np.ones(len(qc), dtype=int)
    in_tissue = pd.to_numeric(qc.get("in_tissue", pd.Series(1, index=qc.index)), errors="coerce").fillna(1).astype(int).to_numpy()
    n_spots = len(qc)
    n_pass = int((qc_pass == 1).sum())
    th = ctx.get("params", {}).get("qc_thresholds") or ctx.get("qc_json", {}).get("thresholds") or {}
    th = th if isinstance(th, dict) else {}
    ribo = ctx["ribo_frac"] if ctx.get("has_expr") and len(ctx.get("ribo_frac", [])) == n_spots else None
    labels = ctx["labels"] if len(ctx["labels"]) == n_spots else np.array(["NA"] * n_spots, dtype=object)
    # summary
    rows = [
        {"metric": "n_spots_total", "value": n_spots, "note": "aligned delivery spots analysed"},
        {"metric": "n_spots_in_qc_table", "value": qc_raw_n, "note": "rows in 02.QC/spot_qc.tsv (pre-subset)"},
        {"metric": "n_spots_qc_pass", "value": n_pass, "note": "qc_pass==1"},
        {"metric": "pct_spots_qc_pass", "value": _r(100.0 * n_pass / max(1, n_spots), 4), "note": "percent"},
        {"metric": "n_spots_in_tissue", "value": int((in_tissue == 1).sum()), "note": "in_tissue==1"},
        {"metric": "mean_total_counts", "value": _r(np.nanmean(total), 4), "note": ""},
        {"metric": "median_total_counts", "value": _r(np.nanmedian(total), 4), "note": ""},
        {"metric": "mean_n_genes", "value": _r(np.nanmean(ngenes), 4), "note": ""},
        {"metric": "median_n_genes", "value": _r(np.nanmedian(ngenes), 4), "note": ""},
        {"metric": "mean_mt_frac", "value": _r(np.nanmean(mt), 6), "note": ""},
        {"metric": "max_mt_frac", "value": _r(np.nanmax(mt), 6), "note": ""},
        {"metric": "n_genes_threshold_lower", "value": _r(th.get("n_genes", {}).get("lower")), "note": "MAD threshold"},
        {"metric": "n_genes_threshold_upper", "value": _r(th.get("n_genes", {}).get("upper")), "note": "MAD threshold"},
        {"metric": "total_counts_threshold_lower", "value": _r(th.get("total_counts", {}).get("lower")), "note": "MAD threshold"},
        {"metric": "total_counts_threshold_upper", "value": _r(th.get("total_counts", {}).get("upper")), "note": "MAD threshold"},
        {"metric": "mt_frac_threshold_upper", "value": _r(th.get("mt_frac", {}).get("upper")), "note": "MAD threshold"},
        {"metric": "n_spots_with_expression_matrix", "value": int(ctx["expr_info"]["expr"].shape[0]) if ctx.get("has_expr") else 0, "note": ctx["expr_info"].get("source", "unavailable")},
    ]
    if ribo is not None:
        rows.append({"metric": "mean_ribo_frac", "value": _r(np.nanmean(ribo), 6), "note": "RPL/RPS genes / raw total"})
    b.write_table(pd.DataFrame(rows), lvl, "qc_summary", title="QC 汇总指标",
                  caption=f"QC 深层汇总：共 {n_spots} 个 spot，其中 qc_pass=1 为 {n_pass} 个（{100.0 * n_pass / max(1, n_spots):.1f}%）；"
                          f"总 counts 中位数 {np.nanmedian(total):.1f}，检出基因数中位数 {np.nanmedian(ngenes):.1f}。")
    # spot-level metrics
    spot_df = pd.DataFrame({
        "spot": spots, "total_counts": total, "n_genes": ngenes, "mt_frac": mt,
        "counts_per_gene": total / np.maximum(ngenes, 1.0), "in_tissue": in_tissue,
        "qc_pass": qc_pass, "domain": labels,
    })
    if ribo is not None:
        spot_df["ribo_frac"] = ribo
    b.write_table(spot_df, lvl, "qc_spot_metrics", title="逐 spot QC 指标表",
                  caption=f"逐 spot 汇总 {n_spots} 行：total_counts、n_genes、mt_frac、counts_per_gene、qc_pass 与所属空间域"
                          + ("，并含 RPL/RPS 核糖体基因比例 ribo_frac。" if ribo is not None else "（表达矩阵不可用，ribo_frac 未计算）。"),
                  digits=6)
    # outliers
    z_rows: dict[str, np.ndarray] = {
        "total_counts": _robust_z(total), "n_genes": _robust_z(ngenes), "mt_frac": _robust_z(mt),
        "counts_per_gene": _robust_z(spot_df["counts_per_gene"].to_numpy()),
    }
    if ribo is not None:
        z_rows["ribo_frac"] = _robust_z(ribo)
    flags = []
    max_abs_z = np.zeros(n_spots)
    for i in range(n_spots):
        reasons = []
        for name, zarr in z_rows.items():
            if np.isfinite(zarr[i]) and abs(zarr[i]) > 3.5:
                reasons.append(f"{name}_{'high' if zarr[i] > 0 else 'low'}")
        if pass_col and qc_pass[i] == 0:
            reasons.append("qc_fail")
        flags.append(";".join(reasons) if reasons else "none")
        max_abs_z[i] = max([abs(float(zarr[i])) for zarr in z_rows.values() if np.isfinite(zarr[i])] or [0.0])
    out_df = pd.DataFrame({
        "spot": spots, "domain": labels, "total_counts": total, "n_genes": ngenes, "mt_frac": mt,
        "counts_per_gene": spot_df["counts_per_gene"].to_numpy(), "qc_pass": qc_pass,
        "max_abs_robust_z": max_abs_z, "flags": flags,
    })
    if ribo is not None:
        out_df["ribo_frac"] = ribo
    for name, zarr in z_rows.items():
        out_df[f"z_{name}"] = zarr
    out_df["is_outlier"] = out_df["flags"].ne("none")
    out_df = out_df.sort_values(["is_outlier", "max_abs_robust_z"], ascending=[False, False], kind="mergesort")
    n_flag = int(out_df["is_outlier"].sum())
    out_top = out_df.head(max(20, min(n_flag, 60))).reset_index(drop=True)
    out_top.insert(0, "outlier_rank", np.arange(1, len(out_top) + 1))
    b.write_table(out_top, lvl, "qc_outliers", title="异常 spot 清单",
                  caption=f"按稳健 z 分数（median/MAD，阈值 |z|>3.5）与 qc_pass 标记异常 spot：共 {n_flag} 个被标记，"
                          f"表内列出前 {len(out_top)} 行及对应 z 分数与原因。", digits=5)
    # threshold sensitivity
    sens_rows = []
    base_in = in_tissue == 1 if (in_tissue == 0).any() else np.ones(n_spots, dtype=bool)
    ng_vals = ngenes[base_in]
    tc_vals = total[base_in]
    mt_vals = mt[base_in]
    ng_med = float(np.nanmedian(ng_vals))
    ng_mad = float(np.nanmedian(np.abs(ng_vals - ng_med))) * 1.4826 or 1.0
    tc_med = float(np.nanmedian(tc_vals))
    tc_mad = float(np.nanmedian(np.abs(tc_vals - tc_med))) * 1.4826 or 1.0
    mt_med = float(np.nanmedian(mt_vals))
    mt_mad = float(np.nanmedian(np.abs(mt_vals - mt_med))) * 1.4826 or 1.0
    for k in (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0):
        m_ng = (ng_vals >= max(20.0, ng_med - k * ng_mad)) & (ng_vals <= ng_med + k * ng_mad)
        m_tc = (tc_vals >= max(50.0, tc_med - k * tc_mad)) & (tc_vals <= tc_med + k * tc_mad)
        m_both = m_ng & m_tc
        sens_rows.append({"scenario": "mad_multiplier", "parameter": "n_genes", "value": k,
                          "n_pass": int(m_ng.sum()), "pct_pass": _r(100.0 * m_ng.mean(), 3),
                          "note": f"median={ng_med:.1f}, 1.4826*MAD={ng_mad:.1f}"})
        sens_rows.append({"scenario": "mad_multiplier", "parameter": "total_counts", "value": k,
                          "n_pass": int(m_tc.sum()), "pct_pass": _r(100.0 * m_tc.mean(), 3),
                          "note": f"median={tc_med:.1f}, 1.4826*MAD={tc_mad:.1f}"})
        sens_rows.append({"scenario": "mad_multiplier", "parameter": "n_genes_and_counts", "value": k,
                          "n_pass": int(m_both.sum()), "pct_pass": _r(100.0 * m_both.mean(), 3),
                          "note": ""})
    for cap in (0.10, 0.15, 0.20, 0.25, 0.30, 0.40):
        m_mt = mt_vals <= cap
        m_all = m_ng & m_tc & m_mt
        sens_rows.append({"scenario": "mt_cap", "parameter": "mt_frac_upper", "value": cap,
                          "n_pass": int(m_mt.sum()), "pct_pass": _r(100.0 * m_mt.mean(), 3), "note": ""})
        sens_rows.append({"scenario": "mt_cap", "parameter": "combined_3mad_and_mt", "value": cap,
                          "n_pass": int(m_all.sum()), "pct_pass": _r(100.0 * m_all.mean(), 3), "note": ""})
    sens = pd.DataFrame(sens_rows)
    b.write_table(sens, lvl, "qc_threshold_sensitivity", title="QC 阈值敏感性扫描",
                  caption=f"对 in_tissue spot（n={int(base_in.sum())}）扫描 MAD 倍数 1.0–5.0 与线粒体比例上限 0.10–0.40，"
                          f"给出不同阈值下保留 spot 数及比例；当前 3×MAD 联合 mt 阈值保留 {n_pass} 个。")
    # correlations
    corr_cols = {"total_counts": total, "n_genes": ngenes, "mt_frac": mt,
                 "counts_per_gene": spot_df["counts_per_gene"].to_numpy()}
    if ribo is not None:
        corr_cols["ribo_frac"] = ribo
    if has_coords:
        corr_cols["x"] = coords[:, 0]
        corr_cols["y"] = coords[:, 1]
    names = list(corr_cols)
    corr_rows = []
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a_v = np.asarray(corr_cols[names[i]], dtype=float)
            b_v = np.asarray(corr_cols[names[j]], dtype=float)
            m = np.isfinite(a_v) & np.isfinite(b_v)
            if m.sum() >= 3:
                pr = stats.pearsonr(a_v[m], b_v[m])
                sr = stats.spearmanr(a_v[m], b_v[m])
                corr_rows.append({"metric_a": names[i], "metric_b": names[j], "n": int(m.sum()),
                                  "pearson_r": _r(pr.statistic, 7), "pearson_p": _r(pr.pvalue, 8),
                                  "spearman_rho": _r(sr.statistic, 7), "spearman_p": _r(sr.pvalue, 8)})
    corr_df = pd.DataFrame(corr_rows)
    b.write_table(corr_df, lvl, "qc_metric_correlations", title="QC 指标相关性表",
                  caption=f"QC 指标与空间坐标的两两 Pearson/Spearman 相关性（共 {len(corr_df)} 对）；用于判断测序深度、检出基因数、线粒体比例是否相互混杂。",
                  digits=7)
    # spatial density grid
    grid_df = pd.DataFrame()
    geom_rows: list[dict[str, Any]] = []
    if has_coords:
        xy = coords
        idx, W = _knn_graph(xy, BOUNDARY_NEIGHBORS)
        nn = _nearest_neighbor_distances(xy, idx)
        bins = 18
        x_edges = np.linspace(xy[:, 0].min(), xy[:, 0].max(), bins + 1)
        y_edges = np.linspace(xy[:, 1].min(), xy[:, 1].max(), bins + 1)
        ix = np.clip(np.digitize(xy[:, 0], x_edges) - 1, 0, bins - 1)
        iy = np.clip(np.digitize(xy[:, 1], y_edges) - 1, 0, bins - 1)
        rows = []
        for gx in range(bins):
            for gy in range(bins):
                m = (ix == gx) & (iy == gy)
                if m.any():
                    rows.append({
                        "grid_x": gx, "grid_y": gy,
                        "x_center": _r(0.5 * (x_edges[gx] + x_edges[gx + 1]), 4),
                        "y_center": _r(0.5 * (y_edges[gy] + y_edges[gy + 1]), 4),
                        "n_spots": int(m.sum()), "mean_counts": _r(np.nanmean(total[m]), 3),
                        "mean_genes": _r(np.nanmean(ngenes[m]), 3), "mean_mt_frac": _r(np.nanmean(mt[m]), 5),
                    })
        grid_df = pd.DataFrame(rows)
        hull = _convex_hull_area(xy)
        bbox_area = float((xy[:, 0].max() - xy[:, 0].min()) * (xy[:, 1].max() - xy[:, 1].min()))
        density = n_spots / hull if hull > 0 else float("nan")
        nn_mean = float(np.nanmean(nn))
        expected_nn = 1.0 / (2.0 * math.sqrt(density)) if density and density > 0 else float("nan")
        geom_rows = [
            {"metric": "n_spots", "value": n_spots, "note": ""},
            {"metric": "bbox_width", "value": _r(xy[:, 0].max() - xy[:, 0].min(), 4), "note": "spatial x range"},
            {"metric": "bbox_height", "value": _r(xy[:, 1].max() - xy[:, 1].min(), 4), "note": "spatial y range"},
            {"metric": "bbox_area", "value": _r(bbox_area, 4), "note": ""},
            {"metric": "convex_hull_area", "value": _r(hull, 4), "note": ""},
            {"metric": "hull_fill_ratio", "value": _r(hull / bbox_area if bbox_area > 0 else float("nan"), 5), "note": "hull area / bbox area"},
            {"metric": "spots_per_area", "value": _r(density, 8), "note": "spots / hull area"},
            {"metric": "nearest_neighbor_mean", "value": _r(nn_mean, 4), "note": "k=1 neighbor distance"},
            {"metric": "nearest_neighbor_median", "value": _r(np.nanmedian(nn), 4), "note": ""},
            {"metric": "clark_evans_ratio", "value": _r(nn_mean / expected_nn if expected_nn and expected_nn > 0 else float("nan"), 5),
             "note": "observed / expected random-Poisson NN distance (<1 clustered)"},
            {"metric": "grid_cells_occupied", "value": int(len(grid_df)), "note": f"of {bins * bins} bins"},
        ]
    else:
        grid_df = _status_table("NOT_APPLICABLE", "spatial coordinates unavailable")
        geom_rows = [{"metric": "status", "value": "NOT_APPLICABLE", "note": "spatial coordinates unavailable"}]
    b.write_table(grid_df, lvl, "qc_spatial_density_grid", title="spot 空间密度网格表",
                  caption=f"将空间坐标等分为 18×18 网格，统计非空网格（{len(grid_df)} 个）内 spot 数与 QC 均值；用于识别组织覆盖空洞或局部过密。")
    geom_df = pd.DataFrame(geom_rows)
    b.write_table(geom_df, lvl, "qc_tissue_geometry", title="组织覆盖几何度量",
                  caption=f"基于 spot 坐标计算组织覆盖几何指标（如凸包面积、hull 填充率、最近邻距离与 Clark-Evans 比值）；"
                          f"当前 {n_spots} 个 spot，覆盖度仅作描述性度量。")
    # input metadata / H&E status
    im_files = []
    for item in ctx.get("input_manifest", {}).get("files", []) or []:
        nm = str(item.get("name", ""))
        if any(tok in nm.lower() for tok in (".png", ".jpg", ".jpeg", ".tif", ".tiff")):
            im_files.append(nm)
    meta_df = pd.DataFrame([
        {"key": "input_format", "value": str(ctx.get("input_manifest", {}).get("input_format", "")), "note": "from 01.RawData/input_manifest.json"},
        {"key": "input_n_files_listed", "value": len(ctx.get("input_manifest", {}).get("files", []) or []), "note": ""},
        {"key": "tissue_image_files_listed", "value": len(im_files), "note": "; ".join(im_files[:5])},
        {"key": "tissue_image_available", "value": bool(im_files), "note": "coordinates-only schematic used when no image is available in deep module"},
        {"key": "expression_source", "value": ctx["expr_info"].get("source", "unavailable"), "note": ctx["expr_info"].get("reason", "")},
    ])
    b.write_table(meta_df, lvl, "qc_input_metadata", title="输入与组织图像元数据核对",
                  caption=f"核对输入清单中的文件数（{len(ctx.get('input_manifest', {}).get('files', []) or [])}）与组织图像文件数（{len(im_files)}）；"
                          f"深层空间图统一使用坐标，不依赖图像文件。")
    # figures
    valid = np.isfinite(total) & np.isfinite(ngenes)
    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    m = valid & np.isfinite(mt)
    sc = ax.scatter(total[m], ngenes[m], c=mt[m], s=5, cmap=theme.continuous_cmap(), linewidths=0, alpha=0.75)
    ax.set_xlabel("Total counts / spot"); ax.set_ylabel("Detected genes / spot")
    ax.set_title("Spot QC joint view (color = mitochondrial fraction)", loc="left")
    fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="Mitochondrial fraction")
    b.save_figure(fig, lvl, "qc_counts_genes_mt_joint", title="QC 联合视图：counts、基因数与线粒体比例",
                  caption=f"在 {n_spots} 个 spot 上展示总 counts 与检出基因数，颜色映射线粒体比例（均值 {np.nanmean(mt):.4f}，最大 {np.nanmax(mt):.4f}）。",
                  how_to="沿对角线分布的 spot 通常质量一致；偏离主趋势且线粒体比例高者需结合空间位置复核。",
                  method="逐 spot 原始总 counts、检出基因数与线粒体比例散点；无阈值截断。",
                  params={"n_spots": n_spots})
    fig, axes = plt.subplots(1, 3, figsize=(10.0, 3.2))
    groups = [("QC pass", qc_pass == 1), ("QC fail", qc_pass == 0)]
    for ax, (col, vals, lab) in zip(axes, [("Total counts", total, "log10 total counts"),
                                           ("Detected genes", ngenes, "log10 detected genes"),
                                           ("Mitochondrial fraction", mt, "mitochondrial fraction")]):
        data = []
        labs = []
        for name, mask in groups:
            if mask.any():
                v = vals[mask]
                if col != "Mitochondrial fraction":
                    v = np.log10(np.maximum(v, 1.0))
                data.append(v[np.isfinite(v)])
                labs.append(f"{name} (n={int(mask.sum())})")
        if data:
            ax.boxplot(data, widths=0.5, patch_artist=True,
                       boxprops={"facecolor": theme.color("grid"), "edgecolor": theme.color("spine")},
                       medianprops={"color": theme.color("accent")})
            ax.set_xticks(range(1, len(labs) + 1)); ax.set_xticklabels(labs, fontsize=7)
        ax.set_title(col, loc="left")
        ax.set_ylabel(lab)
    fig.suptitle("QC metric distributions by pass flag", x=0.01, ha="left", fontsize=11, fontweight="bold")
    b.save_figure(fig, lvl, "qc_distribution_box", title="QC 指标分布（按通过标记分层）",
                  caption=f"比较 qc_pass=1（n={n_pass}）与 qc_pass=0（n={n_spots - n_pass}）的 log counts、log 检出基因数与线粒体比例分布。",
                  how_to="若失败组显著高于或低于通过组，说明 MAD 阈值确实切分了低质量或高线粒体 spot。",
                  method="箱线图展示各 QC 指标在二分层内的中位数与四分位距；counts/genes 取 log10。",
                  params={"n_pass": n_pass, "n_fail": n_spots - n_pass})
    fig, ax = plt.subplots(figsize=(4.8, 3.8))
    if np.isfinite(total).any() and np.isfinite(mt).any():
        m = qc_pass == 1
        ax.scatter(total[m], mt[m], s=5, color=theme.categorical(0), alpha=0.65, linewidths=0, label="qc_pass=1")
        if (~m).any():
            ax.scatter(total[~m], mt[~m], s=5, color=theme.color("accent"), alpha=0.75, linewidths=0, label="qc_pass=0")
        up = th.get("mt_frac", {}).get("upper")
        if up is not None:
            ax.axhline(float(up), color=theme.color("spine"), ls="--", lw=1.0)
        ax.set_xlabel("Total counts / spot"); ax.set_ylabel("Mitochondrial fraction")
        ax.set_title("Mitochondrial fraction vs sequencing depth", loc="left")
        ax.legend(frameon=False, fontsize=7)
    b.save_figure(fig, lvl, "qc_mt_vs_counts", title="线粒体比例与测序深度关系",
                  caption=f"按 qc_pass 分层展示 total counts 与线粒体比例；虚线为上界阈值 {th.get('mt_frac', {}).get('upper', 'NA')}。",
                  how_to="线粒体比例随深度上升时通常提示受损/低质量 spot；需结合实际组织边界解释。",
                  method="原始总 counts 对线粒体比例散点；线粒体比例 = MT- 基因 counts / 总 counts。",
                  params={"mt_upper": th.get("mt_frac", {}).get("upper")})
    if ribo is not None:
        fig, ax = plt.subplots(figsize=(4.8, 3.8))
        m = qc_pass == 1
        ax.scatter(mt[m], ribo[m], s=5, color=theme.categorical(2), alpha=0.65, linewidths=0, label="qc_pass=1")
        if (~m).any():
            ax.scatter(mt[~m], ribo[~m], s=5, color=theme.color("accent"), alpha=0.75, linewidths=0, label="qc_pass=0")
        ax.set_xlabel("Mitochondrial fraction"); ax.set_ylabel("Ribosomal fraction")
        ax.set_title("Ribosomal vs mitochondrial fraction", loc="left")
        ax.legend(frameon=False, fontsize=7)
        b.save_figure(fig, lvl, "qc_ribo_vs_mt", title="核糖体与线粒体比例对照",
                      caption=f"核糖体基因（RPL/RPS）比例均值为 {np.nanmean(ribo):.4f}，线粒体比例均值为 {np.nanmean(mt):.4f}；共 {n_spots} 个 spot。",
                      how_to="两种比例同时偏高的 spot 往往提示应激或组织处理问题；仅作 QC 辅助，不单独过滤。",
                      method="从输入表达矩阵统计 RPL*/RPS* 与 MT-* counts 占总 counts 比例后作散点。",
                      params={"n_spots": n_spots})
    if has_coords:
        idx_sub = _weights_subset(len(total), max_pts, seed)
        for stem, vals, title, cbar in [
            ("qc_spatial_total_counts", total, "Spatial distribution of total counts", "Total counts / spot"),
            ("qc_spatial_n_genes", ngenes, "Spatial distribution of detected genes", "Detected genes / spot"),
            ("qc_spatial_mt_frac", mt, "Spatial distribution of mitochondrial fraction", "Mitochondrial fraction"),
        ]:
            fig, ax = plt.subplots(figsize=(4.8, 4.2))
            v = np.asarray(vals, dtype=float)
            sc = ax.scatter(coords[idx_sub, 0], coords[idx_sub, 1], c=v[idx_sub], s=8,
                            cmap=theme.continuous_cmap(), linewidths=0, alpha=0.9)
            _style_spatial_ax(ax, title)
            fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label=cbar)
            b.save_figure(fig, lvl, stem, title=f"QC 空间图：{cbar}",
                          caption=f"在空间坐标上展示 {len(idx_sub)} 个 spot（共 {n_spots} 个）的 {cbar} 分布；"
                                  f"数值范围 {np.nanmin(v[idx_sub]):.3f}–{np.nanmax(v[idx_sub]):.3f}。",
                          how_to="观察高值或低值是否集中在组织边缘、折叠区或特定区域，以判断技术偏差与真实组织差异。",
                          method=f"按原始空间坐标绘制散点并以连续色阶映射 {cbar}；固定种子 {seed} 下最多绘 {max_pts} 个 spot。",
                          params={"n_plotted": len(idx_sub), "seed": seed})
        # outlier spatial map
        out_flag = out_df.set_index("spot").reindex(spots)["is_outlier"].fillna(False).astype(bool).to_numpy()
        fig, ax = plt.subplots(figsize=(4.8, 4.2))
        ax.scatter(coords[:, 0], coords[:, 1], s=6, color=theme.color("grid"), linewidths=0, label="QC spot")
        if out_flag.any():
            ax.scatter(coords[out_flag, 0], coords[out_flag, 1], s=20, color=theme.color("accent"),
                       linewidths=0, label=f"outlier/flag (n={int(out_flag.sum())})")
        _style_spatial_ax(ax, "Spatial locations of flagged spots")
        ax.legend(frameon=False, fontsize=7, loc="best")
        b.save_figure(fig, lvl, "qc_spatial_outliers", title="异常 spot 空间位置",
                      caption=f"灰色为全部 {n_spots} 个 spot，强调色标出 {int(out_flag.sum())} 个被稳健 z 分数或 qc_pass 标记的异常 spot。",
                      how_to="若异常 spot 聚集在组织边缘或某一侧，提示可能存在技术性切片/覆盖问题而非随机噪声。",
                      method="稳健 z 分数（median/MAD）对 total counts、n_genes、mt_frac、counts_per_gene、ribo_frac 计算，|z|>3.5 或 qc_pass=0 记为标记。",
                      params={"n_flagged": int(out_flag.sum())})
        # density map
        fig, ax = plt.subplots(figsize=(4.8, 4.2))
        hb = ax.hexbin(coords[:, 0], coords[:, 1], gridsize=28, cmap=theme.continuous_cmap(), mincnt=1)
        _style_spatial_ax(ax, "Local spot density (hexbin)")
        fig.colorbar(hb, ax=ax, fraction=0.04, pad=0.02, label="Spots per hexbin")
        b.save_figure(fig, lvl, "qc_spatial_density_hex", title="spot 局部密度六边形图",
                      caption=f"以六边形分箱统计 {n_spots} 个 spot 的局部密度；空格提示组织覆盖缺口或脱片区域。",
                      how_to="密度均匀说明采样覆盖良好；局部过密常见于组织折叠，需结合线粒体比例判断。",
                      method="28×28 网格 hexbin 计数；仅展示含 ≥1 spot 的六边形。",
                      params={"gridsize": 28})
        # geometry schematic
        fig, ax = plt.subplots(figsize=(4.8, 4.2))
        ax.scatter(coords[:, 0], coords[:, 1], s=5, color=theme.categorical(5), linewidths=0.2,
                   edgecolors="white", alpha=0.85)
        if len(coords) >= 3:
            try:
                hull = ConvexHull(coords)
                poly = coords[hull.vertices]
                ax.plot(np.r_[poly[:, 0], poly[0, 0]], np.r_[poly[:, 1], poly[0, 1]],
                        color=theme.color("accent"), lw=1.2)
            except Exception:  # noqa: BLE001
                pass
        for gx in np.linspace(coords[:, 0].min(), coords[:, 0].max(), 10):
            ax.axvline(gx, color=theme.color("grid"), lw=0.3, zorder=0)
        for gy in np.linspace(coords[:, 1].min(), coords[:, 1].max(), 10):
            ax.axhline(gy, color=theme.color("grid"), lw=0.3, zorder=0)
        _style_spatial_ax(ax, "Tissue coverage schematic and convex hull")
        b.save_figure(fig, lvl, "qc_tissue_coverage_schematic", title="组织覆盖示意与凸包",
                      caption=f"在空间坐标上绘制 {n_spots} 个 spot、凸包边界与网格；凸包面积 {_convex_hull_area(coords):.1f}，"
                              f"填充率 {_convex_hull_area(coords) / max(1e-9, (coords[:, 0].max() - coords[:, 0].min()) * (coords[:, 1].max() - coords[:, 1].min())):.3f}。",
                      how_to="查看组织轮廓是否连续、是否存在大片无 spot 区；凸包仅作覆盖示意，不代表真实组织边界。",
                      method="使用原始 spot 坐标与 ConvexHull 计算凸包面积并叠加等距网格。",
                      params={"n_spots": n_spots})
        # threshold sensitivity figure
        fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.4))
        sub = sens[sens["scenario"] == "mad_multiplier"]
        for name, lab in [("n_genes", "n_genes"), ("total_counts", "total_counts"), ("n_genes_and_counts", "combined")]:
            s = sub[sub["parameter"] == name]
            if len(s):
                axes[0].plot(s["value"], s["pct_pass"], marker="o", ms=3, lw=1.2, label=lab)
        axes[0].set_xlabel("MAD multiplier (k)"); axes[0].set_ylabel("Spots passing (%)")
        axes[0].set_title("MAD threshold sensitivity", loc="left"); axes[0].legend(frameon=False, fontsize=7)
        sub2 = sens[sens["scenario"] == "mt_cap"]
        for name, lab in [("mt_frac_upper", "mitochondrial cap only"), ("combined_3mad_and_mt", "3*MAD + mitochondria cap")]:
            s = sub2[sub2["parameter"] == name]
            if len(s):
                axes[1].plot(s["value"], s["pct_pass"], marker="o", ms=3, lw=1.2, label=lab)
        axes[1].set_xlabel("Mitochondrial fraction upper bound"); axes[1].set_ylabel("Spots passing (%)")
        axes[1].set_title("Mitochondrial cap sensitivity", loc="left"); axes[1].legend(frameon=False, fontsize=7)
        b.save_figure(fig, lvl, "qc_threshold_sensitivity_curve", title="QC 阈值敏感性曲线",
                      caption=f"左图扫描 MAD 倍数 1.0–5.0 对保留比例的影响，右图扫描线粒体比例上限 0.10–0.40；当前保留 {n_pass}/{n_spots}。",
                      how_to="曲线陡峭区间表示阈值敏感；平台区表明阈值选择稳健。",
                      method="在 in_tissue spot 上重新应用 median±k×MAD 与 mt 上限组合，统计通过比例。",
                      params={"n_in_tissue": int(base_in.sum())})
    _module_ok(ctx, "qc")


# --------------------------------------------------------------------------- 03.Normalization


def _level_norm(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "03.Normalization"
    hvg_df = _compute_hvg_stats(ctx)
    max_pts = ctx["max_spots_plot"]
    seed = ctx["seed"]
    qc, _ = _qc_aligned(ctx)
    has_expr = ctx.get("has_expr", False)
    info = ctx["expr_info"]
    n_spots = len(ctx["spots"])
    if hvg_df is None or len(hvg_df) == 0:
        _not_applicable(ctx, "normalization", "03.Normalization/hvg.tsv missing or empty", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "hvg.tsv missing or empty"),
                      lvl, "normalization_status", title="标准化状态", caption="未能读取 hvg.tsv，标准化深层分析降级。")
        return
    hv = hvg_df["highly_variable"].astype(bool)
    n_hvg = int(hv.sum())
    mean_col = "means" if "means" in hvg_df.columns else ("mean_log_expr" if "mean_log_expr" in hvg_df.columns else None)
    var_col = None
    for cand in ("variances_norm", "variances", "var_log_expr"):
        if cand in hvg_df.columns and hvg_df[cand].notna().any():
            var_col = cand
            break
    if has_expr:
        X = info["expr"]
        row_sum = np.asarray(X.sum(axis=1)).ravel()
        row_sq = np.asarray(X.multiply(X).sum(axis=1)).ravel()
        row_mean = row_sum / max(1, X.shape[1])
        row_var = np.maximum(row_sq / max(1, X.shape[1]) - row_mean ** 2, 0.0)
    else:
        row_sum = row_sq = row_mean = row_var = np.array([])
    norms = ctx.get("norm_json", {})
    summary_rows = [
        {"metric": "n_spots", "value": int(n_spots), "note": ""},
        {"metric": "n_genes", "value": int(len(hvg_df)), "note": "rows in hvg.tsv"},
        {"metric": "n_hvg", "value": n_hvg, "note": "highly_variable True"},
        {"metric": "pct_hvg", "value": _r(100.0 * n_hvg / max(1, len(hvg_df)), 3), "note": ""},
        {"metric": "method", "value": norms.get("method", "library_size_1e4_then_log1p"), "note": ""},
        {"metric": "target_sum", "value": norms.get("target_sum", 10000), "note": ""},
        {"metric": "hvg_flavor", "value": norms.get("hvg_flavor", "seurat"), "note": ""},
        {"metric": "n_top_genes_param", "value": norms.get("n_top_genes", ctx["params"].get("n_top_genes")), "note": ""},
        {"metric": "n_pcs_param", "value": norms.get("n_pcs", ctx["params"].get("n_pcs")), "note": ""},
        {"metric": "has_expression_matrix", "value": bool(has_expr), "note": info.get("source", "")},
    ]
    if has_expr:
        summary_rows += [
            {"metric": "mean_raw_total_counts", "value": _r(np.mean(ctx["raw_total"]), 3), "note": "before normalization"},
            {"metric": "mean_log_row_sum", "value": _r(np.mean(row_sum), 4), "note": "after log1p(1e4 scaling)"},
            {"metric": "mean_log_row_mean", "value": _r(np.mean(row_mean), 6), "note": ""},
            {"metric": "median_log_row_var", "value": _r(np.median(row_var), 6), "note": ""},
        ]
    b.write_table(pd.DataFrame(summary_rows), lvl, "normalization_summary", title="标准化汇总",
                  caption=f"标准化方法为 {norms.get('method', 'library_size_1e4_then_log1p')}（target_sum={norms.get('target_sum', 10000)}，"
                          f"HVG flavor={norms.get('hvg_flavor', 'seurat')}）；共 {len(hvg_df)} 个基因，其中 {n_hvg} 个高变基因（{100.0 * n_hvg / max(1, len(hvg_df)):.1f}%）。")
    diag_cols = ["gene", "means", "variances", "variances_norm", "highly_variable", "highly_variable_rank",
                 "n_cells_by_counts", "mean_log_expr", "var_log_expr", "detect_fraction", "present_in_expr"]
    diag = hvg_df[[c for c in diag_cols if c in hvg_df.columns]].copy()
    b.write_table(diag, lvl, "hvg_diagnostics", title="HVG 诊断表",
                  caption=f"逐基因记录 HVG 统计量（{len(diag)} 行）：均值、方差、高变标记/排名、检出细胞数与"
                          + ("来自表达矩阵复算的 log 均值/方差/检出比例。" if has_expr else "表达矩阵不可用，复算列标记缺失。"),
                  digits=6)
    top = hvg_df.sort_values(["highly_variable", "highly_variable_rank" if "highly_variable_rank" in hvg_df.columns else "means"],
                             ascending=[False, True], kind="mergesort")
    if var_col and var_col in top.columns:
        top = top.assign(_v=pd.to_numeric(top[var_col], errors="coerce")).sort_values(
            ["highly_variable", "_v"], ascending=[False, False], kind="mergesort").drop(columns=["_v"])
    top50 = top.head(50).reset_index(drop=True)
    top50.insert(0, "rank", np.arange(1, len(top50) + 1))
    b.write_table(top50, lvl, "top_hvg", title="Top 50 高变基因",
                  caption=f"列出排名前 {len(top50)} 的高变基因及其均值、方差与检出信息；高变基因用于 PCA 与下游空间可变基因检验。",
                  digits=6)
    # per-spot shift
    if has_expr:
        spot_shift = pd.DataFrame({
            "spot": ctx["spots"], "raw_total_counts": ctx["raw_total"], "raw_genes": ctx["raw_genes"],
            "log_row_sum": row_sum, "log_row_mean": row_mean, "log_row_var": row_var,
            "normalized_library_size": np.full(n_spots, float(norms.get("target_sum", 10000))),
        })
    else:
        qc_map = qc.set_index(qc.columns[0]).reindex(ctx["spots"]) if len(qc) else pd.DataFrame()
        raw_tot = pd.to_numeric(qc_map.get("total_counts"), errors="coerce") if "total_counts" in qc_map else pd.Series(np.nan, index=ctx["spots"])
        spot_shift = pd.DataFrame({
            "spot": ctx["spots"], "raw_total_counts": raw_tot.to_numpy(),
            "raw_genes": pd.to_numeric(qc_map.get("n_genes"), errors="coerce").to_numpy() if "n_genes" in qc_map else np.nan,
            "log_row_sum": np.nan, "log_row_mean": np.nan, "log_row_var": np.nan,
            "normalized_library_size": np.nan,
        })
        spot_shift["status"] = "EXPRESSION_UNAVAILABLE"
    b.write_table(spot_shift, lvl, "normalization_spot_shift", title="逐 spot 标准化前后指标",
                  caption=f"逐 spot 比较原始总 counts 与标准化后 log 行和/均值/方差（{n_spots} 行）"
                          + ("；标准化后行和接近目标值。" if has_expr else "；表达矩阵不可用，标准化后列为缺失并标注状态。"),
                  digits=6)
    # sensitivity by mean bin
    mean_for_bin = pd.to_numeric(hvg_df[mean_col], errors="coerce") if mean_col else pd.Series(np.nan, index=hvg_df.index)
    valid = mean_for_bin.notna()
    bins_df = pd.DataFrame()
    if valid.any():
        try:
            bins = pd.qcut(mean_for_bin[valid], q=min(10, max(2, int(valid.sum() // 5))), duplicates="drop")
            rows = []
            for bval, idxs in bins.groupby(bins, observed=True).groups.items():
                sub = hvg_df.loc[idxs]
                rows.append({
                    "mean_bin": str(bval), "n_genes": int(len(sub)),
                    "mean_expression": _r(pd.to_numeric(sub[mean_col], errors="coerce").mean(), 6),
                    "mean_variance": _r(pd.to_numeric(sub[var_col], errors="coerce").mean(), 6) if var_col else np.nan,
                    "n_hvg": int(sub["highly_variable"].sum()),
                    "frac_hvg": _r(sub["highly_variable"].mean(), 5),
                    "mean_detect_fraction": _r(sub["detect_fraction"].mean(), 5) if "detect_fraction" in sub else np.nan,
                })
            bins_df = pd.DataFrame(rows)
        except Exception:  # noqa: BLE001
            bins_df = pd.DataFrame()
    if len(bins_df) == 0:
        bins_df = _status_table("NOT_APPLICABLE", "insufficient numeric HVG mean values")
    b.write_table(bins_df, lvl, "hvg_selection_sensitivity", title="HVG 选择按表达均值分箱",
                  caption=f"按基因均值分位分箱（{len(bins_df)} 箱）统计基因数、平均方差、HVG 数量与比例，用于检查 HVG 是否过度集中于高表达或低表达基因。",
                  digits=6)
    # normalization domain stats
    labels = ctx["labels"]
    dom_rows = []
    if len(labels) == n_spots and has_expr:
        for d in _domain_order(labels):
            m = np.asarray(labels).astype(str) == d
            if m.any():
                dom_rows.append({
                    "domain": d, "n_spots": int(m.sum()),
                    "mean_raw_counts": _r(np.mean(ctx["raw_total"][m]), 3),
                    "mean_log_row_mean": _r(np.mean(row_mean[m]), 6),
                    "mean_log_row_var": _r(np.mean(row_var[m]), 6),
                    "mean_mt_frac": _r(np.nanmean(pd.to_numeric(qc.get("mt_frac"), errors="coerce").to_numpy()[m]) if len(qc) == n_spots and "mt_frac" in qc.columns else np.nan, 6),
                })
    if not dom_rows:
        dm = ctx.get("domain_mean")
        if dm is not None and len(dm):
            for c in dm.columns:
                vals = pd.to_numeric(dm[c], errors="coerce")
                dom_rows.append({"domain": str(c), "n_spots": np.nan, "mean_raw_counts": np.nan,
                                 "mean_log_row_mean": _r(vals.mean(), 6),
                                 "mean_log_row_var": _r(vals.var(), 6), "mean_mt_frac": np.nan})
        else:
            dom_rows.append({"domain": "NA", "n_spots": np.nan, "mean_raw_counts": np.nan,
                             "mean_log_row_mean": np.nan, "mean_log_row_var": np.nan, "mean_mt_frac": np.nan})
    dom_df = pd.DataFrame(dom_rows)
    b.write_table(dom_df, lvl, "normalization_domain_stats", title="各空间域标准化指标",
                  caption=f"按空间域汇总标准化后 log 表达均值/方差与原始 counts（{len(dom_df)} 个域）；用于确认域间差异不是测序深度驱动。",
                  digits=6)
    # figures
    # 1 library size hist
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.2))
    if has_expr:
        axes[0].hist(np.log10(np.maximum(ctx["raw_total"], 1.0)), bins=35, color=theme.color("grid"), edgecolor="white", linewidth=0.4)
        axes[1].hist(row_sum, bins=35, color=theme.categorical(0), edgecolor="white", linewidth=0.4)
        axes[0].set_xlabel("log10 raw total counts"); axes[1].set_xlabel("Log-normalized row sum")
    else:
        axes[0].text(0.5, 0.5, "expression matrix unavailable", ha="center", va="center")
        axes[1].axis("off")
    axes[0].set_title("Before normalization", loc="left"); axes[1].set_title("After log1p(1e4 scaling)", loc="left")
    axes[0].set_ylabel("Spots")
    b.save_figure(fig, lvl, "norm_library_hist", title="标准化前后每 spot 文库大小分布",
                  caption=f"左图为原始总 counts（log10）分布，右图为 library-size 1e4 标准化并 log1p 后的行和分布；共 {n_spots} 个 spot。",
                  how_to="标准化后行和应集中且不随测序深度大幅波动。",
                  method="原始 counts 行和 vs 标准化 log1p 行和直方图。",
                  params={"n_spots": n_spots})
    # 2 mean variance
    fig, ax = plt.subplots(figsize=(5.0, 3.8))
    if mean_col and var_col:
        mx = pd.to_numeric(hvg_df[mean_col], errors="coerce").to_numpy()
        vy = pd.to_numeric(hvg_df[var_col], errors="coerce").to_numpy()
        hv_v = hv.to_numpy()
        ok = np.isfinite(mx) & np.isfinite(vy) & (mx > 0)
        ax.scatter(mx[ok & ~hv_v], vy[ok & ~hv_v], s=5, color=theme.neutral_color(), alpha=0.4, linewidths=0, label="non-HVG")
        ax.scatter(mx[ok & hv_v], vy[ok & hv_v], s=6, color=theme.color("accent"), alpha=0.8, linewidths=0, label=f"HVG (n={n_hvg})")
        ax.set_xscale("log")
        if (vy[ok] > 0).any():
            ax.set_yscale("log")
        ax.set_xlabel(f"Gene mean ({mean_col})"); ax.set_ylabel(f"Gene variance ({var_col})")
        ax.set_title("Mean-variance relationship and HVG selection", loc="left")
        ax.legend(frameon=False, fontsize=7)
    else:
        ax.text(0.5, 0.5, "HVG mean/variance unavailable", ha="center", va="center")
    b.save_figure(fig, lvl, "norm_mean_variance_scatter", title="高变基因均值–方差关系",
                  caption=f"展示 {len(hvg_df)} 个基因的均值与方差关系（log 轴）；红色为 {n_hvg} 个高变基因。",
                  how_to="高变基因应位于同等均值下方差更高的上包络，而非仅由高表达驱动。",
                  method=f"使用 hvg.tsv 中 {mean_col} 与 {var_col} 列绘制散点。",
                  params={"n_genes": int(len(hvg_df)), "n_hvg": n_hvg})
    # 3 rank curve
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    if var_col:
        vals = pd.to_numeric(hvg_df[var_col], errors="coerce").sort_values(ascending=False).to_numpy()
        vals = vals[np.isfinite(vals)]
        if len(vals):
            ax.plot(np.arange(1, len(vals) + 1), vals, color=theme.color("accent"), lw=1.4)
            if n_hvg <= len(vals):
                ax.axvline(n_hvg, color=theme.color("spine"), ls="--", lw=1.0)
            ax.set_xlabel("Gene rank"); ax.set_ylabel(var_col)
            ax.set_title("HVG ranking curve", loc="left")
        else:
            ax.text(0.5, 0.5, "no variance values", ha="center", va="center")
    else:
        ax.text(0.5, 0.5, "no variance column", ha="center", va="center")
    b.save_figure(fig, lvl, "norm_hvg_rank_curve", title="HVG 排名曲线与截断位置",
                  caption=f"按 {var_col or 'variance'} 降序排列所有基因，虚线标出第 {n_hvg} 个高变基因的截断位置。",
                  how_to="曲线拐点附近为自然 HVG 边界；截断过早会丢失信息，过晚会纳入噪声。",
                  method="对 hvg.tsv 的方差列排序并绘制秩–值曲线。",
                  params={"n_hvg": n_hvg})
    # 4 HVG mean/detect scatter
    if "detect_fraction" in hvg_df.columns and mean_col:
        fig, ax = plt.subplots(figsize=(5.0, 3.8))
        det = pd.to_numeric(hvg_df["detect_fraction"], errors="coerce").to_numpy()
        mx = pd.to_numeric(hvg_df[mean_col], errors="coerce").to_numpy()
        hv_v = hv.to_numpy()
        ok = np.isfinite(mx) & np.isfinite(det)
        ax.scatter(mx[ok & ~hv_v], det[ok & ~hv_v], s=5, color=theme.neutral_color(), alpha=0.4, linewidths=0)
        ax.scatter(mx[ok & hv_v], det[ok & hv_v], s=6, color=theme.color("accent"), alpha=0.8, linewidths=0)
        ax.set_xscale("log")
        ax.set_xlabel(f"Gene mean ({mean_col})"); ax.set_ylabel("Detection fraction across spots")
        ax.set_title("HVG detection vs mean expression", loc="left")
        b.save_figure(fig, lvl, "norm_hvg_mean_detect_scatter", title="HVG 检出比例与均值关系",
                      caption=f"散点展示 {len(hvg_df)} 个基因的均值与检出 spot 比例；红色高变基因通常具有中等以上检出率。",
                      how_to="若高变基因集中在极低检出区，可能提示噪声；结合均值–方差图联读。",
                      method="表达矩阵复算的每基因检出比例（表达>0 的 spot 比例）对均值散点。",
                      params={"n_hvg": n_hvg})
    # 5 top HVG spatial grid
    if has_expr and len(top50):
        genes = [g for g in top50["gene"].head(6).tolist() if g.upper() in info["gene_upper"]]
        genes = genes[:6]
        if genes:
            coords = ctx["coords"] if ctx["has_coords"] else None
            if coords is not None:
                idx_sub = _weights_subset(n_spots, max_pts, seed)
                ncol = 3
                nrow = int(math.ceil(len(genes) / ncol))
                fig, axes = plt.subplots(nrow, ncol, figsize=(9.4, 3.0 * nrow), squeeze=False)
                for i, ax in enumerate(axes.flat):
                    if i >= len(genes):
                        ax.axis("off"); continue
                    vals = _expr_column(ctx, genes[i])
                    sc = ax.scatter(coords[idx_sub, 0], coords[idx_sub, 1], c=vals[idx_sub], s=6,
                                    cmap=theme.continuous_cmap(), linewidths=0, alpha=0.9)
                    _style_spatial_ax(ax, str(genes[i]))
                fig.suptitle("Spatial expression of top HVGs (log-normalized)", x=0.01, ha="left",
                             fontsize=11, fontweight="bold")
                b.save_figure(fig, lvl, "norm_top_hvg_spatial_grid", title="top HVG 空间表达网格",
                              caption=f"展示排名前 {len(genes)} 的高变基因在空间坐标上的 log-normalized 表达（最多绘制 {len(idx_sub)} 个 spot）。",
                              how_to="高变基因应呈现清晰的空间结构或区域富集，而非随机散点噪声。",
                              method="按 hvg.tsv 排序取 top HVG，在原始空间坐标上以连续色阶映射表达值。",
                              params={"genes": genes, "n_plotted": len(idx_sub)})
    # 6 domain mean expression heatmap from package table
    dm = ctx.get("domain_mean")
    if dm is not None and len(dm) and dm.shape[1] >= 1:
        vals = dm.apply(pd.to_numeric, errors="coerce")
        var_rank = vals.var(axis=1, skipna=True).sort_values(ascending=False)
        genes = [g for g in var_rank.head(25).index if g in vals.index]
        mat = vals.loc[genes].to_numpy(dtype=float)
        mu = np.nanmean(mat, axis=1, keepdims=True)
        sd = np.nanstd(mat, axis=1, keepdims=True)
        z = (mat - mu) / np.where(sd == 0, 1, sd)
        fig, ax = plt.subplots(figsize=(max(4.8, 0.55 * vals.shape[1] + 1.8), max(4.2, 0.24 * len(genes) + 1.2)))
        im = ax.imshow(z, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5, interpolation="nearest")
        ax.set_xticks(range(vals.shape[1])); ax.set_xticklabels([str(c) for c in vals.columns], rotation=45, ha="right", fontsize=7)
        ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=6)
        ax.set_title("Domain mean expression (top variable genes, z-score)", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="z-score across domains")
        b.save_figure(fig, lvl, "norm_domain_expression_heatmap", title="空间域平均表达热图（高变基因）",
                      caption=f"从 domain_mean_expression.tsv 选取域间方差最大的 {len(genes)} 个基因，展示其在 {vals.shape[1]} 个空间域的平均表达（按基因 z-score 缩放）。",
                      how_to="块状高值说明该基因在特定域富集；可与 marker 表及空间图交叉核对。",
                      method="读取交付包 domain_mean_expression.tsv，按域间方差选 top 25 基因并做行 z-score。",
                      params={"n_genes": len(genes), "n_domains": int(vals.shape[1])})
    # 7 domain boxplot of normalized expression (per spot mean of HVGs or log row mean)
    if has_expr and len(labels) == n_spots:
        cats = _domain_order(labels)
        fig, ax = plt.subplots(figsize=(max(4.8, 0.6 * len(cats) + 1.8), 3.8))
        data, labs = [], []
        for d in cats:
            m = np.asarray(labels).astype(str) == d
            if m.any():
                data.append(row_mean[m]); labs.append(f"{d}\nn={int(m.sum())}")
        if data:
            ax.boxplot(data, widths=0.55, patch_artist=True,
                       boxprops={"facecolor": theme.color("grid"), "edgecolor": theme.color("spine")},
                       medianprops={"color": theme.color("accent")})
            ax.set_xticks(range(1, len(labs) + 1)); ax.set_xticklabels(labs, fontsize=6)
        ax.set_ylabel("Per-spot mean log-normalized expression")
        ax.set_title("Normalized expression distribution across domains", loc="left")
        b.save_figure(fig, lvl, "norm_domain_expression_boxplot", title="各空间域标准化表达分布",
                      caption=f"按空间域展示每个 spot 的平均 log 表达（{len(labs)} 个域，共 {n_spots} 个 spot）；整体分布应接近时说明标准化均衡。",
                      how_to="若某域整体显著偏移，需回查该域测序深度与组织质量。",
                      method="对每个 spot 计算标准化 log 表达均值并按域绘制箱线图。",
                      params={"n_domains": len(labs)})
    # 8 normalization diagnostic scatter
    if has_expr:
        fig, axes = plt.subplots(1, 2, figsize=(9.0, 3.4))
        axes[0].scatter(ctx["raw_total"], row_mean, s=4, color=theme.categorical(0), alpha=0.5, linewidths=0)
        axes[0].set_xlabel("Raw total counts"); axes[0].set_ylabel("Per-spot mean log expression")
        axes[0].set_title("Raw depth vs normalized mean", loc="left")
        axes[1].scatter(row_mean, row_var, s=4, color=theme.categorical(2), alpha=0.5, linewidths=0)
        axes[1].set_xlabel("Per-spot mean log expression"); axes[1].set_ylabel("Per-spot variance")
        axes[1].set_title("Mean-variance per spot", loc="left")
        b.save_figure(fig, lvl, "norm_spot_shift_scatter", title="逐 spot 标准化诊断",
                      caption=f"左图展示原始总 counts 与标准化后每 spot 平均 log 表达的关联；右图展示每 spot 均值–方差关系（n={n_spots}）。",
                      how_to="若平均 log 表达随原始深度明显上升，说明标准化仍受深度影响；正常应较平稳。",
                      method="使用标准化后表达矩阵逐 spot 计算均值/方差并与原始总 counts 对照。",
                      params={"n_spots": n_spots})
    _module_ok(ctx, "normalization")


# --------------------------------------------------------------------------- shared domain/PCA helpers


def _pca_scores(ctx: dict[str, Any]) -> dict[str, Any] | None:
    if "pca_scores" in ctx["cache"]:
        return ctx["cache"]["pca_scores"]
    if not (ctx.get("has_expr") and ctx.get("has_coords")):
        ctx["cache"]["pca_scores"] = None
        return None
    info = ctx["expr_info"]
    X = info["expr"]
    n, g = X.shape
    if n < 6 or g < 2:
        ctx["cache"]["pca_scores"] = None
        return None
    hvg_df = ctx.get("hvg")
    gene_idx: list[int] = []
    if hvg_df is not None and len(hvg_df):
        gene_col = "gene" if "gene" in hvg_df.columns else hvg_df.columns[0]
        hv_genes = hvg_df[gene_col].astype(str).tolist()
        if "highly_variable" in hvg_df.columns:
            mask = hvg_df["highly_variable"].astype(str).str.lower().isin({"true", "1", "yes"}).to_numpy()
            hv_genes = [g for g, ok in zip(hv_genes, mask) if ok] or hv_genes
        for gene in hv_genes:
            j = info["gene_upper"].get(gene.upper())
            if j is not None and j not in gene_idx:
                gene_idx.append(int(j))
            if len(gene_idx) >= 600:
                break
    if len(gene_idx) < 2:
        mean = np.asarray(X.mean(axis=0)).ravel()
        sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
        var = np.maximum(sq - mean ** 2, 0.0)
        gene_idx = np.argsort(-var, kind="mergesort")[:min(600, g)].tolist()
    dense = X[:, gene_idx].toarray().astype(np.float64)
    mu = dense.mean(axis=0, keepdims=True)
    sd = dense.std(axis=0, keepdims=True)
    scaled = (dense - mu) / np.where(sd == 0, 1.0, sd)
    scaled = np.clip(scaled, -10, 10)
    from sklearn.decomposition import PCA
    ncomp = int(min(15, max(2, min(n, len(gene_idx)) - 1)))
    pca = PCA(n_components=ncomp, random_state=ctx["seed"], svd_solver="full")
    scores = pca.fit_transform(scaled)
    out = {"scores": scores, "var_ratio": pca.explained_variance_ratio_, "n_genes": len(gene_idx)}
    ctx["cache"]["pca_scores"] = out
    return out


def _spatial_smooth(ctx: dict[str, Any], P: np.ndarray) -> np.ndarray:
    coords = ctx["coords"]
    n = coords.shape[0]
    k = min(7, max(2, n - 1))
    idx, _ = _knn_graph(coords, k)
    nbrs = idx[:, 1:] if idx.shape[1] > 1 else idx
    import warnings
    out = P.copy()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        for _ in range(8):
            out = 0.6 * out + 0.4 * out[nbrs].mean(axis=1)
    return out


def _compute_k_scan(ctx: dict[str, Any]) -> pd.DataFrame:
    if "k_scan" in ctx["cache"]:
        return ctx["cache"]["k_scan"]
    labels = ctx["labels"]
    n = len(labels)
    rows: list[dict[str, Any]] = []
    pca_info = _pca_scores(ctx)
    if pca_info is not None and ctx["has_coords"] and n >= 20:
        from sklearn.cluster import KMeans
        from sklearn.metrics import adjusted_rand_score, silhouette_score
        P = _spatial_smooth(ctx, pca_info["scores"])
        idx, _ = _knn_graph(ctx["coords"], BOUNDARY_NEIGHBORS)
        base_labels = np.asarray(labels).astype(str)
        base_k = len(set(base_labels))
        ks = sorted(set(list(range(2, min(11, n))) + [base_k]))
        for k in ks:
            if k < 2 or k >= n:
                continue
            km = KMeans(n_clusters=k, n_init=5, random_state=ctx["seed"])
            pred = km.fit_predict(P)
            try:
                sil = float(silhouette_score(P, pred)) if n > k else float("nan")
            except Exception:  # noqa: BLE001
                sil = float("nan")
            nbrs = idx[:, :min(6, idx.shape[1])] if idx.shape[1] else idx
            if nbrs.shape[1] > 0:
                coherence = float(np.mean(pred[:, None] == pred[nbrs])) if pred.ndim == 1 else float("nan")
            else:
                coherence = float("nan")
            ari = float(adjusted_rand_score(base_labels, pred.astype(str))) if len(set(base_labels)) > 1 else float("nan")
            rows.append({
                "k": int(k), "method": "spatial_smoothed_pca_kmeans", "silhouette": _r(sil, 6),
                "spatial_coherence": _r(coherence, 6), "ari_vs_delivery_domains": _r(ari, 6),
                "is_delivery_k": bool(k == base_k), "n_spots": int(n),
            })
    if not rows:
        scan = ctx.get("res_scan")
        if scan is not None and len(scan) and "resolution" in scan.columns:
            for _, rec in scan.iterrows():
                nc = pd.to_numeric(rec.get("n_clusters"), errors="coerce")
                rows.append({
                    "k": int(nc) if pd.notna(nc) else 0,
                    "method": f"package_resolution_scan_r{rec.get('resolution')}",
                    "silhouette": np.nan, "spatial_coherence": np.nan,
                    "ari_vs_delivery_domains": np.nan, "is_delivery_k": False, "n_spots": int(n),
                })
        else:
            rows.append({"k": int(len(set(map(str, labels)))) if n else 0, "method": "NOT_APPLICABLE",
                         "silhouette": np.nan, "spatial_coherence": np.nan,
                         "ari_vs_delivery_domains": np.nan, "is_delivery_k": True, "n_spots": int(n)})
    df = pd.DataFrame(rows)
    ctx["cache"]["k_scan"] = df
    return df


# --------------------------------------------------------------------------- trajectory


def _trajectory_compute(ctx: dict[str, Any]) -> dict[str, Any]:
    if "trajectory" in ctx["cache"]:
        return ctx["cache"]["trajectory"]
    result: dict[str, Any] = {"available": False, "reason": "", "method": ""}
    if not ctx.get("has_coords"):
        result["reason"] = "spatial coordinates unavailable"
        ctx["cache"]["trajectory"] = result
        return result
    coords = ctx["coords"]
    n = coords.shape[0]
    labels = np.asarray(ctx["labels"]).astype(str)
    idx, W = _knn_graph(coords, BOUNDARY_NEIGHBORS)
    A_s = _graph_from_neighbors(idx)
    pca_info = _pca_scores(ctx)
    use_diffusion = False
    pt = None
    method = ""
    if pca_info is not None and n >= 12:
        try:
            from sklearn.neighbors import NearestNeighbors
            P = _spatial_smooth(ctx, pca_info["scores"])
            kk = min(11, max(3, n - 1))
            nn = NearestNeighbors(n_neighbors=kk).fit(P)
            nbr = nn.kneighbors(P, return_distance=False)[:, 1:]
            rows = np.repeat(np.arange(n), nbr.shape[1])
            cols = nbr.ravel()
            A_e = sp.csr_matrix((np.ones(rows.shape[0]), (rows, cols)), shape=(n, n))
            A_e = ((A_e + A_e.T) > 0).astype(float)
            G = (A_s + 0.5 * A_e).tocsr()
            G = G + sp.eye(n, format="csr") * 1e-6
            deg = np.asarray(G.sum(axis=1)).ravel()
            d_inv_sqrt = sp.diags(1.0 / np.sqrt(np.maximum(deg, 1e-9)))
            M = d_inv_sqrt @ G @ d_inv_sqrt
            ncomp = min(4, n - 2)
            if n <= 700:
                vals, vecs = np.linalg.eigh(M.toarray())
                order = np.argsort(vals)[::-1]
                vals = vals[order]; vecs = vecs[:, order]
            else:
                vals, vecs = eigsh(M.astype(float), k=max(2, ncomp), which="LA",
                                   v0=np.linspace(1.0, 2.0, n), maxiter=500)
                order = np.argsort(vals)[::-1]
                vals = vals[order]; vecs = vecs[:, order]
            comp = vecs[:, 1] if vecs.shape[1] >= 2 else vecs[:, 0]
            if np.nanstd(comp) > 1e-10:
                pc1 = P[:, 0] if P.shape[1] else np.arange(n)
                if np.nanstd(pc1) > 1e-12:
                    corr = float(np.corrcoef(comp, pc1)[0, 1])
                    if np.isfinite(corr) and corr < 0:
                        comp = -comp
                pt = (comp - np.nanmin(comp)) / max(1e-12, np.nanmax(comp) - np.nanmin(comp))
                use_diffusion = True
                method = ("diffusion pseudotime on combined spatial-kNN + expression-kNN graph "
                          "(first non-trivial diffusion component, sign oriented by PC1; exploratory)")
        except Exception:  # noqa: BLE001
            use_diffusion = False
    if pt is None or not np.isfinite(pt).all():
        # deterministic spatial geodesic fallback from an extreme tissue corner
        from scipy.sparse.csgraph import dijkstra
        dmat = cdist(coords, coords)
        rows = np.repeat(np.arange(n), idx.shape[1])
        cols = idx.ravel()
        w = dmat[rows, cols]
        graph = sp.csr_matrix((w, (rows, cols)), shape=(n, n))
        root = int(np.argmin(coords[:, 0] + coords[:, 1]))
        dist = dijkstra(graph, directed=False, indices=root)
        dist = np.where(np.isfinite(dist), dist, np.nanmax(dist[np.isfinite(dist)]) if np.isfinite(dist).any() else 0.0)
        pt = (dist - dist.min()) / max(1e-12, dist.max() - dist.min())
        method = ("spatial geodesic distance trajectory from tissue-corner root on 6-NN spatial graph "
                  "(fallback; expression unavailable or diffusion failed)")
    result.update({"available": True, "pseudotime": np.asarray(pt, dtype=float), "method": method,
                   "diffusion_used": bool(use_diffusion)})
    ctx["cache"]["trajectory"] = result
    return result


def _trajectory_gene_stats(ctx: dict[str, Any], pt: np.ndarray) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return (gene correlations, binned trends, status)."""
    labels = np.asarray(ctx["labels"]).astype(str)
    dom_rows = []
    for d in _domain_order(labels):
        m = labels == d
        if m.any():
            dom_rows.append({"domain": d, "n_spots": int(m.sum()),
                             "mean_pseudotime": _r(np.nanmean(pt[m]), 6),
                             "median_pseudotime": _r(np.nanmedian(pt[m]), 6),
                             "sd_pseudotime": _r(np.nanstd(pt[m]), 6)})
    domain_df = pd.DataFrame(dom_rows) if dom_rows else pd.DataFrame(
        [{"domain": "NA", "n_spots": 0, "mean_pseudotime": np.nan,
          "median_pseudotime": np.nan, "sd_pseudotime": np.nan}])
    if not ctx.get("has_expr"):
        status = _status_table("NOT_APPLICABLE", "expression matrix unavailable; gene trends not computed")
        return status, status.copy(), domain_df
    info = ctx["expr_info"]
    X = info["expr"]
    n, g = X.shape
    # choose informative genes: top SVG + markers + HVG + up to 600 variable genes
    candidates: list[int] = []
    for gene in list(ctx.get("svg", {}).get("gene", []) if ctx.get("svg") is not None else [])[:120]:
        j = info["gene_upper"].get(str(gene).upper())
        if j is not None and j not in candidates:
            candidates.append(int(j))
    for gene in list(ctx.get("hvg", {}).get("gene", []) if ctx.get("hvg") is not None else [])[:400]:
        j = info["gene_upper"].get(str(gene).upper())
        if j is not None and j not in candidates:
            candidates.append(int(j))
    if len(candidates) < min(300, g):
        mean = np.asarray(X.mean(axis=0)).ravel()
        sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
        var = np.maximum(sq - mean ** 2, 0.0)
        for j in np.argsort(-var, kind="mergesort")[:min(500, g)]:
            if int(j) not in candidates:
                candidates.append(int(j))
        candidates = candidates[:min(800, g)]
    dense = X[:, candidates].toarray().astype(np.float64)
    pt_rank = stats.rankdata(pt, method="average")
    gene_ranks = stats.rankdata(dense, axis=0, method="average")
    pt_c = pt_rank - pt_rank.mean()
    gene_c = gene_ranks - gene_ranks.mean(axis=0, keepdims=True)
    denom = np.sqrt((pt_c ** 2).sum() * (gene_c ** 2).sum(axis=0))
    rho = np.where(denom > 0, (pt_c @ gene_c) / denom, 0.0)
    n_sp = max(3, n)
    t_stat = rho * np.sqrt((n_sp - 2) / np.maximum(1e-12, 1 - rho ** 2))
    pval = 2.0 * stats.t.sf(np.abs(t_stat), df=max(1, n_sp - 2))
    corr = pd.DataFrame({
        "gene": [str(info["genes"][j]) for j in candidates],
        "spearman_rho": rho, "pvalue": pval,
    })
    corr["padj"] = _bh(corr["pvalue"].to_numpy())
    corr["direction"] = np.where(corr["spearman_rho"] >= 0, "increasing", "decreasing")
    corr["n_spots"] = int(n)
    corr = corr.sort_values(["spearman_rho"], ascending=False, key=lambda s: s.abs(), kind="mergesort")
    corr_top = corr.head(200).reset_index(drop=True)
    corr_top.insert(0, "rank", np.arange(1, len(corr_top) + 1))
    # binned trends for top 8 trend genes
    top_genes = [str(g) for g in corr.head(8)["gene"].tolist()]
    gene_to_idx = {str(info["genes"][j]): pos for pos, j in enumerate(candidates)}
    bins = np.quantile(pt, np.linspace(0, 1, 13))
    bins = np.unique(bins)
    bin_rows = []
    if len(bins) >= 3:
        for gi in range(len(bins) - 1):
            lo, hi = bins[gi], bins[gi + 1]
            if gi == len(bins) - 2:
                m = (pt >= lo) & (pt <= hi)
            else:
                m = (pt >= lo) & (pt < hi)
            if not m.any():
                continue
            for gene in top_genes:
                vals = dense[:, gene_to_idx[gene]]
                bin_rows.append({
                    "bin_index": gi + 1, "bin_low": _r(lo, 6), "bin_high": _r(hi, 6),
                    "bin_mean_pseudotime": _r(float(pt[m].mean()), 6), "gene": gene,
                    "mean_expression": _r(float(vals[m].mean()), 6), "n_spots": int(m.sum()),
                })
    bins_df = pd.DataFrame(bin_rows) if bin_rows else _status_table(
        "NOT_APPLICABLE", "pseudotime range too narrow to bin gene trends")
    return corr_top, bins_df, domain_df


# --------------------------------------------------------------------------- 04.Clustering_SpatialDomains


def _level_domains(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "04.Clustering_SpatialDomains"
    domains = ctx["domains"]
    coords = ctx["coords"]
    has_coords = ctx["has_coords"]
    labels = np.asarray(ctx["labels"]).astype(str)
    n_spots = len(labels)
    seed = ctx["seed"]
    max_pts = ctx["max_spots_plot"]
    if domains is None or len(domains) == 0 or not ctx.get("has_domains"):
        _not_applicable(ctx, "spatial_domains", "04.Clustering_SpatialDomains/spatial_domains.tsv missing or empty", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "spatial_domains.tsv missing or empty"),
                      lvl, "domain_status", title="空间域状态", caption="未能读取 spatial_domains.tsv，空间域深层分析降级。")
        return
    qc, _ = _qc_aligned(ctx)
    qc_map = qc.set_index(qc.columns[0]).reindex(ctx["spots"]) if len(qc) >= n_spots else pd.DataFrame()
    total = pd.to_numeric(qc_map.get("total_counts"), errors="coerce").to_numpy(dtype=float) if "total_counts" in qc_map else np.full(n_spots, np.nan)
    ngenes = pd.to_numeric(qc_map.get("n_genes"), errors="coerce").to_numpy(dtype=float) if "n_genes" in qc_map else np.full(n_spots, np.nan)
    mt = pd.to_numeric(qc_map.get("mt_frac"), errors="coerce").to_numpy(dtype=float) if "mt_frac" in qc_map else np.full(n_spots, np.nan)
    cats = _domain_order(labels)
    markers = ctx.get("markers")
    marker_summary = {}
    if markers is not None and len(markers) and "cluster" in markers.columns and "gene" in markers.columns:
        for c, sub in markers.groupby(markers["cluster"].astype(str), sort=True):
            top = sub.sort_values("rank" if "rank" in sub.columns else "score", ascending=True)
            marker_summary[str(c)] = (int(len(sub)), str(top["gene"].iloc[0]) if len(top) else "")
    # spatial metrics helper
    idx = None
    if has_coords:
        idx, _ = _knn_graph(coords, BOUNDARY_NEIGHBORS)
    dom_rows = []
    spatial_rows = []
    for d in cats:
        m = labels == d
        xy = coords[m] if (has_coords and coords is not None) else None
        dom_rows.append({
            "domain": d, "n_spots": int(m.sum()), "pct_spots": _r(100.0 * m.sum() / max(1, n_spots), 3),
            "centroid_x": _r(xy[:, 0].mean(), 4) if xy is not None and len(xy) else np.nan,
            "centroid_y": _r(xy[:, 1].mean(), 4) if xy is not None and len(xy) else np.nan,
            "mean_total_counts": _r(np.nanmean(total[m]), 3) if np.isfinite(total[m]).any() else np.nan,
            "mean_n_genes": _r(np.nanmean(ngenes[m]), 3) if np.isfinite(ngenes[m]).any() else np.nan,
            "mean_mt_frac": _r(np.nanmean(mt[m]), 5) if np.isfinite(mt[m]).any() else np.nan,
            "n_markers": marker_summary.get(d, (0, ""))[0],
            "top_marker": marker_summary.get(d, (0, ""))[1],
        })
        if xy is not None and len(xy):
            hull = _convex_hull_area(xy)
            bbox = float((xy[:, 0].max() - xy[:, 0].min()) * (xy[:, 1].max() - xy[:, 1].min()))
            local_idx = np.where(m)[0]
            sub_idx = idx[local_idx] if idx is not None else None
            same_frac = float(np.mean(labels[sub_idx] == d)) if sub_idx is not None and sub_idx.size else float("nan")
            boundary = float(np.mean(np.any(labels[sub_idx] != d, axis=1))) if sub_idx is not None and sub_idx.size else float("nan")
            spatial_rows.append({
                "domain": d, "n_spots": int(m.sum()), "hull_area": _r(hull, 4),
                "bbox_area": _r(bbox, 4), "fill_ratio": _r(hull / bbox if bbox > 0 else np.nan, 5),
                "same_domain_neighbor_fraction": _r(same_frac, 5),
                "expected_same_domain_fraction": _r(m.sum() / max(1, n_spots), 5),
                "boundary_spot_fraction": _r(boundary, 5),
            })
        else:
            spatial_rows.append({
                "domain": d, "n_spots": int(m.sum()), "hull_area": np.nan, "bbox_area": np.nan,
                "fill_ratio": np.nan, "same_domain_neighbor_fraction": np.nan,
                "expected_same_domain_fraction": _r(m.sum() / max(1, n_spots), 5),
                "boundary_spot_fraction": np.nan,
            })
    dom_df = pd.DataFrame(dom_rows)
    b.write_table(dom_df, lvl, "domain_summary", title="空间域组成与质心汇总",
                  caption=f"共 {len(cats)} 个空间域、{n_spots} 个 spot；最大域为 {dom_df.sort_values('n_spots', ascending=False).iloc[0]['domain']}"
                          f"（{int(dom_df.sort_values('n_spots', ascending=False).iloc[0]['n_spots'])} spot，{dom_df.sort_values('n_spots', ascending=False).iloc[0]['pct_spots']:.1f}%）。"
                          if len(dom_df) else "无空间域。")
    spatial_df = pd.DataFrame(spatial_rows)
    b.write_table(spatial_df, lvl, "domain_spatial_metrics", title="空间域形态与紧凑度度量",
                  caption=f"按域计算凸包面积、填充率、同域近邻比例与边界 spot 比例（{len(spatial_df)} 行）；"
                          f"这些是描述性空间形态指标，不代表生物学功能。", digits=6)
    # composition table
    ref_col = None
    for cand in ("layer", "expression_cluster"):
        if cand in domains.columns and domains[cand].notna().any():
            ref_col = cand
            break
    comp_rows = []
    if ref_col is not None:
        ref_vals = domains[ref_col].fillna("NA").astype(str).to_numpy()
        for d in cats:
            m = labels == d
            for ref in sorted(set(ref_vals[m])):
                n = int((m & (ref_vals == ref)).sum())
                comp_rows.append({"domain": d, "reference_type": ref_col, "category": ref,
                                  "n_spots": n, "pct_within_domain": _r(100.0 * n / max(1, m.sum()), 3)})
    if not comp_rows:
        for d in cats:
            comp_rows.append({"domain": d, "reference_type": "none", "category": "all",
                              "n_spots": int((labels == d).sum()),
                              "pct_within_domain": _r(100.0 * (labels == d).sum() / max(1, n_spots), 3)})
    comp_df = pd.DataFrame(comp_rows)
    b.write_table(comp_df, lvl, "domain_composition_by_layer", title="空间域与参考标签组成表",
                  caption=f"将空间域与 {ref_col or '无参考标签'} 做交叉汇总（{len(comp_df)} 行），给出每域内各参考类别 spot 数及占比。")
    # adjacency / contacts
    nhood = ctx.get("nhood")
    lookup_nhood = {}
    if nhood is not None and len(nhood) and {"source", "target"}.issubset(nhood.columns):
        for _, rec in nhood.iterrows():
            lookup_nhood[(str(rec["source"]), str(rec["target"]))] = (
                float(rec.get("zscore", np.nan)) if pd.notna(rec.get("zscore", np.nan)) else np.nan,
                int(rec.get("count", 0)) if pd.notna(rec.get("count", 0)) else 0)
    contact_rows = []
    mat_contacts = np.zeros((len(cats), len(cats)), dtype=float)
    mat_z = np.full((len(cats), len(cats)), np.nan, dtype=float)
    if has_coords and idx is not None:
        cidx = {c: i for i, c in enumerate(cats)}
        for i in range(n_spots):
            s = cidx.get(labels[i], 0)
            for j in idx[i]:
                t = cidx.get(labels[j], 0)
                mat_contacts[s, t] += 1.0
        # symmetrize undirected contact pairs for reporting
        expected_total = n_spots * idx.shape[1] if idx.shape[1] else 0.0
        for a_i, sa in enumerate(cats):
            for b_i, tb in enumerate(cats):
                obs = float(mat_contacts[a_i, b_i])
                expected = (labels == sa).sum() * (labels == tb).sum() / max(1, n_spots)
                expected_contacts = expected * (idx.shape[1] / max(1, n_spots)) if idx.shape[1] else 0.0
                pz, pc = lookup_nhood.get((sa, tb), (np.nan, 0))
                contact_rows.append({
                    "source": sa, "target": tb, "contacts": int(obs),
                    "expected_contacts": _r(expected_contacts, 3),
                    "enrichment_ratio": _r(obs / expected_contacts if expected_contacts > 0 else np.nan, 5),
                    "package_zscore": _r(pz, 6) if pd.notna(pz) else np.nan,
                    "package_count": pc, "is_self": bool(sa == tb),
                })
                mat_z[a_i, b_i] = pz if pd.notna(pz) else (obs / expected_contacts if expected_contacts > 0 else 0.0)
    else:
        for sa in cats:
            for tb in cats:
                pz, pc = lookup_nhood.get((sa, tb), (np.nan, 0))
                contact_rows.append({
                    "source": sa, "target": tb, "contacts": np.nan, "expected_contacts": np.nan,
                    "enrichment_ratio": np.nan, "package_zscore": _r(pz, 6) if pd.notna(pz) else np.nan,
                    "package_count": pc, "is_self": bool(sa == tb),
                })
                mat_z[cats.index(sa), cats.index(tb)] = pz if pd.notna(pz) else 0.0
    adj_df = pd.DataFrame(contact_rows)
    b.write_table(adj_df, lvl, "domain_adjacency", title="空间域邻接与接触矩阵",
                  caption=f"按 6 近邻空间图统计 {len(cats)} 个域两两接触次数、期望接触数与富集比，并合并交付包 nhood_enrichment 的 z-score；共 {len(adj_df)} 行。",
                  digits=5)
    # centroid distances
    centroids = np.array([[dom_df.loc[dom_df["domain"] == d, "centroid_x"].iloc[0],
                           dom_df.loc[dom_df["domain"] == d, "centroid_y"].iloc[0]] for d in cats], dtype=float)
    dist_rows = []
    for i, a_d in enumerate(cats):
        for j in range(i + 1, len(cats)):
            b_d = cats[j]
            if np.isfinite(centroids[i]).all() and np.isfinite(centroids[j]).all():
                dist = float(np.linalg.norm(centroids[i] - centroids[j]))
            else:
                dist = float("nan")
            dist_rows.append({"domain_a": a_d, "domain_b": b_d, "centroid_distance": _r(dist, 4)})
    if not dist_rows:
        dist_rows.append({"domain_a": "NA", "domain_b": "NA", "centroid_distance": float("nan")})
    dist_df = pd.DataFrame(dist_rows)
    b.write_table(dist_df, lvl, "domain_centroid_distances", title="空间域质心距离表",
                  caption=f"两两空间域质心的欧氏距离（{len(dist_df)} 对）；结合接触矩阵判断空间邻近但转录不同的域。")
    # k scan
    kscan = _compute_k_scan(ctx)
    b.write_table(kscan, lvl, "domain_k_scan_stability", title="空间聚类 K 扫描与稳定性",
                  caption=f"在空间平滑 PCA 上运行 KMeans（K 范围 2–10 及交付 K={len(cats)}），记录轮廓系数、空间同域邻接比例与对交付域标签的 ARI；共 {len(kscan)} 行。",
                  digits=6)
    # qc association
    assoc_rows = []
    metric_map = {"total_counts": total, "n_genes": ngenes, "mt_frac": mt}
    if ctx.get("has_expr") and len(ctx.get("ribo_frac", [])) == n_spots:
        metric_map["ribo_frac"] = ctx["ribo_frac"]
    for name, vals in metric_map.items():
        groups = [vals[labels == d][np.isfinite(vals[labels == d])] for d in cats]
        groups = [g for g in groups if len(g) >= 2]
        if len(groups) >= 2:
            try:
                stat_res = stats.kruskal(*groups)
                assoc_rows.append({"metric": name, "test": "kruskal_wallis", "statistic": _r(stat_res.statistic, 6),
                                   "pvalue": _r(stat_res.pvalue, 10), "n_domains": len(groups),
                                   "n_spots": int(sum(len(g) for g in groups))})
            except Exception:  # noqa: BLE001
                assoc_rows.append({"metric": name, "test": "kruskal_wallis", "statistic": np.nan,
                                   "pvalue": np.nan, "n_domains": len(groups), "n_spots": int(sum(len(g) for g in groups))})
    if not assoc_rows:
        assoc_rows.append({"metric": "NA", "test": "NOT_APPLICABLE", "statistic": np.nan,
                           "pvalue": np.nan, "n_domains": 0, "n_spots": 0})
    assoc_df = pd.DataFrame(assoc_rows)
    assoc_df["padj"] = _bh(assoc_df["pvalue"].to_numpy())
    b.write_table(assoc_df, lvl, "domain_qc_association", title="空间域与 QC 指标关联检验",
                  caption=f"Kruskal–Wallis 检验比较各空间域的 total counts、检出基因数、线粒体比例"
                          + ("与核糖体比例" if "ribo_frac" in metric_map else "")
                          + f"（{len(assoc_df)} 项指标），BH 校正；p 小提示域间存在技术指标差异，需谨慎解释。",
                  digits=8)
    # domain marker summary table (in 04) built from markers top
    if markers is not None and len(markers):
        msum_rows = []
        for d in cats:
            sub = markers[markers["cluster"].astype(str) == d].copy()
            if len(sub):
                sub["padj"] = pd.to_numeric(sub.get("padj"), errors="coerce")
                sub["rank"] = pd.to_numeric(sub.get("rank"), errors="coerce")
                sig = sub[sub["padj"] < ctx["alpha"]] if "padj" in sub.columns else sub.iloc[0:0]
                top = sub.sort_values("rank", kind="mergesort").iloc[0]
                msum_rows.append({
                    "domain": d, "n_markers_total": int(len(sub)), "n_markers_significant": int(len(sig)),
                    "top_gene": str(top["gene"]), "top_rank": int(top["rank"]) if pd.notna(top["rank"]) else 0,
                    "top_score": _r(top.get("score"), 4), "top_logfoldchange": _r(top.get("logfoldchange"), 4),
                    "top_padj": _r(top.get("padj"), 8),
                })
        if msum_rows:
            b.write_table(pd.DataFrame(msum_rows), lvl, "domain_marker_summary", title="各空间域 marker 数量与首位基因",
                          caption=f"汇总每个空间域可用 marker 行数、显著（padj<{ctx['alpha']}）行数与排名第一的 marker 基因。")
    # figures
    pal = theme.categorical_palette()
    if has_coords:
        idx_sub = _weights_subset(n_spots, max_pts, seed)
        xys = coords[idx_sub]
        labs = labels[idx_sub]
        # palette A
        fig, ax = plt.subplots(figsize=(5.2, 4.4))
        for i, d in enumerate(cats):
            m = labs == d
            ax.scatter(xys[m, 0], xys[m, 1], s=8, color=pal[i % len(pal)], linewidths=0,
                       alpha=0.9, label=f"{d} (n={int((labels==d).sum())})")
        _style_spatial_ax(ax, "Spatial domains on tissue coordinates")
        ax.legend(title="domain", fontsize=6, title_fontsize=7, frameon=False, loc="best",
                  ncol=2 if len(cats) > 8 else 1)
        b.save_figure(fig, lvl, "domain_spatial_map_a", title="空间域空间分布（主色板）",
                      caption=f"按空间感知聚类标签为 {len(cats)} 个空间域着色（最多绘制 {len(idx_sub)}/{n_spots} 个 spot）；仅展示计算输出。",
                      how_to="同色 spot 应形成连续区域；边界清晰度需结合 marker 与组织结构判断。",
                      method="使用 spatial_domains.tsv 的 x/y 坐标与 spatial_cluster 标签绘制分类散点。",
                      params={"n_domains": len(cats), "n_plotted": len(idx_sub)})
        # palette B: different marker shapes & centroid labels
        fig, ax = plt.subplots(figsize=(5.2, 4.4))
        markers_symbols = ["o", "s", "^", "D", "v", "P", "X", "*"]
        for i, d in enumerate(cats):
            m = labels == d
            ax.scatter(coords[m, 0], coords[m, 1], s=7,
                       color=pal[(i + 3) % len(pal)], marker=markers_symbols[i % len(markers_symbols)],
                       linewidths=0, alpha=0.85)
            if np.isfinite(centroids[i]).all():
                ax.text(centroids[i, 0], centroids[i, 1], d, fontsize=7, fontweight="bold",
                        ha="center", va="center", color=theme.color("ink"))
        _style_spatial_ax(ax, "Spatial domains with centroid labels (shape-encoded)")
        b.save_figure(fig, lvl, "domain_spatial_map_b", title="空间域空间分布（形状编码与质心标注）",
                      caption=f"第二视角：用不同点形状与偏移色板重新编码 {len(cats)} 个域，并标注各域质心坐标；用于色觉障碍冗余阅读。",
                      how_to="核对质心位置是否落在对应域的几何中心，边界附近是否存在混合 spot。",
                      method="空间坐标散点，颜色与 marker 形状双重编码域标签，质心取域内 spot 坐标均值。",
                      params={"n_domains": len(cats)})
        # small multiples
        show_cats = sorted(cats, key=lambda d: -int((labels == d).sum()))[:12]
        ncol = 3
        nrow = int(math.ceil(len(show_cats) / ncol))
        fig, axes = plt.subplots(nrow, ncol, figsize=(9.2, 2.8 * nrow), squeeze=False)
        for i, ax in enumerate(axes.flat):
            if i >= len(show_cats):
                ax.axis("off"); continue
            d = show_cats[i]
            m = labels == d
            ax.scatter(coords[:, 0], coords[:, 1], s=3, color=theme.color("grid"), linewidths=0)
            ax.scatter(coords[m, 0], coords[m, 1], s=7, color=pal[cats.index(d) % len(pal)], linewidths=0)
            _style_spatial_ax(ax, f"{d} (n={int(m.sum())})")
        fig.suptitle("Per-domain spatial small multiples", x=0.01, ha="left", fontsize=11, fontweight="bold")
        b.save_figure(fig, lvl, "domain_spatial_small_multiples", title="空间域逐域小图（small multiples）",
                      caption=f"逐域高亮展示前 {len(show_cats)} 个域（按 spot 数排序）在组织坐标上的位置，灰点为其他域。",
                      how_to="适合观察小域是否被大域包围、是否呈带状或岛状分布。",
                      method="每个面板重新绘制全部 spot 坐标，目标域使用类别色高亮。",
                      params={"n_domains_shown": len(show_cats)})
    # size bar
    fig, ax = plt.subplots(figsize=(max(4.8, 0.45 * len(cats) + 1.6), 3.4))
    ax.bar(range(len(cats)), dom_df["n_spots"].to_numpy(), color=pal[0], width=0.7)
    ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("Spots"); ax.set_title("Spots per spatial domain", loc="left")
    b.save_figure(fig, lvl, "domain_size_bar", title="空间域 spot 数量",
                  caption=f"各空间域 spot 数（共 {n_spots} 个）；最大域 {dom_df.sort_values('n_spots', ascending=False).iloc[0]['domain']} 占 {dom_df.sort_values('n_spots', ascending=False).iloc[0]['pct_spots']:.1f}%。",
                  how_to="关注极小域（可能由少量离群 spot 构成）与极大域是否被过度合并。",
                  method="按 delivery 空间域标签计数。",
                  params={"n_domains": len(cats)})
    # composition stacked / heatmap
    if ref_col is not None:
        ctab = pd.crosstab(pd.Series(labels, name="domain"), pd.Series(domains[ref_col].fillna("NA").astype(str).to_numpy(), name=ref_col))
    else:
        ctab = pd.DataFrame({d: [int((labels == d).sum())] for d in cats}, index=["spots"])
    fig, ax = plt.subplots(figsize=(max(5.2, 0.45 * len(ctab.columns) + 1.8), 3.8))
    bottom = np.zeros(len(ctab.index))
    for j, col in enumerate(ctab.columns):
        vals = ctab[col].to_numpy(dtype=float)
        tot = np.maximum(ctab.sum(axis=1).to_numpy(dtype=float), 1.0)
        frac = 100.0 * vals / tot
        ax.bar(range(len(ctab.index)), frac, bottom=bottom, color=pal[j % len(pal)], width=0.7,
               label=str(col))
        bottom += frac
    ax.set_xticks(range(len(ctab.index))); ax.set_xticklabels(ctab.index, rotation=45, ha="right", fontsize=7)
    ax.set_ylabel("Composition within domain (%)"); ax.set_title(f"Domain composition by {ref_col or 'count'}", loc="left")
    if len(ctab.columns) <= 12:
        ax.legend(fontsize=6, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    b.save_figure(fig, lvl, "domain_composition_stacked", title="空间域组成堆叠图",
                  caption=f"按 {ref_col or '域自身计数'} 展示每个空间域内部的类别构成百分比（{len(ctab.columns)} 个类别）。",
                  how_to="观察各域是否由单一参考类别主导，或存在跨层混合。",
                  method=f"交叉表 {ref_col or 'domain'} × 空间域后按行归一化为百分比。",
                  params={"reference_type": ref_col or "none"})
    if has_coords:
        # centroid/hull map
        fig, ax = plt.subplots(figsize=(5.2, 4.4))
        for i, d in enumerate(cats):
            m = labels == d
            xy = coords[m]
            ax.scatter(xy[:, 0], xy[:, 1], s=5, color=pal[i % len(pal)], alpha=0.55, linewidths=0)
            if len(xy) >= 3:
                try:
                    hull = ConvexHull(xy)
                    poly = xy[hull.vertices]
                    ax.plot(np.r_[poly[:, 0], poly[0, 0]], np.r_[poly[:, 1], poly[0, 1]],
                            color=pal[i % len(pal)], lw=1.0)
                except Exception:  # noqa: BLE001
                    pass
            if np.isfinite(centroids[i]).all():
                ax.scatter([centroids[i, 0]], [centroids[i, 1]], s=42, color=theme.color("ink"),
                           marker="X", linewidths=0.3, edgecolors="white")
                ax.text(centroids[i, 0], centroids[i, 1], f" {d}", fontsize=7, color=theme.color("ink"))
        _style_spatial_ax(ax, "Domain centroids and convex hulls")
        b.save_figure(fig, lvl, "domain_centroid_hull_map", title="空间域凸包与质心图",
                      caption=f"为 {len(cats)} 个空间域绘制凸包轮廓（≥3 spot）并标记质心（黑色 X）；用于直观比较域的空间延展与紧密度。",
                      how_to="凸包交织严重说明域空间重叠；孤立的凸包提示独立组织区域。",
                      method="对每个域的 spot 坐标计算 ConvexHull 边界与坐标均值质心。",
                      params={"n_domains": len(cats)})
        # adjacency heatmap using package zscore or enrichment ratio
        zmat = mat_z.copy()
        fig, ax = plt.subplots(figsize=(max(4.8, 0.42 * len(cats) + 1.8), max(4.2, 0.42 * len(cats) + 1.4)))
        finite = zmat[np.isfinite(zmat)]
        vmax = max(3.0, float(np.max(np.abs(finite))) if finite.size else 3.0)
        im = ax.imshow(np.nan_to_num(zmat, nan=0.0), cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax)
        ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, rotation=90, fontsize=6)
        ax.set_yticks(range(len(cats))); ax.set_yticklabels(cats, fontsize=6)
        ax.set_title("Domain adjacency / neighbourhood enrichment", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="z-score / enrichment")
        b.save_figure(fig, lvl, "domain_adjacency_heatmap", title="空间域邻接富集热图",
                      caption=f"展示 {len(cats)} 个域两两邻接富集 z-score（交付包 nhood_enrichment；不可用时回退为接触富集比）。",
                      how_to="对角线高表示同域自聚集；非对角高值表示两个域倾向相邻并形成界面。",
                      method="读取 nhood_enrichment.tsv 的 source/target/zscore 并组成方阵；缺失值填 0 绘制。",
                      params={"n_domains": len(cats)})
    # k scan figure
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    if "k" in kscan.columns and kscan["silhouette"].notna().any():
        ax.plot(kscan["k"], kscan["silhouette"], marker="o", ms=3, lw=1.2, color=theme.categorical(0), label="silhouette")
        ax.set_xlabel("Number of spatial domains (K)"); ax.set_ylabel("Silhouette score")
        ax2 = ax.twinx()
        ax2.plot(kscan["k"], kscan["spatial_coherence"], marker="s", ms=3, lw=1.2, color=theme.color("accent"), label="spatial coherence")
        ax2.set_ylabel("Same-domain neighbour fraction")
        lines = ax.get_lines() + ax2.get_lines()
        ax.legend(lines, [l.get_label() for l in lines], frameon=False, fontsize=7)
        ax.set_title("K sweep: silhouette and spatial coherence", loc="left")
    else:
        sub = kscan.copy()
        ax.plot(sub["k"], np.arange(1, len(sub) + 1), marker="o", ms=3)
        ax.set_xlabel("Clusters"); ax.set_ylabel("Scan order")
        ax.set_title("Package resolution scan (stability metrics unavailable)", loc="left")
    b.save_figure(fig, lvl, "domain_k_sweep_metrics", title="空间聚类 K 扫描指标",
                  caption=f"在 K=2–10 与交付 K={len(cats)} 上展示轮廓系数和空间同域近邻比例（{len(kscan)} 个 K 值）；平台区表示稳定 K 范围。",
                  how_to="轮廓系数衡量表达分离，空间一致性衡量空间连续；两者同时较高的 K 更稳健。",
                  method="HVG PCA 经 8 轮空间近邻平滑后 KMeans，计算轮廓系数与 6-NN 同域比例。",
                  params={"n_k": int(len(kscan))})
    # stability ARI figure
    fig, ax = plt.subplots(figsize=(5.4, 3.4))
    if kscan["ari_vs_delivery_domains"].notna().any():
        valid_k = kscan.dropna(subset=["ari_vs_delivery_domains"])
        ax.plot(valid_k["k"], valid_k["ari_vs_delivery_domains"], marker="o", ms=3,
                color=theme.categorical(2), lw=1.2)
        base_rows = kscan[kscan["is_delivery_k"].astype(bool)]
        if len(base_rows):
            ax.axvline(float(base_rows["k"].iloc[0]), color=theme.color("spine"), ls="--", lw=1.0)
        ax.set_ylim(-0.05, 1.05)
        ax.set_xlabel("K"); ax.set_ylabel("ARI vs delivery domains")
        ax.set_title("Stability of domain partitions across K", loc="left")
    else:
        scan = ctx.get("res_scan")
        if scan is not None and len(scan) and "resolution" in scan.columns:
            ax.plot(scan["resolution"], scan["n_clusters"], marker="o", ms=3)
            ax.set_xlabel("Leiden resolution"); ax.set_ylabel("Clusters")
            ax.set_title("Package Leiden resolution scan", loc="left")
        else:
            ax.text(0.5, 0.5, "stability data unavailable", ha="center", va="center")
    b.save_figure(fig, lvl, "domain_stability_ari_curve", title="空间域划分稳定性（ARI 随 K 变化）",
                  caption=f"以交付的 {len(cats)} 个空间域为参考，展示不同 K 划分的调整兰德指数 ARI；虚线标出交付 K 的位置（若可用）。",
                  how_to="ARI 在交付 K 附近应接近 1；随 K 变化平滑说明划分连续演化而非突变。",
                  method="对每个 K 的 KMeans 标签与交付 spatial_cluster 计算 ARI；无表达矩阵时展示交付包分辨率扫描。",
                  params={"n_domains": len(cats)})
    # qc boxplots
    if np.isfinite(total).any():
        fig, axes = plt.subplots(1, 3, figsize=(10.4, 3.4))
        for ax, (name, vals, ylab) in zip(axes, [
            ("Total counts", total, "Total counts / spot"),
            ("Detected genes", ngenes, "Detected genes / spot"),
            ("Mitochondrial fraction", mt, "Mitochondrial fraction"),
        ]):
            data = [vals[labels == d][np.isfinite(vals[labels == d])] for d in cats]
            if any(len(x) for x in data):
                axes_pos = [i + 1 for i, x in enumerate(data) if len(x)]
                bp = ax.boxplot([x for x in data if len(x)], widths=0.55, patch_artist=True,
                                boxprops={"facecolor": theme.color("grid"), "edgecolor": theme.color("spine")},
                                medianprops={"color": theme.color("accent")})
                ax.set_xticks(range(1, len(axes_pos) + 1))
                ax.set_xticklabels([cats[i - 1] for i in axes_pos], rotation=60, fontsize=6)
            ax.set_title(name, loc="left"); ax.set_ylabel(ylab)
        fig.suptitle("QC metrics across spatial domains", x=0.01, ha="left", fontsize=11, fontweight="bold")
        b.save_figure(fig, lvl, "domain_qc_boxplots", title="各空间域 QC 指标分布",
                      caption=f"比较 {len(cats)} 个空间域的 total counts、检出基因数与线粒体比例分布；描述性展示域间技术差异。",
                      how_to="若某域整体深度或线粒体比例异常，其 marker 与空间结论需谨慎解释。",
                      method="按空间域分组绘制箱线图（中位数、四分位）。",
                      params={"n_domains": len(cats)})
    # spatial metrics bar
    if "same_domain_neighbor_fraction" in spatial_df.columns and spatial_df["same_domain_neighbor_fraction"].notna().any():
        fig, ax = plt.subplots(figsize=(max(5.2, 0.42 * len(cats) + 1.8), 3.4))
        x = np.arange(len(cats)); w = 0.38
        ax.bar(x - w / 2, spatial_df["same_domain_neighbor_fraction"].astype(float), width=w,
               color=theme.categorical(0), label="observed same-domain")
        ax.bar(x + w / 2, spatial_df["expected_same_domain_fraction"].astype(float), width=w,
               color=theme.neutral_color(), label="expected by size")
        ax.set_xticks(x); ax.set_xticklabels(cats, rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Neighbour fraction"); ax.set_title("Spatial coherence per domain", loc="left")
        ax.legend(frameon=False, fontsize=7)
        b.save_figure(fig, lvl, "domain_spatial_metrics_bar", title="各域空间聚集度与随机期望对比",
                      caption=f"比较每个空间域的实际同域近邻比例与按域大小计算的随机期望（{len(cats)} 个域）；观察值明显高于期望表示空间自聚集。",
                      how_to="比值显著>1 的域在空间上高度聚集；接近期望者可能较分散或呈细丝状。",
                      method="6-NN 空间图中统计同域邻接比例，期望取域 spot 占比。",
                      params={"n_domains": len(cats)})
    # trajectory
    traj = _trajectory_compute(ctx)
    if traj.get("available"):
        pt = traj["pseudotime"]
        corr_top, bins_df, dom_pt = _trajectory_gene_stats(ctx, pt)
        pt_df = pd.DataFrame({
            "spot": ctx["spots"], "domain": labels, "pseudotime": pt,
            "x": coords[:, 0] if has_coords else np.nan,
            "y": coords[:, 1] if has_coords else np.nan,
        })
        b.write_table(pt_df, lvl, "trajectory_pseudotime", title="逐 spot 轨迹拟时序",
                      caption=f"逐 spot 给出探索性拟时序值（0–1，共 {n_spots} 个 spot）；方法：{traj['method']}。")
        b.write_table(dom_pt, lvl, "trajectory_domain_summary", title="各空间域轨迹拟时序汇总",
                      caption=f"按空间域汇总拟时序均值/中位数/标准差（{len(dom_pt)} 个域）；用于判断轨迹是否沿域顺序变化。")
        if "spearman_rho" in corr_top.columns:
            corr_caption = (f"对候选基因（SVG/HVG/高变基因）计算表达与拟时序的 Spearman 相关并 BH 校正，"
                            f"输出前 {len(corr_top)} 行；最高 |rho|={corr_top['spearman_rho'].abs().max():.3f}。")
        else:
            corr_caption = f"缺少表达矩阵，基因与拟时序相关未计算；已写入 {len(corr_top)} 行降级状态表。"
        b.write_table(corr_top, lvl, "trajectory_gene_correlations", title="基因与拟时序 Spearman 相关",
                      caption=corr_caption,
                      digits=6)
        b.write_table(bins_df, lvl, "trajectory_gene_bins", title="轨迹基因分箱表达趋势",
                      caption=f"取 |rho| 最高或相关方向最强的 {len(set(bins_df.get('gene', [])))} 个基因，按拟时序等分箱统计平均表达（{len(bins_df)} 行）。",
                      digits=6)
        if has_coords:
            fig, ax = plt.subplots(figsize=(5.0, 4.2))
            sc = ax.scatter(coords[:, 0], coords[:, 1], c=pt, s=8, cmap=theme.continuous_cmap(), linewidths=0)
            _style_spatial_ax(ax, "Exploratory diffusion/spatial pseudotime")
            fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="Pseudotime (0–1)")
            b.save_figure(fig, lvl, "trajectory_spatial_map", title="探索性拟时序空间图",
                          caption=f"将拟时序值（0–1）映射到组织坐标；方法：{traj['method']}；共 {n_spots} 个 spot。",
                          how_to="观察拟时序是否沿组织轴平滑过渡；仅为探索性排序，不等同于真实分化谱系。",
                          method=f"拟时序推断：{traj['method']}；按 spot 对齐组织坐标绘制空间图。", params={"n_spots": n_spots}, exploratory=True)
        fig, ax = plt.subplots(figsize=(max(5.0, 0.6 * len(cats) + 1.8), 3.6))
        data = [pt[labels == d] for d in cats]
        if any(len(x) for x in data):
            ax.boxplot([x for x in data if len(x)], widths=0.55, patch_artist=True,
                       boxprops={"facecolor": theme.color("grid"), "edgecolor": theme.color("spine")},
                       medianprops={"color": theme.color("accent")})
            pos = [i + 1 for i, x in enumerate(data) if len(x)]
            ax.set_xticks(pos); ax.set_xticklabels([cats[i - 1] for i in pos], rotation=45, fontsize=7)
        ax.set_ylabel("Pseudotime"); ax.set_title("Pseudotime by spatial domain", loc="left")
        b.save_figure(fig, lvl, "trajectory_domain_boxplot", title="拟时序在各空间域间的分布",
                      caption=f"按空间域展示拟时序分布（{len(cats)} 个域）；方法：{traj['method']}。",
                      how_to="域间中位数差异支持轨迹沿空间域推进；重叠大提示轨迹不完全由域标签决定。",
                      method=f"拟时序推断：{traj['method']}；按空间域分组绘制箱线图。", params={"n_domains": len(cats)}, exploratory=True)
        if ctx.get("has_expr") and "spearman_rho" in corr_top.columns:
            fig, ax = plt.subplots(figsize=(5.0, 3.6))
            top = corr_top.head(15).iloc[::-1]
            ax.barh(top["gene"].astype(str), top["spearman_rho"].astype(float),
                    color=[theme.up_color() if v >= 0 else theme.down_color() for v in top["spearman_rho"]], height=0.65)
            ax.axvline(0, color=theme.color("spine"), lw=0.8)
            ax.set_xlabel("Spearman rho with pseudotime")
            ax.set_title("Top genes correlated with pseudotime", loc="left")
            b.save_figure(fig, lvl, "trajectory_gene_trend_bar", title="与拟时序最相关的基因",
                          caption=f"按 |Spearman rho| 排序展示前 {len(top)} 个基因（rho 范围 {corr_top['spearman_rho'].min():.3f} 至 {corr_top['spearman_rho'].max():.3f}）；探索性趋势。",
                          how_to="正向 rho 表示表达随拟时序上升；需结合空间图与生物学验证。",
                          method="逐基因计算 Spearman 相关并 BH 校正，取 |rho| 前 15。",
                          params={"n_genes": int(len(top))}, exploratory=True)
        if len(bins_df) and "gene" in bins_df.columns and bins_df["gene"].nunique() >= 2:
            genes_b = list(dict.fromkeys(bins_df["gene"].astype(str).tolist()))
            fig, ax = plt.subplots(figsize=(5.6, 3.6))
            for i, gene in enumerate(genes_b):
                sub = bins_df[bins_df["gene"].astype(str) == gene].sort_values("bin_mean_pseudotime")
                if len(sub) >= 2:
                    ax.plot(sub["bin_mean_pseudotime"], sub["mean_expression"], marker="o", ms=2.5,
                            lw=1.2, color=pal[i % len(pal)], label=gene)
            ax.set_xlabel("Pseudotime bin mean"); ax.set_ylabel("Mean log-normalized expression")
            ax.set_title("Gene trends along pseudotime", loc="left")
            ax.legend(frameon=False, fontsize=6, ncol=2)
            b.save_figure(fig, lvl, "trajectory_gene_trend_lines", title="轨迹基因表达趋势曲线",
                          caption=f"展示 {len(genes_b)} 个 top 相关基因在 {len(bins_df) // max(1, len(genes_b))} 个拟时序分箱内的平均表达趋势。",
                          how_to="上升/下降曲线提示与轨迹相关的表达变化；分箱趋势仅作探索性可视化。",
                          method="按拟时序等频分箱计算每基因平均表达并连线。",
                          params={"n_genes": len(genes_b)}, exploratory=True)
    else:
        _not_applicable(ctx, "trajectory", traj.get("reason", "trajectory unavailable"), lvl)
        b.write_table(_status_table("NOT_APPLICABLE", traj.get("reason", "trajectory unavailable")),
                      lvl, "trajectory_status", title="轨迹分析状态", caption="空间坐标不可用，轨迹分析按要求降级为 NOT_APPLICABLE。")
    _module_ok(ctx, "spatial_domains")


# --------------------------------------------------------------------------- 05.SpatiallyVariableGenes


def _level_svg(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "05.SpatiallyVariableGenes"
    svg = ctx.get("svg")
    alpha = ctx["alpha"]
    seed = ctx["seed"]
    max_pts = ctx["max_spots_plot"]
    if svg is None or len(svg) == 0:
        _not_applicable(ctx, "svg", "05.SpatiallyVariableGenes/svg_moran.tsv missing or empty", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "svg_moran.tsv missing or empty"),
                      lvl, "svg_status", title="SVG 状态", caption="未能读取 svg_moran.tsv，SVG 深层分析降级。")
        return
    df = svg.copy()
    if "gene" not in df.columns:
        df = df.rename(columns={df.columns[0]: "gene"})
    df["gene"] = df["gene"].astype(str)
    for col in ("moran_i", "pvalue", "padj"):
        if col not in df.columns:
            df[col] = np.nan
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df = df.sort_values("moran_i", ascending=False, kind="mergesort").reset_index(drop=True)
    df["rank"] = np.arange(1, len(df) + 1)
    df["significant"] = df["padj"] < alpha
    n_tested = int(len(df))
    n_sig = int(df["significant"].sum())
    # summary
    b.write_table(pd.DataFrame([
        {"metric": "n_genes_tested", "value": n_tested, "note": "rows in svg_moran.tsv"},
        {"metric": "n_significant", "value": n_sig, "note": f"padj < {alpha}"},
        {"metric": "pct_significant", "value": _r(100.0 * n_sig / max(1, n_tested), 3), "note": ""},
        {"metric": "max_moran_i", "value": _r(df["moran_i"].max(), 6), "note": str(df["gene"].iloc[0])},
        {"metric": "median_moran_i", "value": _r(df["moran_i"].median(), 6), "note": ""},
        {"metric": "min_moran_i", "value": _r(df["moran_i"].min(), 6), "note": ""},
        {"metric": "expected_null_moran_i", "value": _r(-1.0 / max(1, len(ctx["spots"]) - 1), 6) if ctx["spots"] else np.nan,
         "note": "-1/(n_spots-1) under row-standardized random permutation"},
        {"metric": "n_spots", "value": int(len(ctx["spots"])), "note": ""},
    ]), lvl, "svg_summary", title="空间可变基因汇总",
        caption=f"共检验 {n_tested} 个基因的 Moran's I，其中 FDR<{alpha} 显著者 {n_sig} 个（{100.0 * n_sig / max(1, n_tested):.1f}%）；"
                f"最大 Moran's I={df['moran_i'].max():.3f}（{df['gene'].iloc[0]}），随机置换期望约 {-1.0 / max(1, len(ctx['spots']) - 1):.4f}。")
    # diagnostics
    hvg_stats = _compute_hvg_stats(ctx)
    if len(hvg_stats):
        keep_cols = [c for c in ("gene", "means", "variances", "variances_norm", "highly_variable",
                                 "mean_log_expr", "var_log_expr", "detect_fraction") if c in hvg_stats.columns]
        diag = df.merge(hvg_stats[keep_cols], on="gene", how="left")
    else:
        diag = df.copy()
    b.write_table(diag, lvl, "svg_diagnostics", title="SVG 诊断表",
                  caption=f"在 Moran's I、p、FDR 基础上合并基因均值/方差/检出比例与 HVG 标记（{len(diag)} 行）；用于判断显著 SVG 的检出水平。",
                  digits=6)
    top = df.head(50).reset_index(drop=True)
    top.insert(0, "rank_top", np.arange(1, len(top) + 1))
    b.write_table(top, lvl, "svg_top", title="Top 50 空间可变基因",
                  caption=f"按 Moran's I 降序列出前 {len(top)} 个基因及其 p 值、FDR 与显著性标记。", digits=6)
    # own permutation test / reference control
    perm_rows = []
    null_rows = []
    perm_available = bool(ctx.get("has_expr") and ctx.get("has_coords") and len(ctx.get("spots", [])) == len(ctx.get("labels", [])))
    if perm_available:
        info = ctx["expr_info"]
        coords = ctx["coords"]
        n = coords.shape[0]
        idx, W = _knn_graph(coords, BOUNDARY_NEIGHBORS)
        genes_sel = [g for g in top["gene"].tolist() if g.upper() in info["gene_upper"]][:40]
        rng = np.random.default_rng(seed)
        for g in genes_sel:
            j = info["gene_upper"][g.upper()]
            x = np.asarray(info["expr"][:, j].todense()).ravel() if sp.issparse(info["expr"][:, j]) else np.asarray(info["expr"][:, j]).ravel()
            z = x - x.mean()
            denom = float(np.dot(z, z))
            if denom <= 1e-15:
                continue
            obs_i = _moran_i_vector(x, W)
            # vectorized permutation: permute values across spots
            Z = np.empty((n, N_PERM_SVG), dtype=np.float64)
            for p_i in range(N_PERM_SVG):
                Z[:, p_i] = z[rng.permutation(n)]
            WZ = W @ Z
            num = np.asarray(Z * WZ).sum(axis=0)
            w_sum = float(W.sum())
            null_i = (n / w_sum) * num / denom
            p_perm = float((np.sum(np.abs(null_i) >= abs(obs_i)) + 1) / (N_PERM_SVG + 1))
            row_orig = df.loc[df["gene"] == g]
            perm_rows.append({
                "gene": g, "observed_moran_i": _r(obs_i, 8),
                "package_moran_i": _r(row_orig["moran_i"].iloc[0], 8) if len(row_orig) else np.nan,
                "abs_diff_vs_package": _r(abs(obs_i - float(row_orig["moran_i"].iloc[0])), 8) if len(row_orig) and pd.notna(row_orig["moran_i"].iloc[0]) else np.nan,
                "perm_mean": _r(float(np.mean(null_i)), 8), "perm_sd": _r(float(np.std(null_i)), 8),
                "pvalue_perm": _r(p_perm, 8), "n_perm": N_PERM_SVG, "significant_perm": bool(p_perm < alpha),
            })
        if perm_rows:
            perm_df = pd.DataFrame(perm_rows)
            perm_df["padj_perm"] = _bh(perm_df["pvalue_perm"].to_numpy())
            b.write_table(perm_df, lvl, "svg_permutation", title="SVG 置换检验对照表",
                          caption=f"对 Moran's I 前 {len(perm_df)} 个基因使用 6-NN 行标准化空间权重与 {N_PERM_SVG} 次标签置换重新计算 Moran's I 与置换 p 值；"
                                  f"与交付包解析 p 值并列核对（最大 |差值|={perm_df['abs_diff_vs_package'].max():.4f}）。",
                          digits=8)
            # null controls: random genes (not top) with permutation
            other_genes = [g for g in df["gene"].tolist() if g.upper() in info["gene_upper"] and g not in genes_sel]
            control_genes = other_genes[-min(15, len(other_genes)):] if other_genes else []
            rng2 = np.random.default_rng(seed + 1)
            for g in control_genes:
                j = info["gene_upper"][g.upper()]
                x = np.asarray(info["expr"][:, j].todense()).ravel() if sp.issparse(info["expr"][:, j]) else np.asarray(info["expr"][:, j]).ravel()
                z = x - x.mean(); denom = float(np.dot(z, z))
                if denom <= 1e-15:
                    continue
                obs_i = _moran_i_vector(x, W)
                Zc = np.empty((n, N_PERM_SVG), dtype=np.float64)
                for p_i in range(N_PERM_SVG):
                    Zc[:, p_i] = z[rng2.permutation(n)]
                WZc = W @ Zc
                w_sum_c = float(W.sum())
                nulls = (n / w_sum_c) * np.asarray(Zc * WZc).sum(axis=0) / denom
                null_rows.append({
                    "gene": g, "observed_moran_i": _r(obs_i, 8), "perm_mean": _r(float(np.mean(nulls)), 8),
                    "perm_sd": _r(float(np.std(nulls)), 8),
                    "pvalue_perm": _r(float((np.sum(np.abs(nulls) >= abs(obs_i)) + 1) / (N_PERM_SVG + 1)), 8),
                    "n_perm": N_PERM_SVG, "control": "background_gene",
                })
            if null_rows:
                null_df = pd.DataFrame(null_rows)
                b.write_table(null_df, lvl, "svg_null_controls", title="背景基因 Moran's I 置换对照",
                              caption=f"从非 top SVG 中选取 {len(null_df)} 个背景基因做相同 {N_PERM_SVG} 次置换，观察其 Moran's I 是否接近随机期望；用于检验空间权重实现。",
                              digits=8)
        else:
            b.write_table(_status_table("NOT_APPLICABLE", "selected SVG genes absent from expression matrix"),
                          lvl, "svg_permutation", title="SVG 置换检验对照表", caption="表达矩阵中未找到 top SVG 基因，置换检验降级。")
            _not_applicable(ctx, "svg_permutation", "selected SVG genes absent from expression matrix", lvl)
    else:
        _not_applicable(ctx, "svg_permutation", "expression matrix or coordinates unavailable", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "expression matrix or coordinates unavailable; permutation not computed"),
                      lvl, "svg_permutation", title="SVG 置换检验对照表", caption="表达矩阵或空间坐标不可用，置换检验按要求降级为 NOT_APPLICABLE。")
    # SVG-marker overlap
    markers = ctx.get("markers")
    overlap_rows = []
    if markers is not None and len(markers) and "gene" in markers.columns and "cluster" in markers.columns:
        sig_genes = set(df.loc[df["significant"], "gene"].astype(str))
        rank_col = "rank" if "rank" in markers.columns else "score"
        for d, sub in markers.groupby(markers["cluster"].astype(str), sort=True):
            top_m = sub.sort_values(rank_col, ascending=True if rank_col == "rank" else False).head(20)
            gset = set(top_m["gene"].astype(str))
            if not gset:
                continue
            hit = gset & sig_genes
            # hypergeometric: universe = tested svg genes? use intersection of marker genes and svg tested
            universe = set(df["gene"].astype(str))
            m = len(gset & universe)
            k = len(hit)
            N = len(universe)
            pval = float(stats.hypergeom.sf(k - 1, N, max(1, len(sig_genes)), m)) if N and m and sig_genes else 1.0
            overlap_rows.append({
                "domain": str(d), "n_top_markers": int(len(gset)), "n_svg_significant": int(len(sig_genes)),
                "n_overlap": int(k), "overlap_fraction": _r(k / max(1, len(gset)), 5),
                "jaccard": _r(k / max(1, len(gset | sig_genes)), 5),
                "overlap_genes": ";".join(sorted(hit)), "pvalue_hypergeom": _r(pval, 10),
            })
    if overlap_rows:
        overlap_df = pd.DataFrame(overlap_rows)
        overlap_df["padj"] = _bh(overlap_df["pvalue_hypergeom"].to_numpy())
        b.write_table(overlap_df, lvl, "svg_marker_overlap", title="SVG 与各域 marker 重叠表",
                      caption=f"比较每域 top 20 marker 与显著 SVG 集合（n={n_sig}）的重叠数量、Jaccard 与超几何 p 值；共 {len(overlap_df)} 个域。",
                      digits=8)
    else:
        overlap_df = _status_table("NOT_APPLICABLE", "markers table unavailable")
        b.write_table(overlap_df, lvl, "svg_marker_overlap", title="SVG 与 marker 重叠表",
                      caption="markers.tsv 不可用，SVG-marker 重叠未计算。")
    # figures
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    vals = df["moran_i"].dropna()
    ax.hist(vals, bins=40, color=theme.color("grid"), edgecolor="white", linewidth=0.4)
    ax.axvline(0, color=theme.color("spine"), ls="--", lw=1.0, label="I = 0")
    if ctx["spots"]:
        exp_i = -1.0 / max(1, len(ctx["spots"]) - 1)
        ax.axvline(exp_i, color=theme.categorical(0), ls=":", lw=1.0, label=f"random expectation {exp_i:.4f}")
    ax.set_xlabel("Moran's I"); ax.set_ylabel("Genes"); ax.set_title("Distribution of Moran's I", loc="left")
    ax.legend(frameon=False, fontsize=7)
    b.save_figure(fig, lvl, "svg_moran_hist", title="Moran's I 分布与随机期望",
                  caption=f"展示 {n_tested} 个基因的 Moran's I 分布；虚线为 0，点线为行标准化权重随机置换期望 {-1.0 / max(1, len(ctx['spots']) - 1):.4f}。",
                  how_to="明显右偏且远离随机期望的基因具有空间自相关；分布主体若集中在负值提示空间排斥。",
                  method="直方图展示 svg_moran.tsv 中 Moran's I；解析 p 值经 BH FDR 校正。",
                  params={"n_tested": n_tested})
    fig, ax = plt.subplots(figsize=(5.2, 3.8))
    y = -np.log10(np.clip(df["padj"].astype(float).to_numpy(), 1e-300, 1.0))
    sig = df["significant"].to_numpy()
    ax.scatter(df["moran_i"][~sig], y[~sig], s=6, color=theme.neutral_color(), alpha=0.5, linewidths=0, label="not significant")
    ax.scatter(df["moran_i"][sig], y[sig], s=7, color=theme.color("accent"), alpha=0.8, linewidths=0, label=f"FDR<{alpha} (n={n_sig})")
    label_top = df[df["significant"]].head(8)
    for _, rec in label_top.iterrows():
        ax.annotate(str(rec["gene"]), (rec["moran_i"], min(300.0, -math.log10(max(1e-300, float(rec["padj"]))))),
                    fontsize=6, xytext=(2, 2), textcoords="offset points")
    ax.axhline(-math.log10(alpha), color=theme.color("spine"), ls="--", lw=1.0)
    ax.set_xlabel("Moran's I"); ax.set_ylabel("-log10 FDR")
    ax.set_title("Spatial autocorrelation significance", loc="left")
    ax.legend(frameon=False, fontsize=7)
    b.save_figure(fig, lvl, "svg_volcano", title="空间可变基因显著性散点（Moran's I vs FDR）",
                  caption=f"横轴 Moran's I、纵轴 -log10 FDR；显著基因 {n_sig}/{n_tested}，虚线为 FDR={alpha}，标注前 8 个显著基因。",
                  how_to="右上角为高空间自相关且统计显著的基因；仅显著性不能替代空间模式检查。",
                  method="读取 svg_moran.tsv 的 moran_i 与 padj 绘制散点。",
                  params={"n_significant": n_sig})
    if perm_available and len(perm_rows):
        perm_df = pd.DataFrame(perm_rows)
        fig, ax = plt.subplots(figsize=(5.0, 3.6))
        ax.scatter(perm_df["package_moran_i"], perm_df["observed_moran_i"], s=12,
                   color=theme.categorical(0), alpha=0.8, linewidths=0)
        lim = [min(perm_df["package_moran_i"].min(), perm_df["observed_moran_i"].min()),
               max(perm_df["package_moran_i"].max(), perm_df["observed_moran_i"].max())]
        ax.plot(lim, lim, color=theme.color("spine"), ls="--", lw=0.9)
        ax.set_xlabel("Package analytic Moran's I"); ax.set_ylabel("Deep permutation-observed Moran's I")
        ax.set_title("Moran's I consistency check", loc="left")
        b.save_figure(fig, lvl, "svg_permutation_consistency", title="Moran's I 置换观测与交付包解析值一致性",
                      caption=f"比较前 {len(perm_df)} 个基因的交付包 Moran's I 与自实现 6-NN 权重 Moran's I；最大绝对差 {perm_df['abs_diff_vs_package'].max():.4f}。",
                      how_to="点应紧贴对角线；偏离提示空间权重或基因名匹配异常。",
                      method="相同基因分别读取交付包解析结果与自计算 Moran's I 散点。",
                      params={"n_genes": len(perm_df)})
        fig, ax = plt.subplots(figsize=(5.0, 3.4))
        ax.hist(perm_df["perm_mean"].astype(float), bins=15, color=theme.color("grid"), edgecolor="white", linewidth=0.4,
                label="permutation null mean")
        ax.hist(perm_df["observed_moran_i"].astype(float), bins=15, color=theme.color("accent"), alpha=0.65,
                edgecolor="white", linewidth=0.4, label="observed top genes")
        ax.set_xlabel("Moran's I"); ax.set_ylabel("Genes"); ax.set_title("Top SVG observed vs permutation null", loc="left")
        ax.legend(frameon=False, fontsize=7)
        b.save_figure(fig, lvl, "svg_permutation_null", title="top SVG 置换零分布对照",
                      caption=f"对 {len(perm_df)} 个 top SVG 基因进行 {N_PERM_SVG} 次标签置换，比较观测 Moran's I 与置换均值分布；"
                              f"置换显著（p<{alpha}）基因 {int(perm_df['padj_perm'].lt(alpha).sum()) if 'padj_perm' in perm_df else int((perm_df['pvalue_perm']<alpha).sum())} 个。",
                      how_to="观测分布明显右移说明空间聚集不是随机标签排列造成。",
                      method="固定空间坐标，随机置换表达值 200 次计算 Moran's I 零分布。",
                      params={"n_perm": N_PERM_SVG})
    # overlap bar/heatmap
    if len(overlap_df) and "n_overlap" in overlap_df.columns and overlap_df["domain"].ne("NA").any():
        fig, ax = plt.subplots(figsize=(max(5.2, 0.45 * len(overlap_df) + 1.8), 3.5))
        x = np.arange(len(overlap_df)); w = 0.38
        ax.bar(x - w / 2, overlap_df["n_top_markers"].astype(float), width=w, color=theme.neutral_color(), label="top markers")
        ax.bar(x + w / 2, overlap_df["n_overlap"].astype(float), width=w, color=theme.color("accent"), label="SVG overlap")
        ax.set_xticks(x); ax.set_xticklabels(overlap_df["domain"].astype(str), rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Genes"); ax.set_title("Overlap between top markers and significant SVGs", loc="left")
        ax.legend(frameon=False, fontsize=7)
        b.save_figure(fig, lvl, "svg_marker_overlap_bar", title="各域 marker 与显著 SVG 重叠",
                      caption=f"比较每个域 top 20 marker 数量（灰）与其中属于显著 SVG 的数量（红）；最大重叠 {int(overlap_df['n_overlap'].max())} 个基因。",
                      how_to="重叠越高说明空间可变基因分析捕获了域特异性 marker。",
                      method="markers.tsv 每域 top 20 与显著 SVG 集合取交集计数。",
                      params={"n_domains": len(overlap_df)})
    # top SVG spatial grid + graded maps
    if ctx.get("has_expr") and ctx.get("has_coords"):
        coords = ctx["coords"]
        idx_sub = _weights_subset(len(coords), max_pts, seed)
        top_genes = [g for g in df["gene"].head(6).tolist() if g.upper() in ctx["expr_info"]["gene_upper"]]
        if top_genes:
            ncol = 3; nrow = int(math.ceil(len(top_genes) / ncol))
            fig, axes = plt.subplots(nrow, ncol, figsize=(9.4, 2.9 * nrow), squeeze=False)
            for i, ax in enumerate(axes.flat):
                if i >= len(top_genes):
                    ax.axis("off"); continue
                vals = _expr_column(ctx, top_genes[i])
                sc = ax.scatter(coords[idx_sub, 0], coords[idx_sub, 1], c=vals[idx_sub], s=6,
                                cmap=theme.continuous_cmap(), linewidths=0, alpha=0.9)
                _style_spatial_ax(ax, f"{top_genes[i]} (I={df.loc[df['gene']==top_genes[i],'moran_i'].iloc[0]:.3f})")
            fig.suptitle("Spatial expression of top SVGs", x=0.01, ha="left", fontsize=11, fontweight="bold")
            b.save_figure(fig, lvl, "svg_top_spatial_grid", title="top SVG 空间表达网格",
                          caption=f"展示 Moran's I 最高的 {len(top_genes)} 个基因在空间坐标上的 log-normalized 表达（最多 {len(idx_sub)} 个 spot）。",
                          how_to="高表达区域应形成与组织学或域结构一致的连续斑块。",
                          method="按 svg_moran.tsv 排序取 top 6，在空间坐标上以连续色阶映射表达。",
                          params={"genes": top_genes})
        # graded expression map for top SVG: 5 quantile classes
        if top_genes:
            g0 = top_genes[0]
            vals = _expr_column(ctx, g0)
            q = np.quantile(vals, [0.2, 0.4, 0.6, 0.8])
            graded = np.digitize(vals, q)
            fig, ax = plt.subplots(figsize=(5.0, 4.2))
            for cl in range(5):
                m = graded == cl
                if m.any():
                    ax.scatter(coords[m, 0], coords[m, 1], s=8, color=theme.categorical_palette()[cl % 8],
                               linewidths=0, alpha=0.9, label=f"Q{cl + 1}")
            _style_spatial_ax(ax, f"{g0} expression quintiles")
            ax.legend(title="quintile", frameon=False, fontsize=6, title_fontsize=7, loc="best")
            b.save_figure(fig, lvl, "svg_top_graded_map", title="top SVG 表达分级空间图",
                          caption=f"将 Moran's I 最高基因 {g0}（I={df.loc[df['gene']==g0,'moran_i'].iloc[0]:.3f}）按表达五分位分级展示在空间坐标上。",
                          how_to="分级图突出高表达热点区域；Q5 区域对应基因高表达空间域。",
                          method="取全组织表达 20/40/60/80% 分位数将 spot 分为 5 级后着色。",
                          params={"gene": g0})
        # moran vs mean/detect scatter
        if "detect_fraction" in diag.columns and diag["detect_fraction"].notna().any():
            fig, ax = plt.subplots(figsize=(5.0, 3.8))
            det = pd.to_numeric(diag["detect_fraction"], errors="coerce").to_numpy()
            sig_v = diag["significant"].to_numpy()
            ax.scatter(det[~sig_v], diag["moran_i"][~sig_v], s=6, color=theme.neutral_color(), alpha=0.4, linewidths=0)
            ax.scatter(det[sig_v], diag["moran_i"][sig_v], s=7, color=theme.color("accent"), alpha=0.8, linewidths=0)
            ax.set_xlabel("Detection fraction across spots"); ax.set_ylabel("Moran's I")
            ax.set_title("Spatial autocorrelation vs gene detection", loc="left")
            b.save_figure(fig, lvl, "svg_moran_vs_detection", title="Moran's I 与基因检出比例",
                          caption=f"展示 {len(diag)} 个检验基因的检出比例与 Moran's I 关系（红色为显著基因 {n_sig} 个）；用于检查低检出噪声。",
                          how_to="广泛检出基因的空间模式更可信；极低检出但高 I 需谨慎。",
                          method="表达矩阵复算检出比例对 Moran's I 散点。",
                          params={"n_tested": n_tested, "n_significant": n_sig})
    _module_ok(ctx, "svg")


# --------------------------------------------------------------------------- 06.Neighborhood_CoOccurrence


def _level_nhood(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "06.Neighborhood_CoOccurrence"
    labels = np.asarray(ctx["labels"]).astype(str)
    n_spots = len(labels)
    coords = ctx["coords"]
    has_coords = ctx["has_coords"]
    seed = ctx["seed"]
    max_pts = ctx["max_spots_plot"]
    alpha = ctx["alpha"]
    if n_spots == 0:
        _not_applicable(ctx, "neighborhood", "no spots/domains available", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "spatial domain labels unavailable"),
                      lvl, "nhood_status", title="邻域分析状态", caption="缺少空间域标签，邻域分析降级。")
        return
    cats = _domain_order(labels)
    cidx = {c: i for i, c in enumerate(cats)}
    n_dom = len(cats)
    nhood = ctx.get("nhood")
    cooc = ctx.get("cooc")
    if nhood is None or len(nhood) == 0 or not {"source", "target"}.issubset(nhood.columns):
        nhood_df = pd.DataFrame([{"source": sa, "target": tb, "zscore": np.nan, "count": 0}
                                 for sa in cats for tb in cats])
        nhood_available = False
    else:
        nhood_df = nhood.copy()
        for col in ("zscore", "count"):
            if col not in nhood_df.columns:
                nhood_df[col] = np.nan
            nhood_df[col] = pd.to_numeric(nhood_df[col], errors="coerce")
        nhood_available = True
    # spatial graph
    idx = None
    A_adj = None
    if has_coords and coords is not None:
        idx, W = _knn_graph(coords, BOUNDARY_NEIGHBORS)
        k = idx.shape[1] if idx.ndim == 2 else 0
        if k > 0:
            rows = np.repeat(np.arange(n_spots), k)
            cols = idx.ravel()
            A_adj = sp.csr_matrix((np.ones(rows.shape[0]), (rows, cols)), shape=(n_spots, n_spots))
    # observed contact matrix
    obs = np.zeros((n_dom, n_dom), dtype=float)
    codes = np.array([cidx.get(x, 0) for x in labels], dtype=int)
    if A_adj is not None:
        onehot = sp.csr_matrix((np.ones(n_spots), (np.arange(n_spots), codes)), shape=(n_spots, n_dom))
        obs = (onehot.T @ A_adj @ onehot).toarray().astype(float)
    # neighbour composition
    nbr_rows = []
    comp_mat = np.zeros((n_dom, n_dom), dtype=float)
    if idx is not None and idx.shape[1] > 0:
        for i, d in enumerate(cats):
            m = labels == d
            nb = idx[m].ravel()
            if nb.size:
                counts = np.bincount(codes[nb], minlength=n_dom).astype(float)
                comp_mat[i] = counts / counts.sum()
        for i, d in enumerate(cats):
            for j, t in enumerate(cats):
                nbr_rows.append({"domain": d, "neighbor_domain": t,
                                 "neighbor_fraction": _r(comp_mat[i, j], 6),
                                 "n_neighbor_contacts": int(round(obs[i, j]))})
    else:
        for d in cats:
            for t in cats:
                nbr_rows.append({"domain": d, "neighbor_domain": t,
                                 "neighbor_fraction": np.nan, "n_neighbor_contacts": np.nan})
    neighbor_df = pd.DataFrame(nbr_rows)
    b.write_table(neighbor_df, lvl, "domain_neighbor_composition", title="空间域邻域组成比例",
                  caption=f"按 6-NN 空间图统计每个域邻居来自各域的比例（{len(neighbor_df)} 行）；对角线为同域自接触比例。",
                  digits=6)
    # boundary spots
    boundary_rows = []
    if idx is not None and idx.shape[1] > 0:
        for i in range(n_spots):
            nb_codes = codes[idx[i]]
            n_other = int(np.sum(nb_codes != codes[i]))
            frac = n_other / max(1, idx.shape[1])
            boundary_rows.append({
                "spot": ctx["spots"][i] if i < len(ctx["spots"]) else str(i),
                "domain": labels[i], "n_neighbors": int(idx.shape[1]),
                "n_other_domain_neighbors": n_other, "boundary_fraction": _r(frac, 5),
                "is_boundary": bool(frac > 0),
            })
        boundary_df = pd.DataFrame(boundary_rows)
    else:
        boundary_df = pd.DataFrame([{"spot": s, "domain": labels[i] if i < len(labels) else "NA",
                                     "n_neighbors": np.nan, "n_other_domain_neighbors": np.nan,
                                     "boundary_fraction": np.nan, "is_boundary": np.nan}
                                    for i, s in enumerate(ctx["spots"])] or
                                   [{"spot": "NA", "domain": "NA", "n_neighbors": np.nan,
                                     "n_other_domain_neighbors": np.nan, "boundary_fraction": np.nan,
                                     "is_boundary": np.nan}])
    b.write_table(boundary_df, lvl, "boundary_spots", title="逐 spot 边界位置表",
                  caption=f"逐 spot 统计 6-NN 中属于其他空间域的邻居数与边界比例（{len(boundary_df)} 行）；"
                          f"边界 spot（至少 1 个异域邻居）共 {int(boundary_df['is_boundary'].fillna(False).sum())} 个。",
                  digits=5)
    # permutation null
    perm_rows = []
    null_cache: dict[str, Any] = {}
    if A_adj is not None:
        rng = np.random.default_rng(seed)
        null_stack = np.zeros((n_dom, n_dom, N_PERM_NHOOD), dtype=float)
        for pi in range(N_PERM_NHOOD):
            perm_codes = rng.permutation(codes)
            oh = sp.csr_matrix((np.ones(n_spots), (np.arange(n_spots), perm_codes)), shape=(n_spots, n_dom))
            null_stack[:, :, pi] = (oh.T @ A_adj @ oh).toarray()
        for i, sa in enumerate(cats):
            for j, tb in enumerate(cats):
                o = obs[i, j]
                ns = null_stack[i, j, :]
                mean = float(np.mean(ns)); sd = float(np.std(ns))
                z_perm = (o - mean) / sd if sd > 1e-12 else float("nan")
                p_enrich = float((np.sum(ns >= o) + 1) / (N_PERM_NHOOD + 1))
                p_deplete = float((np.sum(ns <= o) + 1) / (N_PERM_NHOOD + 1))
                perm_rows.append({
                    "source": sa, "target": tb, "observed_contacts": int(o),
                    "null_mean": _r(mean, 4), "null_sd": _r(sd, 4), "z_perm": _r(z_perm, 5),
                    "pvalue_enrichment": _r(p_enrich, 6), "pvalue_depletion": _r(p_deplete, 6),
                    "n_perm": N_PERM_NHOOD, "is_self": bool(sa == tb),
                })
        null_cache = {"stack": null_stack, "obs": obs, "cats": cats}
        ctx["cache"]["nhood_null"] = null_cache
    else:
        perm_rows = [{"source": sa, "target": tb, "observed_contacts": np.nan, "null_mean": np.nan,
                      "null_sd": np.nan, "z_perm": np.nan, "pvalue_enrichment": np.nan,
                      "pvalue_depletion": np.nan, "n_perm": N_PERM_NHOOD, "is_self": bool(sa == tb)}
                     for sa in cats for tb in cats]
    perm_df = pd.DataFrame(perm_rows)
    perm_df["pvalue_enrichment_padj"] = _bh(perm_df["pvalue_enrichment"].to_numpy()) if perm_df["pvalue_enrichment"].notna().any() else np.nan
    b.write_table(perm_df, lvl, "nhood_permutation", title="邻域接触标签置换对照",
                  caption=f"固定 6-NN 空间图，随机置换域标签 {N_PERM_NHOOD} 次生成接触数零分布（保留各域 spot 数）；"
                          f"给出 {len(perm_df)} 个有序域对的观测接触、置换均值/标准差、z 与经验 p 值。"
                          + ("" if A_adj is not None else " 空间坐标不可用，置换列标记缺失。"),
                  digits=6)
    # co-occurrence metrics
    cooc_rows = []
    if cooc is not None and len(cooc) and {"gene", "distance", "value"}.issubset(cooc.columns):
        for d, sub in cooc.groupby(cooc["gene"].astype(str), sort=True):
            sub = sub.sort_values("distance")
            dist = pd.to_numeric(sub["distance"], errors="coerce").to_numpy(dtype=float)
            val = pd.to_numeric(sub["value"], errors="coerce").to_numpy(dtype=float)
            ok = np.isfinite(dist) & np.isfinite(val)
            dist, val = dist[ok], val[ok]
            if len(dist) >= 2:
                max_v = float(np.max(val))
                slope = float(np.polyfit(dist, val, 1)[0])
                # distance at which value drops halfway from start to end or below half max
                half = 0.5 * max_v
                below = np.where(val <= half)[0]
                half_dist = float(dist[below[0]]) if len(below) else float(dist[-1])
                cooc_rows.append({
                    "domain": str(d), "n_points": int(len(dist)),
                    "min_distance": _r(float(dist.min()), 4), "max_distance": _r(float(dist.max()), 4),
                    "max_value": _r(max_v, 5), "min_value": _r(float(val.min()), 5),
                    "initial_value": _r(float(val[0]), 5), "final_value": _r(float(val[-1]), 5),
                    "half_of_max_distance": _r(half_dist, 4), "linear_slope": _r(slope, 7),
                })
    if not cooc_rows:
        cooc_rows = [{"domain": d, "n_points": 0, "min_distance": np.nan, "max_distance": np.nan,
                      "max_value": np.nan, "min_value": np.nan, "initial_value": np.nan,
                      "final_value": np.nan, "half_of_max_distance": np.nan, "linear_slope": np.nan}
                     for d in cats]
    cooc_df = pd.DataFrame(cooc_rows)
    b.write_table(cooc_df, lvl, "cooccurrence_metrics", title="共现/空间衰减曲线汇总",
                  caption=f"对交付包 co_occurrence.tsv 的每个域距离曲线计算最大/首尾值、半最大距离与线性斜率（{len(cooc_df)} 行）；"
                          f"用于量化域共现随距离衰减速度。", digits=6)
    # contact network table
    edge_rows = []
    for i, sa in enumerate(cats):
        for j, tb in enumerate(cats):
            obs_c = obs[i, j] if A_adj is not None else np.nan
            expected = (codes == i).sum() * (codes == j).sum() * (idx.shape[1] if idx is not None else 0) / max(1, n_spots)
            row = nhood_df[(nhood_df["source"].astype(str) == sa) & (nhood_df["target"].astype(str) == tb)]
            z_pkg = float(row["zscore"].iloc[0]) if len(row) and pd.notna(row["zscore"].iloc[0]) else np.nan
            pr = perm_df[(perm_df["source"] == sa) & (perm_df["target"] == tb)]
            p_enr = float(pr["pvalue_enrichment"].iloc[0]) if len(pr) else np.nan
            edge_rows.append({
                "source": sa, "target": tb, "observed_contacts": int(obs_c) if pd.notna(obs_c) else np.nan,
                "expected_contacts": _r(expected, 3) if A_adj is not None else np.nan,
                "enrichment_ratio": _r(obs_c / expected if (A_adj is not None and expected > 0) else np.nan, 5),
                "package_zscore": _r(z_pkg, 5), "perm_pvalue_enrichment": _r(p_enr, 6),
                "edge_strength": _r(z_pkg if pd.notna(z_pkg) else (obs_c / expected if (A_adj is not None and expected > 0) else 0.0), 5),
                "is_self": bool(sa == tb),
            })
    edge_df = pd.DataFrame(edge_rows)
    b.write_table(edge_df, lvl, "domain_contact_network", title="空间域接触网络边表",
                  caption=f"整合交付包 nhood z-score、6-NN 接触数与标签置换 p 值的有向域对边表（{len(edge_df)} 行）；"
                          f"可导入网络工具查看域通讯拓扑。", digits=6)
    # nhood long deep table
    deep_rows = []
    for i, sa in enumerate(cats):
        for j, tb in enumerate(cats):
            row = nhood_df[(nhood_df["source"].astype(str) == sa) & (nhood_df["target"].astype(str) == tb)]
            z_pkg = float(row["zscore"].iloc[0]) if len(row) and pd.notna(row["zscore"].iloc[0]) else np.nan
            c_pkg = int(row["count"].iloc[0]) if len(row) and pd.notna(row["count"].iloc[0]) else 0
            deep_rows.append({
                "source": sa, "target": tb, "package_zscore": _r(z_pkg, 6),
                "package_count": c_pkg, "significant_enrichment": bool(pd.notna(z_pkg) and z_pkg > 1.96),
                "significant_depletion": bool(pd.notna(z_pkg) and z_pkg < -1.96),
                "edge_class": "self" if sa == tb else ("enriched" if (pd.notna(z_pkg) and z_pkg > 1.96) else
                                                        ("depleted" if (pd.notna(z_pkg) and z_pkg < -1.96) else "neutral")),
            })
    nhood_deep = pd.DataFrame(deep_rows)
    b.write_table(nhood_deep, lvl, "nhood_enrichment_deep", title="邻域富集完整域对表",
                  caption=f"将交付包 nhood_enrichment 展开为 {len(nhood_deep)} 个有序域对，并标注显著富集/耗竭（|z|>1.96）与边类型。",
                  digits=6)
    n_pos = int(nhood_deep["significant_enrichment"].sum())
    n_neg = int(nhood_deep["significant_depletion"].sum())
    z_vals = pd.to_numeric(nhood_deep["package_zscore"], errors="coerce")
    summary_rows = [
        {"metric": "n_domains", "value": n_dom, "note": ""},
        {"metric": "n_spots", "value": int(n_spots), "note": ""},
        {"metric": "n_ordered_domain_pairs", "value": int(len(nhood_deep)), "note": ""},
        {"metric": "n_significant_enriched", "value": n_pos, "note": "package zscore > 1.96"},
        {"metric": "n_significant_depleted", "value": n_neg, "note": "package zscore < -1.96"},
        {"metric": "max_zscore", "value": _r(z_vals.max(), 5), "note": ""},
        {"metric": "min_zscore", "value": _r(z_vals.min(), 5), "note": ""},
        {"metric": "package_nhood_available", "value": bool(nhood_available), "note": "06.Neighborhood_CoOccurrence/nhood_enrichment.tsv"},
        {"metric": "n_permutations", "value": N_PERM_NHOOD, "note": "label permutation control"},
    ]
    b.write_table(pd.DataFrame(summary_rows), lvl, "nhood_summary", title="邻域分析汇总",
                  caption=f"{n_dom} 个空间域共 {len(nhood_deep)} 个有序域对；交付包 z-score 显著富集 {n_pos} 对、耗竭 {n_neg} 对；"
                          f"另执行 {N_PERM_NHOOD} 次标签置换作为零对照。")
    # global spatial structure metrics
    struct_rows: list[dict[str, Any]] = [
        {"metric": "n_spots", "value": int(n_spots), "note": ""},
        {"metric": "n_domains", "value": n_dom, "note": ""},
        {"metric": "dominant_domain_fraction", "value": _r(max((codes == i).mean() for i in range(n_dom)), 5), "note": "largest domain share"},
    ]
    if A_adj is not None and idx is not None and idx.shape[1] > 0:
        same = np.array([labels[i] == labels[idx[i]] for i in range(n_spots)], dtype=float)
        same_frac = float(np.mean(same))
        same_row = np.mean(same, axis=1)
        p_dom = np.array([(codes == i).mean() for i in range(n_dom)], dtype=float)
        expected_same = float(np.sum(p_dom ** 2))
        boundary_frac = float(np.mean(np.any(labels[idx] != labels[:, None], axis=1)))
        # local entropy
        ent = np.zeros(n_spots)
        for i in range(n_spots):
            p = comp_mat[codes[i]] if comp_mat[codes[i]].sum() > 0 else np.ones(n_dom) / max(1, n_dom)
            p = p / max(1e-12, p.sum())
            ent[i] = -np.sum(p[p > 0] * np.log2(p[p > 0]))
        nn = _nearest_neighbor_distances(coords, idx)
        hull = _convex_hull_area(coords)
        density = n_spots / hull if hull > 0 else float("nan")
        exp_nn = 1.0 / (2.0 * math.sqrt(density)) if density > 0 else float("nan")
        struct_rows += [
            {"metric": "convex_hull_area", "value": _r(hull, 4), "note": "descriptive"},
            {"metric": "spots_per_area", "value": _r(density, 8), "note": ""},
            {"metric": "nearest_neighbor_mean", "value": _r(float(np.mean(nn)), 4), "note": ""},
            {"metric": "clark_evans_ratio", "value": _r(float(np.mean(nn)) / exp_nn if exp_nn and exp_nn > 0 else np.nan, 5),
             "note": "observed/expected NN distance (<1 clustered)"},
            {"metric": "same_domain_neighbor_fraction", "value": _r(same_frac, 5), "note": "6-NN observed"},
            {"metric": "expected_same_domain_fraction", "value": _r(expected_same, 5), "note": "random label expectation"},
            {"metric": "same_domain_enrichment_ratio", "value": _r(same_frac / expected_same if expected_same > 0 else np.nan, 5), "note": ""},
            {"metric": "boundary_spot_fraction", "value": _r(boundary_frac, 5), "note": "spots with >=1 other-domain neighbour"},
            {"metric": "mean_local_domain_entropy_bits", "value": _r(float(np.mean(ent)), 5), "note": "Shannon entropy of neighbour domain composition"},
            {"metric": "domain_mixing_index", "value": _r(float(np.mean(ent)) / max(1e-9, math.log2(max(2, n_dom))), 5), "note": "entropy normalized by log2(K)"},
        ]
        ctx["cache"]["local_entropy"] = ent
        ctx["cache"]["local_same_frac"] = same_row
    else:
        struct_rows += [{"metric": "geometry_status", "value": "NOT_APPLICABLE", "note": "coordinates unavailable"}]
    struct_df = pd.DataFrame(struct_rows)
    b.write_table(struct_df, lvl, "spatial_structure_metrics", title="组织结构与空间聚集描述性度量",
                  caption=f"汇总全局组织结构指标：同域近邻比例 {struct_df.loc[struct_df['metric']=='same_domain_neighbor_fraction','value'].iloc[0] if 'same_domain_neighbor_fraction' in set(struct_df['metric']) else 'NA'}、"
                          f"边界 spot 比例与 Clark–Evans 比值等；均为描述性指标，不作生物学推断。")
    # figures
    # 1 package z heatmap
    mat = np.full((n_dom, n_dom), np.nan)
    for i, sa in enumerate(cats):
        for j, tb in enumerate(cats):
            row = nhood_deep[(nhood_deep["source"] == sa) & (nhood_deep["target"] == tb)]
            if len(row) and pd.notna(row["package_zscore"].iloc[0]):
                mat[i, j] = float(row["package_zscore"].iloc[0])
    has_mat = np.isfinite(mat).any()
    fig, ax = plt.subplots(figsize=(max(5.0, 0.42 * n_dom + 1.8), max(4.2, 0.42 * n_dom + 1.4)))
    if has_mat:
        vmax = max(3.0, float(np.nanmax(np.abs(mat))))
        im = ax.imshow(np.nan_to_num(mat, nan=0.0), cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax)
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Neighbourhood enrichment z-score")
    else:
        ax.text(0.5, 0.5, "nhood enrichment unavailable", ha="center", va="center")
    ax.set_xticks(range(n_dom)); ax.set_xticklabels(cats, rotation=90, fontsize=6)
    ax.set_yticks(range(n_dom)); ax.set_yticklabels(cats, fontsize=6)
    ax.set_title("Neighbourhood enrichment (source → target)", loc="left")
    b.save_figure(fig, lvl, "nhood_enrichment_heatmap_deep", title="邻域富集 z-score 热图（深层版）",
                  caption=f"展示 {n_dom} 个空间域有序域对的邻域富集 z-score；显著富集 {n_pos} 对、耗竭 {n_neg} 对。"
                          if has_mat else "交付包邻域富集不可用。",
                  how_to="对角线正值反映同域自聚集；非对角正值表示两域边界接触多于随机期望。",
                  method="读取 nhood_enrichment.tsv 的 source/target/zscore 并重排为域矩阵。",
                  params={"n_domains": n_dom})
    # 3 contact counts heatmap
    fig, ax = plt.subplots(figsize=(max(5.0, 0.42 * n_dom + 1.8), max(4.2, 0.42 * n_dom + 1.4)))
    if A_adj is not None:
        im = ax.imshow(np.log1p(obs), cmap=theme.continuous_cmap())
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="log1p(contacts)")
    else:
        ax.text(0.5, 0.5, "coordinates unavailable", ha="center", va="center")
    ax.set_xticks(range(n_dom)); ax.set_xticklabels(cats, rotation=90, fontsize=6)
    ax.set_yticks(range(n_dom)); ax.set_yticklabels(cats, fontsize=6)
    ax.set_title("Observed 6-NN domain contact counts", loc="left")
    b.save_figure(fig, lvl, "nhood_contact_counts_heatmap", title="域间观测接触次数热图",
                  caption=f"基于空间 6-NN 图统计 {n_dom} 个域间的观测接触次数（log1p 着色）；共 {int(obs.sum()) if A_adj is not None else 0} 条邻接边。"
                          if A_adj is not None else "空间坐标不可用，未计算接触矩阵。",
                  how_to="高接触次数反映域在空间上的界面长度；需与置换期望结合判断是否富集。",
                  method="将每 spot 的 6 个最近空间邻居映射到域标签并计数。",
                  params={"k_neighbors": BOUNDARY_NEIGHBORS})
    # 4 edge bar
    fig, ax = plt.subplots(figsize=(6.0, 3.6))
    plot_edges = edge_df.copy()
    plot_edges["strength"] = pd.to_numeric(plot_edges["edge_strength"], errors="coerce")
    plot_edges = plot_edges.dropna(subset=["strength"]).sort_values("strength", ascending=False)
    if len(plot_edges):
        top_pos = plot_edges.head(8)
        top_neg = plot_edges.tail(8)
        sel = pd.concat([top_pos, top_neg]).drop_duplicates(subset=["source", "target"])
        sel = sel.sort_values("strength")
        labels_e = [f"{r.source}->{r.target}" for r in sel.itertuples()]
        colors = [theme.up_color() if v >= 0 else theme.down_color() for v in sel["strength"]]
        ax.barh(range(len(sel)), sel["strength"], color=colors, height=0.65)
        ax.set_yticks(range(len(sel))); ax.set_yticklabels(labels_e, fontsize=6)
        ax.axvline(0, color=theme.color("spine"), lw=0.8)
        ax.set_xlabel("Edge strength (z-score or enrichment ratio)")
        ax.set_title("Top enriched and depleted domain-pair edges", loc="left")
    else:
        ax.text(0.5, 0.5, "no edge data", ha="center", va="center")
    b.save_figure(fig, lvl, "nhood_edge_bar", title="邻域接触边富集/耗竭排名",
                  caption=f"展示最强富集与最强耗竭的域对边（最多 16 条）；正值（红）为富集，负值（蓝）为耗竭，总域对数 {len(edge_df)}。",
                  how_to="关注同时具有高 |z| 与低置换 p 值的边，可能代表真实的空间界面。",
                  method="按交付包 z-score（缺失用接触富集比）排序取首尾各 8 条。",
                  params={"n_edges": int(len(edge_df))})
    # 5 network graph
    fig, ax = plt.subplots(figsize=(5.6, 4.6))
    if has_coords and coords is not None:
        for i, d in enumerate(cats):
            m = labels == d
            pos = coords[m].mean(axis=0) if m.any() else np.array([0.0, 0.0])
            ax.scatter(pos[0], pos[1], s=60 + 30 * math.log1p(int(m.sum())), color=theme.categorical_palette()[i % len(theme.categorical_palette())], linewidths=0.4, edgecolors="white", zorder=3)
            ax.text(pos[0], pos[1], d, fontsize=7, ha="center", va="center", zorder=4, color=theme.color("ink"))
        for _, r in edge_df.iterrows():
            if bool(r["is_self"]):
                continue
            try:
                s = float(r["edge_strength"])
            except (TypeError, ValueError):
                continue
            if not np.isfinite(s) or abs(s) < 2:
                continue
            i = cats.index(str(r["source"])); j = cats.index(str(r["target"]))
            p1 = coords[labels == r["source"]].mean(axis=0)
            p2 = coords[labels == r["target"]].mean(axis=0)
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color=theme.up_color() if s > 0 else theme.down_color(),
                    lw=min(3.0, 0.3 + 0.25 * abs(s)), alpha=0.5, zorder=1)
        _style_spatial_ax(ax, "Domain contact network (|z|>=2 edges shown)")
    else:
        ang = np.linspace(0, 2 * math.pi, n_dom, endpoint=False)
        pos = np.c_[np.cos(ang), np.sin(ang)]
        for i, d in enumerate(cats):
            ax.scatter(pos[i, 0], pos[i, 1], s=60, color=theme.categorical_palette()[i % 8], zorder=3)
            ax.text(pos[i, 0], pos[i, 1], d, fontsize=7, ha="center", va="center", zorder=4)
        ax.set_title("Domain contact network (circular layout; coordinates unavailable)", loc="left")
        ax.set_xticks([]); ax.set_yticks([])
    b.save_figure(fig, lvl, "nhood_network_graph", title="空间域接触网络图",
                  caption=f"节点为 {n_dom} 个空间域（坐标取域质心；无坐标时用环形布局），边表示 |z|≥2 的域间邻域接触，线宽/颜色映射富集方向与强度。",
                  how_to="强边连接空间相邻且统计富集的域；孤立节点代表空间上相对分离的域。",
                  method="以域质心为节点坐标，按 domain_contact_network 边表绘制 |z|≥2 的非自环边。",
                  params={"n_domains": n_dom})
    # 6 cooccurrence decay curves
    if cooc is not None and len(cooc) and {"gene", "distance", "value"}.issubset(cooc.columns):
        fig, ax = plt.subplots(figsize=(5.6, 3.8))
        pal = theme.categorical_palette()
        for i, d in enumerate(cats):
            sub = cooc[cooc["gene"].astype(str) == d].sort_values("distance")
            if len(sub):
                ax.plot(pd.to_numeric(sub["distance"], errors="coerce"),
                        pd.to_numeric(sub["value"], errors="coerce"), lw=1.3,
                        color=pal[i % len(pal)], label=d)
        ax.set_xlabel("Distance"); ax.set_ylabel("Co-occurrence value")
        ax.set_title("Co-occurrence decay curves by domain", loc="left")
        ax.legend(frameon=False, fontsize=6, ncol=2)
        b.save_figure(fig, lvl, "cooccurrence_decay_curves", title="各域共现随距离衰减曲线",
                      caption=f"重绘交付包 co_occurrence.tsv 中 {len(cats)} 个域的距离–共现值曲线；斜率越负表示共现随距离衰减越快。",
                      how_to="平台期长说明域信号可延伸到较远距离；快速下跌提示边界清晰或域尺度较小。",
                      method="按域分组绘制 distance–value 折线。",
                      params={"n_domains": len(cats)})
    # 8 neighbor composition heatmap
    fig, ax = plt.subplots(figsize=(max(5.0, 0.42 * n_dom + 1.8), max(4.2, 0.42 * n_dom + 1.4)))
    if idx is not None:
        im = ax.imshow(comp_mat, cmap=theme.continuous_cmap(), vmin=0, vmax=1)
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Neighbour fraction")
    else:
        ax.text(0.5, 0.5, "coordinates unavailable", ha="center", va="center")
    ax.set_xticks(range(n_dom)); ax.set_xticklabels(cats, rotation=90, fontsize=6)
    ax.set_yticks(range(n_dom)); ax.set_yticklabels(cats, fontsize=6)
    ax.set_title("Neighbour domain composition by domain", loc="left")
    b.save_figure(fig, lvl, "domain_neighbor_composition_heatmap", title="空间域邻域组成热图",
                  caption=f"行归一化 6-NN 邻域组成矩阵（{n_dom}×{n_dom}）；每行和为 1，表示该域邻居落入各域的比例。"
                          if idx is not None else "空间坐标不可用。",
                  how_to="对角线值表示空间自隔离程度；非对角高值指示稳定的域间界面。",
                  method="逐 spot 统计 6 个空间邻居的域标签并按来源域平均。",
                  params={"n_domains": n_dom})
    if has_coords and coords is not None:
        idx_sub = _weights_subset(n_spots, max_pts, seed)
        # 9 boundary map
        is_b = boundary_df["is_boundary"].fillna(False).astype(bool).to_numpy()
        fig, ax = plt.subplots(figsize=(5.0, 4.2))
        ax.scatter(coords[~is_b, 0], coords[~is_b, 1], s=6, color=theme.color("grid"), linewidths=0, label="interior")
        if is_b.any():
            ax.scatter(coords[is_b, 0], coords[is_b, 1], s=12, color=theme.color("accent"), linewidths=0,
                       label=f"boundary (n={int(is_b.sum())})")
        _style_spatial_ax(ax, "Domain boundary spots (>=1 other-domain 6-NN)")
        ax.legend(frameon=False, fontsize=7)
        b.save_figure(fig, lvl, "boundary_spatial_map", title="空间域边界 spot 分布图",
                      caption=f"强调至少含 1 个异域 6-NN 邻居的边界 spot（{int(is_b.sum())}/{n_spots}）；灰色为域内部 spot。",
                      how_to="边界 spot 集中带勾勒域界面；过度分散提示域碎片化或噪声。",
                      method="6-NN 邻域中任一邻居属于不同空间域即标记为边界 spot。",
                      params={"n_boundary": int(is_b.sum()), "n_spots": n_spots})
        # 14 spatial coherence map
        same = ctx["cache"].get("local_same_frac")
        if same is not None:
            fig, ax = plt.subplots(figsize=(5.0, 4.2))
            sc = ax.scatter(coords[:, 0], coords[:, 1], c=same, s=8, cmap=theme.continuous_cmap(), vmin=0, vmax=1, linewidths=0)
            _style_spatial_ax(ax, "Local same-domain neighbour fraction")
            fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="Same-domain fraction")
            b.save_figure(fig, lvl, "domain_spatial_coherence_map", title="局部同域邻接比例空间图",
                          caption=f"逐 spot 展示 6-NN 中同域邻居比例（0–1，共 {n_spots} 个 spot）；值为 1 表示完全处于同域内部。",
                          how_to="颜色过渡带对应域边界；大片低值区提示域边界模糊或斑驳混合。",
                          method="对每 spot 计算其 6 个近邻中同域标签的比例并绘制连续色阶。",
                          params={"k_neighbors": BOUNDARY_NEIGHBORS})
    else:
        b.write_table(_status_table("NOT_APPLICABLE", "spatial coordinates unavailable; boundary/spatial coherence figures not produced"),
                      lvl, "boundary_status", title="边界分析状态", caption="缺少空间坐标，边界与空间一致性图降级。")
        _not_applicable(ctx, "boundary_spatial", "spatial coordinates unavailable", lvl)
    # permutation heatmap & null hist
    zperm = np.full((n_dom, n_dom), np.nan)
    for i, sa in enumerate(cats):
        for j, tb in enumerate(cats):
            row = perm_df[(perm_df["source"] == sa) & (perm_df["target"] == tb)]
            if len(row):
                zperm[i, j] = float(row["z_perm"].iloc[0]) if pd.notna(row["z_perm"].iloc[0]) else np.nan
    fig, ax = plt.subplots(figsize=(max(5.0, 0.42 * n_dom + 1.8), max(4.2, 0.42 * n_dom + 1.4)))
    if np.isfinite(zperm).any():
        vmax = max(3.0, float(np.nanmax(np.abs(zperm))))
        im = ax.imshow(np.nan_to_num(zperm, nan=0.0), cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax)
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Permutation z-score")
    else:
        ax.text(0.5, 0.5, "label permutation unavailable", ha="center", va="center")
    ax.set_xticks(range(n_dom)); ax.set_xticklabels(cats, rotation=90, fontsize=6)
    ax.set_yticks(range(n_dom)); ax.set_yticklabels(cats, fontsize=6)
    ax.set_title("Label-permutation neighbourhood enrichment z", loc="left")
    b.save_figure(fig, lvl, "nhood_permutation_heatmap", title="标签置换邻域富集 z-score 热图",
                  caption=f"随机置换域标签 {N_PERM_NHOOD} 次得到接触零分布，展示 {n_dom} 个域的置换 z-score；控制域大小后的空间富集。",
                  how_to="与交付包解析 z 值方向一致则结果稳健；差异大提示解析近似或边界效应。",
                  method="固定 6-NN 空间图，随机置换域标签 100 次，计算 (obs - null_mean)/null_sd。",
                  params={"n_perm": N_PERM_NHOOD, "n_domains": n_dom})
    if null_cache:
        stack = null_cache["stack"]; obs_m = null_cache["obs"]
        # top non-self or self pair by obs - null_mean
        diffs = [(obs_m[i, j] - np.mean(stack[i, j]), i, j) for i in range(n_dom) for j in range(n_dom)]
        diffs.sort(key=lambda x: -abs(x[0]))
        _, bi, bj = diffs[0]
        fig, ax = plt.subplots(figsize=(5.0, 3.4))
        ax.hist(stack[bi, bj], bins=20, color=theme.color("grid"), edgecolor="white", linewidth=0.4, label="null contacts")
        ax.axvline(obs_m[bi, bj], color=theme.color("accent"), lw=1.6, label=f"observed={obs_m[bi, bj]:.0f}")
        ax.set_xlabel("Domain-pair contact count"); ax.set_ylabel("Permutations")
        ax.set_title(f"Permutation null for {cats[bi]} -> {cats[bj]}", loc="left")
        ax.legend(frameon=False, fontsize=7)
        b.save_figure(fig, lvl, "nhood_permutation_null_hist", title="最强邻域接触的置换零分布",
                      caption=f"对 {cats[bi]} -> {cats[bj]} 域对的 {N_PERM_NHOOD} 次标签置换接触数分布与观测值（{obs_m[bi, bj]:.0f}）对比。",
                      how_to="观测值位于零分布右尾之外表示空间邻接显著多于随机标签排列。",
                      method="保持各域 spot 数与 6-NN 空间图不变，随机置换域标签生成接触计数零分布。",
                      params={"source": cats[bi], "target": cats[bj], "n_perm": N_PERM_NHOOD})
    # structure metrics bar (panels)
    if has_coords:
        keys = ["same_domain_neighbor_fraction", "expected_same_domain_fraction", "boundary_spot_fraction",
                "clark_evans_ratio", "domain_mixing_index"]
        vals = []
        labs = []
        for kname in keys:
            row = struct_df[struct_df["metric"] == kname]
            if len(row) and pd.notna(row["value"].iloc[0]):
                vals.append(float(row["value"].iloc[0])); labs.append(kname)
        if vals:
            fig, ax = plt.subplots(figsize=(max(5.4, 0.55 * len(vals) + 1.8), 3.4))
            ax.bar(range(len(vals)), vals, color=[theme.categorical(i) for i in range(len(vals))], width=0.65)
            ax.set_xticks(range(len(vals))); ax.set_xticklabels(labs, rotation=25, ha="right", fontsize=7)
            ax.set_title("Global spatial structure metrics", loc="left")
            b.save_figure(fig, lvl, "spatial_structure_metrics_bar", title="组织结构描述性度量汇总图",
                          caption=f"展示 {len(vals)} 个全局空间结构指标（同域近邻比例、随机期望、边界比例、Clark–Evans 比值、混合指数）；仅作描述性度量。",
                          how_to="同域比例明显高于期望且 Clark–Evans<1 支持空间聚集；混合指数接近 1 表示域间充分交织。",
                          method="基于 6-NN 空间图与域标签计算各描述性指标并绘图。",
                          params={"n_metrics": len(vals)})
    _module_ok(ctx, "neighborhood")


# --------------------------------------------------------------------------- shared cell-type marker scoring


def _compute_celltype_scores(ctx: dict[str, Any]) -> dict[str, Any] | None:
    if "celltype" in ctx["cache"]:
        return ctx["cache"]["celltype"]
    panels = _load_panels()
    ctx["cache"]["panels"] = panels
    if not ctx.get("has_expr") or len(panels) == 0:
        ctx["cache"]["celltype"] = None
        return None
    info = ctx["expr_info"]
    X = info["expr"]
    n_spots = X.shape[0]
    labels = np.asarray(ctx["labels"]).astype(str)
    panel_rows = []
    score_cols: dict[str, np.ndarray] = {}
    detect_cols: dict[str, np.ndarray] = {}
    present_cols: dict[str, list[str]] = {}
    for _, prow in panels.iterrows():
        markers = list(prow["markers"])
        present: list[tuple[str, str, int]] = []
        for m in markers:
            j = info["gene_upper"].get(str(m).upper())
            if j is not None:
                present.append((str(m), str(info["genes"][int(j)]), int(j)))
        if present:
            z_mat = []
            det_mat = []
            for _m, gene_actual, j in present:
                col = X[:, j]
                x = np.asarray(col.todense()).ravel() if sp.issparse(col) else np.asarray(col).ravel()
                mu = float(np.mean(x)); sd = float(np.std(x, ddof=0))
                z = (x - mu) / sd if sd > 1e-12 else np.zeros_like(x)
                z_mat.append(z)
                det_mat.append((x > 0).astype(float))
            score = np.mean(np.vstack(z_mat), axis=0)
            detect = np.mean(np.vstack(det_mat), axis=0)
            score_cols[str(prow["panel_id"])] = score
            detect_cols[str(prow["panel_id"])] = detect
            present_cols[str(prow["panel_id"])] = [p[0] for p in present]
        panel_rows.append({
            "panel_id": str(prow["panel_id"]), "label": str(prow["label"]),
            "group": str(prow["group"]), "n_markers": int(len(markers)),
            "n_present": int(len(present)), "present_fraction": _r(len(present) / max(1, len(markers)), 4),
            "markers": ";".join(markers), "present_markers": ";".join(p[0] for p in present),
            "source": str(prow["source"]), "license": str(prow["license"]),
        })
    panel_df = pd.DataFrame(panel_rows)
    qualified = [p for p, col in score_cols.items() if panel_df.set_index("panel_id").loc[p, "n_present"] >= 2]
    if len(qualified) < 2:
        qualified = [p for p in score_cols if panel_df.set_index("panel_id").loc[p, "n_present"] >= 1]
    if not qualified:
        ctx["cache"]["celltype"] = None
        return None
    panel_ids = [str(p) for p in panels["panel_id"] if p in qualified]
    score_df = pd.DataFrame({p: score_cols[p] for p in panel_ids})
    detect_df = pd.DataFrame({p: detect_cols[p] for p in panel_ids})
    # softmax relative composition across qualified panels
    mat = score_df.to_numpy(dtype=float)
    mat_clip = np.clip(mat, -10.0, 10.0)
    mat_shift = mat_clip - mat_clip.max(axis=1, keepdims=True)
    exp_m = np.exp(mat_shift)
    prop_mat = exp_m / np.maximum(exp_m.sum(axis=1, keepdims=True), 1e-12)
    prop_df = pd.DataFrame(prop_mat, columns=panel_ids)
    top_idx = np.argmax(prop_mat, axis=1)
    order = np.argsort(-prop_mat, axis=1)
    top_prop = prop_mat[np.arange(n_spots), top_idx]
    second_prop = np.where(prop_mat.shape[1] > 1, prop_mat[np.arange(n_spots), order[:, 1]], 0.0)
    margin = top_prop - second_prop
    label_map = panel_df.set_index("panel_id")["label"].to_dict()
    spot_ann = pd.DataFrame({
        "spot": ctx["spots"], "domain": labels,
        "top_panel_id": [panel_ids[i] for i in top_idx],
        "annotated_label": [str(label_map.get(panel_ids[i], panel_ids[i])) for i in top_idx],
        "top_score": score_df.to_numpy()[np.arange(n_spots), top_idx],
        "top_relative_proportion": top_prop,
        "margin_to_second": margin,
        "confidence": np.where(margin >= 0.25, "high", np.where(margin >= 0.10, "moderate", "low")),
    })
    # long spot scores (for confidence / alternative tables)
    long_rows = []
    for i in range(n_spots):
        for j, p in enumerate(panel_ids):
            long_rows.append({
                "spot": ctx["spots"][i], "domain": labels[i], "panel_id": p,
                "label": str(label_map.get(p, p)), "score": _r(score_df.iloc[i, j], 6),
                "relative_proportion": _r(prop_mat[i, j], 6),
                "detect_fraction": _r(detect_df.iloc[i, j], 5),
            })
    long_df = pd.DataFrame(long_rows)
    # domain composition
    dom_rows = []
    for d in _domain_order(labels):
        m = labels == d
        if not m.any():
            continue
        props = prop_mat[m].mean(axis=0)
        sc = mat[m].mean(axis=0)
        top_j = int(np.argmax(props))
        dom_rows.append({
            "domain": d, "n_spots": int(m.sum()), "dominant_panel_id": panel_ids[top_j],
            "dominant_label": str(label_map.get(panel_ids[top_j], panel_ids[top_j])),
            "dominant_proportion": _r(float(props[top_j]), 6),
            **{f"prop_{p}": _r(float(props[j]), 6) for j, p in enumerate(panel_ids)},
            **{f"score_{p}": _r(float(sc[j]), 6) for j, p in enumerate(panel_ids)},
        })
    domain_df = pd.DataFrame(dom_rows)
    # confidence summary
    conf_df = pd.DataFrame([
        {"metric": "panel_coverage_mean", "value": _r(float(panel_df[panel_df["panel_id"].isin(panel_ids)]["present_fraction"].mean()), 4), "note": "present markers / panel markers across qualified panels"},
        {"metric": "mean_top_relative_proportion", "value": _r(float(top_prop.mean()), 4), "note": "softmax relative score, not absolute fraction"},
        {"metric": "mean_margin_to_second", "value": _r(float(margin.mean()), 4), "note": ""},
        {"metric": "n_spots_high_confidence", "value": int((spot_ann["confidence"] == "high").sum()), "note": "margin>=0.25"},
        {"metric": "n_spots_moderate_confidence", "value": int((spot_ann["confidence"] == "moderate").sum()), "note": "0.10<=margin<0.25"},
        {"metric": "n_spots_low_confidence", "value": int((spot_ann["confidence"] == "low").sum()), "note": "margin<0.10"},
        {"metric": "n_panels_total", "value": int(len(panel_df)), "note": ""},
        {"metric": "n_panels_qualified", "value": int(len(panel_ids)), "note": ">=2 markers present"},
        {"metric": "limitation", "value": "marker-based relative score (softmax); NOT cell2location/RCTD absolute proportions", "note": "no single-cell reference used"},
    ])
    out = {
        "panels": panel_df, "qualified_ids": panel_ids, "scores": score_df,
        "detections": detect_df, "proportions": prop_df, "spot_annotation": spot_ann,
        "long_scores": long_df, "domain_composition": domain_df, "confidence": conf_df,
        "method": "marker-based relative scoring: per-gene z-score across spots, mean within panel marker set; "
                  "softmax over qualified panels gives relative composition (not absolute cell fractions)",
    }
    ctx["cache"]["celltype"] = out
    return out


# --------------------------------------------------------------------------- enrichment (ORA + GSEA)


def _compute_enrichment(ctx: dict[str, Any]) -> dict[str, Any]:
    if "enrichment" in ctx["cache"]:
        return ctx["cache"]["enrichment"]
    alpha = ctx["alpha"]
    organism = _detect_organism(ctx)
    loaded, status_rows = _gene_set_sources(ctx, organism)
    status_df = pd.DataFrame(status_rows)
    # gene universe
    if ctx.get("has_expr"):
        genes_all = [str(g) for g in ctx["expr_info"]["genes"]]
    else:
        gene_set = []
        if ctx.get("hvg") is not None and len(ctx["hvg"]):
            gene_set += ctx["hvg"].iloc[:, 0].astype(str).tolist()
        if ctx.get("markers") is not None and len(ctx["markers"]) and "gene" in ctx["markers"].columns:
            gene_set += ctx["markers"]["gene"].astype(str).tolist()
        dm = ctx.get("domain_mean")
        if dm is not None and len(dm):
            gene_set += [str(g) for g in dm.index]
        genes_all = list(dict.fromkeys(gene_set))
    genes_upper = {g.upper(): g for g in genes_all}
    universe_upper = set(genes_upper)
    n_universe = len(universe_upper)
    # marker sets per domain
    markers = ctx.get("markers")
    marker_sets: dict[str, set[str]] = {}
    if markers is not None and len(markers) and {"cluster", "gene"}.issubset(markers.columns):
        rank_col = "rank" if "rank" in markers.columns else "score"
        for d, sub in markers.groupby(markers["cluster"].astype(str), sort=True):
            sub = sub.copy()
            sub["_rank"] = pd.to_numeric(sub[rank_col], errors="coerce")
            if "padj" in sub.columns:
                sub["_padj"] = pd.to_numeric(sub["padj"], errors="coerce")
            else:
                sub["_padj"] = np.nan
            sub = sub.sort_values(["_padj", "_rank"], ascending=[True, True], na_position="last", kind="mergesort")
            sel = sub.head(max(30, ctx["top_n"]) * 2)
            genes = [g.upper() for g in sel["gene"].astype(str) if g.upper() in universe_upper]
            if len(genes) < min(10, len(sub)):
                genes = [g.upper() for g in sub["gene"].astype(str)[:50] if g.upper() in universe_upper]
            if genes:
                marker_sets[str(d)] = set(genes[:max(ctx["top_n"], 30)])
    # SVG marker set as an additional set
    svg = ctx.get("svg")
    if svg is not None and len(svg) and "gene" in svg.columns:
        sub = svg.copy()
        if "padj" in sub.columns:
            sub["_padj"] = pd.to_numeric(sub["padj"], errors="coerce")
            sub = sub.sort_values("_padj", kind="mergesort")
        genes = [g.upper() for g in sub["gene"].astype(str).head(60) if g.upper() in universe_upper]
        if len(genes) >= 3:
            marker_sets["SVG_top"] = set(genes[:50])
    # pre-map gene sets to universe
    mapped_collections: dict[str, dict[str, set[str]]] = {}
    for cname, cinfo in loaded.items():
        mapped: dict[str, set[str]] = {}
        for term, members in cinfo["sets"].items():
            hit = {str(m).upper() for m in members if str(m).upper() in universe_upper}
            if 5 <= len(hit) <= 500:
                mapped[term] = hit
        if mapped:
            mapped_collections[cname] = mapped
    # ORA
    ora_rows: list[dict[str, Any]] = []
    ora_summary_rows: list[dict[str, Any]] = []
    if marker_sets and n_universe > 0 and mapped_collections:
        for cname, mapped in mapped_collections.items():
            terms = list(mapped.keys())
            set_sizes = np.array([len(mapped[t]) for t in terms], dtype=float)
            for dom_name, cand_set in marker_sets.items():
                K = len(cand_set)
                if K == 0:
                    continue
                hits = np.array([len(cand_set & mapped[t]) for t in terms], dtype=int)
                pvals = stats.hypergeom.sf(hits - 1, n_universe, set_sizes.astype(int), K)
                pvals = np.where(np.isfinite(pvals), pvals, 1.0)
                pvals_adj = _bh(pvals)
                expected = set_sizes * K / max(1, n_universe)
                fold = np.where(expected > 0, hits / expected, np.nan)
                cand_idx = [i for i in range(len(terms)) if hits[i] > 0]
                cand_idx.sort(key=lambda i: (float(pvals_adj[i]), -int(hits[i]), terms[i]))
                top_idx = cand_idx[:20]
                for i in top_idx:
                    genes_hit = sorted(cand_set & mapped[terms[i]])
                    ora_rows.append({
                        "gene_set": dom_name, "collection": cname, "term": str(terms[i]),
                        "set_size": int(set_sizes[i]), "n_query_genes": int(K),
                        "n_hit": int(hits[i]), "expected_hits": _r(expected[i], 4),
                        "fold_enrichment": _r(fold[i], 4), "pvalue": _r(pvals[i], 12),
                        "padj": _r(pvals_adj[i], 12), "significant": bool(pvals_adj[i] < alpha),
                        "genes_hit": ";".join(genes_hit[:30]),
                    })
                ora_summary_rows.append({
                    "gene_set": dom_name, "collection": cname, "n_terms_tested": int(len(terms)),
                    "n_terms_hit": int((hits > 0).sum()), "n_significant": int((pvals_adj < alpha).sum()),
                    "min_pvalue": _r(float(pvals.min()), 12), "min_padj": _r(float(pvals_adj.min()), 12),
                    "n_query_genes": int(K),
                })
    ora_df = pd.DataFrame(ora_rows) if ora_rows else _status_table(
        "NOT_APPLICABLE", "no marker sets or overlapping gene sets available")
    ora_summary_df = pd.DataFrame(ora_summary_rows) if ora_summary_rows else _status_table(
        "NOT_APPLICABLE", "no marker sets or overlapping gene sets available")
    # GSEA ranking metrics per domain
    rank_metrics: dict[str, pd.Series] = {}
    rank_metric_name = ""
    if ctx.get("has_expr") and ctx.get("has_domains"):
        info = ctx["expr_info"]
        X = info["expr"].tocsr()
        labels = np.asarray(ctx["labels"]).astype(str)
        doms = _domain_order(labels)
        D = len(doms)
        n = X.shape[0]
        codes = np.array([doms.index(x) for x in labels], dtype=int)
        H = sp.csr_matrix((np.ones(n), (np.arange(n), codes)), shape=(n, D))
        X2 = X.multiply(X)
        s_mat = H.T @ X
        sq_mat = H.T @ X2
        sums = np.asarray(s_mat.todense()) if sp.issparse(s_mat) else np.asarray(s_mat)
        sumsq = np.asarray(sq_mat.todense()) if sp.issparse(sq_mat) else np.asarray(sq_mat)
        counts = np.bincount(codes, minlength=D).astype(float)
        tot_sum = np.asarray(X.sum(axis=0)).ravel()
        tot_sq = np.asarray(X2.sum(axis=0)).ravel()
        gene_names = [str(g) for g in info["genes"]]
        for di, d in enumerate(doms):
            n_in = max(1.0, counts[di]); n_out = max(1.0, n - counts[di])
            mean_in = sums[di] / n_in
            var_in = np.maximum(sumsq[di] / n_in - mean_in ** 2, 0.0)
            mean_out = (tot_sum - sums[di]) / n_out
            var_out = np.maximum((tot_sq - sumsq[di]) / n_out - mean_out ** 2, 0.0)
            se = np.sqrt(var_in / n_in + var_out / n_out + 1e-8)
            metric = (mean_in - mean_out) / se
            rank_metrics[d] = pd.Series(metric, index=gene_names)
        rank_metric_name = "welch_t_like_domain_vs_rest (log-normalized expression)"
    elif ctx.get("domain_mean") is not None and len(ctx.get("domain_mean")):
        dm = ctx["domain_mean"].apply(pd.to_numeric, errors="coerce")
        for c in dm.columns:
            others = dm.drop(columns=[c]).mean(axis=1)
            metric = dm[c] - others
            rank_metrics[str(c)] = metric
        rank_metric_name = "mean_expression_difference_from_domain_mean_table"
    gsea_collections = {k: v for k, v in mapped_collections.items() if k in ("hallmark", "go:cc", "go:mf", "reactome")}
    gsea_hallmark_rows: list[dict[str, Any]] = []
    gsea_top_rows: list[dict[str, Any]] = []
    running_curves: dict[str, Any] = {}
    if rank_metrics and gsea_collections:
        rng = np.random.default_rng(ctx["seed"])
        for dom_name, metric_series in rank_metrics.items():
            primary = pd.DataFrame({"gene": metric_series.index, "metric": metric_series.to_numpy(dtype=float)})
            primary["upper"] = primary["gene"].str.upper()
            primary = primary.dropna(subset=["metric"]).drop_duplicates("upper", keep="first")
            primary = primary.sort_values(["metric", "upper"], ascending=[False, True], kind="mergesort").reset_index(drop=True)
            N = len(primary)
            if N < 10:
                continue
            metric_arr = primary["metric"].to_numpy(dtype=float)
            abs_w = np.abs(metric_arr)
            upper_to_pos = {str(u): i for i, u in enumerate(primary["upper"])}
            for cname, mapped in gsea_collections.items():
                term_es: list[tuple[str, float, np.ndarray, np.ndarray]] = []
                for term, gene_set in mapped.items():
                    pos = np.array(sorted(upper_to_pos[g] for g in gene_set if g in upper_to_pos), dtype=int)
                    m = len(pos)
                    if m < 5 or m > max(10, N // 2):
                        continue
                    w = abs_w[pos] + 1e-9
                    total_w = w.sum()
                    cum = np.cumsum(w) / total_w
                    idx0 = np.arange(m)
                    miss_after = (pos - idx0) / float(N - m)
                    diff_after = cum - miss_after
                    cum_before = np.concatenate([[0.0], cum[:-1]])
                    miss_before = (pos - idx0) / float(N - m)
                    diff_before = cum_before - miss_before
                    pos_max = float(np.max(np.maximum(diff_after, diff_before)))
                    neg_min = float(np.min(np.minimum(diff_after, diff_before)))
                    es = pos_max if abs(pos_max) >= abs(neg_min) else neg_min
                    term_es.append((str(term), es, pos, w))
                if not term_es:
                    continue
                term_es.sort(key=lambda x: -abs(x[1]))
                # Hallmark: score all; other collections: score top 30 by |ES|
                n_compute = len(term_es) if cname == "hallmark" else min(30, len(term_es))
                sel_terms = term_es[:n_compute]
                # null distributions by unique size (gene-set permutation)
                size_cache: dict[int, np.ndarray] = {}
                for term, es, pos, w in sel_terms:
                    m = len(pos)
                    if m not in size_cache:
                        P = N_PERM_GSEA
                        # random sets of size m
                        rand_pos = np.empty((P, m), dtype=int)
                        for pi in range(P):
                            rand_pos[pi] = np.sort(rng.choice(N, size=m, replace=False))
                        rw = abs_w[rand_pos] + 1e-9
                        rtot = rw.sum(axis=1, keepdims=True)
                        rcum = np.cumsum(rw, axis=1) / rtot
                        ridx = np.arange(m)[None, :]
                        rmiss = (rand_pos - ridx) / float(N - m)
                        rda = rcum - rmiss
                        rcb = np.concatenate([np.zeros((P, 1)), rcum[:, :-1]], axis=1)
                        rdb = rcb - rmiss
                        rpos_max = np.max(np.maximum(rda, rdb), axis=1)
                        rneg_min = np.min(np.minimum(rda, rdb), axis=1)
                        null_es = np.where(np.abs(rpos_max) >= np.abs(rneg_min), rpos_max, rneg_min)
                        size_cache[m] = null_es
                    null_es = size_cache[m]
                    p_perm = float((np.sum(np.abs(null_es) >= abs(es)) + 1) / (N_PERM_GSEA + 1))
                    mean_abs_null = float(np.mean(np.abs(null_es)))
                    nes = es / mean_abs_null if mean_abs_null > 1e-12 else es
                    leading = [str(primary["gene"].iloc[int(p)]) for p in pos[:6]]
                    row = {
                        "domain": dom_name, "collection": cname, "term": term,
                        "set_size": int(m), "es": _r(es, 6), "nes": _r(nes, 6),
                        "pvalue_perm": _r(p_perm, 6), "null_mean_abs_es": _r(mean_abs_null, 6),
                        "n_perm": N_PERM_GSEA, "rank_metric": rank_metric_name,
                        "leading_genes": ";".join(leading),
                        "direction": "enriched_in_domain" if es >= 0 else "depleted_in_domain",
                    }
                    if cname == "hallmark":
                        gsea_hallmark_rows.append(row)
                    gsea_top_rows.append(row)
                # running curves for top hallmark term of first 3 domains
                if cname == "hallmark" and dom_name in sorted(rank_metrics)[:3]:
                    term, es, pos, w = sel_terms[0]
                    m = len(pos)
                    hit_mask = np.zeros(N, dtype=bool); hit_mask[pos] = True
                    weights = np.zeros(N); weights[pos] = abs_w[pos] / max(1e-12, abs_w[pos].sum())
                    running = np.cumsum(weights) - np.cumsum(~hit_mask) / max(1, N - m)
                    running_curves[dom_name] = {"term": term, "es": es, "running": running, "hit_mask": hit_mask,
                                               "n_genes": N}
    if gsea_hallmark_rows:
        hdf = pd.DataFrame(gsea_hallmark_rows)
        hdf["padj"] = hdf.groupby("domain")["pvalue_perm"].transform(lambda s: _bh(s.to_numpy()))
        hallmark_df = hdf
    else:
        hallmark_df = _status_table("NOT_APPLICABLE", "no ranking metric or hallmark gene sets available")
    if gsea_top_rows:
        tdf = pd.DataFrame(gsea_top_rows)
        # keep top 20 per domain × collection by |nes|
        parts = []
        for (dom_name, cname), sub in tdf.groupby(["domain", "collection"], sort=True):
            sub = sub.assign(_abs=sub["nes"].abs()).sort_values("_abs", ascending=False, kind="mergesort").drop(columns=["_abs"])
            parts.append(sub.head(20))
        gsea_top_df = pd.concat(parts, ignore_index=True) if parts else _status_table("NOT_APPLICABLE", "no GSEA terms")
    else:
        gsea_top_df = _status_table("NOT_APPLICABLE", "no GSEA results")
    # ORA/GSEA summary status
    env_note = ("bundled Hallmark/GO CC/GO MF only (clean clone)" if not any(
        r["collection"] in ("go:bp", "reactome", "wikipathways") and r["available"] for r in status_rows)
        else "bundled Hallmark/GO CC/GO MF plus cache-derived GO BP/Reactome/WikiPathways")
    out = {
        "organism": organism, "status_df": status_df, "ora_df": ora_df,
        "ora_summary": ora_summary_df, "gsea_hallmark": hallmark_df,
        "gsea_top": gsea_top_df, "running_curves": running_curves,
        "rank_metric_name": rank_metric_name, "env_note": env_note,
        "n_collections": len(mapped_collections),
        "marker_sets": {k: sorted(v) for k, v in marker_sets.items()},
        "hallmark_sets": loaded.get("hallmark", {}).get("sets", {}),
        "loaded_collections": list(loaded.keys()),
    }
    ctx["cache"]["enrichment"] = out
    return out


# --------------------------------------------------------------------------- tumour hallmark signatures


def _tumor_categories() -> dict[str, str]:
    mapping: dict[str, str] = {}
    for cat, sets in TUMOR_HALLMARK_CATEGORIES.items():
        for s in sets:
            mapping.setdefault(str(s).upper(), cat)
    return mapping


def _compute_tumor_scores(ctx: dict[str, Any]) -> dict[str, Any] | None:
    if "tumor" in ctx["cache"]:
        return ctx["cache"]["tumor"]
    if not ctx.get("has_expr"):
        ctx["cache"]["tumor"] = None
        return None
    enrichment = _compute_enrichment(ctx)
    hallmark_sets = enrichment.get("hallmark_sets") or {}
    if not hallmark_sets:
        ctx["cache"]["tumor"] = None
        return None
    info = ctx["expr_info"]
    X = info["expr"]
    n = X.shape[0]
    if n < 3:
        ctx["cache"]["tumor"] = None
        return None
    dense = X.toarray().astype(np.float32)
    n_genes = dense.shape[1]
    ranks = stats.rankdata(dense, axis=1, method="average").astype(np.float32)
    del dense
    cat_map = _tumor_categories()
    def_rows = []
    score_cols: dict[str, pd.Series] = {}
    scored_sigs: list[str] = []
    if n_genes > 1:
        for sig_name in sorted(hallmark_sets):
            members = hallmark_sets[sig_name]
            cols = [info["gene_upper"][str(m).upper()] for m in members if str(m).upper() in info["gene_upper"]]
            cols = sorted(set(int(c) for c in cols))
            cat = cat_map.get(str(sig_name).upper(), "other")
            scored = len(cols) >= 2
            def_rows.append({
                "signature": sig_name, "category": cat,
                "tumor_related": bool(cat != "other"), "n_genes_total": int(len(members)),
                "n_genes_present": int(len(cols)), "scored": bool(scored),
                "source": "MSigDB Hallmark (H), CC BY 4.0",
                "license": "CC BY 4.0 (MSigDB); gene set membership facts",
            })
            if scored:
                mean_rank = ranks[:, cols].mean(axis=1)
                score = 2.0 * ((mean_rank - 1.0) / max(1.0, n_genes - 1.0) - 0.5)
                score_cols[sig_name] = pd.Series(score, index=ctx["spots"])
                scored_sigs.append(sig_name)
    del ranks
    definitions = pd.DataFrame(def_rows)
    if not scored_sigs:
        ctx["cache"]["tumor"] = None
        return None
    tumor_sigs = [d["signature"] for d in def_rows if d["scored"] and d["tumor_related"]]
    selected = tumor_sigs if tumor_sigs else scored_sigs
    spot_scores = pd.DataFrame({"spot": ctx["spots"], "domain": np.asarray(ctx["labels"]).astype(str)})
    for sig in selected:
        spot_scores[sig] = score_cols[sig].to_numpy(dtype=float)
    spot_scores["mean_tumor_score"] = spot_scores[selected].mean(axis=1)
    labels = np.asarray(ctx["labels"]).astype(str)
    dom_rows = []
    for sig in scored_sigs:
        vals = score_cols[sig].to_numpy(dtype=float)
        cat = cat_map.get(str(sig).upper(), "other")
        for d in _domain_order(labels):
            m = labels == d
            if m.any():
                dom_rows.append({
                    "domain": d, "signature": sig, "category": cat,
                    "tumor_related": bool(cat != "other"),
                    "mean_score": _r(float(np.mean(vals[m])), 6),
                    "sd_score": _r(float(np.std(vals[m])), 6),
                    "median_score": _r(float(np.median(vals[m])), 6), "n_spots": int(m.sum()),
                })
    domain_scores = pd.DataFrame(dom_rows)
    top_dom = domain_scores[domain_scores["tumor_related"]].sort_values("mean_score", ascending=False).head(1) if any(
        domain_scores["tumor_related"]) else domain_scores.sort_values("mean_score", ascending=False).head(1)
    summary = pd.DataFrame([
        {"metric": "n_hallmark_sets_total", "value": int(len(hallmark_sets)), "note": ""},
        {"metric": "n_signatures_scored", "value": int(len(scored_sigs)), "note": ">=2 marker genes present"},
        {"metric": "n_tumor_related_scored", "value": int(len(tumor_sigs)), "note": "categories: proliferation/emt/hypoxia/angiogenesis/immune/apoptosis/metabolism/stroma"},
        {"metric": "n_spots", "value": int(n), "note": ""},
        {"metric": "top_signature_domain", "value": str(top_dom["domain"].iloc[0]) if len(top_dom) else "", "note": ""},
        {"metric": "top_signature", "value": str(top_dom["signature"].iloc[0]) if len(top_dom) else "", "note": ""},
        {"metric": "top_signature_mean_score", "value": _r(float(top_dom["mean_score"].iloc[0]), 6) if len(top_dom) else np.nan, "note": ""},
        {"metric": "method", "value": "rank-based ssGSEA-style signature score over all genes (mean normalized rank of signature genes, scaled to [-1,1]; not R GSVA kernel density)", "note": "exploratory"},
        {"metric": "limitation", "value": "rank-based signature enrichment is relative per spot and depends on gene set coverage; not clinical classification", "note": ""},
    ])
    out = {
        "definitions": definitions, "spot_scores": spot_scores, "domain_scores": domain_scores,
        "summary": summary, "selected_signatures": selected, "scored_signatures": scored_sigs,
        "tumor_signatures": tumor_sigs,
        "method": "rank-based ssGSEA-style score (mean per-spot normalized gene rank within Hallmark set, 2*(mean_rank_norm-0.5), range [-1,1]); not GSVA kernel density",
    }
    ctx["cache"]["tumor"] = out
    return out


# --------------------------------------------------------------------------- CNV proxy (inferCNV-like)


def _read_local_chrom_map(ctx: dict[str, Any], genes: list[str]) -> tuple[pd.DataFrame | None, str]:
    package = ctx["package"]
    for rel in ("01.RawData/gene_chromosome_map.tsv", "01.RawData/gene_positions.tsv",
                "gene_chromosome_map.tsv"):
        p = package / rel
        if p.is_file():
            try:
                df = pd.read_csv(p, sep="\t")
                cols = {c.lower(): c for c in df.columns}
                gcol = cols.get("gene") or cols.get("symbol") or df.columns[0]
                ccol = cols.get("chr") or cols.get("chrom") or cols.get("chromosome")
                pcol = cols.get("pos") or cols.get("position") or cols.get("start")
                if ccol:
                    out = pd.DataFrame({"gene": df[gcol].astype(str), "chr": df[ccol].astype(str)})
                    out["loc"] = pd.to_numeric(df[pcol], errors="coerce") if pcol else np.nan
                    return out, "package_local_gene_chromosome_map"
            except Exception:  # noqa: BLE001
                continue
    rscript = shutil.which("Rscript")
    if not rscript:
        return None, "Rscript unavailable and no local chromosome map"
    organism = _detect_organism(ctx)
    pkg_name = "org.Mm.eg.db" if organism == "mouse" else "org.Hs.eg.db"
    tmp_dir = Path(tempfile.mkdtemp(prefix="omicsflow_spatial_cnv_"))
    try:
        genes_file = tmp_dir / "genes.txt"
        out_file = tmp_dir / "map.tsv"
        r_file = tmp_dir / "map.R"
        genes_file.write_text("\n".join(genes) + "\n", encoding="utf-8")
        r_code = f"""
suppressPackageStartupMessages(suppressWarnings({{
  ok <- requireNamespace("{pkg_name}", quietly=TRUE)
}}))
if (!ok) quit(status=3)
library("{pkg_name}", character.only=TRUE)
suppressPackageStartupMessages(library(AnnotationDbi))
genes <- readLines("{genes_file.as_posix()}", warn=FALSE)
genes <- unique(genes[genes != ""])
map <- function(col) {{
  suppressMessages(suppressWarnings(mapIds(get("{pkg_name}"), keys=genes, column=col, keytype="SYMBOL", multiVals="first")))
}}
chr <- map("CHR")
loc <- map("CHRLOC")
out <- data.frame(gene=genes, chr=ifelse(is.na(chr), "", as.character(chr)),
                  loc=ifelse(is.na(loc), "", as.character(loc)), stringsAsFactors=FALSE)
write.table(out, "{out_file.as_posix()}", sep="\\t", quote=FALSE, row.names=FALSE, col.names=TRUE, na="")
"""
        r_file.write_text(r_code, encoding="utf-8")
        env = dict(os.environ)
        cache_rlib = Path(__file__).resolve().parents[2] / ".cache" / "Rlib"
        if cache_rlib.is_dir():
            existing = env.get("R_LIBS", "")
            env["R_LIBS"] = str(cache_rlib) + (os.pathsep + existing if existing else "")
        proc = subprocess.run([rscript, "--vanilla", str(r_file)], capture_output=True, text=True, timeout=25, env=env)
        if proc.returncode != 0 or not out_file.is_file():
            return None, f"R chromosome mapping failed ({pkg_name}, exit={proc.returncode})"
        mapped = pd.read_csv(out_file, sep="\t", dtype=str).fillna("")
        mapped = mapped[mapped["chr"].astype(str).str.len() > 0]
        if len(mapped) == 0:
            return None, f"no gene symbols mapped via {pkg_name}"
        mapped["loc"] = pd.to_numeric(mapped["loc"], errors="coerce")
        mapped["chr"] = mapped["chr"].astype(str)
        return mapped, f"local_r_annotation:{pkg_name}"
    except Exception as exc:  # noqa: BLE001
        return None, f"R chromosome mapping error: {type(exc).__name__}"
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def _compute_cnv(ctx: dict[str, Any]) -> dict[str, Any] | None:
    if "cnv" in ctx["cache"]:
        return ctx["cache"]["cnv"]
    if not (ctx.get("has_expr") and ctx.get("has_domains")):
        ctx["cache"]["cnv"] = None
        return None
    info = ctx["expr_info"]
    X = info["expr"].tocsr()
    n, g = X.shape
    if n < 20 or g < 50:
        ctx["cache"]["cnv"] = None
        return None
    mean = np.asarray(X.mean(axis=0)).ravel()
    sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
    var = np.maximum(sq - mean ** 2, 0.0)
    order = np.argsort(-var, kind="mergesort")
    cand_idx = [int(j) for j in order[:min(2500, g)] if mean[j] > 0][:2200]
    if len(cand_idx) < 50:
        ctx["cache"]["cnv"] = None
        return None
    genes = [str(info["genes"][j]) for j in cand_idx]
    mapping, mapsrc = _read_local_chrom_map(ctx, genes)
    if mapping is None or len(mapping) == 0:
        ctx["cache"]["cnv"] = {"unavailable_reason": mapsrc, "mapping": None}
        return ctx["cache"]["cnv"]
    valid_chr = {str(i) for i in range(1, 23)} | {"X", "Y", "MT", "M"}
    mapping = mapping[mapping["chr"].isin(valid_chr)].copy()
    mapping = mapping.drop_duplicates("gene", keep="first")
    # order chromosomes naturally
    def chr_key(c: str):
        c = str(c)
        if c.isdigit():
            return (0, int(c))
        if c == "X":
            return (1, 0)
        if c == "Y":
            return (2, 0)
        return (3, c)
    mapping["_chr_order"] = [chr_key(c) for c in mapping["chr"]]
    mapping["_loc_abs"] = mapping["loc"].abs().fillna(1e12)
    mapping = mapping.sort_values(["chr", "_chr_order", "_loc_abs", "gene"], kind="mergesort").reset_index(drop=True)
    num_match = sum(1 for gg in mapping["gene"] if gg.upper() in info["gene_upper"])
    if num_match < 50:
        ctx["cache"]["cnv"] = {"unavailable_reason": "mapped genes not found in expression matrix", "mapping": mapping}
        return ctx["cache"]["cnv"]
    mapped_idx = [info["gene_upper"][gg.upper()] for gg in mapping["gene"] if gg.upper() in info["gene_upper"]]
    map_mask = np.array([gg.upper() in info["gene_upper"] for gg in mapping["gene"]])
    mapping = mapping.loc[map_mask].reset_index(drop=True)
    sub = X[:, mapped_idx].toarray().astype(np.float32)
    mu = sub.mean(axis=0, keepdims=True); sd = sub.std(axis=0, keepdims=True)
    z = np.clip((sub - mu) / np.where(sd == 0, 1.0, sd), -3.0, 3.0)
    del sub
    genes_used = mapping["gene"].astype(str).tolist()
    chrs = mapping["chr"].astype(str).to_numpy()
    window_rows = []
    window_scores = []
    window_meta = []
    win_size = 50
    step = 25
    for chrom in sorted(set(chrs), key=chr_key):
        cols = np.where(chrs == chrom)[0]
        if len(cols) == 0:
            continue
        if len(cols) <= win_size:
            starts = [0]
        else:
            starts = list(range(0, len(cols) - win_size + 1, step))
            if starts[-1] + win_size < len(cols):
                starts.append(len(cols) - win_size)
        for st in starts:
            en = min(len(cols), st + win_size)
            sel = cols[st:en]
            if len(sel) < 5:
                continue
            ws = z[:, sel].mean(axis=1)
            window_scores.append(ws)
            window_meta.append({
                "window_id": f"{chrom}:{len(window_meta) + 1}",
                "chromosome": chrom, "start_gene": genes_used[cols[st]],
                "end_gene": genes_used[cols[en - 1]], "n_genes": int(len(sel)),
                "start_index": int(cols[st]), "end_index": int(cols[en - 1]),
            })
    if not window_scores:
        ctx["cache"]["cnv"] = None
        return None
    Wmat = np.vstack(window_scores).T  # spots × windows
    labels = np.asarray(ctx["labels"]).astype(str)
    doms = _domain_order(labels)
    chrom_scores = {}
    for chrom in sorted(set(chrs), key=chr_key):
        cols = np.where(chrs == chrom)[0]
        if len(cols):
            chrom_scores[chrom] = z[:, cols].mean(axis=1)
    chrom_df = pd.DataFrame(chrom_scores, index=np.arange(n))
    burden = np.mean(np.abs(Wmat), axis=1)
    spot_df = pd.DataFrame({
        "spot": ctx["spots"], "domain": labels, "cnv_score": burden,
        "max_window_score": Wmat.max(axis=1), "min_window_score": Wmat.min(axis=1),
        "n_windows": int(Wmat.shape[1]),
    })
    dom_prof_rows = []
    for d in doms:
        m = labels == d
        if not m.any():
            continue
        for chrom in chrom_df.columns:
            vals = chrom_df[chrom].to_numpy(dtype=float)[m]
            dom_prof_rows.append({
                "domain": d, "chromosome": str(chrom),
                "n_genes": int((chrs == chrom).sum()),
                "mean_cnv_score": _r(float(vals.mean()), 6), "sd_cnv_score": _r(float(vals.std()), 6),
                "n_spots": int(m.sum()),
            })
    dom_prof = pd.DataFrame(dom_prof_rows)
    # window summary across domains
    dom_means = np.zeros((len(doms), Wmat.shape[1]), dtype=float)
    for di, d in enumerate(doms):
        m = labels == d
        dom_means[di] = Wmat[m].mean(axis=0) if m.any() else 0.0
    win_rows = []
    for wi, meta in enumerate(window_meta):
        vals_dom = dom_means[:, wi]
        top_i = int(np.argmax(np.abs(vals_dom)))
        win_rows.append({
            **meta, "top_domain": doms[top_i],
            "top_domain_mean_score": _r(float(vals_dom[top_i]), 5),
            "mean_abs_across_domains": _r(float(np.mean(np.abs(vals_dom))), 5),
            "sd_across_domains": _r(float(np.std(vals_dom)), 5),
        })
    win_df = pd.DataFrame(win_rows)
    status = pd.DataFrame([{
        "status": "ok", "method": "inferCNV-like chromosome-ordered sliding-window expression residual proxy",
        "gene_chromosome_source": mapsrc, "n_genes_requested": int(len(genes)),
        "n_genes_mapped_used": int(len(mapping)), "n_chromosomes": int(len(set(chrs))),
        "n_windows": int(Wmat.shape[1]), "window_size_genes": win_size, "window_step_genes": step,
        "reference": "whole-tissue gene-wise mean/SD (no matched normal reference)",
        "interpretation": "exploratory CNV proxy score; NOT clinical CNV calling; biology/domain expression can confound",
        "reason": "",
    }])
    out = {
        "status": status, "mapping": mapping, "spot_scores": spot_df,
        "domain_profiles": dom_prof, "window_summary": win_df,
        "window_matrix": Wmat, "dom_window_means": dom_means, "doms": doms,
        "chrom_matrix": chrom_df, "method": status["method"].iloc[0],
        "source": mapsrc,
    }
    ctx["cache"]["cnv"] = out
    return out


# --------------------------------------------------------------------------- 07.Markers_Overlay


def _level_markers(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "07.Markers_Overlay"
    markers = ctx.get("markers")
    if markers is None or len(markers) == 0:
        markers = ctx.get("markers_top")
    coords = ctx["coords"]
    has_coords = ctx["has_coords"]
    labels = np.asarray(ctx["labels"]).astype(str)
    n_spots = len(labels)
    seed = ctx["seed"]
    max_pts = ctx["max_spots_plot"]
    alpha = ctx["alpha"]
    if markers is None or len(markers) == 0 or not {"cluster", "gene"}.issubset(markers.columns):
        _not_applicable(ctx, "markers", "07.Markers_Overlay/markers.tsv missing or malformed", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "markers.tsv missing or malformed"),
                      lvl, "marker_status", title="Marker 状态", caption="未能读取 markers.tsv，marker 叠加分析降级。")
        markers_ok = False
        markers = pd.DataFrame(columns=["cluster", "gene", "score", "logfoldchange", "pvalue", "padj", "rank"])
    else:
        markers_ok = True
        markers = markers.copy()
        markers["cluster"] = markers["cluster"].astype(str)
        markers["gene"] = markers["gene"].astype(str)
        for col in ("score", "logfoldchange", "pvalue", "padj", "rank"):
            if col in markers.columns:
                markers[col] = pd.to_numeric(markers[col], errors="coerce")
        if "rank" not in markers.columns:
            markers["rank"] = markers.groupby("cluster")["score"].rank(ascending=False, method="first")
    cats = _domain_order(labels) if n_spots else sorted(markers["cluster"].unique()) if len(markers) else []
    if markers_ok and len(markers):
        msum = []
        for d in cats:
            sub = markers[markers["cluster"] == d].copy()
            if not len(sub):
                continue
            sub = sub.sort_values("rank", kind="mergesort")
            top = sub.iloc[0]
            sig = sub[sub["padj"] < alpha] if "padj" in sub.columns else sub.iloc[0:0]
            msum.append({
                "domain": d, "n_marker_rows": int(len(sub)), "n_significant": int(len(sig)),
                "top_gene": str(top["gene"]), "top_rank": int(top["rank"]) if pd.notna(top["rank"]) else 0,
                "top_score": _r(top.get("score"), 5), "top_logfoldchange": _r(top.get("logfoldchange"), 5),
                "top_padj": _r(top.get("padj"), 10),
                "median_score_top20": _r(sub.head(20)["score"].median(), 5) if "score" in sub.columns else np.nan,
            })
        msum_df = pd.DataFrame(msum) if msum else _status_table("NOT_APPLICABLE", "no markers matched domains")
        b.write_table(msum_df, lvl, "marker_summary", title="各域 marker 汇总",
                      caption=f"按空间域汇总 marker 行数、显著数（padj<{alpha}）与排名第一基因（{len(msum_df)} 行）；"
                              f"top marker 包含 {', '.join(msum_df['top_gene'].astype(str).head(5)) if 'top_gene' in msum_df else ''} 等。")
        top_parts = []
        for d in cats:
            sub = markers[markers["cluster"] == d].sort_values("rank", kind="mergesort").head(ctx["top_n"])
            if len(sub):
                part = sub.copy()
                part["domain"] = d
                part["rank_within_domain"] = np.arange(1, len(part) + 1)
                top_parts.append(part)
        top_df = pd.concat(top_parts, ignore_index=True) if top_parts else _status_table("NOT_APPLICABLE", "no top markers")
        b.write_table(top_df, lvl, "marker_top_per_domain", title="每域 top marker 表",
                      caption=f"每个空间域按排名列出前 {ctx['top_n']} 个 marker（共 {len(top_df)} 行），含 score、logfoldchange、p 值与 FDR。",
                      digits=8)
        # marker-SVG overlap table
        svg = ctx.get("svg")
        ov_rows = []
        if svg is not None and len(svg) and {"gene", "padj"}.issubset(svg.columns):
            svg_sig = set(svg.loc[pd.to_numeric(svg["padj"], errors="coerce") < alpha, "gene"].astype(str))
            for d in cats:
                sub = markers[markers["cluster"] == d].sort_values("rank", kind="mergesort").head(20)
                gs = set(sub["gene"].astype(str))
                hit = gs & svg_sig
                ov_rows.append({
                    "domain": d, "n_top_markers": int(len(gs)), "n_svg_significant": int(len(svg_sig)),
                    "n_overlap": int(len(hit)), "overlap_fraction": _r(len(hit) / max(1, len(gs)), 5),
                    "overlap_genes": ";".join(sorted(hit)),
                    "mean_marker_score_overlap": _r(sub[sub["gene"].isin(hit)]["score"].mean(), 5) if hit and "score" in sub.columns else np.nan,
                })
        if ov_rows:
            b.write_table(pd.DataFrame(ov_rows), lvl, "marker_overlap_svg", title="Top marker 与显著 SVG 重叠表",
                          caption=f"每域 top 20 marker 与交付包显著 SVG 集合的重叠基因数、比例与重叠基因名；共 {len(ov_rows)} 个域。",
                          digits=6)
        # marker annotation hits against panels
        panels = ctx["cache"].get("panels")
        if panels is None:
            panels = _load_panels()
            ctx["cache"]["panels"] = panels
        panel_marker_map: dict[str, list[tuple[str, str, str]]] = {}
        for _, prow in panels.iterrows():
            for mk in prow["markers"]:
                panel_marker_map.setdefault(str(mk).upper(), []).append(
                    (str(prow["panel_id"]), str(prow["label"]), str(prow["source"])))
        hit_rows = []
        for d in cats:
            sub = markers[markers["cluster"] == d].sort_values("rank", kind="mergesort").head(15)
            for _, rec in sub.iterrows():
                for pid, plabel, psrc in panel_marker_map.get(str(rec["gene"]).upper(), []):
                    hit_rows.append({
                        "domain": d, "gene": str(rec["gene"]),
                        "marker_rank": int(rec["rank"]) if pd.notna(rec.get("rank")) else 0,
                        "marker_score": _r(rec.get("score"), 5),
                        "marker_logfoldchange": _r(rec.get("logfoldchange"), 5),
                        "panel_id": pid, "panel_label": plabel, "panel_source": psrc,
                    })
        if hit_rows:
            b.write_table(pd.DataFrame(hit_rows), lvl, "marker_celltype_hits", title="已知 marker 命中与细胞类型注释候选表",
                          caption=f"将每域 top 15 marker 与内置公开细胞类型 marker 面板匹配，共命中 {len(hit_rows)} 条"
                                  f"（{len(set(r['panel_id'] for r in hit_rows))} 个面板）；用于域/spot 注释的探索性证据。")
        else:
            b.write_table(_status_table("NOT_APPLICABLE", "top markers did not overlap curated cell-type marker panels"),
                          lvl, "marker_celltype_hits", title="已知 marker 命中表",
                          caption="每域 top marker 未命中内置面板 marker，按诚实降级记录。")
        # canonical markers check
        canon = ctx.get("canon")
        if canon is not None and len(canon) and "gene" in canon.columns:
            cdf = canon.copy()
            cdf["gene"] = cdf["gene"].astype(str)
            for col in ("moran_i", "pvalue", "padj"):
                if col in cdf.columns:
                    cdf[col] = pd.to_numeric(cdf[col], errors="coerce")
            cdf["svg_significant"] = cdf["padj"] < alpha if "padj" in cdf.columns else np.nan
            cdf["panel_id"] = cdf["gene"].map(lambda g: ",".join(sorted({p[0] for p in panel_marker_map.get(str(g).upper(), [])})))
            cdf["panel_label"] = cdf["gene"].map(lambda g: ";".join(sorted({p[1] for p in panel_marker_map.get(str(g).upper(), [])})))
            cdf["matched_curated_panel"] = cdf["panel_id"].astype(str).str.len() > 0
            cdf = cdf.dropna(axis=1, how="all")
            b.write_table(cdf, lvl, "canonical_marker_check", title="经典 marker 空间自相关核对表",
                          caption=f"核对交付包 canonical_markers_moran.tsv 中 {len(cdf)} 个经典 marker 的 Moran's I/FDR 与内置面板匹配状态。",
                          digits=6)
        else:
            b.write_table(_status_table("NOT_APPLICABLE", "canonical_markers_moran.tsv unavailable"),
                          lvl, "canonical_marker_check", title="经典 marker 核对表", caption="缺少 canonical_markers_moran.tsv。")
    # cell-type annotation tables (domain + spot)
    cell = _compute_celltype_scores(ctx)
    if cell is not None:
        panels = cell["panels"]
        domain_comp = cell["domain_composition"].copy()
        labels_unique = _domain_order(labels)
        panel_ids = cell["qualified_ids"]
        score_cols = [f"score_{p}" for p in panel_ids]
        prop_cols = [f"prop_{p}" for p in panel_ids]
        ann_rows = []
        for d in labels_unique:
            row = domain_comp[domain_comp["domain"] == d]
            if not len(row):
                continue
            r0 = row.iloc[0]
            scores = {p: float(r0.get(f"score_{p}", np.nan)) for p in panel_ids}
            props = {p: float(r0.get(f"prop_{p}", np.nan)) for p in panel_ids}
            order_p = sorted(panel_ids, key=lambda p: -props.get(p, -1e9))
            top_p = order_p[0]
            second_p = order_p[1] if len(order_p) > 1 else ""
            top_score = scores.get(top_p, np.nan)
            second_score = scores.get(second_p, np.nan) if second_p else np.nan
            label_map = panels.set_index("panel_id")["label"].to_dict()
            ann_rows.append({
                "domain": d, "n_spots": int(r0.get("n_spots", 0)),
                "top_panel_id": top_p, "top_label": str(label_map.get(top_p, top_p)),
                "top_panel_mean_score": _r(top_score, 5),
                "top_panel_relative_proportion": _r(props.get(top_p, np.nan), 5),
                "second_panel_id": second_p,
                "panel_score_margin": _r(top_score - second_score if np.isfinite(top_score) and np.isfinite(second_score) else np.nan, 5),
                "n_panels_qualified": int(len(panel_ids)),
                "method": "marker-based relative scoring (exploratory)",
                "note": "domain annotation from mean marker-panel z-scores; verify with canonical markers",
            })
        ann_df = pd.DataFrame(ann_rows) if ann_rows else _status_table("NOT_APPLICABLE", "no qualified marker panels")
        b.write_table(ann_df, lvl, "domain_annotation", title="空间域细胞类型注释候选表",
                      caption=f"基于 {len(panel_ids)} 个具备足够 marker 的公开细胞类型面板，为 {len(ann_df)} 个空间域给出相对 marker 评分最高的候选注释；"
                              f"属于探索性 marker 注释，不是单细胞参考定量的绝对比例。")
        spot_ann = cell["spot_annotation"]
        b.write_table(spot_ann, lvl, "spot_annotation", title="逐 spot 注释候选表",
                      caption=f"逐 spot 给出候选细胞类型标签、相对比例、与第二名 margin 及置信度分层；"
                              f"high/moderate/low = {int((spot_ann['confidence']=='high').sum())}/{int((spot_ann['confidence']=='moderate').sum())}/{int((spot_ann['confidence']=='low').sum())} 个 spot。",
                      digits=6)
    else:
        _not_applicable(ctx, "celltype_annotation", "expression matrix unavailable for marker-panel scoring", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "expression matrix unavailable; marker-panel annotation not computed"),
                      lvl, "domain_annotation", title="空间域注释状态", caption="缺少表达矩阵，marker 面板注释降级。")
        b.write_table(_status_table("NOT_APPLICABLE", "expression matrix unavailable; spot annotation not computed"),
                      lvl, "spot_annotation", title="逐 spot 注释状态", caption="缺少表达矩阵，逐 spot 注释降级。")
    # marker figures
    if markers_ok and len(markers):
        cats_present = [d for d in cats if (markers["cluster"] == d).any()]
        # top marker spatial grid
        if ctx.get("has_expr") and has_coords and coords is not None:
            info = ctx["expr_info"]
            top_genes = []
            for d in cats_present:
                sub = markers[markers["cluster"] == d].sort_values("rank", kind="mergesort").head(1)
                if len(sub):
                    g = str(sub["gene"].iloc[0])
                    if g.upper() in info["gene_upper"]:
                        top_genes.append((d, g))
            top_genes = top_genes[:12]
            if top_genes:
                idx_sub = _weights_subset(n_spots, max_pts, seed)
                ncol = 3; nrow = int(math.ceil(len(top_genes) / ncol))
                fig, axes = plt.subplots(nrow, ncol, figsize=(9.4, 2.8 * nrow), squeeze=False)
                for i, ax in enumerate(axes.flat):
                    if i >= len(top_genes):
                        ax.axis("off"); continue
                    d, gene = top_genes[i]
                    vals = _expr_column(ctx, gene)
                    sc = ax.scatter(coords[idx_sub, 0], coords[idx_sub, 1], c=vals[idx_sub], s=6,
                                    cmap=theme.continuous_cmap(), linewidths=0, alpha=0.9)
                    _style_spatial_ax(ax, f"{d}: {gene}")
                fig.suptitle("Top marker spatial expression per domain", x=0.01, ha="left",
                             fontsize=11, fontweight="bold")
                b.save_figure(fig, lvl, "marker_top_spatial_grid", title="各域 top marker 空间表达网格",
                              caption=f"为前 {len(top_genes)} 个空间域各取首位 marker，在空间坐标上映射其 log-normalized 表达（最多 {len(idx_sub)} 个 spot）。",
                              how_to="每个基因应在其对应域区域高表达；若广泛表达则 marker 特异性有限。",
                              method="markers.tsv 每域 top 1 marker，空间坐标连续色阶散点。",
                              params={"n_genes": len(top_genes)})
                # overlay largest domain outline + its top marker
                sizes = pd.Series(labels).value_counts()
                largest = str(sizes.index[0]) if len(sizes) else None
                if largest is not None:
                    sub_gene = [g for d, g in top_genes if d == largest] or [top_genes[0][1]]
                    gene = sub_gene[0]
                    vals = _expr_column(ctx, gene)
                    m_dom = labels == largest
                    fig, ax = plt.subplots(figsize=(5.0, 4.2))
                    ax.scatter(coords[~m_dom, 0], coords[~m_dom, 1], s=4, color=theme.color("grid"), linewidths=0)
                    sc = ax.scatter(coords[m_dom, 0], coords[m_dom, 1], c=vals[m_dom], s=14,
                                    cmap=theme.continuous_cmap(), linewidths=0.2, edgecolors="white")
                    _style_spatial_ax(ax, f"Largest domain {largest}: top marker {gene}")
                    fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="log-normalized expression")
                    b.save_figure(fig, lvl, "marker_overlay_largest_domain", title="最大空间域 top marker 空间叠图",
                                  caption=f"在最大空间域 {largest}（{int(m_dom.sum())} 个 spot）内高亮展示其首位 marker {gene} 的表达，其他域置灰。",
                                  how_to="观察该 marker 是否在目标域内均匀或局灶高表达，以及是否漏到相邻域。",
                                  method="空间坐标散点：背景灰点 + 目标域点的 marker 连续表达着色。",
                                  params={"domain": largest, "gene": gene})
        # marker heatmap across domains
        dm = ctx.get("domain_mean")
        if dm is not None and len(dm):
            top_m = markers.sort_values("rank", kind="mergesort").groupby("cluster", sort=True).head(2)
            genes = [g for g in top_m["gene"].astype(str).tolist() if g in dm.index]
            genes = list(dict.fromkeys(genes))[:30]
            if genes:
                vals = dm.loc[genes].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
                mu = np.nanmean(vals, axis=1, keepdims=True); sd = np.nanstd(vals, axis=1, keepdims=True)
                z = (vals - mu) / np.where(sd == 0, 1, sd)
                fig, ax = plt.subplots(figsize=(max(5.2, 0.5 * dm.shape[1] + 1.8), max(4.4, 0.22 * len(genes) + 1.2)))
                im = ax.imshow(z, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5, interpolation="nearest")
                ax.set_xticks(range(dm.shape[1])); ax.set_xticklabels([str(c) for c in dm.columns], rotation=45, ha="right", fontsize=7)
                ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=6)
                ax.set_title("Top domain markers mean expression across domains (z-score)", loc="left")
                fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="row z-score")
                b.save_figure(fig, lvl, "marker_domain_heatmap", title="各域 top marker 域平均表达热图",
                              caption=f"每域取前 2 个 marker 共 {len(genes)} 个基因，展示其在 {dm.shape[1]} 个域的平均表达（行 z-score）；块对角提示特异性。",
                              how_to="目标域高值、其他域低值的行对应可信 marker；多域高值提示共享程序。",
                              method="markers.tsv 每域 top 2 与 domain_mean_expression.tsv 合并后行 z-score 热图。",
                              params={"n_genes": len(genes), "n_domains": int(dm.shape[1])})
        # dotplot
        if ctx.get("has_expr"):
            info = ctx["expr_info"]
            top_m = markers.sort_values("rank", kind="mergesort").groupby("cluster", sort=True).head(2)
            genes = []
            seen = set()
            for g in top_m["gene"].astype(str).tolist():
                if g.upper() in info["gene_upper"] and g not in seen:
                    genes.append(g); seen.add(g)
            genes = genes[:24]
            if genes and len(cats) >= 1:
                detect = np.zeros((len(genes), len(cats)))
                scaled = np.zeros((len(genes), len(cats)))
                for gi, gene in enumerate(genes):
                    vals = _expr_column(ctx, gene)
                    zvals = (vals - vals.mean()) / (vals.std() + 1e-12)
                    for di, d in enumerate(cats):
                        m = labels == d
                        detect[gi, di] = float((vals[m] > 0).mean()) if m.any() else 0.0
                        scaled[gi, di] = float(zvals[m].mean()) if m.any() else 0.0
                fig, ax = plt.subplots(figsize=(max(5.0, 0.5 * len(cats) + 1.8), max(4.4, 0.24 * len(genes) + 1.0)))
                xx, yy = np.meshgrid(np.arange(len(cats)), np.arange(len(genes)))
                sc = ax.scatter(xx.ravel(), yy.ravel(), s=(detect.ravel() * 90 + 2),
                                c=scaled.ravel(), cmap=theme.diverging_cmap(), edgecolors=theme.color("spine"), linewidths=0.2)
                ax.set_xticks(range(len(cats))); ax.set_xticklabels(cats, rotation=45, ha="right", fontsize=7)
                ax.set_yticks(range(len(genes))); ax.set_yticklabels(genes, fontsize=6)
                ax.invert_yaxis(); ax.set_title("Marker dotplot: size=detection, color=mean z-score", loc="left")
                fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="Scaled mean expression")
                b.save_figure(fig, lvl, "marker_dotplot", title="marker 表达点图（检出比例与标准化均值）",
                              caption=f"每域取前 2 个 marker 共 {len(genes)} 个基因，在 {len(cats)} 个域中展示检出比例（点大小）与标准化平均表达（颜色）。",
                              how_to="目标域大点且深红表示高检出、高表达；用于快速验证 marker 特异性。",
                              method="表达矩阵按域计算检出比例与 per-gene z-score 均值，绘制点图。",
                              params={"n_genes": len(genes), "n_domains": len(cats)})
        # celltype annotation heatmap
        panels = ctx["cache"].get("panels")
        if panels is None:
            panels = _load_panels(); ctx["cache"]["panels"] = panels
        if cell is not None:
            panel_ids = cell["qualified_ids"]
            label_map = panels.set_index("panel_id")["label"].to_dict()
            sc_mat = cell["domain_composition"].set_index("domain")[[f"score_{p}" for p in panel_ids]].astype(float)
            sc_mat.index = [str(x) for x in sc_mat.index]
            if len(sc_mat) and len(sc_mat.columns):
                vals = sc_mat.to_numpy(dtype=float)
                mu = vals.mean(axis=0, keepdims=True); sd = vals.std(axis=0, keepdims=True)
                # normalize per panel across domains for readability
                z = (vals - mu) / np.where(sd == 0, 1, sd)
                fig, ax = plt.subplots(figsize=(max(5.6, 0.42 * len(panel_ids) + 2.0), max(4.2, 0.42 * len(sc_mat) + 1.4)))
                im = ax.imshow(z, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2, vmax=2)
                ax.set_xticks(range(len(panel_ids))); ax.set_xticklabels([str(label_map.get(p, p)) for p in panel_ids], rotation=60, ha="right", fontsize=6)
                ax.set_yticks(range(len(sc_mat.index))); ax.set_yticklabels(sc_mat.index, fontsize=7)
                ax.set_title("Domain × cell-type marker panel score (z-score across domains)", loc="left")
                fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="panel score z-score")
                b.save_figure(fig, lvl, "marker_celltype_annotation_heatmap", title="空间域×细胞类型 marker 面板评分热图",
                              caption=f"展示 {len(sc_mat.index)} 个空间域在 {len(panel_ids)} 个公开 marker 面板上的相对评分（按面板跨域 z-score）；"
                                      f"仅作探索性细胞类型注释候选。",
                              how_to="每列最高域对应注释候选；横跨多列高值提示混合或共性程序。",
                              method="marker 面板平均 z-score 按域均值后在面板维度 z-score 绘制。",
                              params={"n_domains": int(len(sc_mat)), "n_panels": int(len(panel_ids))})
        if cell is not None and has_coords and coords is not None:
            spot_ann = cell["spot_annotation"]
            labs = spot_ann["annotated_label"].astype(str).to_numpy()
            uniq = sorted(set(labs))
            fig, ax = plt.subplots(figsize=(5.6, 4.4))
            pal = theme.categorical_palette()
            for i, lab in enumerate(uniq):
                m = labs == lab
                ax.scatter(coords[m, 0], coords[m, 1], s=7, color=pal[i % len(pal)], linewidths=0,
                           alpha=0.85, label=f"{lab} ({int(m.sum())})")
            _style_spatial_ax(ax, "Spot-level marker-panel annotation candidates")
            ax.legend(frameon=False, fontsize=5, ncol=2, loc="best")
            b.save_figure(fig, lvl, "spot_annotation_map", title="逐 spot 细胞类型注释候选空间图",
                          caption=f"逐 spot 按相对 marker 评分最高面板着色（{len(uniq)} 类，共 {len(labs)} 个 spot）；"
                                  f"高置信 {int((spot_ann['confidence']=='high').sum())} 个；属于相对评分候选而非绝对比例。",
                          how_to="与空间域图对比：若注释在域内一致支持注释；若斑驳混合则降低置信或提示微环境混合。",
                          method="逐 spot marker 面板 z-score 经 softmax 生成相对比例，取最大比例面板标签着色。",
                          params={"n_labels": len(uniq)})
    # enrichment
    enr = _compute_enrichment(ctx)
    b.write_table(enr["status_df"], lvl, "enrichment_status", title="富集分析基因集资源状态",
                  caption=f"记录使用的物种（{enr['organism']}）与各基因集集合来源/许可/可用性：{enr['env_note']}；"
                          f"共 {enr['n_collections']} 个集合有交集并进入 ORA。")
    b.write_table(enr["ora_df"], lvl, "enrichment_ora_top", title="Domain marker ORA 富集 Top 表",
                  caption=f"对 {len(enr.get('marker_sets', {}))} 个 marker 集合（域 marker 与 SVG_top）在可用基因集集合中做超几何 ORA，"
                          f"每个域×集合保留命中数>0 的前 20 条（共 {len(enr['ora_df'])} 行）；FDR 为集合内 BH 校正。",
                  digits=10)
    b.write_table(enr["ora_summary"], lvl, "enrichment_ora_summary", title="ORA 检验汇总表",
                  caption=f"各 marker 集合×基因集集合的检验条目数、命中条目数、显著条目数（FDR<{alpha}）与最小 p 值；共 {len(enr['ora_summary'])} 行。",
                  digits=12)
    b.write_table(enr["gsea_hallmark"], lvl, "enrichment_gsea_hallmark", title="Hallmark GSEA 结果表",
                  caption=f"对每个空间域按 {enr['rank_metric_name']} 排序，在 Hallmark 集合上运行 preranked GSEA（{N_PERM_GSEA} 次基因集置换零分布，NES 与经验 p），"
                          f"共 {len(enr['gsea_hallmark'])} 行；基因集置换为快速近似，非完整 GSEA 表型置换。",
                  digits=6)
    b.write_table(enr["gsea_top"], lvl, "enrichment_gsea_top", title="全集合 GSEA Top 结果表",
                  caption=f"合并 Hallmark/GO CC/GO MF/Reactome 的 GSEA 结果，每个域×集合按 |NES| 保留前 20 条（共 {len(enr['gsea_top'])} 行，NES 非 NA 行含置换 p 值）。",
                  digits=6)
    # enrichment figures
    ora = enr["ora_df"]
    ora_valid = "collection" in ora.columns and "domain" in ora.columns and ora["collection"].ne("NOT_APPLICABLE").any()
    if ora_valid:
        def _ora_dotplot(collections: list[str], stem: str, title_cn: str, fig_title: str):
            sub = ora[ora["collection"].isin(collections)].copy()
            if not len(sub):
                return False
            sub["neglog"] = -np.log10(np.clip(sub["padj"].astype(float), 1e-300, 1.0))
            top_terms = sub.groupby("term")["neglog"].max().sort_values(ascending=False).head(14).index.tolist()
            sub = sub[sub["term"].isin(top_terms)]
            domains = sorted(sub["domain"].astype(str).unique(), key=lambda s: (0, int(s[1:])) if re.match(r"^D\d+$", s) else (1, s))
            mat_n = np.zeros((len(top_terms), len(domains)))
            mat_p = np.ones((len(top_terms), len(domains)))
            for _, rec in sub.iterrows():
                if rec["domain"] in domains and rec["term"] in top_terms:
                    i = top_terms.index(rec["term"]); j = domains.index(rec["domain"])
                    mat_n[i, j] = float(rec["n_hit"])
                    mat_p[i, j] = float(rec["padj"])
            fig, ax = plt.subplots(figsize=(max(5.2, 0.55 * len(domains) + 2.2), max(3.8, 0.32 * len(top_terms) + 1.2)))
            xx, yy = np.meshgrid(np.arange(len(domains)), np.arange(len(top_terms)))
            neglog = -np.log10(np.clip(mat_p, 1e-300, 1.0))
            mask = mat_n > 0
            if mask.any():
                sc = ax.scatter(xx[mask], yy[mask], s=20 + 18 * mat_n[mask], c=neglog[mask],
                                cmap=theme.continuous_cmap(), edgecolors=theme.color("spine"), linewidths=0.25)
                fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="-log10 FDR")
            ax.set_xticks(range(len(domains))); ax.set_xticklabels(domains, rotation=45, ha="right", fontsize=7)
            ax.set_yticks(range(len(top_terms))); ax.set_yticklabels([t[:52] for t in top_terms], fontsize=6)
            ax.invert_yaxis(); ax.set_title(fig_title, loc="left")
            b.save_figure(fig, lvl, stem, title=title_cn,
                          caption=f"取 {', '.join(collections)} 富集结果中跨域最小 FDR 最小的前 {len(top_terms)} 个条目，"
                                  f"点大小=n_hit，颜色=-log10 FDR；涉及 {len(domains)} 个 marker 集合。",
                          how_to="某域在某条目上出现大点且深色表示该域 marker 显著富集于该通路/组分。",
                          method="hypergeometric ORA + BH FDR，每个域取显著/命中条目；点图同时编码命中的基因数与显著性。",
                          params={"collections": collections, "n_terms": len(top_terms)})
            return True
        _ora_dotplot(["hallmark"], "enrichment_ora_dotplot_hallmark", "Hallmark ORA 富集点图", "Hallmark ORA enrichment dotplot")
        go_cols = [c for c in ("go:cc", "go:mf", "go:bp") if c in set(ora["collection"])]
        if go_cols:
            _ora_dotplot(go_cols, "enrichment_ora_dotplot_go", "GO ORA 富集点图", "GO ORA enrichment dotplot")
        if "reactome" in set(ora["collection"]):
            _ora_dotplot(["reactome"], "enrichment_ora_dotplot_reactome", "Reactome ORA 富集点图", "Reactome ORA enrichment dotplot")
        elif "wikipathways" in set(ora["collection"]):
            _ora_dotplot(["wikipathways"], "enrichment_ora_dotplot_reactome", "WikiPathways ORA 富集点图", "WikiPathways ORA enrichment dotplot")
    # GSEA figures
    hm = enr["gsea_hallmark"]
    if "domain" in hm.columns and hm["domain"].ne("NOT_APPLICABLE").any() and "nes" in hm.columns:
        hm = hm.dropna(subset=["nes"]).copy()
        if len(hm):
            top_terms = hm.assign(_a=hm["nes"].abs()).groupby("term")["_a"].max().sort_values(ascending=False).head(16).index.tolist()
            domains = sorted(hm["domain"].astype(str).unique(), key=lambda s: (0, int(s[1:])) if re.match(r"^D\d+$", s) else (1, s))
            mat = np.zeros((len(top_terms), len(domains)))
            for _, rec in hm.iterrows():
                if rec["term"] in top_terms and rec["domain"] in domains:
                    mat[top_terms.index(rec["term"]), domains.index(rec["domain"])] = float(rec["nes"])
            fig, ax = plt.subplots(figsize=(max(5.4, 0.55 * len(domains) + 2.2), max(4.2, 0.32 * len(top_terms) + 1.2)))
            vmax = max(1.0, float(np.max(np.abs(mat))))
            im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax)
            ax.set_xticks(range(len(domains))); ax.set_xticklabels(domains, rotation=45, ha="right", fontsize=7)
            ax.set_yticks(range(len(top_terms))); ax.set_yticklabels([t.replace("HALLMARK_", "")[:40] for t in top_terms], fontsize=6)
            ax.set_title("Hallmark GSEA NES across spatial domains", loc="left")
            fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="NES")
            b.save_figure(fig, lvl, "enrichment_gsea_nes_heatmap", title="Hallmark GSEA NES 热图",
                          caption=f"展示跨域 |NES| 最大的 {len(top_terms)} 个 Hallmark 条目的 NES 热图（{len(domains)} 个域）；正值表示在域内富集。",
                          how_to="同一行在不同域呈相反 NES 提示域特异性通路程序；结合 ORA 与标记基因解读。",
                          method=f"preranked GSEA（{enr['rank_metric_name']}；{N_PERM_GSEA} 次基因集置换估计 NES/p）。",
                          params={"n_terms": len(top_terms)})
            if enr.get("running_curves"):
                first_dom = sorted(enr["running_curves"])[0]
                curv = enr["running_curves"][first_dom]
                running = np.asarray(curv["running"])
                fig, ax = plt.subplots(figsize=(6.2, 3.2))
                ax.plot(np.arange(len(running)), running, color=theme.color("accent"), lw=1.2)
                hit_pos = np.where(curv["hit_mask"])[0]
                ax.vlines(hit_pos, ymin=float(running.min()) if len(running) else -0.5,
                          ymax=float(running.min()) + 0.08 * max(1e-6, float(running.max() - running.min())),
                          color=theme.color("spine"), lw=0.5, alpha=0.7)
                ax.axhline(0, color=theme.color("grid"), lw=0.6)
                ax.set_xlabel("Gene rank (high → low metric)"); ax.set_ylabel("Running enrichment score")
                ax.set_title(f"GSEA running score: {curv['term']} ({first_dom})", loc="left")
                b.save_figure(fig, lvl, "enrichment_gsea_running_plot", title="GSEA 运行富集曲线示例",
                              caption=f"展示 {first_dom} 中 |NES| 最高的 Hallmark 条目 {curv['term']} 的运行富集曲线（ES={curv['es']:.3f}，基因数 {curv['n_genes']}）；竖线为命中基因位置。",
                              how_to="曲线峰值远离 0 且命中基因富集在排序顶部（正 ES）或底部（负 ES）支持通路方向。",
                              method="按域排序指标计算加权 running enrichment score；命中基因用竖线标记。",
                              params={"domain": first_dom, "term": curv["term"]})
    # tumour signatures
    tumor = _compute_tumor_scores(ctx)
    if tumor is not None:
        b.write_table(tumor["definitions"], lvl, "tumor_signature_definitions", title="肿瘤相关 Hallmark 特征定义表",
                      caption=f"列出 {len(tumor['definitions'])} 个 Hallmark 集合的分类（增殖/EMT/缺氧/血管生成/免疫/凋亡/代谢/基质）"
                              f"、数据中可用基因数、是否评分与来源许可；其中 {int(tumor['definitions']['tumor_related'].sum())} 个标记为肿瘤相关。")
        b.write_table(tumor["spot_scores"], lvl, "tumor_signature_spot_scores", title="逐 spot 肿瘤特征评分表",
                      caption=f"逐 spot 给出 {len(tumor['selected_signatures'])} 个肿瘤相关 Hallmark 特征的 rank-based ssGSEA-style 评分（[-1,1]）"
                              f"与平均分；共 {len(tumor['spot_scores'])} 个 spot。",
                      digits=5)
        b.write_table(tumor["domain_scores"], lvl, "tumor_signature_domain_scores", title="各空间域肿瘤特征评分汇总",
                      caption=f"按空间域汇总 {len(tumor['scored_signatures'])} 个已评分 Hallmark 特征的均值/标准差/中位数（共 {len(tumor['domain_scores'])} 行）；"
                              f"均值最高组合为 {tumor['summary'].loc[tumor['summary']['metric']=='top_signature_domain','value'].iloc[0]} / "
                              f"{tumor['summary'].loc[tumor['summary']['metric']=='top_signature','value'].iloc[0]}。",
                      digits=6)
        b.write_table(tumor["summary"], lvl, "tumor_signature_summary", title="肿瘤特征评分方法与摘要",
                      caption=f"记录肿瘤特征评分方法（rank-based ssGSEA-style，非 GSVA 核密度）、可评分特征数 {len(tumor['scored_signatures'])} 与数据覆盖/局限性说明。")
        # figures
        spot_scores = tumor["spot_scores"]
        selected = tumor["selected_signatures"]
        if has_coords and coords is not None and len(selected):
            priority = ["HALLMARK_HYPOXIA", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                        "HALLMARK_ANGIOGENESIS", "HALLMARK_E2F_TARGETS", "HALLMARK_G2M_CHECKPOINT",
                        "HALLMARK_INTERFERON_GAMMA_RESPONSE", "HALLMARK_APOPTOSIS",
                        "HALLMARK_OXIDATIVE_PHOSPHORYLATION"]
            show = [s for s in priority if s in selected][:6]
            for s in selected:
                if len(show) >= 6:
                    break
                if s not in show:
                    show.append(s)
            if show:
                idx_sub = _weights_subset(n_spots, max_pts, seed)
                ncol = 3; nrow = int(math.ceil(len(show) / ncol))
                fig, axes = plt.subplots(nrow, ncol, figsize=(9.4, 2.9 * nrow), squeeze=False)
                for i, ax in enumerate(axes.flat):
                    if i >= len(show):
                        ax.axis("off"); continue
                    sig = show[i]
                    vals = spot_scores[sig].to_numpy(dtype=float)
                    sc = ax.scatter(coords[idx_sub, 0], coords[idx_sub, 1], c=vals[idx_sub], s=6,
                                    cmap=theme.diverging_cmap(), linewidths=0, alpha=0.9)
                    _style_spatial_ax(ax, sig.replace("HALLMARK_", ""))
                fig.suptitle("Tumour-related Hallmark signature scores (rank-based)", x=0.01, ha="left",
                             fontsize=11, fontweight="bold")
                b.save_figure(fig, lvl, "tumor_signature_spatial_grid", title="肿瘤相关特征评分空间网格",
                              caption=f"展示 {len(show)} 个肿瘤相关 Hallmark 特征的逐 spot rank-based 评分（最多 {len(idx_sub)} 个 spot）；"
                                      f"包括缺氧/EMT/血管生成/增殖/免疫/凋亡等类别（可用时）。",
                              how_to="评分高的空间区域提示对应肿瘤相关转录程序活跃；需结合组织学与 marker 验证。",
                              method="rank-based ssGSEA-style 评分：逐 spot 基因平均秩标准化到 [-1,1]，空间坐标连续色阶。",
                              params={"n_signatures": len(show)}, exploratory=True)
        # heatmap
        ds = tumor["domain_scores"]
        tds = ds[ds["tumor_related"]].copy() if ds["tumor_related"].any() else ds.copy()
        if len(tds):
            sig_var = tds.groupby("signature")["mean_score"].std().sort_values(ascending=False)
            sigs = sig_var.head(25).index.tolist()
            doms = _domain_order(labels)
            mat = np.full((len(doms), len(sigs)), np.nan)
            for _, rec in tds.iterrows():
                if rec["signature"] in sigs and str(rec["domain"]) in doms:
                    mat[doms.index(str(rec["domain"])), sigs.index(rec["signature"])] = float(rec["mean_score"])
            mat = np.nan_to_num(mat, nan=0.0)
            fig, ax = plt.subplots(figsize=(max(5.6, 0.34 * len(sigs) + 1.8), max(4.0, 0.42 * len(doms) + 1.2)))
            vmax = max(0.05, float(np.max(np.abs(mat))))
            im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax)
            ax.set_xticks(range(len(sigs))); ax.set_xticklabels([s.replace("HALLMARK_", "") for s in sigs], rotation=70, ha="right", fontsize=6)
            ax.set_yticks(range(len(doms))); ax.set_yticklabels(doms, fontsize=7)
            ax.set_title("Tumour-related Hallmark mean score by spatial domain", loc="left")
            fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Mean score")
            b.save_figure(fig, lvl, "tumor_signature_heatmap", title="各空间域肿瘤特征评分热图",
                          caption=f"展示 {len(doms)} 个空间域在 {len(sigs)} 个肿瘤相关 Hallmark 特征上的平均评分（按跨域方差选前 25）；正值高表示程序活跃。",
                          how_to="不同域具有不同程序组合；如缺氧与 EMT 共高提示侵袭性微环境（仅探索性）。",
                          method="对逐 spot rank-based 评分按域求均值后绘制发散色阶热图。",
                          params={"n_domains": len(doms), "n_signatures": len(sigs)}, exploratory=True)
        if len(selected):
            var_by_sig = ds[ds["signature"].isin(selected)].groupby("signature")["mean_score"].std().sort_values(ascending=False)
            show4 = var_by_sig.head(4).index.tolist()
            if show4:
                doms = _domain_order(labels)
                fig, axes = plt.subplots(2, 2, figsize=(9.2, 6.2), squeeze=False)
                for ax, sig in zip(axes.flat, show4):
                    data = []
                    for d in doms:
                        m = labels == d
                        if m.any():
                            data.append(spot_scores.loc[m, sig].to_numpy(dtype=float))
                    if data:
                        ax.boxplot(data, widths=0.55, patch_artist=True,
                                   boxprops={"facecolor": theme.color("grid"), "edgecolor": theme.color("spine")},
                                   medianprops={"color": theme.color("accent")})
                        ax.set_xticks(range(1, len(doms) + 1)); ax.set_xticklabels(doms, rotation=45, fontsize=6)
                    ax.set_title(sig.replace("HALLMARK_", ""), loc="left", fontsize=8)
                    ax.set_ylabel("Signature score")
                for ax in axes.flat[len(show4):]:
                    ax.axis("off")
                fig.suptitle("Tumour signature score distributions across domains", x=0.01, ha="left",
                             fontsize=11, fontweight="bold")
                b.save_figure(fig, lvl, "tumor_signature_boxplot", title="代表肿瘤特征评分在各域箱线图",
                              caption=f"按域间均值方差选出前 {len(show4)} 个肿瘤相关特征，展示逐 spot 评分分布；箱线显示中位数/IQR。",
                              how_to="某域中位数显著高于其他域提示该程序在该域活跃；离群 spot 可另行检查。",
                              method="rank-based signature 评分按空间域分组绘制箱线图。",
                              params={"signatures": show4}, exploratory=True)
    else:
        _not_applicable(ctx, "tumor_signature", "expression matrix unavailable for Hallmark signature scoring", lvl)
        b.write_table(_status_table("NOT_APPLICABLE", "expression matrix unavailable; tumour hallmark rank scoring not computed"),
                      lvl, "tumor_signature_status", title="肿瘤特征评分状态", caption="缺少表达矩阵，肿瘤特征评分按要求降级为 NOT_APPLICABLE。")
    # CNV
    cnv = _compute_cnv(ctx)
    if cnv is not None and "status" in cnv and len(cnv["status"]):
        b.write_table(cnv["status"], lvl, "cnv_status", title="CNV 代理分析状态与方法",
                      caption=f"CNV 代理分析状态：{cnv['status']['status'].iloc[0]}；来源 {cnv['source']}，"
                              f"映射并使用 {cnv['status']['n_genes_mapped_used'].iloc[0]} 个基因、{cnv['status']['n_chromosomes'].iloc[0]} 条染色体、"
                              f"{cnv['status']['n_windows'].iloc[0]} 个滑窗；无配对正常参考，为探索性表达代理。")
        b.write_table(cnv["mapping"], lvl, "cnv_gene_mapping", title="CNV 基因–染色体映射表",
                      caption=f"记录 {len(cnv['mapping'])} 个表达高变基因的染色体与位置映射（来源 {cnv['source']}）；未映射基因不参与计算。",
                      digits=4)
        b.write_table(cnv["spot_scores"], lvl, "cnv_spot_scores", title="逐 spot CNV 代理负荷表",
                      caption=f"逐 spot 给出滑窗 CNV 代理负荷（平均绝对窗口评分）、最大/最小窗口评分（{len(cnv['spot_scores'])} 个 spot）；仅作探索性排序。",
                      digits=5)
        b.write_table(cnv["domain_profiles"], lvl, "cnv_chromosome_profiles", title="各空间域染色体 CNV 代理谱",
                      caption=f"按空间域与染色体汇总平均 CNV 代理评分（{len(cnv['domain_profiles'])} 行）；提示域间染色体水平表达偏移。",
                      digits=6)
        b.write_table(cnv["window_summary"], lvl, "cnv_window_summary", title="CNV 滑窗汇总表",
                      caption=f"记录 {len(cnv['window_summary'])} 个染色体有序滑窗的起止基因、基因数、最高评分域与跨域绝对均值；用于热图定位。",
                      digits=5)
        doms = cnv["doms"]
        Wmat = cnv["window_matrix"]
        spot_df = cnv["spot_scores"]
        # window heatmap top variable windows in genomic order
        win_df = cnv["window_summary"]
        if len(win_df):
            top_w = win_df.sort_values("sd_across_domains", ascending=False).head(min(40, len(win_df)))
            top_idx = sorted(top_w.index.tolist())
            mat = cnv["dom_window_means"][:, top_idx]
            fig, ax = plt.subplots(figsize=(max(6.0, 0.16 * len(top_idx) + 2.0), max(3.8, 0.42 * len(doms) + 1.2)))
            vmax = max(0.2, float(np.nanmax(np.abs(mat))) if mat.size else 0.2)
            im = ax.imshow(mat, aspect="auto", cmap=theme.diverging_cmap(), vmin=-vmax, vmax=vmax, interpolation="nearest")
            ax.set_yticks(range(len(doms))); ax.set_yticklabels(doms, fontsize=7)
            step = max(1, len(top_idx) // 8)
            ax.set_xticks(range(0, len(top_idx), step))
            ax.set_xticklabels([win_df.loc[top_idx[i], "chromosome"] for i in range(0, len(top_idx), step)], fontsize=6)
            ax.set_xlabel("Selected genomic windows (ordered by chromosome/position)")
            ax.set_title("CNV proxy window score by spatial domain", loc="left")
            fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Mean window z-score")
            b.save_figure(fig, lvl, "cnv_window_heatmap", title="CNV 代理滑窗评分热图",
                          caption=f"选取跨域标准差最大的 {len(top_idx)} 个染色体滑窗，展示其在不同空间域的平均 CNV 代理评分（{len(doms)} 个域）；"
                                  f"来源 {cnv['source']}，无配对正常参考。",
                          how_to="某域在特定染色体窗口持续偏正/偏负可能提示拷贝数样表达偏移，也可能反映真实转录程序，需谨慎解读。",
                          method="滑窗 50 基因（步长 25）按染色体/位置排序，基因 z-score 后窗口平均；取跨域方差 top 40。",
                          params={"n_windows": len(top_idx)}, exploratory=True)
        if has_coords and coords is not None:
            fig, ax = plt.subplots(figsize=(5.0, 4.2))
            vals = spot_df["cnv_score"].to_numpy(dtype=float)
            sc = ax.scatter(coords[:, 0], coords[:, 1], c=vals, s=8, cmap=theme.continuous_cmap(), linewidths=0)
            _style_spatial_ax(ax, "CNV proxy burden per spot")
            fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="Mean |window score|")
            b.save_figure(fig, lvl, "cnv_burden_spatial_map", title="逐 spot CNV 代理负荷空间图",
                          caption=f"将逐 spot 滑窗 CNV 代理负荷映射到组织坐标（{n_spots} 个 spot，范围 {vals.min():.3f}–{vals.max():.3f}）；探索性。",
                          how_to="负荷高区域提示染色体水平表达偏移较强，但可能受域特异性转录影响。",
                          method="染色体有序滑窗 z-score 绝对均值作为负荷，空间坐标连续着色。",
                          params={"n_spots": n_spots}, exploratory=True)
    else:
        reason = (cnv or {}).get("unavailable_reason", "expression matrix or chromosome mapping unavailable") if isinstance(cnv, dict) else "expression matrix or chromosome mapping unavailable"
        _not_applicable(ctx, "cnv", reason, lvl)
        b.write_table(_status_table("NOT_APPLICABLE", reason, method="inferCNV-like sliding-window CNV proxy"),
                      lvl, "cnv_status", title="CNV 代理分析状态",
                      caption=f"CNV 代理分析按要求降级为 NOT_APPLICABLE：{reason}；未生成任何伪造 CNV 热图或评分。")
    _module_ok(ctx, "markers")


# --------------------------------------------------------------------------- 08.LigandReceptor


def _level_lr(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "08.LigandReceptor"
    pairs = pd.DataFrame([
        {"ligand": lig, "receptor": rec, "lr_class": cls,
         "source": LR_SOURCE, "license": LR_LICENSE}
        for lig, rec, cls in LIGAND_RECEPTOR_PAIRS
    ])
    pairs = pairs.drop_duplicates(subset=["ligand", "receptor"], keep="first").reset_index(drop=True)
    info = ctx["expr_info"]
    has_expr = bool(ctx.get("has_expr") and ctx.get("has_domains"))
    gene_upper = info.get("gene_upper", {}) if has_expr else {}
    pair_rows = []
    present_map = []
    for _, rec in pairs.iterrows():
        lig, rc = str(rec["ligand"]), str(rec["receptor"])
        lj = gene_upper.get(lig.upper()); rj = gene_upper.get(rc.upper())
        present = lj is not None and rj is not None
        pair_rows.append({
            "ligand": lig, "receptor": rc, "lr_class": str(rec["lr_class"]),
            "present_in_data": bool(present),
            "ligand_gene": str(info["genes"][lj]) if lj is not None else "",
            "receptor_gene": str(info["genes"][rj]) if rj is not None else "",
            "source": LR_SOURCE, "license": LR_LICENSE,
        })
        if present:
            present_map.append((lig, rc, str(rec["lr_class"]), int(lj), int(rj)))
    pairs_df = pd.DataFrame(pair_rows)
    b.write_table(pairs_df, lvl, "lr_pairs_curated", title="内置文献整理受配体对清单",
                  caption=f"内置 {len(pairs_df)} 条文献整理的配体–受体基因对（{int(pairs_df['present_in_data'].sum())} 条两个基因均在当前数据中检出）；"
                          f"来源与许可：{LR_LICENSE}。")
    if not has_expr or not present_map:
        reason = "expression matrix unavailable" if not has_expr else "no curated ligand-receptor pair genes found in expression data"
        _not_applicable(ctx, "ligand_receptor", reason, lvl)
        b.write_table(_status_table("NOT_APPLICABLE", reason, method="domain ligand-receptor scoring"),
                      lvl, "lr_status", title="受配体分析状态",
                      caption=f"受配体评分按要求降级为 NOT_APPLICABLE（{reason}）；保留 curated 清单但不伪造互作评分。")
        return
    X = info["expr"]
    n = X.shape[0]
    labels = np.asarray(ctx["labels"]).astype(str)
    doms = _domain_order(labels)
    codes = np.array([doms.index(x) for x in labels], dtype=int)
    D = len(doms)
    genes_used: list[str] = []
    col_for_lig: list[int] = []
    col_for_rec: list[int] = []
    # indices in X for union of LR genes
    union_upper = []
    for lig, rc, _cls, lj, rj in present_map:
        for g in (lig, rc):
            if g.upper() not in union_upper:
                union_upper.append(g.upper())
    lr_indices = [info["gene_upper"][u] for u in union_upper]
    pos_map = {u: i for i, u in enumerate(union_upper)}
    X_lr = X[:, lr_indices].tocsr()
    H = sp.csr_matrix((np.ones(n), (np.arange(n), codes)), shape=(n, D))
    counts = np.bincount(codes, minlength=D).astype(float)
    dom_means = H.T @ X_lr
    dom_means = np.asarray(dom_means.todense()) if sp.issparse(dom_means) else np.asarray(dom_means)
    dom_means = dom_means / counts[:, None]
    Bdet = (X_lr > 0).astype(float)
    dom_detect = H.T @ Bdet
    dom_detect = np.asarray(dom_detect.todense()) if sp.issparse(dom_detect) else np.asarray(dom_detect)
    dom_detect = dom_detect / counts[:, None]
    pair_lig_pos = np.array([pos_map[lig.upper()] for lig, rc, _c, _lj, _rj in present_map], dtype=int)
    pair_rec_pos = np.array([pos_map[rc.upper()] for lig, rc, _c, _lj, _rj in present_map], dtype=int)
    n_pairs = len(present_map)
    def _score_tensor(l_means: np.ndarray, r_means: np.ndarray) -> np.ndarray:
        # l_means/r_means shape (D, n_pairs) -> (n_pairs, D, D)
        lt = np.maximum(l_means, 0.0).T[:, :, None]
        rt = np.maximum(r_means, 0.0).T[:, None, :]
        return np.sqrt(lt * rt)
    l_obs = dom_means[:, pair_lig_pos]
    r_obs = dom_means[:, pair_rec_pos]
    obs_tensor = _score_tensor(l_obs, r_obs)
    rng = np.random.default_rng(ctx["seed"])
    null_samples = np.empty((N_PERM_LR, n_pairs, D, D), dtype=np.float32)
    for pi in range(N_PERM_LR):
        perm_codes = rng.permutation(codes)
        Hp = sp.csr_matrix((np.ones(n), (np.arange(n), perm_codes)), shape=(n, D))
        dm = Hp.T @ X_lr
        dm = np.asarray(dm.todense()) if sp.issparse(dm) else np.asarray(dm)
        dm = dm / counts[:, None]
        null_samples[pi] = _score_tensor(dm[:, pair_lig_pos], dm[:, pair_rec_pos]).astype(np.float32)
    mean_null = null_samples.mean(axis=0)
    sd_null = null_samples.std(axis=0)
    ge_count = (null_samples >= obs_tensor[None, :, :, :] - 1e-12).sum(axis=0)
    le_count = (null_samples <= obs_tensor[None, :, :, :] + 1e-12).sum(axis=0)
    z_perm = (obs_tensor - mean_null) / np.where(sd_null > 1e-12, sd_null, np.nan)
    score_rows = []
    for pi, (lig, rc, cls, lj, rj) in enumerate(present_map):
        for si, sd_name in enumerate(doms):
            for ti, td_name in enumerate(doms):
                obs = float(obs_tensor[pi, si, ti])
                p_enr = float((ge_count[pi, si, ti] + 1) / (N_PERM_LR + 1))
                p_dep = float((le_count[pi, si, ti] + 1) / (N_PERM_LR + 1))
                score_rows.append({
                    "ligand": lig, "receptor": rc, "lr_class": cls,
                    "source_domain": sd_name, "target_domain": td_name,
                    "ligand_mean": _r(float(l_obs[si, pi]), 6),
                    "receptor_mean": _r(float(r_obs[ti, pi]), 6),
                    "ligand_detect_fraction": _r(float(dom_detect[si, pair_lig_pos[pi]]), 5),
                    "receptor_detect_fraction": _r(float(dom_detect[ti, pair_rec_pos[pi]]), 5),
                    "score_product": _r(obs, 6),
                    "null_mean": _r(float(mean_null[pi, si, ti]), 6),
                    "null_sd": _r(float(sd_null[pi, si, ti]), 6),
                    "z_perm": _r(float(z_perm[pi, si, ti]), 6) if np.isfinite(z_perm[pi, si, ti]) else np.nan,
                    "pvalue_enrichment": _r(p_enr, 6), "pvalue_depletion": _r(p_dep, 6),
                    "n_perm": N_PERM_LR,
                })
    scores_df = pd.DataFrame(score_rows)
    scores_df["pvalue_enrichment_padj"] = _bh(scores_df["pvalue_enrichment"].to_numpy())
    b.write_table(scores_df, lvl, "lr_scores", title="受配体域对互作评分全表",
                  caption=f"对 {n_pairs} 个在数据中可匹配的 curated 配体–受体对，在 {D}×{D} 个有序域对上计算"
                          f" score_product=sqrt(mean_ligand_source × mean_receptor_target)，并做 {N_PERM_LR} 次域标签置换得到经验 p 值与 z；"
                          f"共 {len(scores_df)} 行；探索性共表达接近性评分，不代表蛋白互作或因果通讯。",
                  digits=6)
    top = scores_df.sort_values(["pvalue_enrichment_padj", "score_product"], ascending=[True, False],
                                kind="mergesort").head(50).reset_index(drop=True)
    top.insert(0, "top_rank", np.arange(1, len(top) + 1))
    b.write_table(top, lvl, "lr_top", title="受配体域对互作 Top 50 表",
                  caption=f"按置换富集 FDR 与 score_product 排序保留前 {len(top)} 条受配体–域对；"
                          f"首位为 {top['ligand'].iloc[0]}–{top['receptor'].iloc[0]}（{top['source_domain'].iloc[0]}→{top['target_domain'].iloc[0]}，"
                          f"得分 {top['score_product'].iloc[0]:.3f}）。",
                  digits=6)
    # domain summary
    dom_rows = []
    for si, d in enumerate(doms):
        out_scores = scores_df[scores_df["source_domain"] == d]["score_product"].astype(float)
        in_scores = scores_df[scores_df["target_domain"] == d]["score_product"].astype(float)
        sub = scores_df[scores_df["source_domain"] == d].sort_values("score_product", ascending=False)
        best = sub.iloc[0] if len(sub) else None
        dom_rows.append({
            "domain": d, "n_source_interactions": int(len(out_scores)),
            "mean_outgoing_score": _r(float(out_scores.mean()), 6),
            "max_outgoing_score": _r(float(out_scores.max()), 6),
            "mean_incoming_score": _r(float(in_scores.mean()), 6),
            "max_incoming_score": _r(float(in_scores.max()), 6),
            "top_ligand": str(best["ligand"]) if best is not None else "",
            "top_receptor": str(best["receptor"]) if best is not None else "",
            "top_target_domain": str(best["target_domain"]) if best is not None else "",
            "top_score": _r(best["score_product"], 6) if best is not None else np.nan,
        })
    dom_df = pd.DataFrame(dom_rows)
    b.write_table(dom_df, lvl, "lr_domain_summary", title="各空间域受配体通讯倾向汇总",
                  caption=f"按源域汇总 {D} 个空间域的平均/最大 outgoing 与 incoming 受配体评分及首位配体–受体–靶域组合；仅作探索性倾向描述。",
                  digits=6)
    status_df = pd.DataFrame([{
        "status": "ok", "method": "curated ligand-receptor domain-pair product score with label-permutation null",
        "n_pairs_curated": int(len(pairs_df)), "n_pairs_present": int(n_pairs),
        "n_domains": int(D), "n_permutations": N_PERM_LR,
        "score_definition": "sqrt(max(mean_ligand_source,0) * max(mean_receptor_target,0)) on log-normalized expression",
        "source": LR_SOURCE, "license": LR_LICENSE,
        "limitation": "mRNA co-expression proximity score only; no protein-level or spatial-distance constraint; exploratory",
    }])
    b.write_table(status_df, lvl, "lr_status", title="受配体分析状态与方法说明",
                  caption=f"记录 curated 受配体表来源/许可、可匹配对数 {n_pairs}、置换次数 {N_PERM_LR}、评分定义与局限；"
                          f"全程离线、未使用外部数据库或网络。")
    # figures
    # 2 domain-pair communication heatmap
    mat = np.zeros((D, D))
    for pi in range(n_pairs):
        mat += obs_tensor[pi]
    fig, ax = plt.subplots(figsize=(max(5.0, 0.42 * D + 1.8), max(4.2, 0.42 * D + 1.4)))
    im = ax.imshow(np.log1p(mat), cmap=theme.continuous_cmap())
    ax.set_xticks(range(D)); ax.set_xticklabels(doms, rotation=90, fontsize=6)
    ax.set_yticks(range(D)); ax.set_yticklabels(doms, fontsize=6)
    ax.set_xlabel("Target domain"); ax.set_ylabel("Source domain")
    ax.set_title("Aggregated ligand-receptor potential (source → target)", loc="left")
    fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="log1p(sum product score)")
    b.save_figure(fig, lvl, "lr_domain_pair_heatmap", title="域对受配体通讯潜力热图",
                  caption=f"汇总 {n_pairs} 个受配体对在 {D}×{D} 有序域对上的 score_product 总和（log1p 着色）；行=配体源域，列=受体靶域。",
                  how_to="高值域对提示潜在旁分泌/自分泌方向；需结合具体配体–受体对与空间共定位图验证。",
                  method="逐受配体对计算域均值表达乘积平方根并对域对求和。",
                  params={"n_pairs": n_pairs, "n_domains": D}, exploratory=True)
    # 3 dotplot for top pair genes across domains
    show_pairs = top[["ligand", "receptor"]].drop_duplicates().head(10).values.tolist()
    genes_show = []
    for lig, rc in show_pairs:
        for gg in (lig, rc):
            if gg.upper() in info["gene_upper"] and str(info["genes"][info["gene_upper"][gg.upper()]]) not in genes_show:
                genes_show.append(str(info["genes"][info["gene_upper"][gg.upper()]]))
    if genes_show:
        rows_dot = []
        for gg in genes_show:
            j = info["gene_upper"][gg.upper()]
            x = np.asarray(X[:, j].todense()).ravel() if sp.issparse(X[:, j]) else np.asarray(X[:, j]).ravel()
            z = (x - x.mean()) / (x.std() + 1e-12)
            for di, d in enumerate(doms):
                m = labels == d
                rows_dot.append({"gene": gg, "domain": d,
                                 "mean_z": float(z[m].mean()) if m.any() else 0.0,
                                 "detect_fraction": float((x[m] > 0).mean()) if m.any() else 0.0})
        dot_df = pd.DataFrame(rows_dot)
        fig, ax = plt.subplots(figsize=(max(5.2, 0.55 * D + 1.8), max(4.2, 0.25 * len(genes_show) + 1.2)))
        xx, yy = np.meshgrid(np.arange(D), np.arange(len(genes_show)))
        zmat = dot_df.pivot(index="gene", columns="domain", values="mean_z").reindex(index=genes_show, columns=doms).to_numpy()
        dmat = dot_df.pivot(index="gene", columns="domain", values="detect_fraction").reindex(index=genes_show, columns=doms).to_numpy()
        sc = ax.scatter(xx.ravel(), yy.ravel(), s=dmat.ravel() * 90 + 2, c=zmat.ravel(),
                        cmap=theme.diverging_cmap(), edgecolors=theme.color("spine"), linewidths=0.2)
        ax.set_xticks(range(D)); ax.set_xticklabels(doms, rotation=45, ha="right", fontsize=7)
        ax.set_yticks(range(len(genes_show))); ax.set_yticklabels(genes_show, fontsize=6)
        ax.invert_yaxis(); ax.set_title("Top LR pair genes across domains (size=detect, color=z)", loc="left")
        fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="Mean z-score")
        b.save_figure(fig, lvl, "lr_dotplot_domains", title="Top 受配体基因在各域表达点图",
                      caption=f"展示 Top 受配体对涉及的 {len(genes_show)} 个基因在 {D} 个空间域的表达（点大小=检出比例，颜色=平均 z-score）。",
                      how_to="配体在源域高、受体在靶域高的组合与本图配对说明一致，支持候选互作方向。",
                      method="对基因做跨 spot z-score，按域汇总均值与检出比例后绘制点图。",
                      params={"n_genes": len(genes_show)}, exploratory=True)
    if ctx.get("has_coords") and ctx["coords"] is not None:
        coords = ctx["coords"]
        # 4 spatial colocalization of top interaction
        top_rows = scores_df.sort_values("score_product", ascending=False, kind="mergesort")
        cross = top_rows[top_rows["source_domain"] != top_rows["target_domain"]]
        chosen = (cross if len(cross) else top_rows).iloc[0]
        lig_g = info["genes"][info["gene_upper"][str(chosen["ligand"]).upper()]]
        rec_g = info["genes"][info["gene_upper"][str(chosen["receptor"]).upper()]]
        lvals = _expr_column(ctx, str(lig_g)); rvals = _expr_column(ctx, str(rec_g))
        colocal = np.sqrt(np.maximum(lvals, 0) * np.maximum(rvals, 0))
        idx_sub = _weights_subset(n, ctx["max_spots_plot"], ctx["seed"])
        fig, axes = plt.subplots(1, 3, figsize=(11.0, 3.6))
        for ax, vals, ttl in zip(axes, [lvals, rvals, colocal],
                                 [f"Ligand {lig_g}", f"Receptor {rec_g}", f"Co-localization {lig_g}/{rec_g}"]):
            sc = ax.scatter(coords[idx_sub, 0], coords[idx_sub, 1], c=vals[idx_sub], s=6,
                            cmap=theme.continuous_cmap(), linewidths=0)
            _style_spatial_ax(ax, ttl)
            fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02)
        b.save_figure(fig, lvl, "lr_spatial_colocalization", title="Top 受配体对空间共定位图",
                      caption=f"展示得分最高域对 {chosen['ligand']}–{chosen['receptor']}（{chosen['source_domain']}→{chosen['target_domain']}）的"
                              f"配体表达、受体表达与 sqrt(L*R) 共定位空间分布（最多 {len(idx_sub)} 个 spot）。",
                      how_to="配体与受体在相邻或同一区域共同高表达提供空间共定位线索；表达重叠不等于细胞接触或蛋白互作。",
                      method="取逐 spot log-normalized 配体/受体表达及 sqrt(max(L,0)*max(R,0)) 绘制空间图。",
                      params={"ligand": str(chosen["ligand"]), "receptor": str(chosen["receptor"])}, exploratory=True)
        # 5 network graph
        fig, ax = plt.subplots(figsize=(5.6, 4.6))
        pal = theme.categorical_palette()
        positions = []
        for i, d in enumerate(doms):
            m = labels == d
            pos = coords[m].mean(axis=0) if m.any() else np.array([0.0, 0.0])
            positions.append(pos)
        edge_rows = []
        for si, sd_name in enumerate(doms):
            for ti, td_name in enumerate(doms):
                if si == ti:
                    continue
                sub = scores_df[(scores_df["source_domain"] == sd_name) & (scores_df["target_domain"] == td_name)]
                if len(sub):
                    edge_rows.append((sd_name, td_name, float(sub["score_product"].max())))
        edge_rows.sort(key=lambda x: -x[2])
        for sd_name, td_name, wv in edge_rows[:35]:
            si = doms.index(sd_name); ti = doms.index(td_name)
            ax.plot([positions[si][0], positions[ti][0]], [positions[si][1], positions[ti][1]],
                    color=theme.color("spine"), lw=0.3 + 1.4 * min(1.0, wv / max(1e-9, edge_rows[0][2])), alpha=0.45, zorder=1)
        for i, d in enumerate(doms):
            m = labels == d
            ax.scatter(positions[i][0], positions[i][1], s=60 + 25 * math.log1p(int(m.sum())),
                       color=pal[i % len(pal)], linewidths=0.4, edgecolors="white", zorder=3)
            ax.text(positions[i][0], positions[i][1], d, fontsize=7, ha="center", va="center", zorder=4, color=theme.color("ink"))
        _style_spatial_ax(ax, "Top ligand-receptor communication edges between domains")
        b.save_figure(fig, lvl, "lr_network_graph", title="空间域受配体通讯网络图",
                      caption=f"节点位于域质心，展示总分最高的 {min(35, len(edge_rows))} 条非自环域间受配体边（线宽映射最高 score_product）；共 {D} 个域。",
                      how_to="强连接表示某域配体与另一域受体共同高表达；注意方向从配体源域指向受体靶域。",
                      method="每个有向域对取最大受配体 score_product 作为边权，按权重取前 35 条绘制。",
                      params={"n_edges": min(35, len(edge_rows))}, exploratory=True)
    # 6 permutation null histogram for top interaction
    top_idx_row = scores_df.sort_values("score_product", ascending=False, kind="mergesort").iloc[0]
    pi_top = next(i for i, p in enumerate(present_map) if p[0] == top_idx_row["ligand"] and p[1] == top_idx_row["receptor"])
    si_top = doms.index(str(top_idx_row["source_domain"])); ti_top = doms.index(str(top_idx_row["target_domain"]))
    null_vals = null_samples[:, pi_top, si_top, ti_top].astype(float)
    fig, ax = plt.subplots(figsize=(5.0, 3.4))
    ax.hist(null_vals, bins=20, color=theme.color("grid"), edgecolor="white", linewidth=0.4, label="label-permutation null")
    ax.axvline(float(obs_tensor[pi_top, si_top, ti_top]), color=theme.color("accent"), lw=1.6,
               label=f"observed={float(obs_tensor[pi_top, si_top, ti_top]):.3f}")
    ax.set_xlabel("Domain-pair product score"); ax.set_ylabel("Permutations")
    ax.set_title("Permutation null for top ligand-receptor interaction", loc="left")
    ax.legend(frameon=False, fontsize=7)
    b.save_figure(fig, lvl, "lr_permutation_null", title="Top 受配体互作的域标签置换零分布",
                  caption=f"对 {top_idx_row['ligand']}–{top_idx_row['receptor']}（{top_idx_row['source_domain']}→{top_idx_row['target_domain']}）"
                          f"进行 {N_PERM_LR} 次域标签置换，比较零分布与观测 score_product={top_idx_row['score_product']:.3f}（经验 p={top_idx_row['pvalue_enrichment']:.3f}）。",
                  how_to="观测值位于置换零分布右尾之外说明该域对的配体–受体高表达组合不太可能由随机域标签产生。",
                  method="随机置换域标签 100 次并重算域均值乘积平方根得分。",
                  params={"n_perm": N_PERM_LR}, exploratory=True)
    _module_ok(ctx, "ligand_receptor")


# --------------------------------------------------------------------------- 09.Deconvolution


def _level_deconv(ctx: dict[str, Any], b: _Builder, plt: Any) -> None:
    lvl = "09.Deconvolution"
    panels = ctx["cache"].get("panels")
    if panels is None:
        panels = _load_panels()
        ctx["cache"]["panels"] = panels
    cell = _compute_celltype_scores(ctx)
    # detect any pre-existing reference deconvolution tables (outside deep)
    existing_refs = []
    level_dir = ctx["package"] / lvl
    if level_dir.is_dir():
        for p in sorted(level_dir.glob("*.tsv")):
            if "deep" in p.parts:
                continue
            existing_refs.append(p.name)
    if cell is None:
        reason = ("expression matrix unavailable for marker-based scoring" if not ctx.get("has_expr")
                  else "no marker panel with >=1 detected marker in expression data")
        _not_applicable(ctx, "deconvolution", reason, lvl)
        if len(panels):
            ptab = panels.copy()
            ptab["n_present"] = 0
            ptab["present_markers"] = ""
            ptab["present_fraction"] = 0.0
            ptab["markers"] = ptab["markers"].map(lambda x: ";".join(x) if isinstance(x, (list, tuple)) else str(x))
            b.write_table(ptab, lvl, "celltype_panels", title="细胞类型 marker 面板清单（降级）",
                          caption=f"列出 {len(ptab)} 个公开 marker 面板及来源/许可；缺少表达矩阵，未能计算 marker 存在数或相对评分。")
        b.write_table(_status_table("NOT_APPLICABLE", reason, method="marker-based relative scoring",
                                    reference_used=False, existing_reference_tables=";".join(existing_refs)),
                      lvl, "deconv_status", title="去卷积状态与方法说明",
                      caption=f"去卷积按要求降级为 NOT_APPLICABLE（{reason}）；未伪造任何细胞比例。")
        return
    ptab = cell["panels"].copy()
    b.write_table(ptab, lvl, "celltype_panels", title="细胞类型 marker 面板清单",
                  caption=f"列出 {len(ptab)} 个公开细胞类型 marker 面板（免疫面板来自 omicsflow/datasets/immune_markers.json；"
                          f"CNS/血管面板基于公开文献整理），其中 {len(cell['qualified_ids'])} 个面板在数据中有 ≥2 个 marker 检出；含来源与许可。")
    panel_ids = cell["qualified_ids"]
    panels_by_id = ptab.set_index("panel_id")
    # spot scores wide
    spot = cell["spot_annotation"].copy()
    score_df = cell["scores"]; prop_df = cell["proportions"]; detect_df = cell["detections"]
    for p in panel_ids:
        spot[f"score_{p}"] = score_df[p].to_numpy(dtype=float)
        spot[f"prop_{p}"] = prop_df[p].to_numpy(dtype=float)
    b.write_table(spot, lvl, "deconv_spot_scores", title="逐 spot 细胞类型 marker 相对评分与组成",
                  caption=f"逐 spot 给出 {len(panel_ids)} 个 marker 面板的 z-score 均值（score_*）与 softmax 相对比例（prop_*），"
                          f"以及最高面板标签、margin 与置信度；共 {len(spot)} 个 spot。注意：这是 marker 相对评分，不是 cell2location/RCTD 绝对比例。",
                  digits=6)
    dom_comp = cell["domain_composition"].copy()
    b.write_table(dom_comp, lvl, "deconv_domain_composition", title="各空间域细胞类型相对组成",
                  caption=f"按空间域汇总 {len(panel_ids)} 个面板的平均相对比例（prop_*）与平均 z 评分（score_*），并给出主导面板及比例；"
                          f"共 {len(dom_comp)} 个域。")
    conf = cell["confidence"].copy()
    conf_rows = conf.to_dict("records") + [
        {"metric": "existing_reference_tables", "value": len(existing_refs),
         "note": ";".join(existing_refs) if existing_refs else "none; marker-based fallback used"},
        {"metric": "reference_used", "value": False, "note": "no single-cell reference deconvolution performed"},
        {"metric": "limitations", "value": "relative marker scores only; panel marker coverage varies; cannot infer absolute cell fractions or rare cell types",
         "note": "see README/method"},
    ]
    b.write_table(pd.DataFrame(conf_rows), lvl, "deconv_confidence", title="去卷积置信度与局限说明",
                  caption=f"汇总面板 marker 覆盖率均值 {conf.set_index('metric').loc['panel_coverage_mean','value']}、"
                          f"平均最高相对比例 {conf.set_index('metric').loc['mean_top_relative_proportion','value']} 与"
                          f"高/中/低置信 spot 数（{int((spot['confidence']=='high').sum())}/{int((spot['confidence']=='moderate').sum())}/{int((spot['confidence']=='low').sum())}）；"
                          f"并明确记录无单细胞参考、结果为 marker 相对评分的局限。")
    status = pd.DataFrame([{
        "status": "ok", "method": cell["method"],
        "reference_used": False, "reference_note": "no single-cell reference supplied; marker-based relative scoring only",
        "n_panels_listed": int(len(ptab)), "n_panels_qualified": int(len(panel_ids)),
        "n_spots": int(len(spot)), "existing_reference_tables": ";".join(existing_refs),
        "limitation": "softmax relative composition from marker z-scores, NOT absolute cell-type proportions (not cell2location/RCTD); panel coverage and cross-panel score calibration are approximate",
        "panels_sources": "immune_markers.json (OmicsFlow bundled) + literature-curated CNS/vascular panels in deep.py",
    }])
    b.write_table(status, lvl, "deconv_status", title="去卷积方法、参考与降级说明",
                  caption=f"去卷积状态：{cell['method']}；未使用单细胞参考（reference_used=False），因此输出为相对 marker 评分/softmax 组成，"
                          f"而非绝对细胞比例；共 {len(panel_ids)} 个合格面板、{len(spot)} 个 spot。")
    # figures
    coords = ctx["coords"]
    has_coords = ctx["has_coords"] and coords is not None
    label_map = panels_by_id["label"].to_dict() if "label" in panels_by_id.columns else {}
    # 1 panel spatial grid (by panel score or proportion)
    if has_coords:
        mean_prop = prop_df.mean(axis=0)
        show_panels = list(mean_prop.sort_values(ascending=False).index[:6])
        if show_panels:
            idx_sub = _weights_subset(len(spot), ctx["max_spots_plot"], ctx["seed"])
            ncol = 3; nrow = int(math.ceil(len(show_panels) / ncol))
            fig, axes = plt.subplots(nrow, ncol, figsize=(9.4, 2.9 * nrow), squeeze=False)
            for i, ax in enumerate(axes.flat):
                if i >= len(show_panels):
                    ax.axis("off"); continue
                p = show_panels[i]
                vals = prop_df[p].to_numpy(dtype=float)
                sc = ax.scatter(coords[idx_sub, 0], coords[idx_sub, 1], c=vals[idx_sub], s=6,
                                cmap=theme.continuous_cmap(), linewidths=0)
                _style_spatial_ax(ax, str(label_map.get(p, p))[:32])
            fig.suptitle("Relative marker-based cell-type proportions (top panels)", x=0.01, ha="left",
                         fontsize=11, fontweight="bold")
            b.save_figure(fig, lvl, "deconv_spatial_panel_grid", title="细胞类型相对比例空间网格（top 面板）",
                          caption=f"展示平均相对比例最高的 {len(show_panels)} 个 marker 面板的逐 spot softmax 相对比例（最多 {len(idx_sub)} 个 spot）；"
                                  f"为相对评分而非绝对比例。",
                          how_to="观察高比例 spot 是否与空间域/组织区域一致；斑驳混合提示 marker 面板非特异或微环境混合。",
                          method="逐 spot 面板 marker z-score 均值经 softmax 转为相对比例，按面板空间着色。",
                          params={"n_panels": len(show_panels)}, exploratory=True)
        # 2 top proportion spatial map
        vals = spot["top_relative_proportion"].to_numpy(dtype=float)
        fig, ax = plt.subplots(figsize=(5.0, 4.2))
        sc = ax.scatter(coords[:, 0], coords[:, 1], c=vals, s=8, cmap=theme.continuous_cmap(), linewidths=0)
        _style_spatial_ax(ax, "Top marker-panel relative proportion per spot")
        fig.colorbar(sc, ax=ax, fraction=0.04, pad=0.02, label="Top relative proportion")
        b.save_figure(fig, lvl, "deconv_confidence_spatial_map", title="逐 spot 最高面板相对比例空间图",
                      caption=f"将每个 spot 的最高面板相对比例（softmax）映射到空间坐标（均值 {vals.mean():.3f}，范围 {vals.min():.3f}–{vals.max():.3f}）；"
                              f"高值提示该 spot 相对更偏向某一 marker 面板。",
                      how_to="低值区域表示多个面板评分接近，注释置信度较低；需结合 margin 与置信度表。",
                      method="取每个 spot 面板 softmax 比例最大值并以连续色阶绘制。",
                      params={"n_spots": len(vals)}, exploratory=True)
    # 3 domain stacked bar
    if len(dom_comp):
        doms = dom_comp["domain"].astype(str).tolist()
        prop_cols = [f"prop_{p}" for p in panel_ids]
        fig, ax = plt.subplots(figsize=(max(5.8, 0.6 * len(doms) + 2.4), 4.0))
        pal = theme.categorical_palette()
        bottom = np.zeros(len(doms))
        for j, p in enumerate(panel_ids):
            vals = pd.to_numeric(dom_comp[prop_cols[j]], errors="coerce").fillna(0).to_numpy(dtype=float)
            ax.bar(range(len(doms)), vals, bottom=bottom, color=pal[j % len(pal)], width=0.65,
                   label=str(label_map.get(p, p))[:28])
            bottom += vals
        ax.set_xticks(range(len(doms))); ax.set_xticklabels(doms, rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Mean relative proportion (%)" if bottom.max() <= 1.01 else "Mean relative proportion")
        ax.set_ylim(0, max(1.0, float(bottom.max()) * 1.05))
        ax.set_title("Marker-based relative cell-type composition by spatial domain", loc="left")
        ax.legend(fontsize=5, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left", ncol=1)
        b.save_figure(fig, lvl, "deconv_domain_stacked_bar", title="各空间域细胞类型相对组成堆叠图",
                      caption=f"按空间域展示 {len(panel_ids)} 个 marker 面板的平均相对比例（每域总和为 1）；"
                              f"由 marker z-score softmax 得到，非绝对细胞比例。",
                      how_to="比较各域主导面板；同时注意多个面板并存可能反映混合 spot 或 marker 共享。",
                      method="逐 spot softmax 相对比例按域平均后堆叠条形图。",
                      params={"n_domains": len(doms), "n_panels": len(panel_ids)}, exploratory=True)
        # 4 domain heatmap
        mat = dom_comp[prop_cols].apply(pd.to_numeric, errors="coerce").fillna(0).to_numpy(dtype=float)
        fig, ax = plt.subplots(figsize=(max(5.8, 0.34 * len(panel_ids) + 1.8), max(4.0, 0.42 * len(doms) + 1.2)))
        im = ax.imshow(mat, aspect="auto", cmap=theme.continuous_cmap(), vmin=0, vmax=max(0.05, float(mat.max())))
        ax.set_xticks(range(len(panel_ids)))
        ax.set_xticklabels([str(label_map.get(p, p))[:28] for p in panel_ids], rotation=65, ha="right", fontsize=6)
        ax.set_yticks(range(len(doms))); ax.set_yticklabels(doms, fontsize=7)
        ax.set_title("Domain × cell-type relative proportion (softmax marker score)", loc="left")
        fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02, label="Relative proportion")
        b.save_figure(fig, lvl, "deconv_domain_heatmap", title="空间域×细胞类型相对比例热图",
                      caption=f"展示 {len(doms)} 个空间域在 {len(panel_ids)} 个 marker 面板上的平均相对比例热图；"
                              f"数值为 softmax 相对评分组成，不是绝对比例。",
                      how_to="行内高值单元格为该域候选主导细胞类型；跨行比较可观察组成转变。",
                      method="域平均 softmax 相对比例矩阵连续色阶热图。",
                      params={"n_domains": len(doms), "n_panels": len(panel_ids)}, exploratory=True)
        # 5 panel boxplots top variable panels
        dom_mat = mat
        var_panel = np.std(dom_mat, axis=0)
        top_p = np.argsort(-var_panel)[:4]
        if len(top_p):
            nrow = int(math.ceil(len(top_p) / 2))
            fig, axes = plt.subplots(nrow, 2, figsize=(9.2, 3.0 * nrow), squeeze=False)
            for ax, pj in zip(axes.flat, top_p):
                p = panel_ids[int(pj)]
                data = [prop_df[p].to_numpy(dtype=float)[np.asarray(cell["spot_annotation"]["domain"]).astype(str) == d]
                        for d in doms]
                data = [x for x in data if len(x)]
                if data:
                    ax.boxplot(data, widths=0.55, patch_artist=True,
                               boxprops={"facecolor": theme.color("grid"), "edgecolor": theme.color("spine")},
                               medianprops={"color": theme.color("accent")})
                    pos = [i + 1 for i, d in enumerate(doms) if (np.asarray(cell["spot_annotation"]["domain"]).astype(str) == d).any()]
                    ax.set_xticks(pos); ax.set_xticklabels(doms[:len(pos)], rotation=45, fontsize=6)
                ax.set_title(str(label_map.get(p, p)), loc="left", fontsize=8)
                ax.set_ylabel("Relative proportion")
            for ax in axes.flat[len(top_p):]:
                ax.axis("off")
            fig.suptitle("Top variable cell-type relative proportions across domains", x=0.01, ha="left",
                         fontsize=11, fontweight="bold")
            b.save_figure(fig, lvl, "deconv_panel_boxplot", title="代表性细胞类型相对比例在各域分布",
                          caption=f"按跨域标准差选取前 {len(top_p)} 个面板，展示逐 spot softmax 相对比例在各空间域的分布。",
                          how_to="某域整体升高提示该 marker 面板相对活跃；分布重叠大提示面板区分度有限。",
                          method="逐 spot 相对比例按域分组箱线图。",
                          params={"n_panels": int(len(top_p))}, exploratory=True)
    # 6 panel coverage bar
    if len(ptab):
        cov = ptab.copy()
        cov["n_present_num"] = pd.to_numeric(cov["n_present"], errors="coerce")
        cov = cov.sort_values("n_present_num", ascending=False).head(20)
        fig, ax = plt.subplots(figsize=(6.2, 4.2))
        ax.barh(range(len(cov)), cov["n_present_num"].astype(float), color=theme.categorical(0), height=0.65)
        for i, rec in enumerate(cov.itertuples()):
            ax.text(float(rec.n_present_num) + 0.05, i, f"{float(rec.present_fraction):.2f}", va="center", fontsize=6)
        ax.set_yticks(range(len(cov))); ax.set_yticklabels([str(x)[:35] for x in cov["label"]], fontsize=6)
        ax.invert_yaxis(); ax.set_xlabel("Number of detected marker genes")
        ax.set_title("Marker panel coverage in this dataset", loc="left")
        b.save_figure(fig, lvl, "deconv_panel_coverage_bar", title="各细胞类型 marker 面板在本数据中的覆盖度",
                      caption=f"展示检出 marker 数最多的 {len(cov)} 个面板的可用 marker 数与覆盖比例（present fraction）；覆盖不足会降低相对评分可信度。",
                      how_to="优先解读覆盖比例高（如接近 1）的面板；低覆盖面板的结果置信度低，仅作参考。",
                      method="统计每个面板 marker 基因在表达矩阵中的匹配数并除以面板总 marker 数。",
                      params={"n_panels": int(len(cov))})
    # 7 confidence summary bar
    conf_counts = spot["confidence"].value_counts()
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.2))
    cats_conf = ["high", "moderate", "low"]
    axes[0].bar(range(3), [int(conf_counts.get(c, 0)) for c in cats_conf],
                color=[theme.up_color(), theme.categorical(0), theme.neutral_color()], width=0.6)
    axes[0].set_xticks(range(3)); axes[0].set_xticklabels(cats_conf)
    axes[0].set_ylabel("Spots"); axes[0].set_title("Annotation confidence strata", loc="left")
    axes[1].hist(spot["margin_to_second"].astype(float), bins=25, color=theme.categorical(1),
                 edgecolor="white", linewidth=0.4)
    axes[1].set_xlabel("Top1 - Top2 relative proportion margin"); axes[1].set_ylabel("Spots")
    axes[1].set_title("Margin distribution", loc="left")
    b.save_figure(fig, lvl, "deconv_confidence_summary", title="去卷积/注释置信度分层汇总",
                  caption=f"左图为高/中/低置信 spot 数（{int(conf_counts.get('high',0))}/{int(conf_counts.get('moderate',0))}/{int(conf_counts.get('low',0))}），"
                          f"右图为最高与次高面板相对比例差值分布（均值 {spot['margin_to_second'].mean():.3f}）。",
                  how_to="margin 小（右图左侧）的 spot 面板评分接近，注释应视为不确定；仅高 margin 区域适合作为注释候选。",
                  method="以 softmax 相对比例 top1-top2 差值划分 high>=0.25、moderate>=0.10、low<0.10。",
                  params={"n_spots": int(len(spot))})
    _module_ok(ctx, "deconvolution")


# --------------------------------------------------------------------------- entry point


def _write_level_readmes(ctx: dict[str, Any], b: _Builder) -> None:
    package = ctx["package"]
    for lvl in LEVELS:
        lvl_figs = [f for f in b.figures if f["id"].startswith(lvl.replace("/", ".") + ".deep.")]
        lvl_tabs = [t for t in b.tables if t["id"].startswith(lvl.replace("/", ".") + ".deep.")]
        deep_dir = package / lvl / "deep"
        deep_dir.mkdir(parents=True, exist_ok=True)
        lines = [
            f"OmicsFlow spatial deep delivery — {lvl}",
            f"figures: {len(lvl_figs)} (PNG 300 dpi + PDF, English in-figure)",
            f"tables: {len(lvl_tabs)} (TSV, UTF-8, tab-separated)",
            "figure ids:",
        ]
        lines += [f"  - {f['id']}" for f in lvl_figs]
        lines.append("table ids:")
        lines += [f"  - {t['id']} ({t['rows']} rows)" for t in lvl_tabs]
        _write_text(deep_dir / "readme.txt", "\n".join(lines) + "\n")
        na = [x for x in ctx["not_applicable"] if x.get("level") == lvl]
        if na:
            _write_text(deep_dir / "NOT_APPLICABLE.txt",
                        "\n".join(f"{x['analysis']}: {x['status']} - {x['reason']}" for x in na) + "\n")


def run_spatial_deep(package: Path, *, seed: int = 123, alpha: float = 0.05,
                     top_n: int = 20, max_spots_plot: int = 4000,
                     data_dir: str | Path | None = None) -> dict:
    """Expand an existing spatial delivery package with deep figures, tables and ledger modules.

    Parameters
    ----------
    package:
        Existing delivery package directory (containing ``02.QC`` ... ``09.Deconvolution`` and
        ``summary.json``). Existing files are never overwritten except ``0.SupFile`` manifest.
    seed, alpha, top_n, max_spots_plot:
        Fixed-seed deterministic parameters.
    data_dir:
        Optional expression input path (``.h5ad`` file or Visium outs directory) used when the
        original input path in ``params.json`` / ``01.RawData/input_manifest.json`` is unavailable.

    Returns
    -------
    dict
        Manifest ``{"family": "spatial_deep", "figures": [...], "tables": [...], "summary": {...}}``
        with POSIX paths relative to ``package``. The same manifest is written to
        ``0.SupFile/spatial_deep_manifest.json`` (and copied to ``98.SupFile`` if distinct).
    """
    package = Path(package)
    package.mkdir(parents=True, exist_ok=True)
    before_files: set[str] = set()
    for p in package.rglob("*"):
        if p.is_file():
            try:
                before_files.add(p.relative_to(package).as_posix())
            except Exception:  # noqa: BLE001
                pass
    ctx = _prepare_context(package, seed=seed, alpha=alpha, top_n=top_n,
                           max_spots_plot=max_spots_plot, data_dir=data_dir)
    with _plate() as plt:
        b = _Builder(package, plt)
        level_funcs = [
            ("02.QC", _level_qc),
            ("03.Normalization", _level_norm),
            ("04.Clustering_SpatialDomains", _level_domains),
            ("05.SpatiallyVariableGenes", _level_svg),
            ("06.Neighborhood_CoOccurrence", _level_nhood),
            ("07.Markers_Overlay", _level_markers),
            ("08.LigandReceptor", _level_lr),
            ("09.Deconvolution", _level_deconv),
        ]
        for lvl, fn in level_funcs:
            try:
                fn(ctx, b, plt)
            except Exception as exc:  # noqa: BLE001
                msg = _sanitize_message(f"{type(exc).__name__}: {exc}", package)
                ctx["modules"][lvl] = "ERROR"
                ctx["analyses"][lvl] = "ERROR"
                ctx["not_applicable"].append({"analysis": lvl, "status": "ERROR", "reason": msg, "level": lvl})
                try:
                    b.write_table(_status_table("ERROR", msg, level=lvl), lvl, "module_error",
                                  title=f"{lvl} 模块执行异常降级记录",
                                  caption=f"{lvl} 深层模块执行时发生异常，已记录降级状态而未中断整个交付扩展：{msg}")
                except Exception:  # noqa: BLE001
                    pass
        _write_level_readmes(ctx, b)
        # summary counts
        level_counts = {}
        for lvl in LEVELS:
            deep_dir = package / lvl / "deep"
            files_lvl = [p for p in deep_dir.rglob("*") if p.is_file()] if deep_dir.is_dir() else []
            level_counts[lvl] = {
                "figures": len([f for f in b.figures if f["id"].startswith(lvl.replace("/", ".") + ".deep.")]),
                "tables": len([t for t in b.tables if t["id"].startswith(lvl.replace("/", ".") + ".deep.")]),
                "files": len(files_lvl),
            }
        all_after = [p for p in package.rglob("*") if p.is_file()]
        total_files_before_manifest = len(all_after)
        manifest_paths = []
        primary = package / MANIFEST_REL
        manifest_paths.append(MANIFEST_REL.as_posix())
        alt = package / "98.SupFile" / "spatial_deep_manifest.json"
        write_alt = False
        if (package / "98.SupFile").is_dir():
            try:
                if alt.resolve() != primary.resolve():
                    write_alt = True
            except Exception:  # noqa: BLE001
                write_alt = True
        if write_alt:
            manifest_paths.append("98.SupFile/spatial_deep_manifest.json")
        n_manifest_new = sum(1 for p in manifest_paths
                             if p not in before_files and not (package / p).exists())
        total_files = total_files_before_manifest + n_manifest_new
        expr_info = ctx["expr_info"]
        statuses = set(ctx["modules"].values())
        if "ERROR" in statuses:
            overall = "degraded" if (b.figures or b.tables) else "NOT_APPLICABLE"
        elif "NOT_APPLICABLE" in statuses:
            overall = "degraded" if (b.figures or b.tables) else "NOT_APPLICABLE"
        else:
            overall = "ok"
        summary = {
            "schema": SCHEMA,
            "status": overall,
            "n_figures": len(b.figures),
            "n_tables": len(b.tables),
            "counts": {
                "total_files_package": int(total_files),
                "added_or_updated_files": int(len(set(
                    [f["png"] for f in b.figures] + [f["pdf"] for f in b.figures] +
                    [t["path"] for t in b.tables] + manifest_paths))),
                "figures": len(b.figures),
                "figure_files_png_pdf": 2 * len(b.figures),
                "tables": len(b.tables),
            },
            "levels": level_counts,
            "parameters": {"seed": int(seed), "alpha": float(alpha), "top_n": int(top_n),
                           "max_spots_plot": int(max_spots_plot)},
            "inputs": {
                "n_spots": int(len(ctx["spots"])),
                "n_domains": int(len(set(map(str, ctx["labels"])))) if len(ctx.get("labels", [])) else 0,
                "has_coordinates": bool(ctx["has_coords"]),
                "has_expression_matrix": bool(ctx.get("has_expr")),
                "expression_source": expr_info.get("source", "unavailable"),
                "expression_note": expr_info.get("reason", ""),
                "n_genes_expression": int(expr_info["expr"].shape[1]) if expr_info.get("available") else 0,
                "n_hvg": int(pd.to_numeric(ctx.get("hvg", pd.DataFrame()).get("highly_variable", pd.Series(dtype=str)), errors="coerce").astype(str).str.lower().isin({"true", "1", "yes"}).sum()) if ctx.get("hvg") is not None and len(ctx.get("hvg", [])) else 0,
            },
            "modules": ctx["modules"],
            "analyses": ctx["analyses"],
            "not_applicable": ctx["not_applicable"],
            "manifest_paths": manifest_paths,
            "notes": [
                "all figure/table paths are relative POSIX paths inside the delivery package",
                "tables and manifest are deterministic; PDF CreationDate/ModDate cleared",
                "all analyses offline; no dataset or sample names hardcoded",
            ],
        }
        manifest = {
            "family": FAMILY,
            "figures": _jsonable_safe(b.figures),
            "tables": _jsonable_safe(b.tables),
            "summary": _jsonable_safe(summary),
        }
        payload = json.dumps(manifest, ensure_ascii=False, indent=2, sort_keys=False) + "\n"
        _write_text(primary, payload)
        if write_alt:
            _write_text(alt, payload)
    return manifest
