"""Deep bulk RNA-seq enrichment: multi-collection ORA, GSEA, per-pathway curves,
leading-edge tables, pathway-gene maps and cross-contrast summaries.

The module is deliberately offline: every collection is read from a local GMT
path passed in ``ctx["gene_sets"]`` (missing collections are skipped). ORA uses
an exact hypergeometric test (same universe rule as ``clusterProfiler::enricher``:
the tested universe is restricted to genes annotated in the collection, and
only overlapping terms enter the BH adjustment). GSEA uses ``gseapy.prerank``
with the Wald statistic ranking, fixed seed and one worker so repeated runs are
byte-identical. Figures follow ``omicsflow.theme`` (palette, colormaps, fonts,
white background, no PDF timestamps), carry English in-figure text and Chinese
captions/how-to-read text whose numbers are computed from the written tables.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import textwrap
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import stats as _scipy_stats  # noqa: F401 - imported once for clarity/availability check

from . import theme

COLLECTION_ORDER = ("hallmark", "go:cc", "go:mf", "go:bp", "reactome", "wikipathways")
COLLECTION_LABELS = {
    "hallmark": "Hallmark",
    "go:cc": "GO CC",
    "go:mf": "GO MF",
    "go:bp": "GO BP",
    "reactome": "Reactome",
    "wikipathways": "WikiPathways",
}
TOP_N = {"hallmark": 40, "go:cc": 30, "go:mf": 30, "go:bp": 30, "reactome": 30, "wikipathways": 30}
TOP_CNET = 12
DEFAULT_MIN_SIZE = 10
DEFAULT_MAX_SIZE = 500
DEFAULT_PERMUTATIONS = 1000
DEFAULT_FDR_SIG = 0.05
PDF_METADATA = {"CreationDate": None, "ModDate": None}
TABLE_COLUMNS_ORA = [
    "term", "direction", "overlap_count", "query_size", "set_size", "universe_size",
    "gene_ratio", "bg_ratio", "fold_enrichment", "pvalue", "padj", "overlap_genes",
]
TABLE_COLUMNS_GSEA = [
    "term", "es", "nes", "pvalue", "padj", "fwer", "set_size", "n_genes_in_gmt",
    "n_ranked", "tag_pct", "gene_pct", "leading_edge_n", "leading_edge_genes",
]


# --------------------------------------------------------------------------- helpers
def _plt():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    theme.apply_rcparams(plt)
    plt.rcParams["axes.unicode_minus"] = False
    return plt


def _save_fig(fig, base: Path) -> dict:
    base = Path(base)
    base.parent.mkdir(parents=True, exist_ok=True)
    png = base.with_suffix(".png")
    pdf = base.with_suffix(".pdf")
    dpi = int(theme.figure_spec()["dpi"])
    fig.savefig(png, dpi=dpi, facecolor="white")
    fig.savefig(pdf, facecolor="white", metadata=PDF_METADATA)
    _plt().close(fig)
    return {"png": png, "pdf": pdf}


def _rel_to_package(path: Path, package: Path) -> str:
    path = Path(path)
    package = Path(package)
    try:
        return path.relative_to(package).as_posix()
    except ValueError:
        return Path(os.path.relpath(path, package)).as_posix()


def _safe_token(text: str, maxlen: int = 90) -> str:
    token = re.sub(r"[^A-Za-z0-9._-]+", "_", str(text).strip()).strip("._-")
    if not token:
        token = "item"
    if len(token) > maxlen:
        token = token[:maxlen].rstrip("._-")
    return token


def _unique_tokens(names: list[str], maxlen: int = 90) -> dict[str, str]:
    used: dict[str, int] = {}
    mapping: dict[str, str] = {}
    for name in names:
        base = _safe_token(name, maxlen=maxlen)
        count = used.get(base, 0)
        used[base] = count + 1
        mapping[name] = base if count == 0 else f"{base}_{count + 1}"
    return mapping


def _pretty_term(term: str) -> str:
    text = str(term)
    for prefix in ("HALLMARK_", "GOBP_", "GOMF_", "GOCC_", "REACTOME_", "WP_", "KEGG_", "PATHWAY_"):
        if text.startswith(prefix):
            text = text[len(prefix):]
            break
    return text.replace("_", " ")


def _short_label(term: str, width: int = 42) -> str:
    text = _pretty_term(term)
    return text if len(text) <= width else text[: width - 1] + "…"


def _wrap(text: str, width: int = 52) -> str:
    return "\n".join(textwrap.wrap(str(text), width=width)) or str(text)


def _read_gmt(path: str | Path) -> dict[str, set[str]]:
    path = Path(path)
    sets: dict[str, set[str]] = {}
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3:
            continue
        term = parts[0].strip()
        genes = {g.strip() for g in parts[2:] if g.strip()}
        if term and genes:
            sets[term] = genes
    return sets


def _build_ranking(table: pd.DataFrame) -> pd.Series:
    """Gene-name indexed ranking from the ``stat`` column, deterministic tie handling.

    Mirrors :func:`omicsflow.enrichment.build_ranking`: duplicate symbols keep the row with
    the largest |stat|; ranking is sorted descending by ``stat``.
    """
    frame = table.dropna(subset=["stat", "gene_name"]).copy()
    frame["gene_name"] = frame["gene_name"].astype(str)
    frame["_stat"] = pd.to_numeric(frame["stat"], errors="coerce")
    frame = frame[np.isfinite(frame["_stat"].to_numpy(dtype=float))]
    if frame.empty:
        return pd.Series(dtype=float, name="stat")
    frame["_abs"] = frame["_stat"].abs()
    frame = frame.sort_values(["_abs", "gene_name"], ascending=[False, True], kind="mergesort")
    frame = frame.drop_duplicates("gene_name", keep="first")
    frame = frame.sort_values(["_stat", "gene_name"], ascending=[False, True], kind="mergesort")
    return pd.Series(frame["_stat"].to_numpy(dtype=float), index=frame["gene_name"].astype(str),
                     name="stat")


def _significant_genes(table: pd.DataFrame, alpha: float, lfc_threshold: float) -> tuple[set[str], set[str]]:
    padj = pd.to_numeric(table.get("padj"), errors="coerce")
    lfc = pd.to_numeric(table.get("log2FoldChange"), errors="coerce")
    names = table["gene_name"].astype(str)
    valid = padj.notna() & lfc.notna()
    up = set(names[valid & (padj < alpha) & (lfc >= lfc_threshold)])
    down = set(names[valid & (padj < alpha) & (lfc <= -lfc_threshold)])
    return up, down


def _bh_adjust(pvalues: np.ndarray) -> np.ndarray:
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * n / np.arange(1, n + 1, dtype=float)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(n, dtype=float)
    out[order] = np.clip(ranked, 0.0, 1.0)
    return out


def _running_curve(values: np.ndarray, hit_indices: np.ndarray, n_ranked: int) -> np.ndarray:
    """Weighted (p = 1) running enrichment score over all ranked positions."""
    hit = np.zeros(n_ranked, dtype=float)
    hit[hit_indices] = 1.0
    weights = np.abs(values) * hit
    if not np.isfinite(weights).any() or weights.sum() <= 0:
        weights = hit.copy()
    p_hit = np.cumsum(weights) / weights.sum()
    p_miss = np.cumsum(1.0 - hit) / (n_ranked - len(hit_indices))
    return p_hit - p_miss


def _es_details(genes: set[str], rank_map: dict[str, int], values: np.ndarray) -> dict | None:
    """Compute ES, peak rank position and leading-edge hit indices without scanning all ranks."""
    hits = np.array(sorted(rank_map[g] for g in genes if g in rank_map), dtype=int)
    n_hits = len(hits)
    n_ranked = len(values)
    if n_hits == 0 or n_hits >= n_ranked:
        return None
    weights = np.abs(values[hits])
    total = float(weights.sum())
    if not np.isfinite(total) or total <= 0:
        weights = np.ones(n_hits, dtype=float)
        total = float(n_hits)
    cum = np.cumsum(weights) / total
    n_miss = n_ranked - n_hits
    j = np.arange(n_hits, dtype=float)
    at_hit = cum - (hits.astype(float) - j) / n_miss
    cum_prev = np.concatenate(([0.0], cum[:-1]))
    before_hit = cum_prev - (hits.astype(float) - j) / n_miss
    pos_idx = int(np.argmax(at_hit))
    neg_idx = int(np.argmin(before_hit))
    max_pos = float(at_hit[pos_idx])
    min_neg = float(before_hit[neg_idx])
    if abs(max_pos) >= abs(min_neg):
        es = max_pos
        peak = int(hits[pos_idx])
        positive = True
    else:
        es = min_neg
        peak = int(hits[neg_idx] - 1) if hits[neg_idx] > 0 else 0
        positive = False
    if positive:
        lead_mask = hits <= peak
    else:
        lead_mask = hits >= peak
    lead_indices = np.where(lead_mask)[0]
    return {
        "hits": hits,
        "n_hits": n_hits,
        "es": es,
        "peak": int(peak),
        "positive": positive,
        "leading_hit_indices": lead_indices,
    }


def _fgsea_binary() -> str | None:
    import shutil
    return shutil.which("Rscript")


_FGSEA_STATE: dict[str, object] = {}


def _can_fgsea() -> bool:
    import os
    import subprocess
    if os.environ.get("OMICSFLOW_GSEA_BACKEND", "").lower() == "gseapy":
        return False
    if "available" in _FGSEA_STATE:
        return bool(_FGSEA_STATE["available"])
    rscript = _fgsea_binary()
    if not rscript:
        _FGSEA_STATE["available"] = False
        return False
    try:
        proc = subprocess.run(
            [rscript, "-e", "cat(requireNamespace('fgsea', quietly=TRUE))"],
            capture_output=True, text=True, timeout=20,
        )
        ok = proc.returncode == 0 and proc.stdout.strip().upper() == "TRUE"
    except Exception:  # noqa: BLE001
        ok = False
    _FGSEA_STATE["available"] = ok
    return ok


def _gsea_result_fgsea(ranking: pd.Series, gmt_path: Path, sets: dict[str, set[str]],
                       min_size: int, max_size: int, permutations: int, seed: int) -> pd.DataFrame | None:
    import subprocess
    import tempfile
    rscript = _fgsea_binary()
    if not rscript:
        return None
    code = r"""
suppressPackageStartupMessages(library(fgsea))
args <- commandArgs(trailingOnly = TRUE)
r <- read.delim(args[1], header = FALSE, col.names = c("gene", "stat"), quote = "", check.names = FALSE)
r <- r[is.finite(r$stat) & !duplicated(r$gene), , drop = FALSE]
r <- r[order(-r$stat), , drop = FALSE]
stats <- setNames(r$stat, r$gene)
gs <- gmtPathways(args[2])
set.seed(as.integer(args[6]))
res <- suppressWarnings(fgseaSimple(
  gs, stats, nperm = max(100L, as.integer(args[5])), minSize = as.integer(args[3]),
  maxSize = as.integer(args[4]), scoreType = "std", nproc = 1))
if (is.null(res) || nrow(res) == 0) {
  write.table(data.frame(pathway = character(), pval = numeric(), padj = numeric(),
                         ES = numeric(), NES = numeric(), size = integer(),
                         leadingEdge = character()), args[7], sep = "\t",
              quote = FALSE, row.names = FALSE)
} else {
  res$leadingEdge <- vapply(res$leadingEdge, function(x) paste(x, collapse = ";"), character(1))
  write.table(res[, c("pathway", "pval", "padj", "ES", "NES", "size", "leadingEdge")],
              args[7], sep = "\t", quote = FALSE, row.names = FALSE)
}
"""
    try:
        with tempfile.TemporaryDirectory(prefix="omicsflow_fgsea_") as tmp:
            td = Path(tmp)
            rank_path = td / "ranking.tsv"
            out_path = td / "fgsea.tsv"
            pd.DataFrame({"gene": ranking.index.astype(str), "stat": ranking.to_numpy(dtype=float)}).to_csv(
                rank_path, sep="\t", header=False, index=False)
            proc = subprocess.run(
                [rscript, "-e", code, str(rank_path), str(gmt_path), str(int(min_size)),
                 str(int(max_size)), str(int(permutations)), str(int(seed)), str(out_path)],
                capture_output=True, text=True, timeout=300,
            )
            if proc.returncode != 0 or not out_path.is_file():
                return None
            raw = pd.read_csv(out_path, sep="\t", dtype={"pathway": str, "leadingEdge": str})
        if raw.empty:
            return pd.DataFrame(columns=TABLE_COLUMNS_GSEA)
        ranking_index = list(ranking.index.astype(str))
        ranking_values = ranking.to_numpy(dtype=float)
        rank_map = {gene: idx for idx, gene in enumerate(ranking_index)}
        rows = []
        for _, row in raw.iterrows():
            term = str(row["pathway"])
            genes = sets.get(term, set())
            details = _es_details(genes, rank_map, ranking_values)
            if details is None:
                continue
            hits = details["hits"]
            lead_positions = hits[details["leading_hit_indices"]]
            lead_genes = [ranking_index[int(pos)] for pos in lead_positions]
            n_hits = details["n_hits"]
            n_gmt = len(genes) if genes else n_hits
            pval = float(row["pval"])
            rows.append({
                "term": term,
                "es": float(row["ES"]),
                "nes": float(row["NES"]),
                "pvalue": pval,
                "padj": float(row["padj"]),
                "fwer": min(1.0, pval * max(1, len(raw))),
                "set_size": int(n_hits),
                "n_genes_in_gmt": int(n_gmt),
                "n_ranked": int(len(ranking_index)),
                "tag_pct": round(100.0 * n_hits / n_gmt, 4) if n_gmt else 0.0,
                "gene_pct": round(100.0 * n_hits / len(ranking_index), 4) if len(ranking_index) else 0.0,
                "leading_edge_n": int(len(lead_genes)),
                "leading_edge_genes": ";".join(lead_genes),
            })
        if not rows:
            return pd.DataFrame(columns=TABLE_COLUMNS_GSEA)
        out = pd.DataFrame(rows)
        out = out.sort_values(["padj", "nes", "term"], ascending=[True, False, True], kind="mergesort")
        return out.reset_index(drop=True)
    except Exception:  # noqa: BLE001 - fall back to gseapy on any R failure
        return None


def _gsea_result(ranking: pd.Series, gmt_path: Path, sets: dict[str, set[str]],
                 min_size: int, max_size: int, permutations: int, seed: int,
                 threads: int = 1) -> pd.DataFrame:
    """Run gseapy prerank and return the standardised GSEA result table."""
    if ranking.empty:
        return pd.DataFrame(columns=TABLE_COLUMNS_GSEA)
    if _can_fgsea():
        fast = _gsea_result_fgsea(ranking, gmt_path, sets, min_size, max_size, permutations, seed)
        if fast is not None:
            return fast
    import gseapy

    try:
        result = gseapy.prerank(
            rnk=ranking, gene_sets=str(gmt_path), min_size=min_size, max_size=max_size,
            permutation_num=int(permutations), seed=int(seed), threads=int(threads),
            outdir=None, no_plot=True, verbose=False,
        )
    except LookupError:
        return pd.DataFrame(columns=TABLE_COLUMNS_GSEA)
    frame = getattr(result, "res2d", None)
    if frame is None or frame.empty:
        return pd.DataFrame(columns=TABLE_COLUMNS_GSEA)
    ranking_index = list(ranking.index)
    ranking_values = ranking.to_numpy(dtype=float)
    rank_map = {gene: idx for idx, gene in enumerate(ranking_index)}
    rows = []
    for _, raw in frame.iterrows():
        term = str(raw["Term"])
        genes = sets.get(term, set())
        details = _es_details(genes, rank_map, ranking_values)
        if details is None:
            continue
        hits = details["hits"]
        lead_positions = hits[details["leading_hit_indices"]]
        lead_genes = [ranking_index[int(pos)] for pos in lead_positions]
        n_hits = details["n_hits"]
        n_gmt = len(genes) if genes else n_hits
        rows.append({
            "term": term,
            "es": float(raw["ES"]),
            "nes": float(raw["NES"]),
            "pvalue": float(raw["NOM p-val"]),
            "padj": float(raw["FDR q-val"]),
            "fwer": float(raw["FWER p-val"]),
            "set_size": int(n_hits),
            "n_genes_in_gmt": int(n_gmt),
            "n_ranked": int(len(ranking_index)),
            "tag_pct": round(100.0 * n_hits / n_gmt, 4) if n_gmt else 0.0,
            "gene_pct": round(100.0 * n_hits / len(ranking_index), 4) if len(ranking_index) else 0.0,
            "leading_edge_n": int(len(lead_genes)),
            "leading_edge_genes": ";".join(lead_genes),
        })
    if not rows:
        return pd.DataFrame(columns=TABLE_COLUMNS_GSEA)
    out = pd.DataFrame(rows)
    out = out.sort_values(["padj", "nes", "term"], ascending=[True, False, True], kind="mergesort")
    return out.reset_index(drop=True)


def _ora_direction(query: set[str], background: set[str], sets: dict[str, set[str]],
                   direction: str, min_size: int, max_size: int) -> tuple[pd.DataFrame, dict]:
    """Hypergeometric ORA matching ``clusterProfiler::enricher`` universe semantics.

    ``universe`` is restricted to genes annotated in the collection (same as enrichit's
    ``extID = annotatedGenes ∩ universe``); gene sets are then filtered to that universe and
    by size; terms with zero overlap are dropped unless no term overlaps at all (in that case
    all tested terms are reported with p = 1 so the table still documents what was tested).
    """
    annotated: set[str] = set()
    for genes in sets.values():
        annotated |= genes
    universe = annotated & background
    n_universe = len(universe)
    query_in = set(query) & universe
    n_query = len(query_in)
    tested: list[tuple[str, set[str]]] = []
    rows = []
    for term in sorted(sets):
        members = sets[term] & universe
        size = len(members)
        if size < min_size or size > max_size:
            continue
        tested.append((term, members))
        overlap = members & query_in
        count = len(overlap)
        if n_query > 0 and count == 0:
            continue
        if count > 0 and n_universe > 0 and size > 0 and n_query > 0:
            pvalue = float(_scipy_stats.hypergeom.sf(count - 1, n_universe, size, n_query))
        else:
            pvalue = 1.0
        rows.append((term, members, overlap, count, pvalue))
    used_fallback = False
    if not rows and tested:
        used_fallback = True
        for term, members in tested:
            rows.append((term, members, set(), 0, 1.0))
    records = []
    for term, members, overlap, count, pvalue in rows:
        size = len(members)
        expected = (size * n_query / n_universe) if n_universe else 0.0
        records.append({
            "term": term,
            "direction": direction,
            "overlap_count": int(count),
            "query_size": int(n_query),
            "set_size": int(size),
            "universe_size": int(n_universe),
            "gene_ratio": round(count / n_query, 6) if n_query else 0.0,
            "bg_ratio": round(size / n_universe, 6) if n_universe else 0.0,
            "fold_enrichment": round(count / expected, 6) if expected > 0 else 0.0,
            "pvalue": pvalue,
            "padj": 1.0,
            "overlap_genes": ";".join(sorted(overlap)),
        })
    if records:
        padj = _bh_adjust(np.array([r["pvalue"] for r in records], dtype=float))
        for record, adjusted in zip(records, padj):
            record["padj"] = float(adjusted)
        frame = pd.DataFrame(records, columns=TABLE_COLUMNS_ORA)
        frame = frame.sort_values(["pvalue", "overlap_count", "term"],
                                  ascending=[True, False, True], kind="mergesort").reset_index(drop=True)
    else:
        frame = pd.DataFrame(columns=TABLE_COLUMNS_ORA)
    info = {
        "n_query": int(n_query),
        "n_query_raw": int(len(query)),
        "universe_size": int(n_universe),
        "n_tested": int(len(tested)),
        "n_rows": int(len(frame)),
        "n_significant": int((frame["padj"] < DEFAULT_FDR_SIG).sum()) if not frame.empty else 0,
        "fallback_all_terms": bool(used_fallback),
    }
    return frame, info


# --------------------------------------------------------------------------- output registry
class _Output:
    def __init__(self, package: Path, out_dir: Path):
        self.package = Path(package)
        self.out_dir = Path(out_dir)
        self.figures: list[dict] = []
        self.tables: list[dict] = []
        self._figure_ids: set[str] = set()
        self._table_ids: set[str] = set()
        (self.out_dir / "5.Enrichment" / "deep").mkdir(parents=True, exist_ok=True)
        (self.out_dir / "5.Enrichment" / "tables").mkdir(parents=True, exist_ok=True)

    def add_table(self, frame: pd.DataFrame, rel_path: str, table_id: str, title: str,
                  caption: str) -> dict:
        if table_id in self._table_ids:
            raise ValueError(f"duplicate table id: {table_id}")
        self._table_ids.add(table_id)
        path = self.out_dir / rel_path
        path.parent.mkdir(parents=True, exist_ok=True)
        frame.to_csv(path, sep="\t", index=False, na_rep="NA")
        record = {
            "id": table_id,
            "path": _rel_to_package(path, self.package),
            "title": title,
            "caption": caption,
            "rows": int(len(frame)),
            "columns": [str(c) for c in frame.columns],
        }
        self.tables.append(record)
        return record

    def add_figure(self, fig, rel_base: str, figure_id: str, title: str, caption: str,
                   how_to: str, method: str, params: dict, table_ids: list[str]) -> dict:
        if figure_id in self._figure_ids:
            raise ValueError(f"duplicate figure id: {figure_id}")
        self._figure_ids.add(figure_id)
        base = self.out_dir / rel_base
        saved = _save_fig(fig, base)
        record = {
            "id": figure_id,
            "title": title,
            "caption": caption,
            "how_to": how_to,
            "png": _rel_to_package(saved["png"], self.package),
            "pdf": _rel_to_package(saved["pdf"], self.package),
            "method": method,
            "params": params,
            "tables": list(table_ids),
        }
        self.figures.append(record)
        return record


# --------------------------------------------------------------------------- figure builders
def _figure_ora(output: _Output, up: pd.DataFrame, down: pd.DataFrame, *, collection: str,
                collection_label: str, contrast: dict, alpha: float, lfc_threshold: float,
                safe_coll: str, safe_contrast: str, up_info: dict, down_info: dict,
                table_ids: list[str], method: str, min_size: int,
                max_size: int) -> None:
    plt = _plt()
    pair = f"{contrast.get('target', 'Target')} vs {contrast.get('reference', 'Reference')}"
    threshold_note = f"padj < {alpha:g} & |log2FC| >= {lfc_threshold:g}"
    up_n = int(up_info.get("n_query", 0))
    down_n = int(down_info.get("n_query", 0))
    n_tested = int(up_info.get("n_tested", 0))
    source = []
    for direction, frame in (("up", up), ("down", down)):
        if frame.empty:
            continue
        part = frame.copy()
        part["_sort_p"] = pd.to_numeric(part["pvalue"], errors="coerce").fillna(1.0)
        part["_sort_o"] = pd.to_numeric(part["overlap_count"], errors="coerce").fillna(0)
        part = part[pd.to_numeric(part["overlap_count"], errors="coerce").fillna(0) > 0]
        if part.empty:
            continue
        part = part.sort_values(["_sort_p", "_sort_o", "term"], ascending=[True, False, True],
                               kind="mergesort").head(10)
        part["_direction"] = direction
        source.append(part)
    combined = pd.concat(source, ignore_index=True) if source else pd.DataFrame(columns=TABLE_COLUMNS_ORA)
    base = f"5.Enrichment/deep/{safe_coll}/{safe_contrast}"
    fig_id = f"{collection}:{contrast.get('id', 'contrast')}:ora_bubble"
    fig_id_bar = f"{collection}:{contrast.get('id', 'contrast')}:ora_bar"
    universe = int(up_info.get("universe_size") or down_info.get("universe_size") or 0)
    if combined.empty:
        # No overlapping term: draw a real diagnostic panel (set-size distribution + query counts).
        fig, ax = plt.subplots(figsize=(6.4, 4.0))
        sizes = [int(v) for v in up.get("set_size", pd.Series(dtype=int)).tolist()] if not up.empty else []
        if not sizes:
            sizes = [int(v) for v in down.get("set_size", pd.Series(dtype=int)).tolist()] if not down.empty else []
        if sizes:
            ax.hist(sizes, bins=min(20, max(5, len(sizes))), color=theme.categorical(0), edgecolor="white")
            ax.set_xlabel("Gene-set size in tested universe")
            ax.set_ylabel("Number of gene sets")
        else:
            ax.text(0.5, 0.5, f"0 terms overlapped the query\nup={up_n}, down={down_n}, tested sets={n_tested}",
                    ha="center", va="center")
        ax.set_title(f"ORA - {collection_label}: {pair} (no overlapping term)")
        caption = (
            f"{collection_label} 集合的过表达富集（ORA）：对比 {pair}；阈值 {threshold_note}；"
            f"上调查询基因 n={up_n}、下调查询基因 n={down_n}，可检验基因集 n={n_tested}，"
            f"集合注释背景基因 n={universe}；没有任何基因集与查询基因重叠，本图展示该集合在背景中的"
            f"基因集大小分布（n={len(sizes)} 个基因集）。"
        )
        how_to = ("当查询基因数或重叠数为 0 时，无法进行有意义的富集排序；横轴为各基因集在背景中的大小，"
                  "纵轴为基因集个数，用于判断集合大小分布是否正常。")
        output.add_figure(
            fig, f"{base}/ora_bubble", fig_id, f"图：{collection_label} ORA 气泡图（{pair}）",
            caption, how_to, method,
            {"collection": collection, "contrast": contrast.get("id"), "alpha": alpha,
             "lfc_threshold": lfc_threshold, "n_tested": n_tested,
             "query_up": up_n, "query_down": down_n},
            table_ids,
        )
        diag_frame = up if not up.empty else down
        fig, ax = plt.subplots(figsize=(8.0, max(3.4, 3.2)))
        if not diag_frame.empty:
            largest = diag_frame.copy()
            largest["_size"] = pd.to_numeric(largest["set_size"], errors="coerce").fillna(0)
            largest = largest.sort_values(["_size", "term"], ascending=[False, True],
                                          kind="mergesort").head(10).iloc[::-1].reset_index(drop=True)
            y = np.arange(len(largest))
            ax.barh(y, largest["_size"].to_numpy(dtype=float), color=theme.neutral_color(),
                    height=0.64, alpha=0.9)
            for yi, value in zip(y, largest["_size"]):
                ax.text(value, yi, f" {int(value)}", va="center", ha="left",
                        fontsize=theme.type_scale("annotation"))
            ax.set_yticks(y, [_short_label(t, 40) for t in largest["term"]],
                          fontsize=theme.type_scale("annotation"))
            ax.set_xlim(0, float(largest["_size"].max()) * 1.12 if len(largest) else 1.0)
            ax.set_xlabel("Gene-set size in tested universe")
            ax.set_ylabel("Gene set")
            ax.set_title(f"ORA - {collection_label}: {pair} (no overlapping term; largest tested sets)")
            ax.grid(axis="x", alpha=0.35, linewidth=0.5)
            largest_top = largest.iloc[-1] if len(largest) else None
            bar_caption = (
                f"{collection_label} 集合的 ORA 条形图（无重叠诊断）：对比 {pair}；阈值 {threshold_note}；"
                f"上调查询基因 n={up_n}、下调查询基因 n={down_n}，可检验基因集 n={n_tested}，"
                f"集合注释背景基因 n={universe}；由于没有任何基因集与查询基因重叠（重叠 n=0），"
                f"本图改列背景中最大的前 {len(largest)} 个可检验基因集"
                + (f"，最大者为 {largest_top['term']}（集合大小 n={int(largest_top['set_size'])}）"
                   if largest_top is not None else "") + "。"
            )
        else:
            ax.text(0.5, 0.5, f"no testable gene set (n=0)\nquery up={up_n}, down={down_n}",
                    ha="center", va="center")
            ax.axis("off")
            ax.set_title(f"ORA - {collection_label}: {pair} (no testable gene set)")
            bar_caption = (
                f"{collection_label} 集合的 ORA 条形图（无重叠诊断）：对比 {pair}；阈值 {threshold_note}；"
                f"上调查询基因 n={up_n}、下调查询基因 n={down_n}；大小过滤（{min_size}–{max_size}）后可检验基因集 n=0。"
            )
        fig.subplots_adjust(left=0.34, right=0.96, top=0.88, bottom=0.14)
        output.add_figure(
            fig, f"{base}/ora_bar", fig_id_bar, f"图：{collection_label} ORA 条形图（{pair}）",
            bar_caption,
            "当没有基因集与查询基因重叠时，横轴为可检验基因集在其注释背景中的大小，"
            "纵轴为基因集短名；用于记录实际检验范围并核对集合大小过滤是否合理。",
            method,
            {"collection": collection, "contrast": contrast.get("id"), "alpha": alpha,
             "lfc_threshold": lfc_threshold, "n_tested": n_tested,
             "query_up": up_n, "query_down": down_n, "no_overlap": True},
            table_ids,
        )
        return

    combined["_label"] = [
        f"{_short_label(term, 40)} ({direction})"
        for term, direction in zip(combined["term"], combined["_direction"])
    ]
    if combined["_label"].duplicated().any():
        combined["_label"] = [f"{lab} [{idx}]" for idx, lab in enumerate(combined["_label"])]
    combined = combined.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(combined))

    # ---- bubble: x = fold enrichment, size = overlap count, colour = -log10(padj)
    padj = pd.to_numeric(combined["padj"], errors="coerce").fillna(1.0).clip(lower=1e-300)
    neglog = -np.log10(padj.to_numpy(dtype=float))
    fold = pd.to_numeric(combined["fold_enrichment"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    counts = pd.to_numeric(combined["overlap_count"], errors="coerce").fillna(0).to_numpy(dtype=float)
    size_scale = 26 + 26 * np.clip(counts, 0.0, 12.0)
    fig, ax = plt.subplots(figsize=(8.2, max(3.6, 0.36 * len(combined) + 1.7)))
    norm = plt.Normalize(vmin=0.0, vmax=max(1.0, float(neglog.max())))
    cmap = theme.continuous_cmap()
    ax.scatter(fold, y, s=size_scale, c=neglog, cmap=cmap, norm=norm, edgecolor="white",
               linewidth=0.7, alpha=0.9)
    ax.axvline(1.0, color=theme.color("muted"), linewidth=0.8, linestyle="--")
    if len(combined) <= 24:
        for xi, yi, pj in zip(fold, y, padj.to_numpy(dtype=float)):
            ax.annotate(f"{pj:.2g}", (xi, yi), xytext=(5, 0), textcoords="offset points",
                        fontsize=theme.type_scale("annotation"), color=theme.color("muted"),
                        va="center")
    ax.set_yticks(y, combined["_label"].tolist(), fontsize=theme.type_scale("annotation"))
    ax.set_xlabel("Fold enrichment (observed / expected)")
    ax.set_ylabel("Gene set (direction)")
    n_sig_display = int((pd.to_numeric(combined["padj"], errors="coerce") < DEFAULT_FDR_SIG).sum())
    ax.set_title(f"ORA - {collection_label}: {pair}\nup n={up_n}, down n={down_n}; tested sets n={n_tested}; displayed n={len(combined)}")
    ax.grid(axis="x", alpha=0.35, linewidth=0.5)
    sm = plt.cm.ScalarMappable(norm=norm, cmap=cmap)
    sm.set_array([])
    fig.colorbar(sm, ax=ax, shrink=0.75, label="-log10(adjusted p)")
    for value, label in ((1, "1"), (3, "3"), (6, "6")):
        ax.scatter([], [], s=26 + 26 * value, c=theme.neutral_color(), edgecolor="white", label=f"count {label}")
    ax.legend(title="Overlap", frameon=False, fontsize=theme.type_scale("legend"),
              loc="lower right")
    fig.subplots_adjust(left=0.32, right=0.84, top=0.88, bottom=0.13)
    best = combined.iloc[0]
    caption_bubble = (
        f"{collection_label} 集合的过表达富集（ORA）气泡图：对比 {pair}；阈值 {threshold_note}；"
        f"上调查询基因 n={up_n}、下调查询基因 n={down_n}，集合注释背景基因 n={universe}，"
        f"可检验基因集 n={n_tested}，图中展示每个方向 p 值最小的前 10 条（合计 n={len(combined)}，"
        f"其中 padj<{DEFAULT_FDR_SIG:g} 的有 {n_sig_display} 条；ORA 表中同方向有重叠的条目数分别为 "
        f"up={len(up)}、down={len(down)}）。最显著条目为 {best['term']}（{best['_direction']}），"
        f"重叠 {int(best['overlap_count'])} 个基因，p={float(best['pvalue']):.3g}，padj={float(best['padj']):.3g}。"
    )
    how_to_bubble = (
        "纵轴为基因集（括号内为上调/下调方向），横轴为富集倍数（实际重叠数/期望重叠数，虚线=1 表示无富集）；"
        "点越大表示重叠基因越多，颜色越深表示 -log10(padj) 越大；点旁数字为 adj p 值。"
    )
    output.add_figure(
        fig, f"{base}/ora_bubble", fig_id, f"图：{collection_label} ORA 气泡图（{pair}）",
        caption_bubble, how_to_bubble, method,
        {"collection": collection, "contrast": contrast.get("id"), "alpha": alpha,
         "lfc_threshold": lfc_threshold, "n_tested": n_tested,
         "query_up": up_n, "query_down": down_n, "displayed": int(len(combined)),
         "top_terms": int(min(10, len(combined)))},
        table_ids,
    )

    # ---- bar: x = -log10(padj), colour = direction
    fig, ax = plt.subplots(figsize=(7.8, max(3.4, 0.34 * len(combined) + 1.5)))
    colours = [theme.up_color() if d == "up" else theme.down_color() for d in combined["_direction"]]
    ax.barh(y, neglog, color=colours, height=0.64, alpha=0.9)
    ax.axvline(-np.log10(max(alpha, 1e-300)), color=theme.color("muted"), linewidth=0.9,
               linestyle="--", label=f"-log10(alpha={alpha:g})")
    ax.set_yticks(y, combined["_label"].tolist(), fontsize=theme.type_scale("annotation"))
    ax.set_xlabel("-log10(adjusted p)")
    ax.set_ylabel("Gene set (direction)")
    ax.set_title(f"ORA - {collection_label}: {pair} (top terms by p)")
    ax.grid(axis="x", alpha=0.35, linewidth=0.5)
    handles = []
    if (combined["_direction"] == "up").any():
        from matplotlib.patches import Patch

        handles.append(Patch(facecolor=theme.up_color(), label="up-regulated query"))
    if (combined["_direction"] == "down").any():
        from matplotlib.patches import Patch

        handles.append(Patch(facecolor=theme.down_color(), label="down-regulated query"))
    if handles:
        ax.legend(handles=handles, frameon=False, fontsize=theme.type_scale("legend"), loc="lower right")
    fig.subplots_adjust(left=0.32, right=0.96, top=0.88, bottom=0.13)
    caption_bar = (
        f"{collection_label} 集合的过表达富集（ORA）条形图：对比 {pair}；阈值 {threshold_note}；"
        f"上调查询基因 n={up_n}、下调查询基因 n={down_n}，可检验基因集 n={n_tested}，"
        f"展示每个方向 p 值最小的前 10 条（合计 n={len(combined)} 条）；"
        f"最显著条目 {best['term']}（{best['_direction']}）的 -log10(padj)={-np.log10(max(float(best['padj']), 1e-300)):.2f}，"
        f"重叠 {int(best['overlap_count'])} 个基因。"
    )
    how_to_bar = (
        "纵轴为基因集，横轴为 -log10(校正后 p 值)，数值越大越显著；虚线为显著性阈值 -log10(alpha)；"
        "橙色表示上调查询基因富集，蓝色表示下调查询基因富集。"
    )
    output.add_figure(
        fig, f"{base}/ora_bar", fig_id_bar, f"图：{collection_label} ORA 条形图（{pair}）",
        caption_bar, how_to_bar, method,
        {"collection": collection, "contrast": contrast.get("id"), "alpha": alpha,
         "lfc_threshold": lfc_threshold, "n_tested": n_tested,
         "query_up": up_n, "query_down": down_n, "displayed": int(len(combined))},
        table_ids,
    )


def _top_gsea(gsea: pd.DataFrame, n: int, by: str = "padj") -> pd.DataFrame:
    if gsea.empty:
        return gsea
    data = gsea.copy()
    data["_abs_nes"] = pd.to_numeric(data["nes"], errors="coerce").abs().fillna(0.0)
    if by == "abs_nes":
        return data.sort_values(["_abs_nes", "padj", "term"], ascending=[False, True, True],
                                kind="mergesort").head(n)
    return data.sort_values(["padj", "_abs_nes", "term"], ascending=[True, False, True],
                            kind="mergesort").head(n)


def _figure_gsea_summary(output: _Output, gsea: pd.DataFrame, *, collection: str,
                         collection_label: str, contrast: dict, ranking: pd.Series,
                         sets: dict[str, set[str]], ranking_values: np.ndarray,
                         rank_map: dict[str, int], safe_coll: str, safe_contrast: str,
                         gsea_table_id: str, method: str, permutations: int, seed: int,
                         fdr_sig: float, top_curves: int, min_size: int,
                         max_size: int) -> None:
    plt = _plt()
    contrast_id = contrast.get("id", "contrast")
    pair = f"{contrast.get('target', 'Target')} vs {contrast.get('reference', 'Reference')}"
    base = f"5.Enrichment/deep/{safe_coll}/{safe_contrast}"
    ranking_index = list(ranking.index)
    n_tested = int(len(gsea))
    if gsea.empty:
        # Still emit the required diagnostic figure (never an empty canvas).
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        ax.text(0.5, 0.5, f"No gene set passed size filter\nranked genes={len(ranking)}\n"
                          f"min_size={min_size}, max_size={max_size}",
                ha="center", va="center")
        ax.axis("off")
        ax.set_title(f"GSEA - {collection_label}: {pair} (no testable gene set)")
        caption = (f"{collection_label} 集合的 GSEA：对比 {pair}；排序基因 n={len(ranking)}；"
                   f"在 min_size={min_size}/max_size={max_size} 过滤后没有可检验基因集（n=0），"
                   f"因此无 NES/FDR 结果。")
        output.add_figure(
            fig, f"{base}/gsea_bubble", f"{collection}:{contrast_id}:gsea_bubble",
            f"图：{collection_label} GSEA 气泡图（{pair}）", caption,
            "该图仅说明没有基因集满足大小过滤条件；请检查物种/基因名匹配与大小阈值。",
            method, {"collection": collection, "contrast": contrast_id, "min_size": min_size,
                     "max_size": max_size, "permutations": permutations, "seed": seed},
            [gsea_table_id],
        )
        return
    n_sig = int((pd.to_numeric(gsea["padj"], errors="coerce") < fdr_sig).sum())
    top20 = _top_gsea(gsea, 20, by="padj")
    best = top20.iloc[0]
    # ---- bubble
    chosen = top20.iloc[::-1].reset_index(drop=True)
    padj = pd.to_numeric(chosen["padj"], errors="coerce").fillna(1.0).clip(lower=1e-300)
    sizes = 24 + 28 * np.clip(-np.log10(padj.to_numpy(dtype=float)), 0.0, 10.0)
    nes = pd.to_numeric(chosen["nes"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    colours = [theme.up_color() if value >= 0 else theme.down_color() for value in nes]
    y = np.arange(len(chosen))
    fig, ax = plt.subplots(figsize=(8.6, max(3.6, 0.36 * len(chosen) + 1.7)))
    ax.scatter(nes, y, s=sizes, c=colours, alpha=0.88, edgecolor="white", linewidth=0.7)
    ax.axvline(0, color=theme.color("muted"), linewidth=0.8)
    ax.set_yticks(y, [_short_label(t, 42) for t in chosen["term"]], fontsize=theme.type_scale("annotation"))
    ax.set_xlabel("Normalised enrichment score (NES)")
    ax.set_ylabel("Gene set")
    ax.set_title(f"GSEA - {collection_label}: {pair}\nranked n={len(ranking)}; tested sets n={n_tested}; padj<{fdr_sig:g}: {n_sig}; top {len(chosen)} by padj")
    ax.grid(axis="x", alpha=0.35, linewidth=0.5)
    for value, label in ((1.3, "padj ~ 0.05"), (2.0, "0.01"), (3.0, "0.001")):
        ax.scatter([], [], s=24 + 28 * value, c=theme.neutral_color(), edgecolor="white", label=label)
    ax.legend(title="Significance (point size)", frameon=False,
              fontsize=theme.type_scale("legend"), loc="center left", bbox_to_anchor=(1.01, 0.5))
    fig.subplots_adjust(left=0.35, right=0.78, top=0.87, bottom=0.14)
    caption_bubble = (
        f"{collection_label} 集合的 GSEA 气泡图：对比 {pair}；排序基因 n={len(ranking)}，"
        f"检验基因集 n={n_tested}，其中 FDR<{fdr_sig:g} 的 n={n_sig}；图中按 FDR 升序展示前 {len(chosen)} 条。"
        f"显著性最高条目为 {best['term']}（NES={float(best['nes']):.2f}，FDR={float(best['padj']):.3g}，"
        f"p={float(best['pvalue']):.3g}，集合在排序表中命中 n={int(best['set_size'])} 个基因）。"
        f"方法：{method}。"
    )
    how_to_bubble = (
        "纵轴为基因集，横轴为标准化富集分数 NES（>0 表示在排序表前端/上调基因中富集，<0 表示下调端富集）；"
        "点大小表示 -log10(FDR) 显著性，橙色为正 NES、蓝色为负 NES。"
    )
    output.add_figure(
        fig, f"{base}/gsea_bubble", f"{collection}:{contrast_id}:gsea_bubble",
        f"图：{collection_label} GSEA 气泡图（{pair}）", caption_bubble, how_to_bubble, method,
        {"collection": collection, "contrast": contrast_id, "n_ranked": int(len(ranking)),
         "n_tested": n_tested, "n_significant": n_sig, "fdr_sig": fdr_sig,
         "permutations": permutations, "seed": seed, "top_n": int(len(chosen))},
        [gsea_table_id],
    )

    # ---- bar by |NES|
    top_bar = _top_gsea(gsea, 20, by="abs_nes").iloc[::-1].reset_index(drop=True)
    nes_bar = pd.to_numeric(top_bar["nes"], errors="coerce").fillna(0.0).to_numpy(dtype=float)
    colours_bar = [theme.up_color() if value >= 0 else theme.down_color() for value in nes_bar]
    y = np.arange(len(top_bar))
    fig, ax = plt.subplots(figsize=(8.0, max(3.4, 0.36 * len(top_bar) + 1.5)))
    ax.barh(y, nes_bar, color=colours_bar, height=0.62, alpha=0.9)
    ax.axvline(0, color=theme.color("muted"), linewidth=0.8)
    axis_limit = max(0.5, float(np.nanmax(np.abs(nes_bar))) if len(nes_bar) else 1.0) * 1.28
    ax.set_xlim(-axis_limit, axis_limit)
    for yi, value, pj in zip(y, nes_bar, pd.to_numeric(top_bar["padj"], errors="coerce").fillna(1.0)):
        offset = 0.02 * axis_limit if value >= 0 else -0.02 * axis_limit
        ha = "left" if value >= 0 else "right"
        ax.text(value + offset, yi, f"{pj:.2g}", va="center", ha=ha,
                fontsize=theme.type_scale("annotation"), color=theme.color("muted"))
    ax.set_yticks(y, [_short_label(t, 42) for t in top_bar["term"]], fontsize=theme.type_scale("annotation"))
    ax.set_xlabel("Normalised enrichment score (NES)")
    ax.set_ylabel("Gene set")
    ax.set_title(f"GSEA - {collection_label}: {pair} (top {len(top_bar)} by |NES|; labels = FDR)")
    ax.grid(axis="x", alpha=0.35, linewidth=0.5)
    fig.subplots_adjust(left=0.35, right=0.96, top=0.88, bottom=0.14)
    top_bar_term = top_bar.iloc[-1] if len(top_bar) else best
    caption_bar = (
        f"{collection_label} 集合的 GSEA 条形图：对比 {pair}；按 |NES| 从大到小展示前 {len(top_bar)} 条"
        f"（共检验 n={n_tested} 条，FDR<{fdr_sig:g} 的有 n={n_sig} 条）；"
        f"|NES| 最大的条目为 {top_bar_term['term']}（NES={float(top_bar_term['nes']):.2f}，"
        f"FDR={float(top_bar_term['padj']):.3g}）。橙色为正 NES，蓝色为负 NES。"
    )
    how_to_bar = (
        "横轴为 NES，条形长度表示富集强度方向；条形末端的数字为该基因集的 FDR；"
        "橙色条形表示上调端富集（NES>0），蓝色表示下调端富集（NES<0）。"
    )
    output.add_figure(
        fig, f"{base}/gsea_bar", f"{collection}:{contrast_id}:gsea_bar",
        f"图：{collection_label} GSEA 条形图（{pair}）", caption_bar, how_to_bar, method,
        {"collection": collection, "contrast": contrast_id, "n_ranked": int(len(ranking)),
         "n_tested": n_tested, "n_significant": n_sig, "top_n": int(len(top_bar)),
         "permutations": permutations, "seed": seed},
        [gsea_table_id],
    )

    # ---- ridge plot (top 8 by padj / |NES|)
    top_ridge = _top_gsea(gsea, min(8, len(gsea)), by="padj")
    curves = []
    for _, row in top_ridge.iterrows():
        term = str(row["term"])
        details = _es_details(sets.get(term, set()), rank_map, ranking_values)
        if details is None:
            continue
        running = _running_curve(ranking_values, details["hits"], len(ranking_values))
        curves.append((row, details, running))
    if curves:
        n_rows = len(curves)
        fig, ax = plt.subplots(figsize=(8.4, max(3.6, 0.55 * n_rows + 1.8)))
        ranks_x = np.arange(len(ranking_values))
        spacing = 1.15
        for idx, (row, details, running) in enumerate(curves):
            baseline = (n_rows - 1 - idx) * spacing
            colour = theme.up_color() if float(row["nes"]) >= 0 else theme.down_color()
            ax.fill_between(ranks_x, baseline, baseline + running, color=colour, alpha=0.28, linewidth=0)
            ax.plot(ranks_x, baseline + running, color=colour, linewidth=1.1)
            ax.axhline(baseline, color=theme.color("grid"), linewidth=0.5)
            label = f"{_short_label(str(row['term']), 30)} (NES {float(row['nes']):.2f})"
            ax.text(-0.01 * len(ranking_values), baseline, label, ha="right", va="center",
                    fontsize=theme.type_scale("annotation"), color=theme.color("ink"))
        ax.set_yticks([])
        ax.set_xlim(0, max(len(ranking_values) - 1, 1))
        ax.set_xlabel("Gene rank (left = highest statistic, right = lowest)")
        ax.set_ylabel("Running enrichment score (offset by gene set)")
        ax.set_title(f"GSEA ridge - {collection_label}: {pair} (top {len(curves)} gene sets)")
        fig.subplots_adjust(left=0.40, right=0.97, top=0.88, bottom=0.14)
        ridge_terms = ", ".join(str(r["term"]) for r, _, _ in curves[:3])
        caption_ridge = (
            f"{collection_label} 集合的 GSEA 运行富集分数山脊图：对比 {pair}；取 FDR 最小的前 "
            f"{len(curves)} 条基因集（共检验 n={n_tested}，FDR<{fdr_sig:g} 的 n={n_sig}）；"
            f"排序基因 n={len(ranking)}。最显著条目为 {curves[0][0]['term']}（NES={float(curves[0][0]['nes']):.2f}，"
            f"FDR={float(curves[0][0]['padj']):.3g}）；展示的前 3 条为 {ridge_terms}。"
        )
        how_to_ridge = (
            "每一行是一条基因集的加权运行富集曲线（p=1），行基线对应该基因集；曲线向上凸表示该集合成员集中在"
            "排序表前端（NES>0，橙色），向下凹表示富集在末端（NES<0，蓝色）；右侧标注基因集短名与 NES。"
        )
        output.add_figure(
            fig, f"{base}/gsea_ridge", f"{collection}:{contrast_id}:gsea_ridge",
            f"图：{collection_label} GSEA 山脊图（{pair}）", caption_ridge, how_to_ridge, method,
            {"collection": collection, "contrast": contrast_id, "n_ranked": int(len(ranking)),
             "n_tested": n_tested, "n_curves": int(len(curves)),
             "permutations": permutations, "seed": seed},
            [gsea_table_id],
        )

    # ---- leading edge tables and per-pathway curves for the top N gene sets
    slug_map = _unique_tokens([str(t) for t in gsea["term"].tolist()], maxlen=80)
    curve_rows = _top_gsea(gsea, top_curves, by="padj")
    curve_rows = curve_rows.sort_values(["padj", "nes", "term"], ascending=[True, False, True],
                                       kind="mergesort").reset_index(drop=True)
    for rank_index, (_, row) in enumerate(curve_rows.iterrows(), start=1):
        term = str(row["term"])
        slug = slug_map.get(term, _safe_token(term, maxlen=80))
        genes = sets.get(term, set())
        details = _es_details(genes, rank_map, ranking_values)
        if details is None:
            continue
        hits = details["hits"]
        lead_positions = set(int(p) for p in hits[details["leading_hit_indices"]])
        gene_rows = []
        for pos in hits:
            gene = ranking_index[int(pos)]
            gene_rows.append({
                "gene": gene,
                "stat": float(ranking_values[int(pos)]),
                "rank": int(pos) + 1,
                "in_set": 1,
                "leading_edge": int(int(pos) in lead_positions),
            })
        edge = pd.DataFrame(gene_rows, columns=["gene", "stat", "rank", "in_set", "leading_edge"])
        edge = edge.sort_values("rank", kind="mergesort").reset_index(drop=True)
        le_id = f"leading_edge:{collection}:{contrast_id}:{slug}"
        le_path = f"5.Enrichment/deep/{safe_coll}/{safe_contrast}/leading_edge/{slug}.tsv"
        n_le = int(edge["leading_edge"].sum()) if not edge.empty else 0
        top_le = edge[edge["leading_edge"] == 1].head(5)["gene"].tolist() if not edge.empty else []
        le_caption = (
            f"{collection_label} 集合 · {contrast_id} 对比 · 基因集 {term} 的成员命中表："
            f"该集合在排序表（n={len(ranking)}）中的命中基因 n={len(edge)}（集合原始大小 n={int(row['n_genes_in_gmt'])}），"
            f"其中 leading-edge 核心基因 n={n_le}（按 ES 峰值位置={details['peak'] + 1} 划分）；"
            f"ES={float(row['es']):.3f}，NES={float(row['nes']):.2f}，p={float(row['pvalue']):.3g}，"
            f"FDR={float(row['padj']):.3g}；in_set=1 表示属于该基因集，leading_edge=1 表示核心贡献基因"
            f"{'（前 5 个核心基因：' + ', '.join(top_le) + '）' if top_le else ''}。"
        )
        edge_record = output.add_table(
            edge, le_path, le_id,
            f"表：{collection_label} {term} leading-edge 基因表（{pair}）",
            le_caption,
        )
        # per-pathway running curve (three panels, unique title/data per gene set)
        running = _running_curve(ranking_values, hits, len(ranking_values))
        ranks = np.arange(len(running))
        es_value = details["es"]
        colour = theme.up_color() if es_value >= 0 else theme.down_color()
        fig = plt.figure(figsize=(7.6, 5.0))
        grid = fig.add_gridspec(3, 1, height_ratios=[3.1, 0.40, 1.05], hspace=0.07)
        ax = fig.add_subplot(grid[0])
        ax_hit = fig.add_subplot(grid[1], sharex=ax)
        ax_metric = fig.add_subplot(grid[2], sharex=ax)
        ax.plot(ranks, running, color=colour, linewidth=theme.line_width("series"))
        ax.fill_between(ranks, 0, running, where=running >= 0, color=colour, alpha=0.20, linewidth=0)
        ax.fill_between(ranks, 0, running, where=running < 0, color=colour, alpha=0.20, linewidth=0)
        ax.axhline(0, color=theme.color("muted"), linewidth=0.7)
        ax.axvline(details["peak"], color=theme.color("muted"), linewidth=0.8, linestyle="--")
        ax.scatter([details["peak"]], [es_value], s=32, color=colour, zorder=3, edgecolor="white")
        ax.annotate(f"ES = {es_value:.3f}", (details["peak"], es_value), textcoords="offset points",
                    xytext=(10, -14 if es_value >= 0 else 14), fontsize=theme.type_scale("subtitle"),
                    color=colour)
        ax.set_ylabel("Running enrichment score")
        ax.set_title(
            _wrap(term, 46) + "\n" + f"{collection_label} | {pair} | NES={float(row['nes']):.2f}, "
            f"FDR={float(row['padj']):.3g}, p={float(row['pvalue']):.3g}"
        )
        ax.text(
            0.985, 0.95,
            f"ES {float(row['es']):.3f} | NES {float(row['nes']):.2f}\n"
            f"FDR {float(row['padj']):.3g} | p {float(row['pvalue']):.3g}\n"
            f"hits {len(hits)}/{len(ranking)} | peak rank {details['peak'] + 1}\n"
            f"leading edge n={n_le}",
            transform=ax.transAxes, ha="right", va="top", fontsize=theme.type_scale("annotation"),
            color=theme.color("ink"),
            bbox={"boxstyle": "round,pad=0.3", "facecolor": "white", "edgecolor": theme.color("grid"),
                  "alpha": 0.9},
        )
        ax.tick_params(labelbottom=False)
        ax_hit.vlines(hits, 0, 1, color=theme.color("ink"), linewidth=0.55)
        ax_hit.set_ylim(0, 1)
        ax_hit.set_yticks([0.5], ["Hits"], fontsize=theme.type_scale("annotation"))
        ax_hit.tick_params(labelbottom=False, length=0)
        ax_metric.fill_between(ranks, ranking_values, 0, color=theme.neutral_color(), linewidth=0)
        ax_metric.axhline(0, color=theme.color("muted"), linewidth=0.6)
        ax_metric.set_ylabel("Rank metric", fontsize=theme.type_scale("annotation"))
        ax_metric.set_xlabel("Gene rank (left = highest statistic)")
        ax_metric.set_xlim(0, max(len(ranking_values) - 1, 1))
        fig.subplots_adjust(left=0.14, right=0.97, top=0.86, bottom=0.13)
        curve_id = f"{collection}:{contrast_id}:curve:{slug}"
        curve_caption = (
            f"{collection_label} 集合 · {pair} · 基因集 {term} 的 GSEA 运行富集曲线：排序基因 n={len(ranking)}，"
            f"该集合命中 n={len(hits)} 个基因（原始集合 n={int(row['n_genes_in_gmt'])}），"
            f"ES={es_value:.3f}，NES={float(row['nes']):.2f}，p={float(row['pvalue']):.3g}，"
            f"FDR={float(row['padj']):.3g}，峰值位于第 {details['peak'] + 1} 位，"
            f"leading-edge 核心基因 n={n_le}（详见同目录 leading_edge/{slug}.tsv）；"
            f"方法：加权（p=1）Kolmogorov-Smirnov 型富集分数，{method}，"
            f"min_size={min_size}，max_size={max_size}。"
        )
        curve_how = (
            "上图：运行富集分数 ES 随基因排序位置的变化，虚线标出峰值位置；中图：该基因集成员在排序表中的"
            "命中位置（条形码）；下图：排序统计量（Wald stat）沿排序位置的分布。左端为最上调基因，右端为最下调基因。"
        )
        output.add_figure(
            fig, f"{base}/curves/{rank_index:02d}_{slug}", curve_id,
            f"图：{collection_label} GSEA 通路曲线 {rank_index:02d}：{term}（{pair}）",
            curve_caption, curve_how, method,
            {"collection": collection, "contrast": contrast_id, "term": term,
             "permalink": f"5.Enrichment/deep/{safe_coll}/{safe_contrast}/curves/{rank_index:02d}_{slug}.png",
             "n_ranked": int(len(ranking)), "n_hits": int(len(hits)), "es": float(row["es"]),
             "nes": float(row["nes"]), "padj": float(row["padj"]), "pvalue": float(row["pvalue"]),
             "peak_rank": int(details["peak"] + 1), "leading_edge_n": n_le,
             "permutations": permutations, "seed": seed},
            [gsea_table_id, edge_record["id"]],
        )

    # ---- pathway-gene leading-edge matrix for top 12 gene sets
    _figure_pathway_gene_heatmap(
        output, gsea, sets=sets, ranking_index=ranking_index, ranking_values=ranking_values,
        rank_map=rank_map, collection=collection, collection_label=collection_label,
        contrast=contrast, safe_coll=safe_coll, safe_contrast=safe_contrast,
        gsea_table_id=gsea_table_id, method=method, fdr_sig=fdr_sig,
        permutations=permutations, seed=seed,
    )


def _figure_pathway_gene_heatmap(output: _Output, gsea: pd.DataFrame, *, sets: dict[str, set[str]],
                                 ranking_index: list[str], ranking_values: np.ndarray,
                                 rank_map: dict[str, int], collection: str, collection_label: str,
                                 contrast: dict, safe_coll: str, safe_contrast: str,
                                 gsea_table_id: str, method: str, fdr_sig: float,
                                 permutations: int, seed: int) -> None:
    plt = _plt()
    contrast_id = contrast.get("id", "contrast")
    pair = f"{contrast.get('target', 'Target')} vs {contrast.get('reference', 'Reference')}"
    base = f"5.Enrichment/deep/{safe_coll}/{safe_contrast}"
    top = _top_gsea(gsea, TOP_CNET, by="padj")
    if top.empty:
        return
    stat_map = {gene: float(ranking_values[idx]) for idx, gene in enumerate(ranking_index)}
    ranked_genes = set(rank_map)
    selected_genes: list[str] = []
    row_sets: list[tuple[str, set[str]]] = []
    for _, row in top.iterrows():
        term = str(row["term"])
        genes = sets.get(term, set()) & ranked_genes
        details = _es_details(sets.get(term, set()), rank_map, ranking_values)
        if details is not None:
            lead = [ranking_index[int(pos)] for pos in details["hits"][details["leading_hit_indices"]]]
        else:
            lead = []
        lead = sorted(lead, key=lambda g: (-abs(stat_map.get(g, 0.0)), g))[:5]
        row_sets.append((term, genes))
        for gene in lead:
            if gene not in selected_genes:
                selected_genes.append(gene)
        if len(selected_genes) >= 60:
            break
    selected_genes = selected_genes[:60]
    if not selected_genes:
        return
    matrix = np.full((len(row_sets), len(selected_genes)), np.nan, dtype=float)
    for i, (term, genes) in enumerate(row_sets):
        for j, gene in enumerate(selected_genes):
            if gene in genes:
                matrix[i, j] = stat_map.get(gene, 0.0)
    finite = matrix[np.isfinite(matrix)]
    vmax = float(np.max(np.abs(finite))) if finite.size else 1.0
    vmax = vmax if vmax > 0 else 1.0
    fig, ax = plt.subplots(figsize=(max(6.6, min(15.0, 0.24 * len(selected_genes) + 3.2)),
                                     max(4.0, 0.42 * len(row_sets) + 2.0)))
    cmap = theme.diverging_cmap().with_extremes(bad="#f1eee7")
    im = ax.imshow(np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax,
                   interpolation="nearest")
    ax.set_xticks(np.arange(len(selected_genes)))
    ax.set_xticklabels(selected_genes, rotation=90, fontsize=theme.type_scale("note"))
    ylabels = [
        f"{_short_label(term, 30)} (NES {float(row['nes']):.2f}, FDR {float(row['padj']):.2g})"
        for (term, _), (_, row) in zip(row_sets, top.iterrows())
    ]
    ax.set_yticks(np.arange(len(row_sets)))
    ax.set_yticklabels(ylabels, fontsize=theme.type_scale("annotation"))
    ax.set_xticks(np.arange(-0.5, len(selected_genes), 1), minor=True)
    ax.set_yticks(np.arange(-0.5, len(row_sets), 1), minor=True)
    ax.grid(which="minor", color="white", linewidth=0.5, alpha=0.6)
    ax.tick_params(which="minor", length=0)
    ax.set_xlabel("Leading-edge genes (union of top 5 per gene set, ordered by first appearance)")
    ax.set_ylabel("Gene set")
    ax.set_title(f"Pathway-gene leading-edge matrix - {collection_label}: {pair} (top {len(row_sets)} gene sets, {len(selected_genes)} genes)")
    fig.colorbar(im, ax=ax, shrink=0.75, label="Ranking statistic (Wald stat); grey = not in gene set")
    fig.subplots_adjust(left=0.30, right=0.92, top=0.88, bottom=0.28)
    best = top.iloc[0]
    caption = (
        f"{collection_label} 集合的通路-基因 leading-edge 矩阵：对比 {pair}；按 FDR 取前 {len(row_sets)} 条"
        f"基因集（共检验 n={len(gsea)}，FDR<{fdr_sig:g} 的有 {int((pd.to_numeric(gsea['padj'], errors='coerce') < fdr_sig).sum())} 条），"
        f"每行取 leading-edge 中 |stat| 最大的前 5 个基因并取并集（n={len(selected_genes)} 个基因，上限 60）；"
        f"最显著基因集为 {best['term']}（NES={float(best['nes']):.2f}，FDR={float(best['padj']):.3g}）。"
        f"矩阵颜色为排序统计量 Wald stat（红=上调，蓝=下调），灰色表示该基因不属于该基因集。"
    )
    how_to = (
        "行是富集基因集（纵轴标注 NES 与 FDR），列是这些基因集 leading-edge 核心基因的并集；"
        "每个单元格显示该基因在该基因集中的排序统计量（仅当基因属于该集时着色），可看出不同通路共享或特异的"
        "核心上调/下调基因。"
    )
    output.add_figure(
        fig, f"{base}/pathway_gene_heatmap", f"{collection}:{contrast_id}:pathway_gene_heatmap",
        f"图：{collection_label} 通路-基因 leading-edge 矩阵（{pair}）", caption, how_to, method,
        {"collection": collection, "contrast": contrast_id, "n_gene_sets": int(len(row_sets)),
         "n_genes": int(len(selected_genes)), "n_tested": int(len(gsea)),
         "permutations": permutations, "seed": seed},
        [gsea_table_id],
    )


# --------------------------------------------------------------------------- VST and core heatmap
def _extract_vst(ctx: dict, diff_table: pd.DataFrame, contrast: dict) -> dict | None:
    """Resolve the VST matrix to gene-name lookup plus samples ordered by contrast groups."""
    vst = ctx.get("vst")
    if not isinstance(vst, pd.DataFrame) or vst.empty:
        return None
    df = vst.copy()
    diff_ids = set(diff_table["gene_id"].astype(str)) if "gene_id" in diff_table.columns else set()
    diff_names = set(diff_table["gene_name"].astype(str)) if "gene_name" in diff_table.columns else set()
    known = diff_ids | diff_names
    index_keys = {str(v) for v in df.index[: min(len(df.index), 50)]}
    if not (index_keys & known):
        for column in ("gene_id", "gene_name"):
            if column in df.columns:
                keys = {str(v) for v in df[column].astype(str).head(200)}
                if keys & known:
                    df = df.set_index(df[column].astype(str))
                    break
    df.index = df.index.astype(str)
    groups = ctx.get("groups")
    group_map: dict[str, str] = {}
    if isinstance(groups, pd.Series) and len(groups):
        group_map = {str(k): str(v) for k, v in groups.items()}
    sample_cols = [c for c in df.columns if str(c) in group_map]
    if not sample_cols:
        sample_cols = [c for c in df.columns if str(c) not in ("gene_id", "gene_name")]
    sample_cols = [c for c in sample_cols if pd.to_numeric(df[c], errors="coerce").notna().any()]
    if not sample_cols:
        return None
    col_order = {c: idx for idx, c in enumerate(df.columns)}
    group_labels = {c: group_map.get(str(c), "") for c in sample_cols}
    observed = [g for g in [contrast.get("reference"), contrast.get("target")] if g is not None and g in group_labels.values()]
    for g in sorted(set(g for g in group_labels.values() if g)):
        if g not in observed:
            observed.append(g)
    order_index = {g: idx for idx, g in enumerate(observed)}
    ordered = sorted(sample_cols, key=lambda c: (order_index.get(group_labels[c], len(order_index)),
                                                 col_order[c]))
    name_to_id: dict[str, str] = {}
    if {"gene_name", "gene_id"}.issubset(set(diff_table.columns)):
        for name, gid in zip(diff_table["gene_name"].astype(str), diff_table["gene_id"].astype(str)):
            if name not in name_to_id:
                name_to_id[name] = gid
    return {"frame": df, "samples": ordered, "groups": [group_labels[c] for c in ordered],
            "levels": observed, "name_to_id": name_to_id, "index": set(df.index)}


def _vst_row(vst_info: dict | None, gene: str):
    if vst_info is None:
        return None
    frame = vst_info["frame"]
    if gene in vst_info["index"]:
        return frame.loc[gene]
    gid = vst_info["name_to_id"].get(gene)
    if gid is not None and gid in vst_info["index"]:
        return frame.loc[gid]
    return None


def _figure_core_heatmap(output: _Output, gsea: pd.DataFrame, *, ctx: dict,
                         diff_table: pd.DataFrame, contrast: dict, sets: dict[str, set[str]],
                         ranking_index: list[str], ranking_values: np.ndarray,
                         rank_map: dict[str, int], collection: str, collection_label: str,
                         collection_safe: str, contrast_safe: str, gsea_table_id: str,
                         method: str, fdr_sig: float, permutations: int, seed: int) -> None:
    plt = _plt()
    contrast_id = contrast.get("id", "contrast")
    pair = f"{contrast.get('target', 'Target')} vs {contrast.get('reference', 'Reference')}"
    base = f"5.Enrichment/deep/{collection_safe}/{contrast_safe}"
    fig_id = f"{collection}:{contrast_id}:gsea_core_heatmap"
    top = _top_gsea(gsea, 8, by="padj")
    if top.empty:
        fig, ax = plt.subplots(figsize=(6.4, 3.2))
        ax.text(0.5, 0.5, f"No testable gene set for core-enrichment heatmap\nranked genes={len(ranking_index)}",
                ha="center", va="center")
        ax.axis("off")
        ax.set_title(f"Core enrichment genes - {collection_label}: {pair} (no gene set)")
        caption = (f"{collection_label} 集合的 GSEA 核心基因热图：对比 {pair}；排序基因 n={len(ranking_index)}；"
                   f"没有可检验基因集（n=0），无法提取 leading-edge 核心基因。")
        output.add_figure(
            fig, f"{base}/gsea_core_heatmap", fig_id,
            f"图：{collection_label} GSEA 核心基因热图（{pair}）", caption,
            "该图仅说明没有基因集通过大小过滤，无法绘制核心基因表达热图。", method,
            {"collection": collection, "contrast": contrast_id, "n_ranked": int(len(ranking_index)),
             "permutations": permutations, "seed": seed},
            [gsea_table_id],
        )
        return
    stat_map = {gene: float(ranking_values[idx]) for idx, gene in enumerate(ranking_index)}
    pathway_genes: list[tuple[str, str, list[str]]] = []
    selected: list[str] = []
    for _, row in top.iterrows():
        term = str(row["term"])
        details = _es_details(sets.get(term, set()), rank_map, ranking_values)
        if details is None:
            lead: list[str] = []
        else:
            lead = [ranking_index[int(pos)] for pos in details["hits"][details["leading_hit_indices"]]]
        lead = sorted(lead, key=lambda g: (-abs(stat_map.get(g, 0.0)), g))[:6]
        pathway_genes.append((term, str(row["nes"]), lead))
        for gene in lead:
            if gene not in selected:
                selected.append(gene)
        if len(selected) >= 48:
            break
    selected = selected[:48]
    vst_info = _extract_vst(ctx, diff_table, contrast)
    matrix = None
    samples: list[str] = []
    sample_groups: list[str] = []
    if vst_info is not None and selected:
        rows = []
        used_genes = []
        for gene in selected:
            series = _vst_row(vst_info, gene)
            if series is None:
                continue
            values = pd.to_numeric(series.reindex(vst_info["samples"]), errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(values).any():
                continue
            rows.append(values)
            used_genes.append(gene)
        if len(rows) >= 2 and len(vst_info["samples"]) >= 2:
            matrix = np.vstack(rows)
            selected = used_genes
            samples = [str(s) for s in vst_info["samples"]]
            sample_groups = list(vst_info["groups"])
    mode = "vst"
    if matrix is None:
        mode = "stat"
        genes = selected or [g for _, _, lead in pathway_genes for g in lead]
        dedup = []
        for gene in genes:
            if gene not in dedup:
                dedup.append(gene)
        genes = dedup[:48]
        if not genes:
            return
        matrix = np.full((len(pathway_genes), len(genes)), np.nan, dtype=float)
        for i, (term, _, _) in enumerate(pathway_genes):
            members = sets.get(term, set())
            for j, gene in enumerate(genes):
                if gene in members:
                    matrix[i, j] = stat_map.get(gene, 0.0)
        selected = genes
        samples = [f"stat:{term}" for term, _, _ in []]  # unused in fallback

    if mode == "vst":
        finite = np.isfinite(matrix)
        mean = np.where(finite, matrix, 0.0).sum(axis=1, keepdims=True) / np.maximum(finite.sum(axis=1, keepdims=True), 1)
        centered = np.where(finite, matrix - mean, 0.0)
        std = np.sqrt(np.where(finite, centered ** 2, 0.0).sum(axis=1, keepdims=True) / np.maximum(finite.sum(axis=1, keepdims=True), 1))
        std = np.where(std == 0, 1.0, std)
        z = centered / std
        n_genes, n_samples = z.shape
        n_levels = max(1, len(vst_info["levels"]))
        palette = theme.categorical_palette()
        level_colors = {level: palette[idx % len(palette)] for idx, level in enumerate(vst_info["levels"])}
        fig = plt.figure(figsize=(max(6.8, min(14.5, 0.34 * n_samples + 3.4)),
                                    max(4.4, min(11.5, 0.17 * n_genes + 2.4))))
        grid = fig.add_gridspec(2, 1, height_ratios=[0.16, max(1.0, 0.15 * n_genes)], hspace=0.03)
        ax_top = fig.add_subplot(grid[0])
        ax = fig.add_subplot(grid[1])
        group_codes = np.array([[vst_info["levels"].index(g) if g in vst_info["levels"] else 0
                                 for g in sample_groups]])
        from matplotlib.colors import ListedColormap

        ax_top.imshow(group_codes, aspect="auto", interpolation="nearest",
                      cmap=ListedColormap([level_colors[level] for level in vst_info["levels"]]
                                          or [theme.categorical(0)]),
                      vmin=-0.5, vmax=max(n_levels - 0.5, 0.5))
        ax_top.set_yticks([])
        ax_top.set_xticks([])
        for spine in ax_top.spines.values():
            spine.set_visible(False)
        # group label at the middle of each contiguous block
        start = 0
        for idx in range(1, len(sample_groups) + 1):
            if idx == len(sample_groups) or sample_groups[idx] != sample_groups[start]:
                mid = (start + idx - 1) / 2.0
                ax_top.text(mid, -0.9, f"{sample_groups[start]} (n={idx - start})", ha="center", va="bottom",
                            fontsize=theme.type_scale("annotation"))
                start = idx
        im = ax.imshow(z, aspect="auto", cmap=theme.diverging_cmap(), vmin=-2.5, vmax=2.5,
                       interpolation="nearest")
        ax.set_xticks(np.arange(n_samples))
        ax.set_xticklabels(samples, rotation=90, fontsize=theme.type_scale("note"))
        if n_genes <= 50:
            ax.set_yticks(np.arange(n_genes))
            ax.set_yticklabels(selected, fontsize=theme.type_scale("note"))
        else:
            ax.set_yticks([])
            ax.set_ylabel(f"{n_genes} genes")
        for idx in range(1, len(sample_groups)):
            if sample_groups[idx] != sample_groups[idx - 1]:
                ax.axvline(idx - 0.5, color="white", linewidth=1.2)
                ax_top.axvline(idx - 0.5, color="white", linewidth=1.2)
        ax.set_xlabel("Samples (ordered by group)")
        ax.set_ylabel("Leading-edge genes (top 6 per gene set, ordered by pathway)")
        best = top.iloc[0]
        ax.set_title(
            f"Core enrichment genes (VST row z-score) - {collection_label}: {pair}\n"
            f"top {len(pathway_genes)} gene sets, {n_genes} genes, {n_samples} samples"
        )
        fig.colorbar(im, ax=ax, shrink=0.72, label="Row z-score (VST)")
        fig.subplots_adjust(left=0.18, right=0.90, top=0.84, bottom=0.20)
        group_text = ", ".join(f"{level}=n{int(np.sum(np.array(sample_groups) == level))}"
                               for level in vst_info["levels"] if level)
        terms_text = "; ".join(f"{term} (NES {float(row['nes']):.2f}, FDR {float(row['padj']):.3g})"
                               for (term, _, _), (_, row) in zip(pathway_genes, top.iterrows()))
        caption = (
            f"{collection_label} 集合的 GSEA 核心基因表达热图：对比 {pair}；按 FDR 取前 {len(pathway_genes)} 条"
            f"基因集（共检验 n={len(gsea)}，FDR<{fdr_sig:g} 的 n={int((pd.to_numeric(gsea['padj'], errors='coerce') < fdr_sig).sum())} 条），"
            f"每条取 leading-edge 中 |stat| 前 6 个基因并取并集（实际匹配到 VST 的基因 n={n_genes}，样本 n={n_samples}；"
            f"分组：{group_text}）；展示基因集：{terms_text}。每行按样本做 z 分数（发散色板，范围 ±2.5）。"
        )
        how_to = (
            "行是核心富集基因（按所属基因集顺序排列，可能跨基因集共享），列是样本（按分组排列，顶部色带标出分组）；"
            "颜色越红表示该基因在该样本中相对其均值越高（z 分数越大），越蓝越低；白色竖线分隔分组。"
        )
        output.add_figure(
            fig, f"{base}/gsea_core_heatmap", fig_id,
            f"图：{collection_label} GSEA 核心基因热图（{pair}）", caption, how_to, method,
            {"collection": collection, "contrast": contrast_id, "n_gene_sets": int(len(pathway_genes)),
             "n_genes": int(n_genes), "n_samples": int(n_samples), "groups": group_text,
             "mode": "vst", "permutations": permutations, "seed": seed},
            [gsea_table_id],
        )
    else:
        n_genes, n_cols = matrix.shape
        finite = matrix[np.isfinite(matrix)]
        vmax = float(np.max(np.abs(finite))) if finite.size else 1.0
        vmax = vmax if vmax > 0 else 1.0
        fig, ax = plt.subplots(figsize=(max(6.6, min(15.0, 0.24 * n_cols + 3.2)), max(3.8, 0.4 * n_genes + 1.8)))
        cmap = theme.diverging_cmap().with_extremes(bad="#f1eee7")
        im = ax.imshow(np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax,
                       interpolation="nearest")
        ax.set_xticks(np.arange(n_cols))
        ax.set_xticklabels(selected, rotation=90, fontsize=theme.type_scale("note"))
        ax.set_yticks(np.arange(len(pathway_genes)))
        ax.set_yticklabels([
            f"{_short_label(term, 30)} (NES {nes})" for term, nes, _ in pathway_genes
        ], fontsize=theme.type_scale("annotation"))
        ax.set_xlabel("Leading-edge genes")
        ax.set_ylabel("Gene set")
        ax.set_title(f"Core enrichment genes (ranking statistic; VST unavailable) - {collection_label}: {pair}")
        fig.colorbar(im, ax=ax, shrink=0.75, label="Wald statistic")
        fig.subplots_adjust(left=0.30, right=0.92, top=0.88, bottom=0.28)
        caption = (
            f"{collection_label} 集合的 GSEA 核心基因热图：对比 {pair}；未取得可用的 VST 表达矩阵，"
            f"改用排序统计量绘制前 {len(pathway_genes)} 条基因集（n={len(top)} 条候选）"
            f"的 leading-edge 基因（n={n_genes}）；颜色为 Wald stat（红=上调，蓝=下调），灰色=该基因不属于该基因集。"
        )
        how_to = "行是基因集，列是其 leading-edge 核心基因；单元格颜色表示该基因的排序统计量方向与强度。"
        output.add_figure(
            fig, f"{base}/gsea_core_heatmap", fig_id,
            f"图：{collection_label} GSEA 核心基因热图（{pair}）", caption, how_to, method,
            {"collection": collection, "contrast": contrast_id, "n_gene_sets": int(len(pathway_genes)),
             "n_genes": int(n_genes), "mode": "stat", "permutations": permutations, "seed": seed},
            [gsea_table_id],
        )


# --------------------------------------------------------------------------- cross-contrast figures
def _venn2_axis(ax, names: list[str], sets: list[set[str]]) -> None:
    from matplotlib.patches import Circle

    a, b = sets
    only_a, only_b, both = len(a - b), len(b - a), len(a & b)
    ax.add_patch(Circle((0.38, 0.5), 0.30, facecolor=theme.categorical(0), alpha=0.35,
                        edgecolor=theme.categorical(0)))
    ax.add_patch(Circle((0.62, 0.5), 0.30, facecolor=theme.categorical(1), alpha=0.35,
                        edgecolor=theme.categorical(1)))
    ax.text(0.25, 0.5, str(only_a), ha="center", va="center", fontsize=12)
    ax.text(0.50, 0.5, str(both), ha="center", va="center", fontsize=12)
    ax.text(0.75, 0.5, str(only_b), ha="center", va="center", fontsize=12)
    ax.text(0.30, 0.88, names[0], ha="center", va="center", fontsize=9)
    ax.text(0.70, 0.88, names[1], ha="center", va="center", fontsize=9)
    ax.set_xlim(0.02, 0.98)
    ax.set_ylim(0.10, 1.02)
    ax.set_aspect("equal")
    ax.axis("off")


def _venn3_axis(ax, names: list[str], sets: list[set[str]]) -> None:
    from matplotlib.patches import Circle

    a, b, c = sets
    centres = [(0.36, 0.62), (0.64, 0.62), (0.50, 0.38)]
    colours = [theme.categorical(0), theme.categorical(1), theme.categorical(2)]
    for (cx, cy), colour in zip(centres, colours):
        ax.add_patch(Circle((cx, cy), 0.27, facecolor=colour, alpha=0.30, edgecolor=colour))
    labels = {
        "a": (0.28, 0.70), "b": (0.72, 0.70), "c": (0.50, 0.18),
        "ab": (0.50, 0.68), "ac": (0.39, 0.40), "bc": (0.61, 0.40), "abc": (0.50, 0.50),
    }
    counts = {
        "a": len(a - b - c), "b": len(b - a - c), "c": len(c - a - b),
        "ab": len((a & b) - c), "ac": len((a & c) - b), "bc": len((b & c) - a),
        "abc": len(a & b & c),
    }
    for key, (x, y) in labels.items():
        ax.text(x, y, str(counts[key]), ha="center", va="center", fontsize=11)
    ax.text(0.24, 0.93, names[0], ha="center", va="center", fontsize=9)
    ax.text(0.76, 0.93, names[1], ha="center", va="center", fontsize=9)
    ax.text(0.50, 0.04, names[2], ha="center", va="center", fontsize=9)
    ax.set_xlim(0.02, 0.98)
    ax.set_ylim(-0.02, 1.0)
    ax.set_aspect("equal")
    ax.axis("off")


def _upset_axis(ax, names: list[str], sets: list[set[str]]) -> list[tuple[tuple[str, ...], int]]:
    from itertools import combinations

    n_sets = len(sets)
    intersections: list[tuple[tuple[str, ...], int]] = []
    for size in range(1, min(n_sets, 6) + 1):
        for combo in combinations(range(n_sets), size):
            members = set(sets[combo[0]])
            for idx in combo[1:]:
                members &= sets[idx]
            for idx in range(n_sets):
                if idx not in combo:
                    members -= sets[idx]
            if members:
                intersections.append((tuple(names[i] for i in combo), len(members)))
    intersections.sort(key=lambda item: (-item[1], item[0]))
    intersections = intersections[:16]
    if not intersections:
        ax.text(0.5, 0.5, "no significant genes in any contrast", ha="center", va="center")
        ax.axis("off")
        return intersections
    x = np.arange(len(intersections))
    sizes = [item[1] for item in intersections]
    ax.bar(x, sizes, color=theme.categorical(0), width=0.62)
    ax.set_xticks([])
    ax.set_ylabel("Genes in intersection")
    ax.set_title("UpSet: non-empty intersections of significant DE genes")
    for xi, value in zip(x, sizes):
        ax.text(xi, value, str(value), ha="center", va="bottom", fontsize=theme.type_scale("note"))
    ax.grid(axis="y", alpha=0.3, linewidth=0.5)
    return intersections


def _cross_contrast_single(output: _Output, records: list[dict], *, alpha: float,
                           lfc_threshold: float, fdr_sig: float, method_note: str) -> None:
    plt = _plt()
    if not records:
        return
    contrast = records[0]["contrast"]
    pair = f"{contrast.get('target', 'Target')} vs {contrast.get('reference', 'Reference')}"
    contrast_id = contrast.get("id", "contrast")
    rows = []
    for record in records:
        coll = record["collection"]
        up = record["up_df"]
        down = record["down_df"]
        gsea = record["gsea"]
        ora_up_terms = set(up.loc[pd.to_numeric(up["padj"], errors="coerce") < fdr_sig, "term"]) if not up.empty else set()
        ora_down_terms = set(down.loc[pd.to_numeric(down["padj"], errors="coerce") < fdr_sig, "term"]) if not down.empty else set()
        if gsea.empty:
            gsea_up = set()
            gsea_down = set()
        else:
            gsea_up = set(gsea.loc[(pd.to_numeric(gsea["padj"], errors="coerce") < fdr_sig)
                                   & (pd.to_numeric(gsea["nes"], errors="coerce") > 0), "term"])
            gsea_down = set(gsea.loc[(pd.to_numeric(gsea["padj"], errors="coerce") < fdr_sig)
                                     & (pd.to_numeric(gsea["nes"], errors="coerce") < 0), "term"])
        rows.append({
            "collection": coll,
            "collection_label": record["collection_label"],
            "contrast": contrast_id,
            "n_ora_up_sig": len(ora_up_terms),
            "n_ora_down_sig": len(ora_down_terms),
            "n_ora_shared": len(ora_up_terms & ora_down_terms),
            "n_gsea_up_sig": len(gsea_up),
            "n_gsea_down_sig": len(gsea_down),
            "n_gsea_shared": len(gsea_up & gsea_down),
        })
    summary_frame = pd.DataFrame(rows)
    table_id = f"cross:{contrast_id}:up_down_overlap"
    table_path = "5.Enrichment/tables/cross_contrast/up_down_pathway_overlap.tsv"
    total_ora_up = int(summary_frame["n_ora_up_sig"].sum())
    total_ora_down = int(summary_frame["n_ora_down_sig"].sum())
    total_ora_shared = int(summary_frame["n_ora_shared"].sum())
    total_gsea_up = int(summary_frame["n_gsea_up_sig"].sum())
    total_gsea_down = int(summary_frame["n_gsea_down_sig"].sum())
    table_caption = (
        f"单对比内上调/下调通路汇总表：对比 {pair}；显著性阈值 padj<{fdr_sig:g}；"
        f"按集合数 n={len(summary_frame)} 统计 ORA 显著条目（上调合计 n={total_ora_up}，下调合计 n={total_ora_down}，"
        f"方向共享合计 n={total_ora_shared}）与 GSEA 显著条目（NES>0 合计 n={total_gsea_up}，NES<0 合计 n={total_gsea_down}）。"
        f"ORA 查询阈值 padj<{alpha:g} & |log2FC|>={lfc_threshold:g}。"
    )
    output.add_table(summary_frame, table_path, table_id,
                     f"表：单对比上调/下调通路汇总（{pair}）", table_caption)

    # pooled ORA term sets across collections (prefixed to avoid cross-collection name collisions)
    pooled_up: set[str] = set()
    pooled_down: set[str] = set()
    for record in records:
        coll = record["collection"]
        up = record["up_df"]
        down = record["down_df"]
        if not up.empty:
            pooled_up |= {f"{coll}:{t}" for t in up.loc[pd.to_numeric(up["padj"], errors="coerce") < fdr_sig, "term"]}
        if not down.empty:
            pooled_down |= {f"{coll}:{t}" for t in down.loc[pd.to_numeric(down["padj"], errors="coerce") < fdr_sig, "term"]}
    fig = plt.figure(figsize=(10.4, 4.6))
    grid = fig.add_gridspec(1, 2, width_ratios=[1.0, 1.35], wspace=0.28)
    ax_left = fig.add_subplot(grid[0])
    _venn2_axis(ax_left, [f"ORA up (n={len(pooled_up)})", f"ORA down (n={len(pooled_down)})"],
                [pooled_up, pooled_down])
    ax_left.set_title(f"{theme.panel_letter(0)} ORA significant terms (padj<{fdr_sig:g})")
    ax_right = fig.add_subplot(grid[1])
    x = np.arange(len(summary_frame))
    width = 0.36
    ax_right.bar(x - width / 2, summary_frame["n_gsea_up_sig"], width, color=theme.up_color(), label="NES > 0")
    ax_right.bar(x + width / 2, summary_frame["n_gsea_down_sig"], width, color=theme.down_color(), label="NES < 0")
    for xi, (up_n, down_n) in enumerate(zip(summary_frame["n_gsea_up_sig"], summary_frame["n_gsea_down_sig"])):
        ax_right.text(xi - width / 2, up_n, str(int(up_n)), ha="center", va="bottom",
                      fontsize=theme.type_scale("note"))
        ax_right.text(xi + width / 2, down_n, str(int(down_n)), ha="center", va="bottom",
                      fontsize=theme.type_scale("note"))
    ax_right.set_xticks(x)
    ax_right.set_xticklabels(summary_frame["collection_label"], rotation=20, ha="right",
                             fontsize=theme.type_scale("annotation"))
    ax_right.set_ylabel("Significant GSEA gene sets")
    ax_right.set_title(f"{theme.panel_letter(1)} GSEA significant sets by direction")
    ax_right.legend(frameon=False, fontsize=theme.type_scale("legend"))
    ax_right.grid(axis="y", alpha=0.3, linewidth=0.5)
    fig.suptitle(f"Up/down pathway overlap - {pair} (n collections={len(records)})",
                 fontsize=theme.type_scale("title"))
    fig.subplots_adjust(left=0.06, right=0.98, top=0.83, bottom=0.20)
    figure_id = f"cross:{contrast_id}:up_down_pathway_overlap"
    caption = (
        f"单对比上调/下调通路交集图：对比 {pair}；阈值 padj<{fdr_sig:g}；左图比较跨 {len(records)} 个集合合并后的"
        f"ORA 显著基因集（上调度 n={len(pooled_up)}，下调度 n={len(pooled_down)}，两者交集 n={len(pooled_up & pooled_down)}）；"
        f"右图按集合统计 GSEA 显著（padj<{fdr_sig:g}）且 NES>0（合计 n={total_gsea_up}）与 NES<0（合计 n={total_gsea_down}）"
        f"的基因集数。排序与检验参数见各集合 GSEA 表。"
    )
    how_to = (
        "左图两个圆分别代表上调与下调方向显著富集的 ORA 术语集合，圆内数字为仅上调、仅下调与两者共享的术语数；"
        "右图每组柱子为同一集合中 NES>0（橙色）与 NES<0（蓝色）的 GSEA 显著基因集个数。"
    )
    output.add_figure(
        fig, "5.Enrichment/deep/cross_contrast/up_down_pathway_overlap", figure_id,
        f"图：单对比上调/下调通路交集（{pair}）", caption, how_to, method_note,
        {"contrast": contrast_id, "fdr_sig": fdr_sig, "alpha": alpha, "lfc_threshold": lfc_threshold,
         "n_collections": len(records), "ora_up": len(pooled_up), "ora_down": len(pooled_down),
         "ora_shared": len(pooled_up & pooled_down)},
        [table_id],
    )

    # within-contrast pathway clustering heatmap (Jaccard gene overlap)
    candidates = []
    for record in records:
        gsea = record["gsea"]
        if gsea.empty:
            continue
        ranking_set = set(record["ranking_index"])
        for _, row in gsea.iterrows():
            candidates.append({
                "collection": record["collection"],
                "collection_label": record["collection_label"],
                "term": str(row["term"]),
                "padj": float(row["padj"]),
                "nes": float(row["nes"]),
                "sets": record["sets"],
                "ranking_set": ranking_set,
            })
    candidates.sort(key=lambda c: (c["padj"], -abs(c["nes"]), c["collection"], c["term"]))
    selected = []
    per_collection: dict[str, int] = {}
    for cand in candidates:
        if per_collection.get(cand["collection"], 0) >= 5:
            continue
        selected.append(cand)
        per_collection[cand["collection"]] = per_collection.get(cand["collection"], 0) + 1
        if len(selected) >= 30:
            break
    jac_table_path = "5.Enrichment/tables/cross_contrast/pathway_clustering_jaccard.tsv"
    jac_table_id = f"cross:{contrast_id}:pathway_jaccard"
    jac_base = "5.Enrichment/deep/cross_contrast/pathway_clustering_heatmap"
    jac_fig_id = f"cross:{contrast_id}:pathway_clustering_heatmap"
    pair_rows = []
    n_paths = len(selected)
    if n_paths >= 2:
        effective = []
        for cand in selected:
            members = cand["sets"].get(cand["term"], set()) & cand["ranking_set"]
            effective.append(members if members else cand["sets"].get(cand["term"], set()))
        matrix = np.zeros((n_paths, n_paths), dtype=float)
        for i in range(n_paths):
            for j in range(i + 1, n_paths):
                inter = len(effective[i] & effective[j])
                union = len(effective[i] | effective[j])
                value = inter / union if union else 0.0
                matrix[i, j] = matrix[j, i] = value
                pair_rows.append({
                    "term_a": selected[i]["term"], "collection_a": selected[i]["collection"],
                    "term_b": selected[j]["term"], "collection_b": selected[j]["collection"],
                    "jaccard": round(float(value), 6),
                })
        from scipy.cluster.hierarchy import linkage, leaves_list, dendrogram

        dist = 1.0 - matrix
        np.fill_diagonal(dist, 0.0)
        dist = np.clip((dist + dist.T) / 2.0, 0.0, None)
        try:
            z_link = linkage(dist[np.triu_indices(n_paths, k=1)], method="average")
            order = list(leaves_list(z_link))
        except Exception:  # noqa: BLE001 - fall back to the selection order
            z_link = None
            order = list(range(n_paths))
        ordered = matrix[np.ix_(order, order)]
        labels = [
            f"{selected[i]['collection_label']}: {_short_label(selected[i]['term'], 26)} "
            f"(NES {selected[i]['nes']:.2f})"
            for i in range(n_paths)
        ]
        ordered_labels = [labels[i] for i in order]
        height = max(5.0, min(13.0, 0.33 * n_paths + 3.0))
        if z_link is not None:
            fig = plt.figure(figsize=(height + 2.0, height))
            grid = fig.add_gridspec(2, 2, height_ratios=[0.18, 1.0], width_ratios=[0.16, 1.0],
                                    hspace=0.02, wspace=0.02)
            ax_top_d = fig.add_subplot(grid[0, 1])
            ax_left_d = fig.add_subplot(grid[1, 0])
            ax = fig.add_subplot(grid[1, 1])
            dendrogram(z_link, ax=ax_top_d, orientation="top", no_labels=True, color_threshold=0,
                       above_threshold_color=theme.color("muted"))
            ax_top_d.axis("off")
            dendrogram(z_link, ax=ax_left_d, orientation="left", no_labels=True, color_threshold=0,
                       above_threshold_color=theme.color("muted"))
            ax_left_d.invert_yaxis()
            ax_left_d.axis("off")
        else:
            fig, ax = plt.subplots(figsize=(height, max(4.5, 0.3 * n_paths + 2.5)))
        im = ax.imshow(ordered, cmap=theme.continuous_cmap(), vmin=0.0, vmax=1.0,
                       interpolation="nearest", aspect="auto")
        ax.set_xticks(np.arange(n_paths))
        ax.set_xticklabels(ordered_labels, rotation=90, fontsize=theme.type_scale("note"))
        ax.set_yticks(np.arange(n_paths))
        ax.set_yticklabels(ordered_labels, fontsize=theme.type_scale("note"))
        if n_paths <= 16:
            for i in range(n_paths):
                for j in range(n_paths):
                    value = ordered[i, j]
                    ax.text(j, i, f"{value:.2f}" if i != j else "", ha="center", va="center",
                            fontsize=5.8, color="white" if value > 0.62 else theme.color("ink"))
        ax.set_title(f"Within-contrast pathway clustering (gene overlap Jaccard) - {pair}\n"
                     f"{n_paths} pathways, average linkage")
        fig.colorbar(im, ax=ax, shrink=0.72, label="Jaccard overlap of pathway genes")
        if z_link is not None:
            fig.subplots_adjust(left=0.06, right=0.88, top=0.84, bottom=0.30)
        else:
            fig.subplots_adjust(left=0.28, right=0.90, top=0.84, bottom=0.30)
        jac_frame = pd.DataFrame(pair_rows, columns=["term_a", "collection_a", "term_b", "collection_b", "jaccard"])
        mean_j = float(jac_frame["jaccard"].mean()) if not jac_frame.empty else 0.0
        jac_table_caption = (
            f"单对比内通路聚类 Jaccard 表：对比 {pair}；共选入 {n_paths} 条通路"
            f"（每集合 padj 最小的至多 5 条，总上限 30），两两组合 n={len(jac_frame)} 对；"
            f"Jaccard 基于各通路在排序基因集中的成员重叠，均值={mean_j:.3f}，"
            f"最大={float(jac_frame['jaccard'].max()) if not jac_frame.empty else 0.0:.3f}。"
        )
        output.add_table(jac_frame, jac_table_path, jac_table_id,
                         f"表：单对比内通路两两 Jaccard 重叠（{pair}）", jac_table_caption)
        best_sel = selected[0]
        jac_caption = (
            f"单对比内通路聚类热图：对比 {pair}；按 FDR 与 |NES| 选取 {n_paths} 条通路（每个集合至多 5 条），"
            f"以通路基因集合（限定在排序基因内）的 Jaccard 重叠为相似度，做平均连锁层次聚类（顶部与左侧树状图）；"
            f"最显著通路为 {best_sel['term']}（{best_sel['collection_label']}，NES={best_sel['nes']:.2f}，"
            f"FDR={best_sel['padj']:.3g}）；两两 Jaccard 均值={mean_j:.3f}（n={len(jac_frame)} 对）。"
        )
        jac_how = (
            "行与列是同一批富集通路（按聚类树排序）；颜色越深表示两条通路共享的排序基因比例越高（Jaccard 越接近 1）；"
            "热点块表示功能相近的通路，右侧/下方标签给出集合与 NES。"
        )
        output.add_figure(
            fig, jac_base, jac_fig_id,
            f"图：单对比内通路聚类热图（{pair}）", jac_caption, jac_how,
            "Jaccard overlap of pathway member genes, average-linkage hierarchical clustering "
            "(scipy.cluster.hierarchy)",
            {"contrast": contrast_id, "n_pathways": n_paths, "n_pairs": len(jac_frame),
             "max_per_collection": 5, "fdr_sig": fdr_sig},
            [jac_table_id],
        )
    else:
        jac_frame = pd.DataFrame(columns=["term_a", "collection_a", "term_b", "collection_b", "jaccard"])
        output.add_table(jac_frame, jac_table_path, jac_table_id,
                         f"表：单对比内通路两两 Jaccard 重叠（{pair}）",
                         f"单对比内通路聚类 Jaccard 表：对比 {pair}；可用通路不足 2 条（n={n_paths}），表为空。")
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        ax.text(0.5, 0.5, f"fewer than 2 selectable pathways (n={n_paths})", ha="center", va="center")
        ax.axis("off")
        ax.set_title(f"Within-contrast pathway clustering - {pair} (not enough pathways)")
        output.add_figure(
            fig, jac_base, jac_fig_id, f"图：单对比内通路聚类热图（{pair}）",
            f"单对比内通路聚类热图：对比 {pair}；可选通路 n={n_paths}<2，无法聚类。",
            "需要至少两条通路才能计算两两 Jaccard 与聚类。", "Jaccard overlap clustering",
            {"contrast": contrast_id, "n_pathways": n_paths}, [jac_table_id],
        )


def _cross_contrast_multi(output: _Output, records: list[dict], *, contrasts: list[dict],
                          differential: dict, alpha: float, lfc_threshold: float,
                          fdr_sig: float, method_note: str) -> None:
    plt = _plt()
    contrast_ids = [str(c.get("id")) for c in contrasts]
    sig_sets: dict[str, set[str]] = {}
    for cid in contrast_ids:
        table = differential.get(cid)
        if table is None and cid in differential:
            table = differential[cid]
        if table is None:
            sig_sets[cid] = set()
        else:
            up, down = _significant_genes(table, alpha, lfc_threshold)
            sig_sets[cid] = up | down
    pair_rows = []
    for i in range(len(contrast_ids)):
        for j in range(i + 1, len(contrast_ids)):
            a, b = contrast_ids[i], contrast_ids[j]
            sa, sb = sig_sets.get(a, set()), sig_sets.get(b, set())
            union = len(sa | sb)
            pair_rows.append({
                "contrast_a": a, "contrast_b": b, "n_a": len(sa), "n_b": len(sb),
                "n_shared": len(sa & sb), "n_union": union,
                "jaccard": round(len(sa & sb) / union, 6) if union else 0.0,
            })
    overlap_frame = pd.DataFrame(pair_rows, columns=[
        "contrast_a", "contrast_b", "n_a", "n_b", "n_shared", "n_union", "jaccard"])
    overlap_table_id = "cross:multi:de_contrast_overlap"
    overlap_path = "5.Enrichment/tables/cross_contrast/de_contrast_overlap.tsv"
    total_shared = int(overlap_frame["n_shared"].sum()) if not overlap_frame.empty else 0
    overlap_caption = (
        f"多对比显著差异基因重叠表：对比数 n={len(contrast_ids)}（{', '.join(contrast_ids)}）；"
        f"阈值 padj<{alpha:g} & |log2FC|>={lfc_threshold:g}；列出每一对对比各自的显著基因数"
        f"（{', '.join(f'{cid}={len(sig_sets.get(cid, set()))}' for cid in contrast_ids)}）、共享数"
        f"（合计 {total_shared}）、并集数与 Jaccard 指数（共 {len(overlap_frame)} 对）。"
    )
    output.add_table(overlap_frame, overlap_path, overlap_table_id,
                     "表：多对比显著差异基因重叠", overlap_caption)

    fig_id = "cross:multi:de_venn_upset"
    fig_base = "5.Enrichment/deep/cross_contrast/de_contrast_overlap"
    if len(contrast_ids) in (2, 3):
        fig, ax = plt.subplots(figsize=(6.6, 5.0))
        names = [f"{cid} (n={len(sig_sets.get(cid, set()))})" for cid in contrast_ids]
        sets_list = [sig_sets.get(cid, set()) for cid in contrast_ids]
        if len(contrast_ids) == 2:
            _venn2_axis(ax, names, sets_list)
            ax.set_title(f"Shared significant DE genes across contrasts (n=2)")
        else:
            _venn3_axis(ax, names, sets_list)
            ax.set_title(f"Shared significant DE genes across contrasts (n=3)")
        fig.subplots_adjust(left=0.04, right=0.96, top=0.86, bottom=0.08)
    else:
        fig = plt.figure(figsize=(max(7.0, 0.6 * len(contrast_ids) + 4.0), 6.0))
        grid = fig.add_gridspec(2, 1, height_ratios=[2.0, 1.3], hspace=0.35)
        ax_top = fig.add_subplot(grid[0])
        ax_bottom = fig.add_subplot(grid[1])
        intersections = _upset_axis(ax_top, contrast_ids, [sig_sets.get(cid, set()) for cid in contrast_ids])
        if intersections:
            x = np.arange(len(intersections))
            for xi, (combo, _) in enumerate(intersections):
                for row_idx, cid in enumerate(contrast_ids):
                    if cid in combo:
                        ax_bottom.scatter(xi, len(contrast_ids) - 1 - row_idx, s=42,
                                          color=theme.categorical(0))
                    else:
                        ax_bottom.scatter(xi, len(contrast_ids) - 1 - row_idx, s=16,
                                          color=theme.color("grid"))
            ax_bottom.set_yticks(range(len(contrast_ids)))
            ax_bottom.set_yticklabels(list(reversed(contrast_ids)), fontsize=theme.type_scale("note"))
            ax_bottom.set_xticks(x)
            ax_bottom.set_xticklabels([f"{len(c)} sets" for c, _ in intersections], rotation=45, ha="right",
                                      fontsize=theme.type_scale("note"))
            ax_bottom.set_xlim(-0.6, len(intersections) - 0.4)
            ax_bottom.set_ylim(-0.6, len(contrast_ids) - 0.4)
            ax_bottom.set_title("Intersection membership matrix")
        else:
            ax_bottom.axis("off")
        fig.suptitle(f"UpSet: shared significant DE genes across {len(contrast_ids)} contrasts",
                     fontsize=theme.type_scale("title"))
        fig.subplots_adjust(left=0.12, right=0.97, top=0.86, bottom=0.22)
    fig_caption = (
        f"多对比显著差异基因 Venn/UpSet 图：对比数 n={len(contrast_ids)}；阈值 padj<{alpha:g} 且 "
        f"|log2FC|>={lfc_threshold:g}；各对比显著基因数分别为 "
        f"{', '.join(f'{cid}=n{len(sig_sets.get(cid, set()))}' for cid in contrast_ids)}；"
        f"两两共享基因合计 n={total_shared}（逐对结果见 de_contrast_overlap.tsv，共 {len(overlap_frame)} 对）。"
    )
    how_to = (
        "每个区域（Venn）或每根柱子与下方点阵（UpSet）对应一组对比的显著差异基因交集，数字为基因数；"
        "重叠越多说明对比间共享的差异信号越强。"
    )
    output.add_figure(
        fig, fig_base, fig_id, "图：多对比显著差异基因 Venn/UpSet",
        fig_caption, how_to, method_note,
        {"contrasts": contrast_ids, "alpha": alpha, "lfc_threshold": lfc_threshold,
         "n_significant": {cid: len(sig_sets.get(cid, set())) for cid in contrast_ids}},
        [overlap_table_id],
    )

    # shared pathway heatmap across contrasts
    by_collection: dict[str, dict[str, dict[str, tuple[float, float]]]] = {}
    for record in records:
        coll = record["collection"]
        cid = record["contrast_id"]
        gsea = record["gsea"]
        by_collection.setdefault(coll, {})
        if gsea.empty:
            continue
        for _, row in gsea.iterrows():
            term = str(row["term"])
            by_collection[coll].setdefault(term, {})[cid] = (float(row["nes"]), float(row["padj"]))
    selected_terms: list[dict] = []
    per_coll_count: dict[str, int] = {}
    for coll, terms in by_collection.items():
        scored = []
        for term, per_contrast in terms.items():
            min_p = min((v[1] for v in per_contrast.values()), default=1.0)
            max_abs = max((abs(v[0]) for v in per_contrast.values()), default=0.0)
            scored.append((min_p, -max_abs, term, per_contrast))
        scored.sort(key=lambda item: (item[0], item[1], item[2]))
        for min_p, _, term, per_contrast in scored[:8]:
            selected_terms.append({"collection": coll, "term": term, "per_contrast": per_contrast})
    if len(selected_terms) > 40:
        selected_terms.sort(key=lambda item: (
            min(v[1] for v in item["per_contrast"].values()), item["collection"], item["term"]))
        selected_terms = selected_terms[:40]
    shared_table_id = "cross:multi:shared_pathways"
    shared_table_path = "5.Enrichment/tables/cross_contrast/shared_pathways.tsv"
    shared_fig_id = "cross:multi:shared_pathway_heatmap"
    shared_fig_base = "5.Enrichment/deep/cross_contrast/shared_pathway_heatmap"
    long_rows = []
    for item in selected_terms:
        for cid in contrast_ids:
            nes, padj = item["per_contrast"].get(cid, (np.nan, np.nan))
            long_rows.append({
                "collection": item["collection"], "term": item["term"], "contrast": cid,
                "nes": nes, "padj": padj,
            })
    shared_long = pd.DataFrame(long_rows, columns=["collection", "term", "contrast", "nes", "padj"])
    n_shared_terms = len(selected_terms)
    n_cells = len(shared_long)
    n_sig_cells = int((pd.to_numeric(shared_long["padj"], errors="coerce") < fdr_sig).sum()) if n_cells else 0
    shared_table_caption = (
        f"多对比共享通路表：对比数 n={len(contrast_ids)}；每个集合按最小 FDR 与 |NES| 取前至多 8 条通路"
        f"（总上限 40），实际选入通路 n={n_shared_terms} 条，展开为 n={n_cells} 行（通路×对比），"
        f"其中 FDR<{fdr_sig:g} 的单元 n={n_sig_cells}；NA 表示该通路的 NES/FDR 在该对比中缺失。"
    )
    output.add_table(shared_long, shared_table_path, shared_table_id,
                     "表：多对比共享富集通路（NES/FDR 长表）", shared_table_caption)
    if selected_terms:
        matrix = np.full((n_shared_terms, len(contrast_ids)), np.nan, dtype=float)
        padj_matrix = np.full((n_shared_terms, len(contrast_ids)), np.nan, dtype=float)
        for i, item in enumerate(selected_terms):
            for j, cid in enumerate(contrast_ids):
                if cid in item["per_contrast"]:
                    matrix[i, j], padj_matrix[i, j] = item["per_contrast"][cid]
        finite = matrix[np.isfinite(matrix)]
        vmax = float(np.max(np.abs(finite))) if finite.size else 1.0
        vmax = vmax if vmax > 0 else 1.0
        fig, ax = plt.subplots(figsize=(max(7.0, 0.75 * len(contrast_ids) + 4.0),
                                        max(4.8, min(14.0, 0.32 * n_shared_terms + 2.0))))
        cmap = theme.diverging_cmap().with_extremes(bad="#f1eee7")
        im = ax.imshow(np.ma.masked_invalid(matrix), aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax,
                       interpolation="nearest")
        ax.set_xticks(np.arange(len(contrast_ids)))
        ax.set_xticklabels(contrast_ids, rotation=25, ha="right", fontsize=theme.type_scale("annotation"))
        ax.set_yticks(np.arange(n_shared_terms))
        labels = [
            f"{COLLECTION_LABELS.get(item['collection'], item['collection'])}: "
            f"{_short_label(item['term'], 34)}"
            for item in selected_terms
        ]
        ax.set_yticklabels(labels, fontsize=theme.type_scale("note"))
        for i in range(n_shared_terms):
            for j in range(len(contrast_ids)):
                if np.isfinite(padj_matrix[i, j]) and padj_matrix[i, j] < fdr_sig:
                    ax.plot(j, i, marker="*", color=theme.color("ink"), markersize=5, linestyle="none")
        ax.set_xlabel("Contrast")
        ax.set_ylabel("Gene set (collection: term)")
        ax.set_title(f"Shared pathway enrichment across contrasts (NES)\n"
                     f"{n_shared_terms} pathways x {len(contrast_ids)} contrasts; stars: FDR<{fdr_sig:g}")
        fig.colorbar(im, ax=ax, shrink=0.75, label="NES; grey = not tested")
        fig.subplots_adjust(left=0.34, right=0.90, top=0.88, bottom=0.18)
        shared_caption = (
            f"多对比共享通路热图：对比数 n={len(contrast_ids)}（{', '.join(contrast_ids)}）；"
            f"从每个集合按最小 FDR 与 |NES| 选前至多 8 条通路（总上限 40，实际 n={n_shared_terms} 条），"
            f"矩阵 n={n_cells} 个单元中 FDR<{fdr_sig:g} 的 n={n_sig_cells} 个；"
            f"颜色为 NES（发散色板，红=上调端富集，蓝=下调端富集），星号标出 FDR<{fdr_sig:g}，灰色表示该对比缺失。"
            f"排序阈值 padj<{alpha:g} 且 |log2FC|>={lfc_threshold:g}。"
        )
        shared_how = (
            "行是基因集（集合: 名称），列是对比；同一行在不同对比中的颜色与星号反映该通路在不同对比中的"
            "富集方向与显著性一致性，灰色表示该集合/对比没有该通路结果。"
        )
        output.add_figure(
            fig, shared_fig_base, shared_fig_id, "图：多对比共享通路热图",
            shared_caption, shared_how, method_note,
            {"contrasts": contrast_ids, "n_pathways": n_shared_terms, "n_cells": n_cells,
             "n_significant_cells": n_sig_cells, "fdr_sig": fdr_sig},
            [shared_table_id],
        )
    else:
        shared_long = pd.DataFrame(columns=["collection", "term", "contrast", "nes", "padj"])
        output.add_table(shared_long, shared_table_path, shared_table_id,
                         "表：多对比共享富集通路（NES/FDR 长表）",
                         f"多对比共享通路表：对比数 n={len(contrast_ids)}；没有可汇总的 GSEA 结果（n=0）。")
        fig, ax = plt.subplots(figsize=(6.4, 3.0))
        ax.text(0.5, 0.5, "no GSEA results available across contrasts", ha="center", va="center")
        ax.axis("off")
        ax.set_title("Shared pathway enrichment across contrasts (empty)")
        output.add_figure(
            fig, shared_fig_base, shared_fig_id, "图：多对比共享通路热图",
            f"多对比共享通路热图：对比数 n={len(contrast_ids)}；没有可汇总的 GSEA 结果。",
            "该图仅说明没有可用的 GSEA 结果。", method_note,
            {"contrasts": contrast_ids, "n_pathways": 0}, [shared_table_id],
        )


# --------------------------------------------------------------------------- GO classification (0.SupFile)
def _run_go_classification(output: _Output, all_genes: set[str], loaded: dict[str, dict],
                           contrast_ids: list[str]) -> dict:
    """Full-gene (not only significant) GO CC/MF/BP classification counts and bar figures."""
    plt = _plt()
    info: dict[str, Any] = {"background_genes": len(all_genes), "ontologies": {}}
    if not all_genes:
        info["skipped"] = "no genes in differential tables"
        return info
    ontology_specs = [
        ("go:cc", "GO CC", "GO_CC"),
        ("go:mf", "GO MF", "GO_MF"),
        ("go:bp", "GO BP", "GO_BP"),
    ]
    all_frames = []
    base_dir = "0.SupFile/GOclassification"
    for index, (collection, ontology, token) in enumerate(ontology_specs):
        entry = loaded.get(collection)
        if entry is None:
            info["ontologies"][ontology] = {"skipped": "collection not available"}
            continue
        sets = entry["sets"]
        rows = []
        for term in sorted(sets):
            members = sets[term]
            n_genes = len(members & all_genes)
            rows.append({
                "ontology": ontology,
                "collection": collection,
                "term": term,
                "n_genes": int(n_genes),
                "set_size": int(len(members)),
                "pct_of_all_genes": round(100.0 * n_genes / len(all_genes), 4) if all_genes else 0.0,
            })
        frame = pd.DataFrame(rows, columns=["ontology", "collection", "term", "n_genes",
                                            "set_size", "pct_of_all_genes"])
        frame = frame[frame["n_genes"] > 0]
        frame = frame.sort_values(["n_genes", "term"], ascending=[False, True], kind="mergesort")
        all_frames.append(frame)
        n_terms = len(sets)
        n_annotated_terms = int(len(frame))
        if frame.empty:
            info["ontologies"][ontology] = {"n_terms": n_terms, "n_terms_with_genes": 0,
                                            "skipped": "no term overlaps the gene list"}
            continue
        top = frame.head(20).iloc[::-1].reset_index(drop=True)
        y = np.arange(len(top))
        counts = top["n_genes"].to_numpy(dtype=float)
        colour = theme.categorical(index)
        fig, ax = plt.subplots(figsize=(8.2, max(3.6, 0.34 * len(top) + 1.8)))
        ax.barh(y, counts, color=colour, height=0.66, alpha=0.88)
        max_count = float(counts.max()) if len(counts) else 1.0
        for yi, value in zip(y, counts):
            ax.text(value + 0.01 * max_count, yi, f"{int(value)}", va="center", ha="left",
                    fontsize=theme.type_scale("annotation"), color=theme.color("ink"))
        ax.set_yticks(y, [_short_label(t, 44) for t in top["term"]],
                      fontsize=theme.type_scale("annotation"))
        ax.set_xlim(0, max_count * 1.12 if max_count > 0 else 1.0)
        ax.set_xlabel("Number of genes annotated to the GO term")
        ax.set_ylabel("GO term")
        ax.set_title(f"GO classification - {ontology}: all genes n={len(all_genes)}\n"
                     f"top 20 of {n_annotated_terms} terms with >=1 gene (collection {entry['label']})")
        ax.grid(axis="x", alpha=0.35, linewidth=0.5)
        fig.subplots_adjust(left=0.34, right=0.96, top=0.86, bottom=0.13)
        best = frame.iloc[0]
        caption = (
            f"0.SupFile/GOclassification 全基因 GO 分类计数图（{ontology}）：以全部基因（n={len(all_genes)}；"
            f"{len(contrast_ids)} 个对比差异表基因并集，非仅显著基因）与 {entry['label']} 基因集求交，"
            f"本体共 n={n_terms} 个 GO 术语，其中与全部基因有交集 n={n_annotated_terms} 个；图中展示基因数最多的"
            f"前 20 个术语（n={len(top)}）。最高为 {best['term']}（n={int(best['n_genes'])} 个基因，"
            f"占全部基因 {float(best['pct_of_all_genes']):.2f}%）；注：一个基因可属于多个 GO 术语。"
        )
        how_to = (
            "纵轴为 GO 术语（短名），横轴为全部基因中注释到该术语的基因数；条形长度与末端数字为基因数，"
            "用于概览全基因组在 GO 三本体下的功能分布，不依赖差异显著性。"
        )
        output.add_figure(
            fig, f"{base_dir}/go_classification_{token}",
            f"go_classification:{token}",
            f"图：全基因 GO 分类计数（{ontology}）", caption, how_to,
            f"set intersection between all genes (n={len(all_genes)}) and local {entry['label']} GMT; "
            f"counts per GO term; no significance threshold",
            {"ontology": ontology, "collection": collection, "background_genes": len(all_genes),
             "n_terms": n_terms, "n_terms_with_genes": n_annotated_terms,
             "top_n_shown": int(len(top)), "top_term": str(best["term"]),
             "top_term_genes": int(best["n_genes"])},
            ["go_classification:counts"],
        )
        info["ontologies"][ontology] = {
            "collection": collection, "n_terms": n_terms,
            "n_terms_with_genes": n_annotated_terms, "top_term": str(best["term"]),
            "top_term_genes": int(best["n_genes"]), "top_n_shown": int(len(top)),
        }
    if all_frames:
        combined = pd.concat(all_frames, ignore_index=True)
    else:
        combined = pd.DataFrame(columns=["ontology", "collection", "term", "n_genes",
                                         "set_size", "pct_of_all_genes"])
    counts_caption = (
        f"0.SupFile/GOclassification 全基因 GO 分类计数表：全部基因（n={len(all_genes)}，来自 {len(contrast_ids)} 个对比"
        f"差异表的基因名并集，非仅显著基因）；列出可用本体（{', '.join(k for k in info['ontologies'] if 'skipped' not in info['ontologies'][k]) or '无'}）"
        f"中各 GO 术语的注释基因数，共 n={len(combined)} 行；列包含 ontology、collection、term、n_genes（与全部基因交集大小）、"
        f"set_size（GMT 中基因集大小）与 pct_of_all_genes（占全部基因百分比）。"
    )
    output.add_table(
        combined, f"{base_dir}/go_classification_counts.tsv", "go_classification:counts",
        "表：全基因 GO 分类计数（GO CC / GO MF / GO BP）", counts_caption,
    )
    return info


# --------------------------------------------------------------------------- PPI (5.Enrichment/4.PPI)
PPI_NODE_COLUMNS = ["gene", "gene_id", "baseMean", "log2FoldChange", "stat", "pvalue", "padj",
                    "degree", "weighted_degree"]
PPI_EDGE_COLUMNS = ["gene_a", "gene_b", "score", "evidence", "source"]


def _genesets_cache_dir() -> Path:
    override = os.environ.get("OMICSFLOW_GENESETS_DIR")
    if override:
        return Path(override)
    return Path(__file__).resolve().parents[1] / ".cache" / "genesets"


def _string_cache_path(organism: str | None) -> Path | None:
    if organism not in ("mouse", "human"):
        return None
    directory = _genesets_cache_dir()
    candidates = [
        directory / f"string_{organism}_v12.0_ppi.tsv.gz",
        directory / f"string_{organism}_v12.0_ppi.tsv",
        directory / f"string_{organism}_ppi.tsv.gz",
        directory / f"string_{organism}_ppi.tsv",
    ]
    for path in candidates:
        if path.is_file():
            return path
    return None


def _load_string_edges(path: Path | None) -> tuple[pd.DataFrame | None, str, str]:
    if path is None or not path.is_file():
        return None, "", "no STRING cache"
    try:
        frame = pd.read_csv(path, sep="\t", dtype={"gene_a": str, "gene_b": str})
    except Exception:  # noqa: BLE001 - unreadable cache falls back gracefully
        return None, "", f"STRING cache unreadable: {path.name}"
    if not {"gene_a", "gene_b", "score"}.issubset(set(frame.columns)):
        return None, "", f"STRING cache missing columns: {path.name}"
    frame = frame.copy()
    frame["gene_a"] = frame["gene_a"].astype(str)
    frame["gene_b"] = frame["gene_b"].astype(str)
    frame["score"] = pd.to_numeric(frame["score"], errors="coerce").fillna(0.0)
    frame = frame[frame["gene_a"] != frame["gene_b"]].copy()
    a = np.minimum(frame["gene_a"].to_numpy(), frame["gene_b"].to_numpy())
    b = np.maximum(frame["gene_a"].to_numpy(), frame["gene_b"].to_numpy())
    frame["gene_a"] = a
    frame["gene_b"] = b
    frame["evidence"] = "STRING_v12.0_combined_score"
    label = f"STRING v12.0 local cache ({path.name}; combined_score >= 700; CC BY 4.0)"
    frame["source"] = label
    method = f"STRING v12.0 protein links (local cache {path.name}, combined_score>=700)"
    return frame[PPI_EDGE_COLUMNS].reset_index(drop=True), label, method


def _fallback_ppi_edges(genes: list[str], *, vst_info: dict | None, loaded: dict[str, dict],
                        stat_map: dict[str, float], string_note: str) -> pd.DataFrame:
    """Deterministic local fallback: VST co-expression + shared pathway membership (not STRING)."""
    gene_set = set(genes)
    best: dict[tuple[str, str], dict[str, Any]] = {}

    def _register(a: str, b: str, score: int, evidence: str) -> None:
        if a == b:
            return
        key = (a, b) if a < b else (b, a)
        record = best.get(key)
        if record is None:
            best[key] = {"score": int(score), "evidence": {evidence}}
        else:
            record["score"] = max(record["score"], int(score))
            record["evidence"].add(evidence)

    if vst_info is not None and len(genes) >= 2:
        ranked_genes = sorted(genes, key=lambda g: (-abs(stat_map.get(g, 0.0)), g))[:300]
        rows = []
        used = []
        for gene in ranked_genes:
            series = _vst_row(vst_info, gene)
            if series is None:
                continue
            values = pd.to_numeric(series.reindex(vst_info["samples"]), errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(values).any() or np.nanstd(values) == 0:
                continue
            rows.append(values)
            used.append(gene)
        if len(rows) >= 2:
            mat = np.vstack(rows)
            finite_cols = np.isfinite(mat).all(axis=0)
            if finite_cols.sum() >= 3:
                corr = np.corrcoef(mat[:, finite_cols])
                corr = np.nan_to_num(corr, nan=0.0)
                pairs = []
                for i in range(len(used)):
                    for j in range(i + 1, len(used)):
                        r = float(corr[i, j])
                        if abs(r) >= 0.8:
                            pairs.append((abs(r), used[i], used[j], r))
                pairs.sort(key=lambda item: (-item[0], item[1], item[2]))
                for abs_r, a, b, _ in pairs[:300]:
                    score = int(round(min(1000.0, abs_r * 1000.0)))
                    _register(a, b, score, "coexpression_abs_pearson>=0.8")

    # shared pathway co-membership (bounded, deterministic)
    pair_counts: dict[tuple[str, str], int] = {}
    for collection in sorted(loaded):
        sets = loaded[collection]["sets"]
        for term in sorted(sets):
            members = sorted(sets[term] & gene_set)
            if len(members) < 2 or len(members) > 80:
                continue
            for i in range(len(members)):
                for j in range(i + 1, len(members)):
                    key = (members[i], members[j])
                    pair_counts[key] = pair_counts.get(key, 0) + 1
            if len(pair_counts) > 60000:
                break
        if len(pair_counts) > 60000:
            break
    ranked_pairs = sorted(pair_counts.items(),
                          key=lambda item: (-item[1], -abs(stat_map.get(item[0][0], 0.0)) - abs(stat_map.get(item[0][1], 0.0)),
                                            item[0][0], item[0][1]))
    for (a, b), count in ranked_pairs[:300]:
        score = int(min(1000, 200 + 100 * count))
        _register(a, b, score, "shared_pathway_membership")

    if not best:
        return pd.DataFrame(columns=PPI_EDGE_COLUMNS)
    rows = []
    for (a, b), record in sorted(best.items()):
        rows.append({
            "gene_a": a, "gene_b": b, "score": record["score"],
            "evidence": "+".join(sorted(record["evidence"])),
            "source": string_note,
        })
    frame = pd.DataFrame(rows, columns=PPI_EDGE_COLUMNS)
    frame = frame.sort_values(["score", "gene_a", "gene_b"], ascending=[False, True, True],
                              kind="mergesort").reset_index(drop=True)
    return frame


def _ppi_nodes(genes: set[str], diff_table: pd.DataFrame, edges: pd.DataFrame) -> pd.DataFrame:
    columns = PPI_NODE_COLUMNS
    if not genes:
        return pd.DataFrame(columns=columns)
    sub = diff_table.copy()
    sub["gene_name"] = sub["gene_name"].astype(str)
    sub = sub[sub["gene_name"].isin(genes)]
    if sub.empty:
        return pd.DataFrame(columns=columns)
    sub["_abs"] = pd.to_numeric(sub["stat"], errors="coerce").abs().fillna(-1.0)
    sub = sub.sort_values(["_abs", "gene_id"], ascending=[False, True], kind="mergesort")
    sub = sub.drop_duplicates("gene_name", keep="first")
    pair_map: dict[str, list[float]] = {}
    if not edges.empty:
        for _, row in edges.iterrows():
            a, b, score = str(row["gene_a"]), str(row["gene_b"]), float(row["score"])
            pair_map.setdefault(a, []).append(score)
            pair_map.setdefault(b, []).append(score)
    rows = []
    for _, row in sub.iterrows():
        gene = str(row["gene_name"])
        scores = pair_map.get(gene, [])
        rows.append({
            "gene": gene,
            "gene_id": str(row.get("gene_id", "")),
            "baseMean": float(row.get("baseMean", np.nan)) if pd.notna(row.get("baseMean", np.nan)) else np.nan,
            "log2FoldChange": float(row.get("log2FoldChange", np.nan)) if pd.notna(row.get("log2FoldChange", np.nan)) else np.nan,
            "stat": float(row.get("stat", np.nan)) if pd.notna(row.get("stat", np.nan)) else np.nan,
            "pvalue": float(row.get("pvalue", np.nan)) if pd.notna(row.get("pvalue", np.nan)) else np.nan,
            "padj": float(row.get("padj", np.nan)) if pd.notna(row.get("padj", np.nan)) else np.nan,
            "degree": int(len(scores)),
            "weighted_degree": float(sum(scores)),
        })
    nodes = pd.DataFrame(rows, columns=columns)
    nodes = nodes.sort_values(["degree", "weighted_degree", "stat", "gene"],
                              ascending=[False, False, False, True], kind="mergesort").reset_index(drop=True)
    return nodes


def _write_ppi(output: _Output, *, contrast: dict, contrast_safe: str, diff_table: pd.DataFrame,
               up_genes: set[str], down_genes: set[str], loaded: dict[str, dict],
               string_frame: pd.DataFrame | None, string_label: str, string_method: str,
               alpha: float, lfc_threshold: float, ctx: dict) -> dict:
    cid = str(contrast.get("id", "contrast"))
    pair = f"{contrast.get('target', 'Target')} vs {contrast.get('reference', 'Reference')}"
    all_genes = set(up_genes) | set(down_genes)
    subsets = [("all", all_genes), ("up", set(up_genes)), ("down", set(down_genes))]
    stat_map = {}
    if "gene_name" in diff_table.columns and "stat" in diff_table.columns:
        tmp = diff_table[["gene_name", "stat"]].copy()
        tmp["gene_name"] = tmp["gene_name"].astype(str)
        tmp["_abs"] = pd.to_numeric(tmp["stat"], errors="coerce").abs().fillna(-1.0)
        tmp = tmp.sort_values(["_abs"], ascending=[False], kind="mergesort").drop_duplicates("gene_name")
        stat_map = {row["gene_name"]: float(row["stat"]) if pd.notna(row["stat"]) else 0.0
                    for _, row in tmp.iterrows()}
    vst_info = _extract_vst(ctx, diff_table, contrast)
    ppi_info: dict[str, Any] = {"contrast": cid, "source": "no edges built; see subsets",
                                "subsets": {}}
    used_string = False
    used_fallback = False
    used_small = False
    for label, genes in subsets:
        edge_source_note = (
            "local co-expression/pathway co-membership fallback (not STRING)"
        )
        edges = pd.DataFrame(columns=PPI_EDGE_COLUMNS)
        method_desc = ""
        if len(genes) >= 2:
            string_edges = pd.DataFrame(columns=PPI_EDGE_COLUMNS)
            if string_frame is not None and not string_frame.empty:
                mask = string_frame["gene_a"].isin(genes) & string_frame["gene_b"].isin(genes)
                string_edges = string_frame.loc[mask].copy()
                string_edges = string_edges.sort_values(
                    ["score", "gene_a", "gene_b"], ascending=[False, True, True], kind="mergesort"
                ).reset_index(drop=True)
            if not string_edges.empty:
                edges = string_edges[PPI_EDGE_COLUMNS].reset_index(drop=True)
                method_desc = string_method
                used_string = True
            else:
                used_fallback = True
                note = ("STRING v12.0 cache matched no edge for this gene set; "
                        "used local co-expression/pathway co-membership fallback (not STRING)")
                if string_frame is None:
                    note = ("no STRING cache available; used local co-expression/pathway co-membership "
                            "fallback (not STRING)")
                edges = _fallback_ppi_edges(sorted(genes), vst_info=vst_info, loaded=loaded,
                                            stat_map=stat_map, string_note=edge_source_note)
                method_desc = note
        else:
            used_small = True
            method_desc = (f"节点数 n={len(genes)}<2，无法构建互作边；输出空边表与节点表以保持交付结构完整"
                           + ("" if string_frame is not None else "；当前无 STRING 缓存，若节点>=2 会使用本地共表达/通路共成员回退"))
        nodes = _ppi_nodes(genes, diff_table, edges)
        nodes_id = f"ppi:{cid}:nodes_{label}"
        edges_id = f"ppi:{cid}:edges_{label}"
        nodes_rel = f"5.Enrichment/4.PPI/{contrast_safe}_nodes_{label}.tsv"
        edges_rel = f"5.Enrichment/4.PPI/{contrast_safe}_edges_{label}.tsv"
        hubs = nodes.head(5)
        hub_text = "; ".join(f"{h['gene']}(degree={int(h['degree'])})" for _, h in hubs.iterrows()) or "无"
        nodes_caption = (
            f"5.Enrichment/4.PPI {label.upper()} 差异基因 PPI 节点表：对比 {pair}；阈值 padj<{alpha:g} & "
            f"|log2FC|>={lfc_threshold:g}（ALL=UP∪DOWN）；节点 n={len(nodes)}（UP 基因 n={len(up_genes)}，"
            f"DOWN 基因 n={len(down_genes)}）；度最高的节点：{hub_text}；"
            f"互作来源/方法：{method_desc}；degree/weighted_degree 基于该子集内的边表计算。"
        )
        score_min = float(edges["score"].min()) if not edges.empty else 0.0
        score_max = float(edges["score"].max()) if not edges.empty else 0.0
        edges_caption = (
            f"5.Enrichment/4.PPI {label.upper()} 差异基因 PPI 边表：对比 {pair}；子集节点 n={len(genes)}"
            f"（阈值同节点表）；边 n={len(edges)}，score 范围 [{score_min:.0f}, {score_max:.0f}]；"
            f"互作来源/方法：{method_desc}；"
            + ("节点数 <2 或无可用证据，边表为空。"
               if edges.empty else f"evidence 列记录证据类型（{', '.join(sorted(set(edges['evidence'].astype(str))))}）。")
        )
        output.add_table(nodes, nodes_rel, nodes_id,
                         f"表：{label.upper()} PPI 节点（{pair}）", nodes_caption)
        output.add_table(edges, edges_rel, edges_id,
                         f"表：{label.upper()} PPI 边（{pair}）", edges_caption)
        ppi_info["subsets"][label] = {
            "n_nodes": int(len(nodes)), "n_edges": int(len(edges)),
            "method": method_desc,
            "source_values": sorted(set(edges["source"].astype(str))) if not edges.empty else [],
        }
    if used_string and used_fallback:
        ppi_info["source"] = ("STRING v12.0 local cache for subsets with matches; "
                              "local fallback (not STRING) for subsets without matches; see subsets.method")
    elif used_string:
        ppi_info["source"] = string_method
    elif used_fallback:
        ppi_info["source"] = "local co-expression/pathway co-membership fallback (not STRING); see subsets.method"
    elif used_small:
        ppi_info["source"] = "no edges built (all subsets have <2 significant genes); see subsets.method"
    return ppi_info


# --------------------------------------------------------------------------- public entry point
def run_enrichment_deep(package: Path, ctx: dict) -> dict:
    """Run multi-collection ORA, GSEA, per-pathway figures and cross-contrast summaries.

    See the module docstring for the expected ``ctx`` keys. Every path in the returned
    ``figures`` / ``tables`` records is relative to ``package`` and uses POSIX separators.
    """
    started = time.time()
    package = Path(package)
    out_dir = Path(ctx.get("out_dir") or package)
    differential = ctx.get("differential") or {}
    contrasts = list(ctx.get("contrasts") or [])
    if not contrasts and isinstance(differential, dict):
        contrasts = [{"id": str(cid), "reference": "", "target": "", "variable": ""}
                     for cid in differential]
    alpha = float(ctx.get("alpha", 0.05))
    lfc_threshold = float(ctx.get("lfc_threshold", 1.0))
    seed = int(ctx.get("seed", 123))
    reproducible = bool(ctx.get("reproducible", False))
    min_size = int(ctx.get("min_size", DEFAULT_MIN_SIZE))
    max_size = int(ctx.get("max_size", DEFAULT_MAX_SIZE))
    permutations = int(ctx.get("permutations", DEFAULT_PERMUTATIONS))
    threads = int(ctx.get("threads", 4))
    fdr_sig = float(ctx.get("fdr_sig", DEFAULT_FDR_SIG))
    organism = ctx.get("organism")
    gene_sets_raw = dict(ctx.get("gene_sets") or {})
    top_override = ctx.get("top_n")

    output = _Output(package, out_dir)
    contrast_ids = [str(c.get("id", f"contrast_{idx + 1}")) for idx, c in enumerate(contrasts)]
    contrast_tokens = _unique_tokens(contrast_ids, maxlen=80)

    ordered_collections = [c for c in COLLECTION_ORDER if c in gene_sets_raw]
    ordered_collections += sorted(c for c in gene_sets_raw if c not in COLLECTION_ORDER)
    collection_tokens = _unique_tokens(ordered_collections, maxlen=60)

    loaded: dict[str, dict] = {}
    skipped_collections: dict[str, str] = {}
    for collection in ordered_collections:
        raw_path = gene_sets_raw[collection]
        path = Path(raw_path) if raw_path is not None else None
        if path is None or not path.is_file():
            skipped_collections[collection] = "missing GMT file"
            continue
        sets = _read_gmt(path)
        if not sets:
            skipped_collections[collection] = "empty GMT file"
            continue
        loaded[collection] = {"path": path, "sets": sets,
                              "label": COLLECTION_LABELS.get(collection, collection)}

    all_background_genes: set[str] = set()
    for value in differential.values():
        if isinstance(value, pd.DataFrame) and "gene_name" in value.columns:
            all_background_genes |= set(value["gene_name"].dropna().astype(str))
    go_classification_info = _run_go_classification(output, all_background_genes, loaded, contrast_ids)

    string_path = Path(ctx["string_ppi"]) if ctx.get("string_ppi") else _string_cache_path(organism)
    string_frame, string_label, string_method = _load_string_edges(string_path)

    records: list[dict] = []
    skipped_contrasts: list[str] = []
    ppi_by_contrast: dict[str, dict] = {}
    by_collection_summary: dict[str, dict] = {}
    for collection in loaded:
        by_collection_summary[collection] = {
            "label": loaded[collection]["label"],
            "n_figures": 0, "n_tables": 0, "n_ora_tables": 0,
            "n_gsea_tables": 0, "n_curve_figures": 0, "n_leading_edge_tables": 0,
            "contrasts": [],
        }

    import gseapy as _gseapy

    gseapy_version = getattr(_gseapy, "__version__", "unknown")
    if _can_fgsea():
        gsea_method_short = f"fgsea::fgseaSimple（R，nperm={permutations}，seed={seed}）"
        gsea_method = (
            f"fgsea::fgseaSimple (R), ranking metric = Wald stat, nperm={permutations}, "
            f"seed={seed}, min_size={min_size}, max_size={max_size}, offline local GMT"
        )
    else:
        gsea_method_short = f"gseapy.prerank（{gseapy_version}），{permutations} 次置换"
        gsea_method = (
            f"gseapy.prerank {gseapy_version}, ranking metric = Wald stat, {permutations} permutations, "
            f"seed={seed}, threads={threads}, min_size={min_size}, max_size={max_size}, offline local GMT"
        )
    for contrast_index, contrast in enumerate(contrasts):
        cid = contrast_ids[contrast_index]
        table = differential.get(cid)
        if table is None and cid in differential:
            table = differential[cid]
        if table is None:
            original_id = contrast.get("id")
            if original_id in differential:
                table = differential[original_id]
        if not isinstance(table, pd.DataFrame) or table.empty:
            skipped_contrasts.append(cid)
            continue
        if not {"stat", "gene_name", "padj", "log2FoldChange"}.issubset(set(table.columns)):
            skipped_contrasts.append(cid)
            continue
        ranking = _build_ranking(table)
        if ranking.empty:
            skipped_contrasts.append(cid)
            continue
        ranking_index = list(ranking.index)
        ranking_values = ranking.to_numpy(dtype=float)
        rank_map = {gene: idx for idx, gene in enumerate(ranking_index)}
        background = set(ranking_index)
        up_genes, down_genes = _significant_genes(table, alpha, lfc_threshold)
        cid_safe = contrast_tokens[cid]
        pair = f"{contrast.get('target', 'Target')} vs {contrast.get('reference', 'Reference')}"

        ppi_by_contrast[cid] = _write_ppi(
            output, contrast=contrast, contrast_safe=cid_safe, diff_table=table,
            up_genes=up_genes, down_genes=down_genes, loaded=loaded,
            string_frame=string_frame, string_label=string_label, string_method=string_method,
            alpha=alpha, lfc_threshold=lfc_threshold, ctx=ctx,
        )

        for collection in loaded:
            info = loaded[collection]
            sets = info["sets"]
            label = info["label"]
            coll_safe = collection_tokens[collection]
            summary_entry = by_collection_summary[collection]
            summary_entry["contrasts"].append(cid)

            # ---- ORA (up + down)
            before_ora_tables = len(output.tables)
            before_ora_figures = len(output.figures)
            up_df, up_info = _ora_direction(up_genes, background, sets, "up", min_size, max_size)
            down_df, down_info = _ora_direction(down_genes, background, sets, "down", min_size, max_size)
            ora_method = (
                f"hypergeometric over-representation test (scipy) with collection-annotated universe "
                f"and BH adjustment; thresholds padj<{alpha:g} & |log2FC|>={lfc_threshold:g}; "
                f"min_size={min_size}, max_size={max_size}"
            )

            def _ora_caption(frame: pd.DataFrame, direction: str, info_dict: dict) -> str:
                base_text = (
                    f"{label} 集合 {direction} 方向 ORA 表：对比 {pair}；阈值 padj<{alpha:g} 且 "
                    f"|log2FC|>={lfc_threshold:g}；查询基因（集合背景内）n={info_dict['n_query']}"
                    f"（原始显著基因 n={info_dict['n_query_raw']}），集合注释背景基因 n={info_dict['universe_size']}，"
                    f"大小合格（{min_size}–{max_size}）的基因集 n={info_dict['n_tested']}，表中条目 n={len(frame)}，"
                    f"padj<{fdr_sig:g} 的 n={int((pd.to_numeric(frame['padj'], errors='coerce') < fdr_sig).sum()) if not frame.empty else 0}"
                )
                if not frame.empty:
                    top = frame.iloc[0]
                    base_text += (
                        f"；最显著条目 {top['term']}：重叠 {int(top['overlap_count'])}/{int(top['set_size'])} 个基因"
                        f"（查询 n={int(top['query_size'])}，背景 n={int(top['universe_size'])}），"
                        f"p={float(top['pvalue']):.3g}，padj={float(top['padj']):.3g}"
                    )
                if info_dict.get("fallback_all_terms"):
                    base_text += "；因查询基因与任何基因集均无重叠，表中列出全部可检验基因集（p=1）以记录检验范围"
                return base_text + "。"

            up_table_id = f"ora_up:{collection}:{cid}"
            down_table_id = f"ora_down:{collection}:{cid}"
            up_rel = f"5.Enrichment/tables/ora/{coll_safe}/{cid_safe}_ORA_up.tsv"
            down_rel = f"5.Enrichment/tables/ora/{coll_safe}/{cid_safe}_ORA_down.tsv"
            output.add_table(up_df, up_rel, up_table_id,
                             f"表：{label} ORA 上调（{pair}）",
                             _ora_caption(up_df, "up", up_info))
            output.add_table(down_df, down_rel, down_table_id,
                             f"表：{label} ORA 下调（{pair}）",
                             _ora_caption(down_df, "down", down_info))

            _figure_ora(
                output, up_df, down_df, collection=collection, collection_label=label,
                contrast=contrast, alpha=alpha, lfc_threshold=lfc_threshold,
                safe_coll=coll_safe, safe_contrast=cid_safe, up_info=up_info, down_info=down_info,
                table_ids=[up_table_id, down_table_id], method=ora_method,
                min_size=min_size, max_size=max_size,
            )
            summary_entry["n_ora_tables"] += len(output.tables) - before_ora_tables
            summary_entry["n_tables"] += len(output.tables) - before_ora_tables
            summary_entry["n_figures"] += len(output.figures) - before_ora_figures

            # ---- GSEA
            gsea = _gsea_result(ranking, info["path"], sets, min_size, max_size,
                                permutations, seed, threads)
            gsea_table_id = f"gsea:{collection}:{cid}"
            gsea_rel = f"5.Enrichment/tables/gsea/{coll_safe}/{cid_safe}_GSEA.tsv"
            if gsea.empty:
                gsea_caption = (
                    f"{label} 集合 GSEA 表：对比 {pair}；排序基因 n={len(ranking_index)}；"
                    f"在 min_size={min_size}、max_size={max_size} 过滤后没有可检验基因集（n=0）。"
                )
            else:
                n_sig = int((pd.to_numeric(gsea["padj"], errors="coerce") < fdr_sig).sum())
                top_row = gsea.iloc[0]
                gsea_caption = (
                    f"{label} 集合 GSEA 表：对比 {pair}；排序基因 n={len(ranking_index)}（Wald stat 降序），"
                    f"检验基因集 n={len(gsea)}，其中 FDR<{fdr_sig:g} 的 n={n_sig}；"
                    f"最显著条目 {top_row['term']}：ES={float(top_row['es']):.3f}，NES={float(top_row['nes']):.2f}，"
                    f"p={float(top_row['pvalue']):.3g}，FDR={float(top_row['padj']):.3g}，"
                    f"集合在排序表中命中 n={int(top_row['set_size'])}/{int(top_row['n_genes_in_gmt'])} 个基因，"
                    f"leading-edge 核心基因 n={int(top_row['leading_edge_n'])}；"
                    f"方法：{gsea_method_short}，"
                    f"min_size={min_size}，max_size={max_size}，离线 GMT {info['path'].name}。"
                )
            output.add_table(gsea, gsea_rel, gsea_table_id,
                             f"表：{label} GSEA 结果（{pair}）", gsea_caption)
            summary_entry["n_gsea_tables"] += 1
            summary_entry["n_tables"] += 1

            if isinstance(top_override, dict):
                top_n = int(top_override.get(collection, TOP_N.get(collection, 30)))
            elif top_override is not None:
                top_n = int(top_override)
            else:
                top_n = TOP_N.get(collection, 30)
            top_n = max(0, min(top_n, len(gsea)))
            before_figures = len(output.figures)
            before_tables = len(output.tables)
            _figure_gsea_summary(
                output, gsea, collection=collection, collection_label=label, contrast=contrast,
                ranking=ranking, sets=sets, ranking_values=ranking_values, rank_map=rank_map,
                safe_coll=coll_safe, safe_contrast=cid_safe, gsea_table_id=gsea_table_id,
                method=gsea_method, permutations=permutations, seed=seed, fdr_sig=fdr_sig,
                top_curves=top_n, min_size=min_size, max_size=max_size,
            )
            _figure_core_heatmap(
                output, gsea, ctx=ctx, diff_table=table, contrast=contrast, sets=sets,
                ranking_index=ranking_index, ranking_values=ranking_values, rank_map=rank_map,
                collection=collection, collection_label=label, collection_safe=coll_safe,
                contrast_safe=cid_safe, gsea_table_id=gsea_table_id, method=gsea_method,
                fdr_sig=fdr_sig, permutations=permutations, seed=seed,
            )
            new_figures = len(output.figures) - before_figures
            new_tables = len(output.tables) - before_tables
            curve_figures = sum(1 for f in output.figures[before_figures:]
                                if ":curve:" in f["id"])
            summary_entry["n_figures"] += new_figures
            summary_entry["n_tables"] += new_tables
            summary_entry["n_curve_figures"] += curve_figures
            summary_entry["n_leading_edge_tables"] += max(0, new_tables - 0)
            records.append({
                "collection": collection, "collection_label": label, "safe_coll": coll_safe,
                "contrast": contrast, "contrast_id": cid, "safe_contrast": cid_safe,
                "sets": sets, "gmt_path": info["path"], "ranking": ranking,
                "ranking_index": ranking_index, "ranking_values": ranking_values,
                "rank_map": rank_map, "up_df": up_df, "down_df": down_df,
                "up_info": up_info, "down_info": down_info, "gsea": gsea,
            })

    processed_contrasts = [c for c in contrast_ids if c not in skipped_contrasts]
    cross_method = (
        "set operations on significant genes/terms and Jaccard similarity of pathway members; "
        "Venn for 2-3 contrasts, UpSet-style intersection bars for more"
    )
    if len(processed_contrasts) == 1 and records:
        _cross_contrast_single(output, records, alpha=alpha, lfc_threshold=lfc_threshold,
                               fdr_sig=fdr_sig, method_note=cross_method)
    elif len(processed_contrasts) >= 2:
        _cross_contrast_multi(
            output, records, contrasts=[c for c in contrasts if str(c.get("id")) not in skipped_contrasts],
            differential=differential, alpha=alpha, lfc_threshold=lfc_threshold,
            fdr_sig=fdr_sig, method_note=cross_method,
        )

    # ---- manifest + summary
    n_ora_figures = sum(1 for f in output.figures if ":ora_bubble" in f["id"] or ":ora_bar" in f["id"])
    n_gsea_figures = sum(1 for f in output.figures if any(tag in f["id"] for tag in (
        ":gsea_bubble", ":gsea_bar", ":gsea_ridge", ":gsea_core_heatmap", ":pathway_gene_heatmap")))
    n_curve_figures = sum(1 for f in output.figures if ":curve:" in f["id"])
    n_cross_figures = sum(1 for f in output.figures if f["id"].startswith("cross:"))
    n_ora_tables = sum(1 for t in output.tables if t["id"].startswith("ora_"))
    n_gsea_tables = sum(1 for t in output.tables if t["id"].startswith("gsea:"))
    n_leading_edge_tables = sum(1 for t in output.tables if t["id"].startswith("leading_edge:"))
    n_cross_tables = sum(1 for t in output.tables if t["id"].startswith("cross:"))
    n_go_figures = sum(1 for f in output.figures if f["id"].startswith("go_classification:"))
    n_go_tables = sum(1 for t in output.tables if t["id"].startswith("go_classification:"))
    n_ppi_tables = sum(1 for t in output.tables if t["id"].startswith("ppi:"))
    n_ppi_figures = sum(1 for f in output.figures if f["id"].startswith("ppi:"))
    summary = {
        "family": "enrichment",
        "n_figures": len(output.figures),
        "n_tables": len(output.tables),
        "n_ora_figures": n_ora_figures,
        "n_gsea_figures": n_gsea_figures,
        "n_curve_figures": n_curve_figures,
        "n_cross_figures": n_cross_figures,
        "n_go_classification_figures": n_go_figures,
        "n_ppi_figures": n_ppi_figures,
        "n_ora_tables": n_ora_tables,
        "n_gsea_tables": n_gsea_tables,
        "n_leading_edge_tables": n_leading_edge_tables,
        "n_cross_tables": n_cross_tables,
        "n_go_classification_tables": n_go_tables,
        "n_ppi_tables": n_ppi_tables,
        "n_contrasts": len(processed_contrasts),
        "contrasts": processed_contrasts,
        "collections": list(loaded.keys()),
        "skipped_collections": skipped_collections,
        "skipped_contrasts": skipped_contrasts,
        "by_collection": by_collection_summary,
        "go_classification": go_classification_info,
        "ppi": {
            "string_cache_available": string_frame is not None,
            "string_cache_file": string_path.name if string_path is not None else None,
            "string_method": string_method,
            "contrasts": ppi_by_contrast,
        },
        "parameters": {
            "organism": organism,
            "alpha": alpha,
            "lfc_threshold": lfc_threshold,
            "fdr_sig": fdr_sig,
            "seed": seed,
            "reproducible": reproducible,
            "min_size": min_size,
            "max_size": max_size,
            "permutations": permutations,
            "threads": threads,
            "top_n": top_override if top_override is not None else dict(TOP_N),
            "gseapy_version": gseapy_version,
            "offline": True,
        },
        "manifest": "5.Enrichment/deep/enrichment_deep_manifest.json",
        "seconds": 0.0 if reproducible else round(time.time() - started, 3),
    }
    manifest = {
        "schema": "omicsflow.enrichment_deep/1",
        "family": "enrichment",
        "parameters": summary["parameters"],
        "figures": output.figures,
        "tables": output.tables,
        "summary": summary,
    }
    manifest_path = out_dir / "5.Enrichment" / "deep" / "enrichment_deep_manifest.json"
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(manifest, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return {"family": "enrichment", "figures": output.figures, "tables": output.tables,
            "summary": summary}

