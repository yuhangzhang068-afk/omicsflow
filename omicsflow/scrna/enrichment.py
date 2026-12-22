"""Enrichment on local gene sets only (no network): GSEA (gseapy prerank) + GO ORA.

Human GMTs bundled with OmicsFlow: MSigDB Hallmark (h.all.v2023.2.Hs) and GO CC/MF
(c5.go.cc / c5.go.mf v2023.2). Mouse: demo Hallmark + m5 GO CC/MF. Every gene set file
used is recorded in ``enrichment_summary.tsv`` / info.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

from .common import PACKAGE_ROOT, bh_adjust

DATASETS = PACKAGE_ROOT / "omicsflow" / "datasets"


def _gmt_paths(organism: str) -> dict[str, Path]:
    if organism == "human":
        return {
            "hallmark": DATASETS / "h.all.v2023.2.Hs.symbols.gmt",
            "go_cc": DATASETS / "c5.go.cc.v2023.2.Hs.symbols.gmt",
            "go_mf": DATASETS / "c5.go.mf.v2023.2.Hs.symbols.gmt",
        }
    return {
        "hallmark": DATASETS / "demo" / "mh.all.v2022.1.Mm.symbols.gmt",
        "go_cc": DATASETS / "m5.go.cc.v2023.2.Mm.symbols.gmt",
        "go_mf": DATASETS / "m5.go.mf.v2023.2.Mm.symbols.gmt",
    }


def parse_gmt(path: Path) -> dict[str, set[str]]:
    sets: dict[str, set[str]] = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        parts = line.split("\t")
        if len(parts) < 3:
            continue
        sets[parts[0]] = {g.strip() for g in parts[2:] if g.strip()}
    return sets


def ora(gene_list: list[str], background: set[str], sets: dict[str, set[str]],
        min_size: int = 5, max_size: int = 500) -> pd.DataFrame:
    genes = set(gene_list) & background
    rows = []
    M = len(background)
    if not genes or M == 0:
        return pd.DataFrame(columns=["term", "overlap", "set_size", "n_genes", "background",
                                     "pvalue", "padj", "genes"])
    for term, members in sets.items():
        members = members & background
        if len(members) < min_size or len(members) > max_size:
            continue
        ov = genes & members
        if len(ov) == 0:
            continue
        p = float(hypergeom.sf(len(ov) - 1, M, len(members), len(genes)))
        rows.append({"term": term, "overlap": len(ov), "set_size": len(members),
                     "n_genes": len(genes), "background": M, "pvalue": p,
                     "genes": ";".join(sorted(ov))})
    df = pd.DataFrame(rows)
    if not df.empty:
        df["padj"] = bh_adjust(df["pvalue"].to_numpy())
        df = df.sort_values(["padj", "pvalue"], kind="stable").reset_index(drop=True)
    return df


def run_enrichment(pseudobulk_de: pd.DataFrame, markers: pd.DataFrame, organism: str,
                   outdir: Path, seed: int = 999, permutation_num: int = 1000,
                   alpha: float = 0.05) -> tuple[dict, dict]:
    """Run GSEA/ORA on local GMTs; writes tables under ``outdir``. Returns (info, tables)."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    gmt = _gmt_paths(organism)
    info: dict = {"organism": organism, "ran": False, "gsea_tables": [], "ora_tables": [],
                  "gene_sets": {k: str(Path(v).relative_to(PACKAGE_ROOT)) for k, v in gmt.items()},
                  "missing_gene_sets": [k for k, v in gmt.items() if not Path(v).is_file()],
                  "reason": None, "n_gsea_sets": 0, "n_ora_terms": 0}
    tables: dict[str, pd.DataFrame] = {}
    summary_rows = []

    hallmark_sets = parse_gmt(gmt["hallmark"]) if gmt["hallmark"].is_file() else {}
    go_sets = {}
    for key in ("go_cc", "go_mf"):
        if gmt[key].is_file():
            go_sets.update(parse_gmt(gmt[key]))
    gsea_ok = False
    if pseudobulk_de is not None and not pseudobulk_de.empty and hallmark_sets:
        de = pseudobulk_de.copy()
        de["stat"] = pd.to_numeric(de.get("stat"), errors="coerce")
        de["log2FoldChange"] = pd.to_numeric(de.get("log2FoldChange"), errors="coerce")
        metric_col = "stat" if de["stat"].notna().any() else "log2FoldChange"
        for (ct, contrast), sub in de.groupby(["cell_type", "contrast"], sort=True):
            sub = sub.dropna(subset=[metric_col])
            if len(sub) < 20:
                continue
            rnk = sub.set_index("gene")[metric_col].astype(float)
            rnk = rnk.groupby(level=0).max().sort_values(ascending=False)
            overlap = len(set(rnk.index) & {g for s in hallmark_sets.values() for g in s})
            if overlap < 5:
                continue
            try:
                import gseapy
                res = gseapy.prerank(rnk=rnk, gene_sets=str(gmt["hallmark"]), min_size=5,
                                     max_size=500, permutation_num=permutation_num, seed=seed,
                                     threads=2, outdir=None, no_plot=True, verbose=False)
                frame = res.res2d.copy()
                frame = frame.rename(columns={"Name": "term"})
                for col, new in (("NES", "nes"), ("NOM p-val", "pvalue"), ("FDR q-val", "padj"),
                                 ("ES", "es"), ("Gene %", "gene_pct"), ("Lead_genes", "lead_genes")):
                    if col in frame.columns:
                        frame = frame.rename(columns={col: new})
                frame["cell_type"] = ct
                frame["contrast"] = contrast
                frame = frame.sort_values("padj", kind="stable")
                name = f"gsea_{ct}_{contrast}.tsv".replace("/", "_")
                frame.to_csv(outdir / name, sep="\t", index=False)
                tables[f"gsea_{ct}_{contrast}"] = frame
                info["gsea_tables"].append(name)
                gsea_ok = True
                info["n_gsea_sets"] += int(len(frame))
                sig = frame[pd.to_numeric(frame.get("padj"), errors="coerce") < 0.25]
                top = sig.head(5) if not sig.empty else frame.head(3)
                summary_rows.append({
                    "analysis": "gsea", "unit": ct, "contrast": contrast, "gene_set": "hallmark",
                    "n_tested": int(len(frame)), "n_sig_fdr25": int(len(sig)),
                    "top_terms": ";".join(f"{r['term']}({float(r.get('nes', 0)):.2f})" for _, r in top.iterrows()),
                    "table": name, "note": "prerank GSEA, local GMT",
                })
            except Exception as exc:  # noqa: BLE001
                info.setdefault("errors", []).append(f"gsea {ct}/{contrast}: {type(exc).__name__}")
        # GO over-representation on significant DE genes
        if go_sets:
            background = set(de["gene"].astype(str))
            for (ct, contrast), sub in de.groupby(["cell_type", "contrast"], sort=True):
                for direction, sign in (("up", 1), ("down", -1)):
                    if "direction" in sub.columns:
                        genes = sub.loc[sub["direction"] == direction, "gene"].astype(str).tolist()
                    else:
                        continue
                    if len(genes) < 3:
                        continue
                    df = ora(genes, background, go_sets)
                    if df.empty:
                        continue
                    df["cell_type"] = ct
                    df["contrast"] = contrast
                    df["direction"] = direction
                    name = f"go_ora_{ct}_{contrast}_{direction}.tsv".replace("/", "_")
                    df.to_csv(outdir / name, sep="\t", index=False)
                    tables[f"go_ora_{ct}_{contrast}_{direction}"] = df
                    info["ora_tables"].append(name)
                    info["n_ora_terms"] += int(len(df))
                    sig = df[df["padj"] < alpha]
                    summary_rows.append({
                        "analysis": "go_ora", "unit": ct, "contrast": f"{contrast}:{direction}",
                        "gene_set": "go_cc_mf", "n_tested": int(len(df)),
                        "n_sig_fdr5": int(len(sig)),
                        "top_terms": ";".join(sig.head(5)["term"].tolist()) if not sig.empty else ";".join(df.head(3)["term"].tolist()),
                        "table": name, "note": f"{len(genes)} genes, hypergeometric BH",
                    })

    if not gsea_ok and markers is not None and not markers.empty and go_sets:
        # No tested DE (single-sample dataset): describe cluster marker genes by GO ORA.
        background = set(markers["gene"].astype(str))
        for cl, sub in markers.groupby(markers["cluster"].astype(str), sort=True):
            genes = sub.head(50)["gene"].astype(str).tolist()
            df = ora(genes, background, go_sets)
            if df.empty:
                continue
            df["cluster"] = cl
            name = f"go_ora_cluster_{cl}.tsv"
            df.to_csv(outdir / name, sep="\t", index=False)
            tables[f"go_ora_cluster_{cl}"] = df
            info["ora_tables"].append(name)
            info["n_ora_terms"] += int(len(df))
            sig = df[df["padj"] < alpha]
            summary_rows.append({
                "analysis": "go_ora_markers", "unit": f"cluster_{cl}", "contrast": "descriptive",
                "gene_set": "go_cc_mf", "n_tested": int(len(df)), "n_sig_fdr5": int(len(sig)),
                "top_terms": ";".join(sig.head(5)["term"].tolist()) if not sig.empty else ";".join(df.head(3)["term"].tolist()),
                "table": name, "note": "top 50 cluster markers, hypergeometric BH (descriptive)",
            })

    summary = pd.DataFrame(summary_rows)
    if summary.empty:
        info["reason"] = ("no genes in the dataset overlap the local gene sets (e.g. simulated Gene1..N symbols) "
                          "or no sufficiently sized gene sets")
        summary = pd.DataFrame(columns=["analysis", "unit", "contrast", "gene_set", "n_tested",
                                        "n_sig_fdr25", "n_sig_fdr5", "top_terms", "table", "note"])
    else:
        info["ran"] = True
    summary.to_csv(outdir / "enrichment_summary.tsv", sep="\t", index=False)
    tables["enrichment_summary"] = summary
    return info, tables