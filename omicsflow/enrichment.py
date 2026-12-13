"""Gene set enrichment: gseapy ``prerank`` against a local GMT file (no network).

The ranking is the Wald statistic of every contrast produced by the engine; genes are keyed by
``gene_name`` because the GMT files in use are symbol based. Nothing is fetched at run time:
``gseapy.prerank`` is handed a path to a local GMT, and ``organism`` is never used (it only
matters for the online Enrichr gene-set names).
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import pandas as pd

from .plots import enrichment_barplot


class EnrichmentError(RuntimeError):
    """Raised when the enrichment step cannot run on the given inputs."""


def build_ranking(table: pd.DataFrame, metric: str = "stat") -> pd.Series:
    """Gene-name indexed ranking, sorted descending; duplicate names keep the strongest signal."""
    if metric not in table.columns:
        raise EnrichmentError(f"差异表里没有 {metric} 列（可用：{', '.join(table.columns)}）")
    frame = table.dropna(subset=[metric, "gene_name"]).copy()
    frame["gene_name"] = frame["gene_name"].astype(str)
    frame["_abs"] = frame[metric].abs()
    frame = frame.sort_values("_abs", ascending=False, kind="stable").drop_duplicates("gene_name")
    ranking = frame.set_index("gene_name")[metric].astype(float).sort_values(ascending=False)
    return ranking


def run_enrichment(differential_dir: str | Path, gmt: str | Path, outdir: str | Path,
                   min_size: int = 10, max_size: int = 500, permutation_num: int = 1000,
                   seed: int = 123, threads: int = 4, metric: str = "stat",
                   fdr: float = 0.25) -> dict:
    """Run prerank GSEA for every contrast found in ``differential_dir/engine.json``."""
    import gseapy

    differential_dir = Path(differential_dir)
    outdir = Path(outdir)
    (outdir / "enrichment").mkdir(parents=True, exist_ok=True)
    (outdir / "plots").mkdir(parents=True, exist_ok=True)

    engine = json.loads((differential_dir / "engine.json").read_text(encoding="utf-8"))
    gmt_path = Path(gmt)
    if not gmt_path.is_file():
        raise EnrichmentError(f"找不到 GMT 文件：{gmt}")
    gene_sets = [line.split("\t", 1)[0] for line in gmt_path.read_text(encoding="utf-8").splitlines() if line.strip()]

    summaries = []
    started = time.time()
    for contrast in engine["contrasts"]:
        contrast_started = time.time()
        table = pd.read_csv(differential_dir / contrast["table"], sep="\t")
        ranking = build_ranking(table, metric=metric)
        result = gseapy.prerank(
            rnk=ranking, gene_sets=str(gmt_path), min_size=min_size, max_size=max_size,
            permutation_num=permutation_num, seed=seed, threads=threads, outdir=None, no_plot=True,
            verbose=False,
        )
        frame = result.res2d.copy()
        frame = frame.sort_values("FDR q-val", kind="stable")
        path = outdir / "enrichment" / f"{contrast['id']}.gsea.tsv"
        frame.to_csv(path, sep="\t", index=False)

        significant = frame[frame["FDR q-val"].astype(float) < fdr]
        figure = enrichment_barplot(
            significant if not significant.empty else frame.head(10),
            outdir / "plots" / f"{contrast['id']}_enrichment.png",
            title=f"{contrast['target']} vs {contrast['reference']}",
        )
        summaries.append({
            "id": contrast["id"],
            "target": contrast["target"],
            "reference": contrast["reference"],
            "n_ranked_genes": int(len(ranking)),
            "n_gene_sets_tested": int(len(frame)),
            "n_significant": int(len(significant)),
            "fdr_threshold": fdr,
            "table": f"enrichment/{contrast['id']}.gsea.tsv",
            "figure": figure.replace(str(outdir) + "/", ""),
            "top_terms": [
                {"term": str(row["Term"]), "nes": float(row["NES"]), "fdr": float(row["FDR q-val"])}
                for _, row in frame.head(5).iterrows()
            ],
            "seconds": round(time.time() - contrast_started, 2),
        })

    info = {
        "method": "gseapy.prerank",
        "gseapy_version": gseapy.__version__,
        "gmt": gmt_path.name,
        "n_gene_sets_in_gmt": len(gene_sets),
        "parameters": {"metric": metric, "min_size": min_size, "max_size": max_size,
                       "permutation_num": permutation_num, "seed": seed, "threads": threads,
                       "fdr_threshold": fdr, "offline": True},
        "contrasts": summaries,
        "seconds": round(time.time() - started, 2),
    }
    (outdir / "enrichment.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n",
                                            encoding="utf-8")
    return info


def cmd_enrichment(args) -> int:
    info = run_enrichment(
        args.differential, args.gmt, args.out,
        min_size=getattr(args, "min_size", 10), max_size=getattr(args, "max_size", 500),
        permutation_num=getattr(args, "permutations", 1000), seed=getattr(args, "seed", 123),
    )
    print(f"[enrichment] gseapy {info['gseapy_version']}，GMT {info['gmt']}"
          f"（{info['n_gene_sets_in_gmt']} 个基因集），离线；总耗时 {info['seconds']} 秒")
    for contrast in info["contrasts"]:
        print(f"  {contrast['id']}：排序基因 {contrast['n_ranked_genes']}，"
              f"检验 {contrast['n_gene_sets_tested']} 个基因集，"
              f"FDR < {contrast['fdr_threshold']} 的有 {contrast['n_significant']} 个")
        for term in contrast["top_terms"][:3]:
            print(f"    {term['term']}：NES {term['nes']:.2f}，FDR {term['fdr']:.3f}")
    return 0
