"""Gene set enrichment: gseapy ``prerank`` against a local GMT file (no network).

The ranking is the Wald statistic of every contrast produced by the engine; genes are keyed by
``gene_name`` because the GMT files in use are symbol based. Nothing is fetched at run time:
``gseapy.prerank`` is handed a path to a local GMT, and gseapy's own ``organism`` argument is
never used (it only matters for the online Enrichr gene-set names).
"""

from __future__ import annotations
from .errors import OmicsFlowError, Severity

import hashlib
import json
import time
from pathlib import Path

import pandas as pd

from .plots import build_rnaseq_figures, enrichment_barplot
from .genesets import describe_gene_set, resolve_gene_set

DATASETS = Path(__file__).resolve().parent / "datasets"

# Bundled Hallmark gene sets (MSigDB, CC BY 4.0). Source, checksum and licence of each file are
# registered in omicsflow/datasets/hallmark_registry.json and omicsflow/datasets/demo_registry.json.
BUNDLED_GENE_SETS = {
    "mouse": {"file": DATASETS / "demo" / "mh.all.v2022.1.Mm.symbols.gmt",
              "label": "MSigDB 小鼠 Hallmark（mh.all.v2022.1.Mm.symbols.gmt，CC BY 4.0）"},
    "human": {"file": DATASETS / "h.all.v2023.2.Hs.symbols.gmt",
              "label": "MSigDB 人源 Hallmark（h.all.v2023.2.Hs.symbols.gmt，CC BY 4.0）"},
}


class EnrichmentError(OmicsFlowError, RuntimeError):
    """Raised when the enrichment step cannot run on the given inputs."""

    code = "E_ENRICHMENT"
    severity = Severity.NEEDS_HUMAN
    hint = "检查基因集 GMT 与物种是否匹配、min_size/max_size 是否合适"


def bundled_gene_set(organism: str) -> Path:
    """Path of the Hallmark GMT bundled for ``organism``."""
    entry = BUNDLED_GENE_SETS.get(organism)
    if entry is None:
        raise EnrichmentError(f"不支持的物种 {organism!r}（可选：{', '.join(BUNDLED_GENE_SETS)}）")
    if not entry["file"].is_file():
        raise EnrichmentError(f"内置的 {organism} 基因集文件不存在：{entry['file']}")
    return entry["file"]


def identify_gene_set(gmt: str | Path) -> tuple[str | None, str | None]:
    """Which registered gene set a GMT file is — by content (sha256), not by path.

    Covers every collection in ``genesets_registry.json`` (Hallmark, GO CC/MF/BP); a GMT the
    registry does not know (e.g. a user-supplied licensed KEGG file) returns ``(None, None)``.
    """
    meta = describe_gene_set(gmt)
    if meta.get("registered"):
        return meta.get("organism"), meta.get("label")
    return None, None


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
                   fdr: float = 0.25, organism: str | None = None,
                   reproducible: bool = False, gene_set_metadata: dict | None = None) -> dict:
    """Run prerank GSEA for every contrast found in ``differential_dir/engine.json``.

    ``reproducible=True`` writes ``0.0`` for every timing field in ``enrichment.json``.
    """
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
    if gene_set_metadata is None:
        gene_set_metadata = describe_gene_set(gmt_path)
    detected_organism = gene_set_metadata.get("organism") if gene_set_metadata.get("registered") else None
    detected_label = gene_set_metadata.get("label") if gene_set_metadata.get("registered") else None
    organism = organism or detected_organism
    label = detected_label or (BUNDLED_GENE_SETS[organism]["label"] if organism in BUNDLED_GENE_SETS else None)

    summaries = []
    started = time.time()
    for contrast in engine["contrasts"]:
        contrast_started = time.time()
        table = pd.read_csv(differential_dir / contrast["table"], sep="\t")
        ranking = build_ranking(table, metric=metric)
        try:
            result = gseapy.prerank(
                rnk=ranking, gene_sets=str(gmt_path), min_size=min_size, max_size=max_size,
                permutation_num=permutation_num, seed=seed, threads=threads, outdir=None, no_plot=True,
                verbose=False,
            )
        except LookupError as exc:  # gseapy: no gene set passed min_size / max_size filtering
            raise EnrichmentError(
                f"没有任何基因集通过过滤（min_size={min_size}，max_size={max_size}）："
                f"GMT {gmt_path.name} 里的基因名与排序表里的 gene_name 对不上。"
                "常见原因是物种不匹配（--organism 用错），或 min_size 设得太大。"
            ) from exc
        frame = result.res2d.copy()
        frame = frame.sort_values("FDR q-val", kind="stable")
        path = outdir / "enrichment" / f"{contrast['id']}_gsea.tsv"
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
            "table": f"enrichment/{contrast['id']}_gsea.tsv",
            "figure": figure.replace(str(outdir) + "/", ""),
            "top_terms": [
                {"term": str(row["Term"]), "nes": float(row["NES"]), "fdr": float(row["FDR q-val"])}
                for _, row in frame.head(5).iterrows()
            ],
            "seconds": 0.0 if reproducible else round(time.time() - contrast_started, 2),
        })

    info = {
        "method": "gseapy.prerank",
        "gseapy_version": gseapy.__version__,
        "gmt": gmt_path.name,
        "organism": organism,
        "gene_set_label": label,
        "gene_set": gene_set_metadata,
        "n_gene_sets_in_gmt": len(gene_sets),
        "parameters": {"metric": metric, "min_size": min_size, "max_size": max_size,
                       "permutation_num": permutation_num, "seed": seed, "threads": threads,
                       "fdr_threshold": fdr, "offline": True},
        "contrasts": summaries,
        "seconds": 0.0 if reproducible else round(time.time() - started, 2),
    }
    (outdir / "enrichment.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n",
                                            encoding="utf-8")
    # T5 first-tier RNA-seq figure suite (PCA, volcano, MA, heatmaps, GSEA curves/bubble,
    # contrast overlap) + figures_manifest.json; rendered from the differential + enrichment
    # tables so every caption number matches the drawn data.
    try:
        figures = build_rnaseq_figures(differential_dir, outdir / "plots", gmt=gmt_path,
                                       enrichment_dir=outdir)
        info["figures_manifest"] = "plots/figures_manifest.json"
        info["n_figures"] = len(figures)
    except Exception as exc:  # noqa: BLE001 - figure failure must not drop the statistics
        info["figures_manifest"] = None
        info["n_figures"] = 0
        info["figures_error"] = f"{type(exc).__name__}: {exc}"
    (outdir / "enrichment.json").write_text(json.dumps(info, indent=2, ensure_ascii=False) + "\n",
                                            encoding="utf-8")
    return info


def cmd_enrichment(args) -> int:
    gmt = getattr(args, "gmt", None)
    organism = getattr(args, "organism", None)
    collection = getattr(args, "gene_set", None)
    if gmt and (organism or collection):
        raise EnrichmentError("--gmt 与 --organism/--gene-set 只能给一个：--gmt 用你指定的 GMT，"
                              "--organism + --gene-set 用登记的内置/可下载基因集")
    metadata = None
    if gmt:
        if not Path(gmt).is_file():
            raise EnrichmentError(f"找不到 GMT 文件：{gmt}")
    else:
        if not organism:
            raise EnrichmentError("请给 --gmt <本地 GMT 文件>，或 --organism mouse|human 配合 "
                                  "--gene-set hallmark|go:cc|go:mf|go:bp（默认 hallmark）")
        resolved = resolve_gene_set(collection or "hallmark", organism)
        gmt = resolved["path"]
        metadata = resolved["metadata"]
    info = run_enrichment(
        args.differential, gmt, args.out,
        min_size=getattr(args, "min_size", 10), max_size=getattr(args, "max_size", 500),
        permutation_num=getattr(args, "permutations", 1000), seed=getattr(args, "seed", 123),
        organism=organism, gene_set_metadata=metadata,
    )
    species = f"，物种 {info['organism']}" if info.get("organism") else ""
    print(f"[enrichment] gseapy {info['gseapy_version']}，GMT {info['gmt']}"
          f"（{info['n_gene_sets_in_gmt']} 个基因集{species}），离线；总耗时 {info['seconds']} 秒")
    for contrast in info["contrasts"]:
        print(f"  {contrast['id']}：排序基因 {contrast['n_ranked_genes']}，"
              f"检验 {contrast['n_gene_sets_tested']} 个基因集，"
              f"FDR < {contrast['fdr_threshold']} 的有 {contrast['n_significant']} 个")
        for term in contrast["top_terms"][:3]:
            print(f"    {term['term']}：NES {term['nes']:.2f}，FDR {term['fdr']:.3f}")
    return 0
