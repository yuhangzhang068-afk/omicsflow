#!/usr/bin/env python3
"""Regenerate the golden regression fixtures under tests/fixtures/golden/ (OP 6.1).

All inputs are synthetic (fixed seeds), no real or patient data.
Usage: .venv/bin/python scripts/make_golden.py
"""

from __future__ import annotations

import json
import shutil
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from omicsflow.amplicon import run_amplicon  # noqa: E402
from omicsflow.engine_pydeseq2 import run_differential  # noqa: E402
from omicsflow.enrichment import run_enrichment  # noqa: E402
from omicsflow.metabolomics import run_metabolomics  # noqa: E402

GOLDEN = ROOT / "tests" / "fixtures" / "golden"


def _write_json(path: Path, data: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def make_rnaseq(out: Path) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261216)
    n_genes = 40
    samples = ["S1", "S2", "S3", "S4", "S5", "S6"]
    base = rng.uniform(80, 400, n_genes)
    fold = np.ones(n_genes)
    fold[:5] = 4.0  # first five genes up in treat
    counts = np.zeros((n_genes, 6), dtype=int)
    for j in range(6):
        mu = base * (fold if j >= 3 else 1.0)
        counts[:, j] = rng.poisson(rng.gamma(shape=20.0, scale=mu / 20.0))
    frame = pd.DataFrame(counts, columns=samples)
    frame.insert(0, "feature_id", [f"G{i:03d}" for i in range(n_genes)])
    frame.to_csv(out / "counts.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": samples, "group": ["ctrl"] * 3 + ["treat"] * 3}).to_csv(
        out / "observations.tsv", sep="\t", index=False)
    (out / "contrasts.yaml").write_text(yaml.safe_dump(
        {"contrasts": [{"id": "treatment_ctrl_treat", "comparison": ["group", "ctrl", "treat"]}]}),
        encoding="utf-8")
    work = out / "_engine"
    info = run_differential(out / "counts.tsv", out / "observations.tsv", out / "contrasts.yaml",
                            work, alpha=0.1, n_cpus=1, reproducible=True)
    table = pd.read_csv(work / "differential" / "treatment_ctrl_treat.tsv", sep="\t")
    sig = table[table["padj"] < 0.1].sort_values("gene_id")
    expected = {
        "schema": "omicsflow.golden.rnaseq/1",
        "alpha": 0.1,
        "n_genes": info["n_genes"],
        "n_samples": info["n_samples"],
        "n_significant": int(len(sig)),
        "significant_gene_ids": sig["gene_id"].tolist(),
        "significant_log2fc": {r.gene_id: round(float(r.log2FoldChange), 4) for r in sig.itertuples()},
        "top_padj": round(float(table["padj"].min()), 6),
    }
    _write_json(out / "expected.json", expected)
    return expected


def make_enrichment(out: Path, rnaseq_dir: Path) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    # Build a differential dir from the golden rnaseq engine output (deterministic) or fixed table.
    work = out / "_differential"
    (work / "differential").mkdir(parents=True, exist_ok=True)
    engine = run_differential(rnaseq_dir / "counts.tsv", rnaseq_dir / "observations.tsv",
                              rnaseq_dir / "contrasts.yaml", work, alpha=0.1, n_cpus=1, reproducible=True)
    table_path = work / "differential" / "treatment_ctrl_treat.tsv"
    table = pd.read_csv(table_path, sep="\t")
    # Match the synthetic precision contract in tests/test_golden.py.
    table["stat"] = table["stat"].round(6)
    # give every gene a simple symbol g0..g39 so GMT matches
    table["gene_name"] = [f"g{i}" for i in range(len(table))]
    table.to_csv(table_path, sep="\t", index=False)
    gmt_lines = []
    for k in range(4):
        members = [f"g{i}" for i in range(k * 10, k * 10 + 10)]
        gmt_lines.append(f"SET{k}\thttp://example.invalid/set{k}\t" + "\t".join(members))
    (out / "sets.gmt").write_text("\n".join(gmt_lines) + "\n", encoding="utf-8")
    env_out = out / "_enrichment"
    info = run_enrichment(work, out / "sets.gmt", env_out, min_size=5, max_size=50,
                          permutation_num=100, seed=123, threads=1, fdr=0.25, reproducible=True)
    contrast = info["contrasts"][0]
    result_table = pd.read_csv(env_out / contrast["table"], sep="\t")
    top = result_table.sort_values("NES", ascending=False).iloc[0]
    expected = {
        "schema": "omicsflow.golden.enrichment/1",
        "n_gene_sets_in_gmt": info["n_gene_sets_in_gmt"],
        "n_ranked_genes": int(contrast["n_ranked_genes"]),
        "n_gene_sets_tested": int(contrast["n_gene_sets_tested"]),
        "n_significant": int(contrast["n_significant"]),
        "top_term": str(top["Term"]),
        "top_nes": round(float(top["NES"]), 4),
        "top_fdr": round(float(top["FDR q-val"]), 6),
        "term_order": result_table["Term"].tolist(),
    }
    _write_json(out / "expected.json", expected)
    return expected


def make_amplicon(out: Path) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261216)
    n_taxa = 20
    samples = ["A1", "A2", "A3", "A4", "B1", "B2", "B3", "B4"]
    base = rng.uniform(50, 500, n_taxa)
    counts = np.zeros((n_taxa, 8), dtype=int)
    for j in range(8):
        mu = base.copy()
        if j >= 4:
            mu[:4] *= 2.0
        counts[:, j] = rng.poisson(mu)
    frame = pd.DataFrame(counts, columns=samples)
    frame.insert(0, "feature_id", [f"ASV{i:02d}" for i in range(n_taxa)])
    frame.to_csv(out / "table.tsv", sep="\t", index=False)
    pd.DataFrame({"sample": samples, "group": ["A"] * 4 + ["B"] * 4}).to_csv(
        out / "observations.tsv", sep="\t", index=False)
    work = out / "_run"
    result = run_amplicon(out / "table.tsv", out / "observations.tsv", work,
                          group_column="group", reference="A", target="B",
                          permutations=99, seed=1, skip_da=True)
    alpha = pd.read_csv(work / "alpha_diversity.tsv", sep="\t").set_index("sample")
    perm = pd.read_csv(work / "permanova.tsv", sep="\t").set_index("distance")
    expected = {
        "schema": "omicsflow.golden.amplicon/1",
        "n_features_filtered": int(result["input"]["n_features_filtered"]),
        "alpha_sample_A1": {k: round(float(alpha.loc["A1", k]), 6) for k in ("observed", "shannon", "simpson")},
        "beta": {dist: {
            "permanova_f": round(float(perm.loc[dist, "permanova_pseudo_f"]), 6),
            "permanova_r2": round(float(perm.loc[dist, "permanova_r2"]), 6),
            "permanova_p": round(float(perm.loc[dist, "permanova_p"]), 6),
            "permdisp_f": round(float(perm.loc[dist, "permdisp_pseudo_f"]), 6),
            "permdisp_p": round(float(perm.loc[dist, "permdisp_p"]), 6),
        } for dist in perm.index},
    }
    _write_json(out / "expected.json", expected)
    return expected


def make_metabolomics(out: Path) -> dict:
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20261216)
    n_features = 15
    samples = ["A1", "A2", "A3", "A4", "B1", "B2", "B3", "B4", "QC1", "QC2", "QC3"]
    base_l2 = rng.normal(np.log2(1e5), 0.4, n_features)
    noise = rng.normal(0, 0.15, (n_features, 11))
    l2 = base_l2[:, None] + noise
    l2[:3, 4:8] += 1.0
    l2[3:6, 4:8] -= 1.0
    raw = np.power(2.0, l2) * rng.lognormal(0, 0.1, 11)[None, :]
    frame = pd.DataFrame(raw, columns=samples)
    frame.insert(0, "feature_id", [f"M{i:02d}" for i in range(n_features)])
    frame.to_csv(out / "quant.tsv", sep="\t", index=False, na_rep="")
    meta = pd.DataFrame({
        "sample": samples,
        "group": ["A"] * 4 + ["B"] * 4 + ["QC"] * 3,
        "sample_type": ["sample"] * 8 + ["QC"] * 3,
        "injection_order": list(range(1, 12)),
    })
    meta.to_csv(out / "observations.tsv", sep="\t", index=False)
    ratios = pd.DataFrame({
        "ratio_id": ["R1", "R2", "R3", "R4"],
        "numerator": ["M00", "M01", "M03", "M06"],
        "denominator": ["M03", "M04", "M00", "M07"],
    })
    ratios.to_csv(out / "ratios.tsv", sep="\t", index=False)
    pathways = pd.DataFrame({
        "feature_id": [f"M{i:02d}" for i in range(9)],
        "pathway_id": ["PW1"] * 9,
        "pathway_name": ["Golden pathway"] * 9,
    })
    pathways.to_csv(out / "pathways.tsv", sep="\t", index=False)
    work = out / "_run"
    result = run_metabolomics(out / "quant.tsv", out / "observations.tsv", work,
                              ratios_path=out / "ratios.tsv", pathways_path=out / "pathways.tsv",
                              cv_folds=4, cv_repeats=1, seed=7, alpha=0.05, make_plots=True)
    linear = pd.read_csv(work / "differential_linear.tsv", sep="\t")
    ratio = pd.read_csv(work / "differential_ratio.tsv", sep="\t")
    expected = {
        "schema": "omicsflow.golden.metabolomics/1",
        "n_features_filtered": int(result["input"]["n_features_filtered"]),
        "qc_cv_median_pct": round(float(result["qc"]["qc_cv_median_pct"]), 4),
        "linear_significant_ids": linear.loc[linear["significant"].astype(bool), "feature_id"].tolist(),
        "linear_log2fc": {r.feature_id: round(float(r.log2FC), 4) for r in linear.itertuples()},
        "ratio_significant_ids": ratio.loc[ratio["significant"].astype(bool), "ratio_id"].tolist(),
        "plsda_balanced_accuracy_mean": round(float(result["plsda"]["balanced_accuracy_mean"]), 6),
        "pathway_significant": pd.read_csv(work / "pathways.tsv", sep="\t").set_index("pathway_id")["significant"].to_dict(),
    }
    _write_json(out / "expected.json", expected)
    return expected


def main() -> int:
    if GOLDEN.exists():
        shutil.rmtree(GOLDEN)
    rnaseq = make_rnaseq(GOLDEN / "rnaseq")
    enrichment = make_enrichment(GOLDEN / "enrichment", GOLDEN / "rnaseq")
    amplicon = make_amplicon(GOLDEN / "amplicon")
    metabolomics = make_metabolomics(GOLDEN / "metabolomics")
    # remove large intermediate outputs; keep inputs and expected.json only
    for sub in ("rnaseq", "enrichment", "amplicon", "metabolomics"):
        for child in (GOLDEN / sub).iterdir():
            if child.name.startswith("_"):
                shutil.rmtree(child)
    print(json.dumps({"rnaseq": rnaseq["n_significant"], "enrichment": enrichment["top_term"],
                      "amplicon_features": amplicon["n_features_filtered"],
                      "metabolomics_linear": len(metabolomics["linear_significant_ids"])}, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
