"""Golden regression suite (OP 6.1): synthetic fixture + stored expected values per analysis.

Run by CI on every push via unittest discovery and an explicit CI step.
"""

import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from omicsflow.amplicon import run_amplicon
from omicsflow.engine_pydeseq2 import run_differential
from omicsflow.enrichment import run_enrichment
from omicsflow.metabolomics import run_metabolomics

GOLDEN = Path(__file__).resolve().parent / "fixtures" / "golden"


def _expected(name: str) -> dict:
    return json.loads((GOLDEN / name / "expected.json").read_text(encoding="utf-8"))


class GoldenRegressionTest(unittest.TestCase):
    def test_rnaseq_golden(self):
        exp = _expected("rnaseq")
        fixture = GOLDEN / "rnaseq"
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "engine"
            info = run_differential(fixture / "counts.tsv", fixture / "observations.tsv",
                                    fixture / "contrasts.yaml", out, alpha=exp["alpha"],
                                    n_cpus=1, reproducible=True)
            self.assertEqual(info["n_genes"], exp["n_genes"])
            self.assertEqual(info["n_samples"], exp["n_samples"])
            table = pd.read_csv(out / "differential" / "treatment_ctrl_treat.tsv", sep="\t")
            sig = table[table["padj"] < exp["alpha"]].sort_values("gene_id")
            self.assertEqual(sig["gene_id"].tolist(), exp["significant_gene_ids"])
            got = {r.gene_id: float(r.log2FoldChange) for r in sig.itertuples()}
            for gid, value in exp["significant_log2fc"].items():
                self.assertAlmostEqual(got[gid], value, delta=5e-4)

    def test_enrichment_golden(self):
        exp = _expected("enrichment")
        fixture = GOLDEN / "enrichment"
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            diff_dir = tmp_path / "differential"
            run_differential(GOLDEN / "rnaseq" / "counts.tsv", GOLDEN / "rnaseq" / "observations.tsv",
                             GOLDEN / "rnaseq" / "contrasts.yaml", diff_dir,
                             alpha=0.1, n_cpus=1, reproducible=True)
            tpath = diff_dir / "differential" / "treatment_ctrl_treat.tsv"
            table = pd.read_csv(tpath, sep="\t")
            # Stabilise the synthetic Wald input across BLAS implementations.
            # Rounding to 12 versus 10 decimals reproduced both observed FDRs.
            order = table["stat"].sort_values(ascending=False).index
            table["stat"] = table["stat"].round(6)
            self.assertTrue(table["stat"].is_unique)
            self.assertTrue(order.equals(table["stat"].sort_values(ascending=False).index))
            table["gene_name"] = [f"g{i}" for i in range(len(table))]
            table.to_csv(tpath, sep="\t", index=False)
            out = tmp_path / "enrichment"
            info = run_enrichment(diff_dir, fixture / "sets.gmt", out, min_size=5, max_size=50,
                                  permutation_num=100, seed=123, threads=1, fdr=0.25, reproducible=True)
            contrast = info["contrasts"][0]
            self.assertEqual(info["n_gene_sets_in_gmt"], exp["n_gene_sets_in_gmt"])
            self.assertEqual(int(contrast["n_ranked_genes"]), exp["n_ranked_genes"])
            self.assertEqual(int(contrast["n_gene_sets_tested"]), exp["n_gene_sets_tested"])
            self.assertEqual(int(contrast["n_significant"]), exp["n_significant"])
            result_table = pd.read_csv(out / contrast["table"], sep="\t")
            self.assertEqual(result_table["Term"].tolist(), exp["term_order"])
            top = result_table.sort_values("NES", ascending=False).iloc[0]
            self.assertEqual(str(top["Term"]), exp["top_term"])
            self.assertAlmostEqual(float(top["NES"]), exp["top_nes"], delta=5e-4)
            self.assertAlmostEqual(float(top["FDR q-val"]), exp["top_fdr"], delta=5e-4)

    def test_amplicon_golden(self):
        exp = _expected("amplicon")
        fixture = GOLDEN / "amplicon"
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "amplicon"
            result = run_amplicon(fixture / "table.tsv", fixture / "observations.tsv", out,
                                  group_column="group", reference="A", target="B",
                                  permutations=99, seed=1, skip_da=True)
            self.assertEqual(result["input"]["n_features_filtered"], exp["n_features_filtered"])
            alpha = pd.read_csv(out / "alpha_diversity.tsv", sep="\t").set_index("sample")
            for k, v in exp["alpha_sample_A1"].items():
                self.assertAlmostEqual(float(alpha.loc["A1", k]), v, delta=1e-4)
            perm = pd.read_csv(out / "permanova.tsv", sep="\t").set_index("distance")
            for dist, values in exp["beta"].items():
                self.assertAlmostEqual(float(perm.loc[dist, "permanova_pseudo_f"]), values["permanova_f"], delta=2e-4)
                self.assertAlmostEqual(float(perm.loc[dist, "permanova_r2"]), values["permanova_r2"], delta=2e-4)
                self.assertAlmostEqual(float(perm.loc[dist, "permanova_p"]), values["permanova_p"], delta=1e-6)
                self.assertAlmostEqual(float(perm.loc[dist, "permdisp_pseudo_f"]), values["permdisp_f"], delta=2e-4)
                self.assertAlmostEqual(float(perm.loc[dist, "permdisp_p"]), values["permdisp_p"], delta=1e-6)

    def test_metabolomics_golden(self):
        exp = _expected("metabolomics")
        fixture = GOLDEN / "metabolomics"
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "metabolomics"
            result = run_metabolomics(fixture / "quant.tsv", fixture / "observations.tsv", out,
                                      ratios_path=fixture / "ratios.tsv",
                                      pathways_path=fixture / "pathways.tsv",
                                      cv_folds=4, cv_repeats=1, seed=7, alpha=0.05, make_plots=True)
            self.assertEqual(result["input"]["n_features_filtered"], exp["n_features_filtered"])
            self.assertAlmostEqual(float(result["qc"]["qc_cv_median_pct"]), exp["qc_cv_median_pct"], delta=1e-3)
            linear = pd.read_csv(out / "differential_linear.tsv", sep="\t")
            self.assertEqual(linear.loc[linear["significant"].astype(bool), "feature_id"].tolist(),
                             exp["linear_significant_ids"])
            got = {r.feature_id: float(r.log2FC) for r in linear.itertuples()}
            for fid, value in exp["linear_log2fc"].items():
                self.assertAlmostEqual(got[fid], value, delta=5e-4)
            ratio = pd.read_csv(out / "differential_ratio.tsv", sep="\t")
            self.assertEqual(ratio.loc[ratio["significant"].astype(bool), "ratio_id"].tolist(),
                             exp["ratio_significant_ids"])
            self.assertAlmostEqual(float(result["plsda"]["balanced_accuracy_mean"]),
                                   exp["plsda_balanced_accuracy_mean"], delta=1e-6)
            pathways = pd.read_csv(out / "pathways.tsv", sep="\t").set_index("pathway_id")
            for pid, value in exp["pathway_significant"].items():
                self.assertEqual(bool(pathways.loc[pid, "significant"]), bool(value))


if __name__ == "__main__":
    unittest.main()
