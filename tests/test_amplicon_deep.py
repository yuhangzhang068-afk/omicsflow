"""Tests for the deep amplicon delivery (NovoMagic-style numbered levels)."""

from __future__ import annotations

import hashlib
import json
import os
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.amplicon import filter_features
from omicsflow.amplicon_deep import LEVELS, run_amplicon_deep

REPO_ROOT = Path(__file__).resolve().parent.parent
FLOORS_PATH = REPO_ROOT / "docs" / "parity" / "floors.json"
REF_SCRIPT = REPO_ROOT / "scripts" / "references" / "amplicon_deep_ref.R"
FIGURE_EXTS = {".png", ".pdf", ".svg", ".jpg", ".jpeg"}
TABLE_EXTS = {".tsv", ".csv", ".xls", ".xlsx"}


def _write_synthetic(tmpdir: Path, *, n_samples: int = 36, n_features: int = 80,
                     seed: int = 2024, with_taxonomy: bool = True,
                     with_function: bool = False) -> dict:
    rng = np.random.default_rng(seed)
    samples = [f"S{i:02d}" for i in range(n_samples)]
    half = n_samples // 2
    groups = np.array(["A"] * half + ["B"] * (n_samples - half))
    age = rng.normal(45, 10, n_samples)
    batch = np.array(["b1", "b2"] * (n_samples // 2) + (["b1"] if n_samples % 2 else []))
    z = rng.normal(0, 1, n_samples)
    base = rng.uniform(30, 1000, n_features)
    presence = rng.uniform(0.35, 0.95, n_features)
    log_mu = np.log(base)[:, None] + rng.normal(0, 0.5, (n_features, n_samples))
    mask = rng.random((n_features, n_samples)) < presence[:, None]
    # extra richness in group B (features 60..79), moderate counts to raise Shannon/observed
    rich_start = min(60, max(0, n_features - 20))
    rich_end = min(n_features, rich_start + 20)
    mask[rich_start:rich_end, :half] = False
    if rich_end > rich_start:
        n_rich = rich_end - rich_start
        mask[rich_start:rich_end, half:] = rng.random((n_rich, n_samples - half)) < 0.9
        log_mu[rich_start:rich_end, half:] = (
            np.log(1000) + rng.normal(0, 0.2, (n_rich, n_samples - half))
        )
    # planted differential features 0..9
    diff_end = min(10, n_features)
    mask[0:diff_end, :] = rng.random((diff_end, n_samples)) < 0.95
    up_end = min(5, diff_end)
    log_mu[0:up_end, half:] += np.log(50.0)
    log_mu[up_end:diff_end, :half] += np.log(50.0)
    # co-varying module 20..29
    mod_start, mod_end = (20, 30) if n_features >= 30 else (0, 0)
    if mod_end > mod_start:
        n_mod = mod_end - mod_start
        mask[mod_start:mod_end, :] = rng.random((n_mod, n_samples)) < 0.98
        log_mu[mod_start:mod_end, :] = (
            np.log(150) + 1.4 * z[None, :] + rng.normal(0, 0.15, (n_mod, n_samples))
        )
    # age-associated features 30..34
    env_start, env_end = (30, 35) if n_features >= 35 else (0, 0)
    if env_end > env_start:
        n_env = env_end - env_start
        mask[env_start:env_end, :] = rng.random((n_env, n_samples)) < 0.95
        age_z = (age - age.mean()) / age.std()
        log_mu[env_start:env_end, :] = (
            np.log(120) + 0.9 * age_z[None, :] + rng.normal(0, 0.15, (n_env, n_samples))
        )
    counts = pd.DataFrame(rng.poisson(np.exp(log_mu) * mask).astype(float),
                          index=[f"F{i:02d}" for i in range(n_features)], columns=samples)
    meta = pd.DataFrame({"sample": samples, "group": groups, "age": age, "batch": batch})
    tmpdir.mkdir(parents=True, exist_ok=True)
    table_path = tmpdir / "table.tsv"
    obs_path = tmpdir / "observations.tsv"
    out_counts = counts.copy()
    out_counts.insert(0, "feature_id", out_counts.index)
    out_counts.to_csv(table_path, sep="\t", index=False)
    meta.to_csv(obs_path, sep="\t", index=False)

    tax_path = None
    if with_taxonomy:
        phyla = ["Firmicutes", "Bacteroidetes", "Proteobacteria"]
        families = [f"Family{j}" for j in range(8)]
        genera = [f"Genus{j}" for j in range(20)]
        rows = []
        for i, fid in enumerate(counts.index):
            rows.append({
                "feature_id": fid,
                "Phylum": phyla[i % len(phyla)],
                "Family": families[i % len(families)],
                "Genus": genera[i % len(genera)],
            })
        tax_path = tmpdir / "taxonomy.tsv"
        pd.DataFrame(rows).to_csv(tax_path, sep="\t", index=False)

    func_path = None
    if with_function:
        func_ids = [f"FUNC{j}" for j in range(6)]
        rows = []
        for i, fid in enumerate(counts.index):
            row = {"feature_id": fid}
            for j, fun in enumerate(func_ids):
                row[fun] = 1.0 if i % len(func_ids) == j else 0.15
            rows.append(row)
        func_path = tmpdir / "function_table.tsv"
        pd.DataFrame(rows).to_csv(func_path, sep="\t", index=False)

    return {
        "counts": counts, "meta": meta, "table": table_path, "obs": obs_path,
        "taxonomy": tax_path, "function": func_path, "samples": samples,
        "groups": groups, "differential": [f"F{i:02d}" for i in range(min(10, n_features))],
        "module": [f"F{i:02d}" for i in range(20, min(30, n_features))],
        "env_features": [f"F{i:02d}" for i in range(30, min(35, n_features))],
    }


def _scan_dir(directory: Path) -> dict[str, int]:
    files: list[str] = []
    for dirpath, dirnames, filenames in os.walk(directory):
        dirnames.sort()
        for name in sorted(filenames):
            full = Path(dirpath) / name
            if full.is_file() or full.is_symlink():
                files.append(full.relative_to(directory).as_posix())
    figures, tables = set(), set()
    for rel in files:
        stem, ext = os.path.splitext(rel)
        ext = ext.lower()
        if ext in FIGURE_EXTS:
            figures.add(stem)
        elif ext in TABLE_EXTS:
            tables.add(stem)
    return {"files": len(files), "figures": len(figures), "tables": len(tables)}


def _md5(path: Path) -> str:
    return hashlib.md5(path.read_bytes()).hexdigest()  # noqa: S324 - integrity check only


def _r_vegan_available() -> bool:
    if not shutil.which("Rscript"):
        return False
    proc = subprocess.run(
        ["Rscript", "-e", "quit(status = as.integer(!requireNamespace('vegan', quietly = TRUE)))"],
        capture_output=True, text=True, timeout=60,
    )
    return proc.returncode == 0


class AmpliconDeepSyntheticTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = Path(tempfile.mkdtemp(prefix="amplicon_deep_test_"))
        cls.data = _write_synthetic(cls.tmp / "inputs", with_taxonomy=True, with_function=False)
        cls.pkg1 = cls.tmp / "pkg1"
        cls.pkg2 = cls.tmp / "pkg2"
        cls.manifest = run_amplicon_deep(
            cls.pkg1, cls.data["table"], cls.data["obs"],
            taxonomy=cls.data["taxonomy"], seed=123, alpha=0.05, permutations=199,
        )
        cls.manifest2 = run_amplicon_deep(
            cls.pkg2, cls.data["table"], cls.data["obs"],
            taxonomy=cls.data["taxonomy"], seed=123, alpha=0.05, permutations=199,
        )

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def test_required_levels_and_floors(self):
        for level in LEVELS:
            self.assertTrue((self.pkg1 / level).is_dir(), level)
        floors = json.loads(FLOORS_PATH.read_text(encoding="utf-8"))
        amplicon_floors = floors["amplicon"]
        # This two-group fixture has no functional input. Its baseline is
        # independent of the three-comparison full delivery target.
        thresholds = json.loads((REPO_ROOT / "tests/fixtures/amplicon_deep_counts.json").read_text())
        for required in amplicon_floors["required_levels"]:
            self.assertIn(required, LEVELS)
            self.assertGreater(_scan_dir(self.pkg1 / required)["files"], 0, required)
        totals = {"files": 0, "figures": 0, "tables": 0}
        for level in LEVELS:
            counts = _scan_dir(self.pkg1 / level)
            self.assertGreater(counts["files"], 0, level)
            for key in totals:
                totals[key] += counts[key]
            self.assertEqual(self.manifest["levels"][level]["files"], counts["files"])
            self.assertEqual(self.manifest["levels"][level]["figures"], counts["figures"])
            self.assertEqual(self.manifest["levels"][level]["tables"], counts["tables"])
        self.assertEqual(set(thresholds), set(LEVELS))
        for level, expected in thresholds.items():
            measured = _scan_dir(self.pkg1 / level)
            for key in ("files", "figures", "tables"):
                self.assertGreaterEqual(measured[key], expected[key], (level, key))
        from scripts.parity_check import evaluate
        metrics = {"files": totals["files"], "distinct_figures": totals["figures"],
                   "distinct_tables": totals["tables"]}
        scan = {"total": metrics, "by_level": self.manifest["levels"]}
        result = evaluate(scan, [], amplicon_floors, "amplicon")
        for key, value in metrics.items():
            target = amplicon_floors["floor"][key]
            self.assertEqual(result["metrics"][key]["passed"], value >= target)
            self.assertEqual(result["metrics"][key]["shortfall"], max(0, target - value))
        self.assertEqual(result["passed"], all(v >= amplicon_floors["floor"][k]
                                               for k, v in metrics.items()))
        self.assertEqual(self.manifest["family"], "amplicon_deep")
        self.assertEqual(set(self.manifest["levels"]), set(LEVELS))
        self.assertEqual(self.manifest["summary"]["totals"]["figures"], totals["figures"])
        self.assertTrue((self.pkg1 / "0.SupFile" / "amplicon_deep_manifest.json").is_file())
        stored = json.loads((self.pkg1 / "0.SupFile" / "amplicon_deep_manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(stored["family"], "amplicon_deep")

    def test_manifest_contract_and_relative_paths(self):
        manifest = self.manifest
        figure_ids, table_ids, figure_stems = set(), set(), set()
        png_md5 = set()
        for entry in manifest["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, entry)
            self.assertNotIn(entry["id"], figure_ids)
            figure_ids.add(entry["id"])
            self.assertRegex(entry["caption"], r"\d")
            self.assertTrue(entry["how_to"])
            self.assertTrue(entry["method"])
            for key in ("png", "pdf"):
                rel = entry[key]
                self.assertFalse(rel.startswith("/"))
                self.assertNotIn("\\", rel)
                self.assertNotIn(str(self.pkg1), rel)
                full = self.pkg1 / rel
                self.assertTrue(full.is_file(), rel)
                self.assertGreater(full.stat().st_size, 0)
            png_path = self.pkg1 / entry["png"]
            pdf_path = self.pkg1 / entry["pdf"]
            self.assertEqual(png_path.stem, pdf_path.stem)
            self.assertEqual(png_path.parent, pdf_path.parent)
            full_stem = f"{entry['level']}/{png_path.stem}"
            self.assertNotIn(full_stem, figure_stems)
            figure_stems.add(full_stem)
            png_md5.add(_md5(png_path))
        self.assertEqual(len(png_md5), len(manifest["figures"]), "duplicate figure PNG content")

        for entry in manifest["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, entry)
            self.assertNotIn(entry["id"], table_ids)
            table_ids.add(entry["id"])
            rel = entry["path"]
            self.assertFalse(rel.startswith("/"))
            self.assertNotIn(str(self.pkg1), rel)
            full = self.pkg1 / rel
            self.assertTrue(full.is_file(), rel)
            frame = pd.read_csv(full, sep="\t", keep_default_na=False)
            self.assertEqual(len(frame), entry["rows"], rel)
            self.assertEqual(list(frame.columns), entry["columns"], rel)
            self.assertRegex(entry["caption"], r"\d")
        raw = json.dumps(manifest, ensure_ascii=False)
        self.assertNotIn(str(self.pkg1), raw)
        self.assertNotIn(str(REPO_ROOT), raw)

    def test_tables_nonempty_and_no_nan(self):
        for entry in self.manifest["tables"]:
            full = self.pkg1 / entry["path"]
            self.assertGreater(entry["rows"], 0, entry["path"])
            text = full.read_text(encoding="utf-8")
            for token in ("\tNaN\t", "\tNaN\n", "\tnan\t", "\tinf\t"):
                self.assertNotIn(token, text, f"{entry['path']} contains {token.strip()}")
            frame = pd.read_csv(full, sep="\t", keep_default_na=False)
            self.assertNotIn("NaN", set(frame.astype(str).stack().tolist()), entry["path"])
        # per level file tally sanity: PNG+PDF pairs and tables
        self.assertGreaterEqual(self.manifest["levels"]["03.TaxonVisual"]["figures"], 10)
        self.assertGreaterEqual(self.manifest["levels"]["04.AlphaDiversity"]["tables"], 20)
        self.assertGreaterEqual(self.manifest["levels"]["05.BetaDiversity"]["figures"], 15)

    def test_known_truth_alpha_and_beta(self):
        alpha = pd.read_csv(self.pkg1 / "04.AlphaDiversity" / "tables" / "alpha_diversity.tsv", sep="\t")
        groups_a = alpha[alpha["group"] == "A"]
        groups_b = alpha[alpha["group"] == "B"]
        self.assertGreater(groups_b["observed"].mean(), groups_a["observed"].mean())
        self.assertGreater(groups_b["shannon"].mean(), groups_a["shannon"].mean())
        kruskal = pd.read_csv(self.pkg1 / "04.AlphaDiversity" / "tables" / "alpha_tests_kruskal.tsv", sep="\t")
        row_obs = kruskal[kruskal["index"] == "observed"].iloc[0]
        row_sha = kruskal[kruskal["index"] == "shannon"].iloc[0]
        self.assertLess(float(row_obs["p_value"]), 0.05)
        self.assertLess(float(row_sha["p_value"]), 0.05)
        self.assertTrue(bool(row_obs["significant"]))

        beta = pd.read_csv(self.pkg1 / "05.BetaDiversity" / "tables" / "beta_stats.tsv", sep="\t").set_index("distance")
        self.assertGreater(float(beta.loc["bray_curtis", "permanova_r2"]), 0.1)
        self.assertLessEqual(float(beta.loc["bray_curtis", "permanova_p"]), 0.05)
        self.assertTrue(bool(beta.loc["bray_curtis", "permanova_significant"]))
        self.assertLess(float(beta.loc["bray_curtis", "anosim_r"]), 1.01)
        self.assertGreater(float(beta.loc["bray_curtis", "anosim_r"]), 0.0)
        self.assertGreater(float(beta.loc["bray_curtis", "mrpp_a"]), 0.0)
        coords = pd.read_csv(self.pkg1 / "05.BetaDiversity" / "tables" / "nmds_bray_curtis_coords.tsv", sep="\t")
        self.assertEqual(len(coords), 36)
        self.assertTrue(np.isfinite(coords[["NMDS1", "NMDS2"]].to_numpy()).all())
        pcoa = pd.read_csv(self.pkg1 / "05.BetaDiversity" / "tables" / "pcoa_bray_curtis_coords.tsv", sep="\t")
        self.assertEqual(len(pcoa), 36)
        self.assertTrue(np.isfinite(pcoa[["PC1", "PC2"]].to_numpy()).all())

    def test_known_truth_da_correlation_and_env(self):
        merged = pd.read_csv(self.pkg1 / "06.StatTest" / "tables" / "da_results_all.tsv", sep="\t")
        hits = pd.read_csv(self.pkg1 / "06.StatTest" / "tables" / "da_consensus_hits.tsv", sep="\t")
        self.assertGreater(len(hits), 0)
        planted = set(self.data["differential"])
        recalled = planted & set(hits["feature_id"].astype(str))
        self.assertGreaterEqual(len(recalled), 8, f"recalled planted differential features: {sorted(recalled)}")
        up_planted = {f"F{i:02d}" for i in range(5)}
        for fid in up_planted & recalled:
            row = hits[hits["feature_id"] == fid].iloc[0]
            self.assertEqual(row["direction"], "+")
        self.assertIn("welch_clr_effect", set(merged.columns))
        self.assertIn("wilcoxon_clr_effect", set(merged.columns))
        self.assertEqual(self.manifest["summary"]["da"]["status"], "ok")

        edges = pd.read_csv(self.pkg1 / "07.CorrelationAnalysis" / "tables" / "network_edges.tsv", sep="\t")
        module = set(self.data["module"])
        module_edges = edges[edges["feature_a"].isin(module) & edges["feature_b"].isin(module)]
        self.assertGreaterEqual(len(module_edges), 10)
        nodes = pd.read_csv(self.pkg1 / "07.CorrelationAnalysis" / "tables" / "network_nodes.tsv", sep="\t")
        self.assertTrue((nodes.loc[nodes["feature_id"].isin(module), "degree"] > 0).all())

        env_age = pd.read_csv(self.pkg1 / "07.CorrelationAnalysis" / "tables" / "env_assoc_age.tsv", sep="\t")
        top_env = env_age.head(15)["feature_id"].astype(str)
        self.assertGreaterEqual(len(set(top_env) & set(self.data["env_features"])), 2)
        self.assertIn("env_assoc_batch.tsv", set(x["path"].split("/")[-1] for x in self.manifest["tables"]))

        mic = pd.read_csv(self.pkg1 / "07.CorrelationAnalysis" / "tables" / "micropita_selected_samples.tsv", sep="\t")
        self.assertEqual(mic["strategy"].nunique(), 5)
        self.assertEqual(len(mic), 5 * self.manifest["summary"]["levels_summary"]["07.CorrelationAnalysis"]["micropita"]["n_select"])
        self.assertTrue(set(mic["sample"]).issubset(set(self.data["samples"])))

    def test_degraded_function_level_and_metadata_fallbacks(self):
        self.assertEqual(self.manifest["summary"]["function_prediction"]["status"], "not_applicable")
        self.assertTrue((self.pkg1 / "08.FunctionPrediction" / "NOT_APPLICABLE.txt").is_file())
        self.assertTrue((self.pkg1 / "08.FunctionPrediction" / "readme.txt").is_file())
        self.assertEqual(self.manifest["levels"]["08.FunctionPrediction"]["figures"], 0)
        self.assertTrue((self.pkg1 / "05.BetaDiversity" / "NOT_APPLICABLE.txt").is_file())

    def test_determinism_bytes(self):
        manifest1 = (self.pkg1 / "0.SupFile" / "amplicon_deep_manifest.json").read_bytes()
        manifest2 = (self.pkg2 / "0.SupFile" / "amplicon_deep_manifest.json").read_bytes()
        self.assertEqual(manifest1, manifest2)
        for level in LEVELS:
            dir1 = self.pkg1 / level
            dir2 = self.pkg2 / level
            files1 = sorted(p.relative_to(dir1).as_posix() for p in dir1.rglob("*") if p.is_file())
            files2 = sorted(p.relative_to(dir2).as_posix() for p in dir2.rglob("*") if p.is_file())
            self.assertEqual(files1, files2, level)
            for rel in files1:
                b1 = (dir1 / rel).read_bytes()
                b2 = (dir2 / rel).read_bytes()
                self.assertEqual(b1, b2, f"{level}/{rel} differs between repeated runs")

    def test_r_reference_consistency(self):
        if not _r_vegan_available():
            self.skipTest("Rscript with vegan not available")
        counts = filter_features(self.data["counts"][self.data["samples"]])
        out = self.tmp / "r_ref"
        filtered_path = self.tmp / "filtered_counts.tsv"
        frame = counts.copy()
        frame.insert(0, "feature_id", frame.index)
        frame.to_csv(filtered_path, sep="\t", index=False)
        proc = subprocess.run(
            ["Rscript", str(REF_SCRIPT), "--table", str(filtered_path),
             "--observations", str(self.data["obs"]), "--out", str(out),
             "--seed", "123", "--permutations", "199"],
            capture_output=True, text=True, timeout=180,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr[-1000:])

        r_alpha = pd.read_csv(out / "alpha.tsv", sep="\t").set_index("sample")
        py_alpha = pd.read_csv(self.pkg1 / "04.AlphaDiversity" / "tables" / "alpha_diversity.tsv",
                               sep="\t").set_index("sample")
        for col in ("observed", "shannon", "simpson", "dominance", "invsimpson",
                    "chao1", "ace", "fisher_alpha", "pielou_e", "goods_coverage"):
            self.assertTrue(np.allclose(r_alpha[col].astype(float), py_alpha[col].astype(float),
                                        rtol=1e-4, atol=1e-5), f"alpha mismatch: {col}")

        for metric in ("bray_curtis", "jaccard", "aitchison", "hellinger", "chi_square"):
            r_dist = pd.read_csv(out / f"distance_{metric}.tsv", sep="\t", index_col=0)
            py_dist = pd.read_csv(self.pkg1 / "05.BetaDiversity" / "tables" / f"distance_{metric}.tsv",
                                  sep="\t", index_col=0)
            self.assertTrue(np.allclose(r_dist.to_numpy(dtype=float), py_dist.to_numpy(dtype=float),
                                        rtol=1e-4, atol=1e-6), f"distance mismatch: {metric}")

        r_stats = pd.read_csv(out / "stats.tsv", sep="\t").set_index("distance")
        py_stats = pd.read_csv(self.pkg1 / "05.BetaDiversity" / "tables" / "beta_stats.tsv",
                               sep="\t").set_index("distance")
        for metric in ("bray_curtis", "jaccard", "aitchison", "hellinger", "chi_square"):
            self.assertAlmostEqual(float(py_stats.loc[metric, "permanova_pseudo_f"]),
                                   float(r_stats.loc[metric, "permanova_f"]), delta=0.01)
            self.assertAlmostEqual(float(py_stats.loc[metric, "permanova_r2"]),
                                   float(r_stats.loc[metric, "permanova_r2"]), delta=0.005)
            self.assertAlmostEqual(float(py_stats.loc[metric, "anosim_r"]),
                                   float(r_stats.loc[metric, "anosim_r"]), delta=0.005)
            self.assertAlmostEqual(float(py_stats.loc[metric, "mrpp_a"]),
                                   float(r_stats.loc[metric, "mrpp_a"]), delta=0.005)
            self.assertAlmostEqual(float(py_stats.loc[metric, "mrpp_delta"]),
                                   float(r_stats.loc[metric, "mrpp_delta"]), delta=max(0.01, 0.01 * abs(float(r_stats.loc[metric, "mrpp_delta"]))))


class AmpliconDeepDegradationTest(unittest.TestCase):
    def test_no_taxonomy_no_function_degrades_honestly(self):
        tmp = Path(tempfile.mkdtemp(prefix="amplicon_deep_degrade_"))
        try:
            data = _write_synthetic(tmp / "inputs", n_samples=14, n_features=24,
                                    seed=99, with_taxonomy=False, with_function=False)
            # add a single-level metadata column to ensure graceful skip is recorded
            meta = pd.read_csv(data["obs"], sep="\t")
            meta["constant_col"] = "only_level"
            meta.to_csv(data["obs"], sep="\t", index=False)
            manifest = run_amplicon_deep(tmp / "pkg", data["table"], data["obs"],
                                         seed=5, permutations=49)
            pkg = tmp / "pkg"
            for level in LEVELS:
                self.assertTrue((pkg / level).is_dir(), level)
            self.assertTrue((pkg / "08.FunctionPrediction" / "NOT_APPLICABLE.txt").is_file())
            self.assertTrue((pkg / "08.FunctionPrediction" / "readme.txt").is_file())
            self.assertEqual(manifest["summary"]["function_prediction"]["status"], "not_applicable")
            self.assertEqual(manifest["levels"]["08.FunctionPrediction"]["figures"], 0)
            self.assertEqual(manifest["levels"]["08.FunctionPrediction"]["tables"], 0)
            self.assertFalse(manifest["summary"]["taxonomy"]["available"])
            self.assertEqual(manifest["summary"]["taxonomy"]["ranks"], ["Feature"])
            self.assertTrue((pkg / "02.FeatureAnalysis" / "readme.txt").is_file())
            self.assertIn("feature_id", (pkg / "02.FeatureAnalysis" / "readme.txt").read_text(encoding="utf-8"))
            self.assertTrue((pkg / "05.BetaDiversity" / "NOT_APPLICABLE.txt").is_file())
            # single-level metadata variable recorded as skipped rather than tested
            var_summary = pd.read_csv(pkg / "07.CorrelationAnalysis" / "tables" / "env_variable_summary.tsv", sep="\t")
            const_row = var_summary[var_summary["variable"] == "constant_col"]
            self.assertEqual(const_row["status"].iloc[0], "skipped_single_level")
            # manifest paths remain relative and 0.SupFile manifest exists
            raw = (pkg / "0.SupFile" / "amplicon_deep_manifest.json").read_text(encoding="utf-8")
            self.assertNotIn(str(pkg), raw)
            self.assertNotIn("/Users/", raw)
            self.assertIn("08.FunctionPrediction", manifest["summary"]["not_applicable"][-1])
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


class AmpliconDeepFunctionTest(unittest.TestCase):
    def test_function_table_generates_honest_outputs(self):
        tmp = Path(tempfile.mkdtemp(prefix="amplicon_deep_function_"))
        try:
            data = _write_synthetic(tmp / "inputs", n_samples=14, n_features=24,
                                    seed=77, with_taxonomy=False, with_function=True)
            manifest = run_amplicon_deep(tmp / "pkg", data["table"], data["obs"],
                                         function_table=data["function"], seed=6, permutations=49)
            pkg = tmp / "pkg"
            self.assertEqual(manifest["summary"]["function_prediction"]["status"], "ok")
            self.assertGreaterEqual(manifest["levels"]["08.FunctionPrediction"]["figures"], 8)
            self.assertGreaterEqual(manifest["levels"]["08.FunctionPrediction"]["tables"], 10)
            self.assertTrue((pkg / "08.FunctionPrediction" / "readme.txt").is_file())
            rel = pd.read_csv(pkg / "08.FunctionPrediction" / "tables" / "function_relative.tsv", sep="\t")
            sample_cols = [c for c in rel.columns if c != "function_id"]
            self.assertEqual(len(sample_cols), 14)
            col_sums = rel[sample_cols].sum(axis=0).to_numpy(dtype=float)
            self.assertTrue(np.allclose(col_sums, 1.0, atol=1e-6))
            abs_df = pd.read_csv(pkg / "08.FunctionPrediction" / "tables" / "function_absolute.tsv", sep="\t")
            self.assertEqual(abs_df.shape[0], 6)
            top10 = pd.read_csv(pkg / "08.FunctionPrediction" / "tables" / "function_top10.tsv", sep="\t")
            self.assertGreater(len(top10), 0)
            tests = pd.read_csv(pkg / "08.FunctionPrediction" / "tables" / "function_group_tests.tsv", sep="\t")
            self.assertTrue(tests["q_value"].between(0, 1).all())
            for entry in manifest["figures"]:
                if entry["level"] == "08.FunctionPrediction":
                    self.assertTrue((pkg / entry["png"]).is_file())
                    self.assertTrue((pkg / entry["pdf"]).is_file())
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


if __name__ == "__main__":
    unittest.main()
