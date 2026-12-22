"""Tests for omicsflow.multiomics_deep (V2 Epic G).

Covers:
* gene-level omt mode on synthetic data with known truth + independent R base reference
  (Hallmark per-set regression, direction concordance, hypergeometric ORA, ssGSEA/GSVA),
  floor counts (>=50 figures, >=35 tables, >=100 files), relative manifest paths,
  byte-identical repeat runs;
* generic sample-level multi-omics mode on synthetic 4-view data with planted shared
  factor/group/cross-view modules/view-specific signal, validating CCA, MOFA-style factor
  recovery, DIABLO/PLS-DA AUC, consensus clustering ARI, WGCNA module-trait association,
  pathway/GSVA mapping, R base + optional mixOmics reference, floor and determinism;
* honest degradation for empty packages/views, disjoint samples, single view / no labels.
"""

from __future__ import annotations

import hashlib
import json
import re
import shutil
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.multiomics_deep import run_multiomics_deep

REPO_ROOT = Path(__file__).resolve().parents[1]
HALLMARK_GMT = REPO_ROOT / "omicsflow" / "datasets" / "h.all.v2023.2.Hs.symbols.gmt"
RSCRIPT = shutil.which("Rscript")
BAD_TOKEN_RE = re.compile(r"(?i)(?:^|\t)(nan|inf|-inf)(?:\t|$)")


def _hallmark_sets() -> dict[str, list[str]]:
    sets: dict[str, list[str]] = {}
    for line in HALLMARK_GMT.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3:
            sets[parts[0]] = [g for g in parts[2:] if g]
    return sets


def _file_hashes(root: Path) -> dict[str, str]:
    return {
        p.relative_to(root).as_posix(): hashlib.md5(p.read_bytes()).hexdigest()
        for p in sorted(root.rglob("*")) if p.is_file()
    }


def _check_manifest_deliverables(tc: unittest.TestCase, package: Path, manifest: dict,
                                 *, min_figures: int, min_tables: int, min_files: int) -> None:
    tc.assertEqual(manifest["family"], "multiomics_deep")
    tc.assertIn(manifest["mode"], ("gene_level_concordance", "sample_level_multiomics"))
    raw_manifest = json.dumps(manifest, ensure_ascii=False)
    tc.assertNotIn(str(package.resolve()), raw_manifest)
    tc.assertNotIn(str(REPO_ROOT), raw_manifest)
    tc.assertIn("summary", manifest)
    tc.assertGreaterEqual(len(manifest["figures"]), min_figures)
    tc.assertGreaterEqual(len(manifest["tables"]), min_tables)
    manifest_path = package / "0.SupFile" / "multiomics_deep_manifest.json"
    tc.assertTrue(manifest_path.is_file())
    tc.assertEqual(json.loads(manifest_path.read_text(encoding="utf-8"))["family"], "multiomics_deep")
    # figures
    fig_stems = set()
    fig_ids = set()
    for entry in manifest["figures"]:
        for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
            tc.assertIn(key, entry)
        tc.assertNotIn(entry["id"], fig_ids)
        fig_ids.add(entry["id"])
        for key in ("png", "pdf"):
            rel = entry[key]
            tc.assertFalse(Path(rel).is_absolute(), rel)
            tc.assertNotIn("\\", rel)
            tc.assertTrue((package / rel).is_file(), rel)
        png = Path(entry["png"])
        pdf = Path(entry["pdf"])
        tc.assertEqual(png.with_suffix("").as_posix(), pdf.with_suffix("").as_posix())
        tc.assertEqual(png.suffix.lower(), ".png")
        tc.assertEqual(pdf.suffix.lower(), ".pdf")
        fig_stems.add(png.with_suffix("").as_posix())
    tc.assertEqual(len(fig_stems), len(manifest["figures"]))
    # PNGs should be distinct files (no copied/renamed duplicates)
    png_hashes: dict[str, list[str]] = {}
    for entry in manifest["figures"]:
        p = package / entry["png"]
        digest = hashlib.md5(p.read_bytes()).hexdigest()
        png_hashes.setdefault(digest, []).append(entry["png"])
    tc.assertEqual(sum(1 for v in png_hashes.values() if len(v) > 1), 0)
    # tables
    table_ids = set()
    for entry in manifest["tables"]:
        for key in ("id", "path", "title", "caption", "rows", "columns"):
            tc.assertIn(key, entry)
        tc.assertNotIn(entry["id"], table_ids)
        table_ids.add(entry["id"])
        rel = entry["path"]
        tc.assertFalse(Path(rel).is_absolute(), rel)
        p = package / rel
        tc.assertTrue(p.is_file(), rel)
        tc.assertGreater(int(entry["rows"]), 0, rel)
        tc.assertGreaterEqual(len(entry["columns"]), 1, rel)
        text = p.read_text(encoding="utf-8", errors="replace")
        lines = text.strip().splitlines()
        tc.assertGreaterEqual(len(lines), 2, f"empty table {rel}")
        tc.assertIsNone(BAD_TOKEN_RE.search(text), f"NaN/Inf token in {rel}")
    # package-level counts/floor/size
    files = [p for p in package.rglob("*") if p.is_file()]
    all_stems = {p.with_suffix("").relative_to(package).as_posix()
                 for p in files if p.suffix.lower() in (".png", ".pdf")}
    n_tables = sum(1 for p in files if p.suffix.lower() in (".tsv", ".csv"))
    tc.assertGreaterEqual(len(files), min_files)
    tc.assertGreaterEqual(len(all_stems), min_figures)
    tc.assertGreaterEqual(n_tables, min_tables)
    total_mb = sum(p.stat().st_size for p in files) / 1e6
    tc.assertLess(total_mb, 40.0, f"delivery volume too large: {total_mb:.1f} MB")
    # no absolute local paths in any generated text deliverable
    pkg_resolved = str(package.resolve())
    repo_resolved = str(REPO_ROOT.resolve())
    for p in files:
        if p.suffix.lower() not in (".json", ".md", ".tsv", ".csv", ".txt"):
            continue
        text = p.read_text(encoding="utf-8", errors="replace")
        tc.assertNotIn(pkg_resolved, text, p.relative_to(package).as_posix())
        tc.assertNotIn(repo_resolved, text, p.relative_to(package).as_posix())
        tc.assertNotIn("/" + "Users" + "/", text, p.relative_to(package).as_posix())
    # summary files
    tc.assertTrue((package / "0.SupFile" / "multiomics_deep_summary.json").is_file())
    tc.assertTrue((package / "0.SupFile" / "multiomics_deep_summary.md").is_file())
    for key in ("schema", "family", "mode", "status", "params", "counts", "key_metrics",
                "reference", "not_applicable", "warnings", "limitations", "outputs"):
        tc.assertIn(key, manifest["summary"])


def _write_gene_package(package: Path, scores_df: pd.DataFrame) -> None:
    inp = package / "0.SupFile" / "inputs"
    inp.mkdir(parents=True, exist_ok=True)
    scores_df.to_csv(inp / "gene_scores.csv", index=False)


def _make_gene_scores(seed: int = 2024) -> tuple[pd.DataFrame, dict]:
    sets = _hallmark_sets()
    ids = list(sets.keys())
    disjoint = None
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            for k in range(j + 1, len(ids)):
                a, b, c = set(sets[ids[i]]), set(sets[ids[j]]), set(sets[ids[k]])
                if (not (a & b)) and (not (a & c)) and (not (b & c)) and min(len(a), len(b), len(c)) >= 5:
                    disjoint = (ids[i], ids[j], ids[k])
                    break
            if disjoint:
                break
        if disjoint:
            break
    assert disjoint is not None
    set_a, set_b, set_c = disjoint
    rng = np.random.default_rng(seed)
    genes: list[str] = []
    seen: set[str] = set()
    set_genes: dict[str, list[str]] = {}
    for sid in ids:
        picked: list[str] = []
        for g in sets[sid]:
            if g not in seen:
                picked.append(g)
                seen.add(g)
            if len(picked) >= 8:
                break
        if len(picked) < 8:
            for g in sets[sid]:
                if g not in picked:
                    picked.append(g)
                if len(picked) >= 8:
                    break
        set_genes[sid] = picked
        genes.extend(picked)
    genes = list(dict.fromkeys(genes))
    gidx = {g: i for i, g in enumerate(genes)}
    x = rng.normal(size=len(genes))
    y = 0.55 * x + rng.normal(scale=0.85, size=len(genes))
    # set A: positive concordant, first 5 genes strongly positive (top concordant + ORA)
    for idx_g, g in enumerate(set_genes[set_a]):
        if idx_g < 5:
            x[gidx[g]] = 3.2 + 0.2 * rng.normal()
            y[gidx[g]] = 0.9 * x[gidx[g]] + 0.06 * rng.normal()
        else:
            x[gidx[g]] = 0.8 + 0.15 * rng.normal()
            y[gidx[g]] = 0.88 * x[gidx[g]] + 0.06 * rng.normal()
    # set B: discordant (x negative, y positive), all opposite direction
    for g in set_genes[set_b]:
        x[gidx[g]] = -1.2 + 0.2 * rng.normal()
        y[gidx[g]] = -0.85 * x[gidx[g]] + 0.06 * rng.normal()
    # set C: strong up ORA target (top up genes)
    for g in set_genes[set_c]:
        x[gidx[g]] = 5.0 + 0.2 * rng.normal()
        y[gidx[g]] = 0.92 * x[gidx[g]] + 0.06 * rng.normal()
    scores = pd.DataFrame({"sym": genes, "z_rnaseq": x, "score_array": y})
    info = {"set_a": set_a, "set_b": set_b, "set_c": set_c, "set_genes": set_genes,
            "genes": genes, "scores": scores}
    return scores, info


def _make_sample_dataset(tmpdir: Path, seed: int = 11) -> tuple[dict, pd.DataFrame, dict]:
    sets = _hallmark_sets()
    set_lines = [(sid, sets[sid]) for sid in list(sets.keys())[:25]]
    genes: list[str] = []
    seen: set[str] = set()
    used_sets: list[str] = []
    for sid, glist in set_lines:
        picked: list[str] = []
        for g in glist:
            if g not in seen:
                picked.append(g)
                seen.add(g)
            if len(picked) >= 5:
                break
        if len(picked) == 5:
            genes.extend(picked)
            used_sets.append(sid)
        if len(used_sets) >= 12:
            break
    genes = list(dict.fromkeys(genes))[:60]
    assert len(genes) == 60

    rng = np.random.default_rng(seed)
    n = 48
    samples = [f"S{i:03d}" for i in range(n)]
    groups = np.array(["ctrl"] * (n // 2) + ["case"] * (n - n // 2))
    g = np.where(groups == "case", 1.0, -1.0)
    g = (g - g.mean()) / g.std(ddof=1)
    lat = rng.normal(size=n)
    lat = lat - (lat @ g / n) * g
    lat = (lat - lat.mean()) / lat.std(ddof=1)
    mod_f = 0.7 * lat + 0.7 * rng.normal(size=n)
    mod_f = (mod_f - mod_f.mean()) / mod_f.std(ddof=1)
    score_trait = g + 0.4 * rng.normal(size=n)
    score_trait = (score_trait - score_trait.mean()) / score_trait.std(ddof=1)

    def mk_view(p: int, names: list[str], *, anti: bool = False) -> pd.DataFrame:
        X = rng.normal(0, 0.55, (p, n))
        n_g = min(10, p)
        X[:n_g] += 1.7 * g
        i1 = n_g
        i2 = min(p, i1 + 6)
        X[i1:i2] += 1.35 * lat
        i3 = i2
        i4 = min(p, i3 + 6)
        X[i3:i4] += 1.2 * mod_f
        i5 = i4
        i6 = min(p, i5 + 6)
        X[i5:i6] += 1.1 * rng.normal(size=n)
        if anti and p >= 34:
            X[30:34] -= 1.5 * g
        return pd.DataFrame(X, index=names, columns=samples)

    views: dict[str, object] = {}
    views["transcript"] = mk_view(60, genes)  # DataFrame feature x sample
    prot_df = mk_view(60, genes)
    prot_path = tmpdir / "protein.tsv"
    prot_out = prot_df.T.copy()  # sample x feature flat file
    prot_out.insert(0, "sample", prot_out.index.astype(str))
    prot_out.to_csv(prot_path, sep="\t", index=False)
    views["protein"] = prot_path
    met_df = mk_view(40, [f"M{i:03d}" for i in range(40)], anti=True)
    views["metabolite"] = met_df.T.copy()  # DataFrame sample x feature
    micro_df = mk_view(35, [f"T{i:03d}" for i in range(35)])
    micro_path = tmpdir / "microbiome.tsv"
    micro_out = micro_df.copy()
    micro_out.insert(0, "feature", micro_out.index.astype(str))
    micro_out.to_csv(micro_path, sep="\t", index=False)
    views["microbiome"] = micro_path
    labels = pd.DataFrame({"sample": samples, "group": groups, "score": score_trait})
    truth = {
        "samples": samples, "groups": groups, "g": g, "lat": lat, "mod_f": mod_f,
        "group_genes": set(genes[:10]), "latent_genes": set(genes[10:16]),
        "anti_features": {f"M{i:03d}" for i in range(30, 34)},
        "genes": genes, "used_sets": used_sets,
    }
    return views, labels, truth


class TestGeneLevelDeep(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.tmp = Path(tempfile.mkdtemp(prefix="multiomics_deep_test_gene_"))
        cls.scores, cls.info = _make_gene_scores()
        cls.pkg = cls.tmp / "pkg1"
        _write_gene_package(cls.pkg, cls.scores)
        cls.manifest = run_multiomics_deep(cls.pkg, seed=123, alpha=0.05, top_n=20)

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _table(self, name: str) -> pd.DataFrame:
        return pd.read_csv(self.pkg / "5.Enrichment" / "deep" / "tables" / name, sep="\t")

    def test_gene_mode_floor_and_deliverables(self) -> None:
        self.assertEqual(self.manifest["mode"], "gene_level_concordance")
        self.assertEqual(self.manifest["summary"]["status"], "ok")
        _check_manifest_deliverables(self, self.pkg, self.manifest,
                                     min_figures=50, min_tables=35, min_files=100)
        # all 50 Hallmark sets must have a distinct regression figure and a table
        fig_names = [Path(f["png"]).stem for f in self.manifest["figures"]]
        set_names = [t for t in fig_names if t.startswith("HALLMARK_")]
        self.assertEqual(len(set_names), 50)
        self.assertEqual(len(set(set_names)), 50)
        table_paths = [t["path"] for t in self.manifest["tables"]]
        set_tables = [p for p in table_paths if "/hallmark_sets/" in p]
        self.assertEqual(len(set_tables), 50)
        self.assertIn("sample_level_methods_status.tsv", " ".join(table_paths))

    def test_gene_mode_known_truth_and_reference(self) -> None:
        info = self.info
        hallmark = self._table("hallmark_set_concordance.tsv").set_index("set_id")
        a, b, c = info["set_a"], info["set_b"], info["set_c"]
        # set A positive concordant
        self.assertGreater(float(hallmark.loc[a, "pearson_r"]), 0.7)
        self.assertGreater(float(hallmark.loc[a, "spearman_rho"]), 0.5)
        self.assertGreater(float(hallmark.loc[a, "prop_direction_concordant"]), 0.7)
        # set B opposite direction
        self.assertLess(float(hallmark.loc[b, "pearson_r"]), -0.7)
        self.assertLess(float(hallmark.loc[b, "prop_direction_concordant"]), 0.2)
        # set C strongly positive
        self.assertGreater(float(hallmark.loc[c, "pearson_r"]), 0.9)
        self.assertGreater(float(hallmark.loc[c, "prop_direction_concordant"]), 0.9)
        # top concordant / discordant gene tables reflect planted genes
        top_conc = pd.read_csv(self.pkg / "4.Differential" / "deep" / "tables" / "top_concordant_genes.tsv", sep="\t")
        top_disc = pd.read_csv(self.pkg / "4.Differential" / "deep" / "tables" / "top_discordant_genes.tsv", sep="\t")
        self.assertGreaterEqual(len(set(top_conc["sym"]) & set(info["set_genes"][a])), 1)
        self.assertGreaterEqual(len(set(top_disc["sym"]) & set(info["set_genes"][b])), 4)
        # known enrichment: set C is strongly enriched among top up genes
        ora = self._table("pathway_ora_z_rnaseq.tsv").set_index("set_id")
        self.assertGreaterEqual(float(ora.loc[c, "overlap_up"]), 6)
        self.assertGreater(float(ora.loc[c, "fold_up"]), 4.0)
        self.assertLess(float(ora.loc[c, "q_value_up"]), 0.05)
        self.assertGreaterEqual(len(ora), 50)
        # global consistency sanity
        km = self.manifest["summary"]["key_metrics"]
        self.assertGreater(float(km["pearson"]), 0.3)
        self.assertGreater(int(km["n_direction_concordant_sets"]), 20)
        # R base reference comparison
        if RSCRIPT and (REPO_ROOT / "scripts" / "references" / "multiomics_deep_ref.R").is_file():
            ref = self.manifest["summary"]["reference"]
            self.assertEqual(ref["status"], "ok", ref.get("reason"))
            self.assertGreaterEqual(ref.get("n_metrics", 0), 10)
            for name, diff in ref["max_abs_diffs"].items():
                if diff is None:
                    continue
                self.assertLess(float(diff), 1e-8, name)
            self.assertTrue((self.pkg / "4.Differential" / "deep" / "tables" / "reference_gene_comparison.tsv").is_file())
        else:
            self.assertIn(self.manifest["summary"]["reference"]["status"], ("r_not_available", "skipped"))

    def test_gene_mode_determinism(self) -> None:
        pkg2 = self.tmp / "pkg2"
        _write_gene_package(pkg2, self.scores)
        manifest2 = run_multiomics_deep(pkg2, seed=123, alpha=0.05, top_n=20)
        self.assertEqual(self.manifest["summary"]["mode"], manifest2["summary"]["mode"])
        h1 = _file_hashes(self.pkg)
        h2 = _file_hashes(pkg2)
        self.assertEqual(set(h1), set(h2))
        diffs = [k for k in h1 if h1[k] != h2[k]]
        self.assertEqual(diffs, [])
        # explicitly verify manifest, tables and PDFs are byte identical
        for rel in list(h1.keys()):
            if rel.endswith(".pdf") or rel.endswith(".tsv") or rel.endswith("manifest.json"):
                self.assertEqual(h1[rel], h2[rel], rel)


class TestSampleLevelDeep(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.tmp = Path(tempfile.mkdtemp(prefix="multiomics_deep_test_sample_"))
        data_dir = cls.tmp / "data"
        data_dir.mkdir()
        cls.views, cls.labels, cls.truth = _make_sample_dataset(data_dir, seed=11)
        cls.pkg = cls.tmp / "pkg1"
        cls.manifest = run_multiomics_deep(cls.pkg, views=cls.views, labels=cls.labels,
                                           seed=7, alpha=0.05, top_n=20)

    @classmethod
    def tearDownClass(cls) -> None:
        shutil.rmtree(cls.tmp, ignore_errors=True)

    def _table(self, rel: str) -> pd.DataFrame:
        return pd.read_csv(self.pkg / "4.Differential" / "deep" / "tables" / rel, sep="\t")

    def _enrich(self, name: str) -> pd.DataFrame:
        return pd.read_csv(self.pkg / "5.Enrichment" / "deep" / "tables" / name, sep="\t")

    def test_sample_floor_deliverables_and_manifest(self) -> None:
        self.assertEqual(self.manifest["mode"], "sample_level_multiomics")
        self.assertEqual(self.manifest["summary"]["status"], "ok")
        _check_manifest_deliverables(self, self.pkg, self.manifest,
                                     min_figures=40, min_tables=25, min_files=80)
        qc = self._table("view_qc_summary.tsv")
        self.assertEqual(set(qc["view"]), {"transcript", "protein", "metabolite", "microbiome"})
        self.assertTrue((qc["status"] == "ok").all())
        orient = dict(zip(qc["view"], qc["orientation_detected"]))
        self.assertEqual(orient["transcript"], "feature_x_sample")
        self.assertEqual(orient["protein"], "sample_x_feature")
        self.assertEqual(orient["metabolite"], "sample_x_feature")
        self.assertEqual(orient["microbiome"], "feature_x_sample")
        self.assertEqual(int(self.manifest["summary"]["counts"]["n_samples_common"]), 48)

    def test_sample_known_truth(self) -> None:
        km = self.manifest["summary"]["key_metrics"]
        truth = self.truth
        # DIABLO / PLS-DA group discrimination AUC
        self.assertGreater(float(km["diablo"]["auc_oof"]), 0.85)
        self.assertGreater(float(km["diablo"]["balanced_accuracy"]), 0.8)
        # Consensus clustering recovers planted groups
        self.assertGreater(float(km["consensus"]["ari_labels"]), 0.8)
        self.assertGreater(float(km["consensus"]["nmi_labels"]), 0.8)
        self.assertEqual(int(km["consensus"]["best_k"]), 2)
        self.assertGreater(float(km["consensus"]["stability_mean_ari"]), 0.6)
        # WGCNA module-trait association with planted group/trait
        self.assertGreater(float(km["wgcna"]["max_abs_module_trait_r"]), 0.75)
        assoc = self._table("wgcna_module_trait_association.tsv")
        self.assertGreater(float(assoc["r"].abs().max()), 0.75)
        mod_sum = self._table("wgcna_module_summary.tsv")
        cross_mod = mod_sum[(mod_sum["n_views"] >= 2) & (mod_sum["n_features"] >= 4)]
        self.assertGreaterEqual(len(cross_mod), 1)
        # MOFA-style factor recovery of planted group/shared/module factors
        scores = self._table("mofa_factor_scores.tsv")
        fcols = [c for c in scores.columns if re.fullmatch(r"F\d+", str(c))]
        self.assertGreaterEqual(len(fcols), 2)
        self.assertGreater(float(km["mofa"]["top_variance_explained_pct"]), 10.0)
        for key in ("g", "lat", "mod_f"):
            best = max(abs(float(np.corrcoef(scores[c], truth[key])[0, 1])) for c in fcols)
            self.assertGreater(best, 0.75, key)
        # CCA high canonical correlation from shared factors
        cca = self._table("cca_correlations.tsv")
        first = cca[cca["component"] == 1]
        tp = first[(first["view_a"] == "transcript") & (first["view_b"] == "protein")]
        self.assertGreater(float(tp["canonical_correlation"].iloc[0]), 0.5)
        self.assertGreater(float(first["canonical_correlation"].min()), 0.5)
        # Cross-view correlation direction: positive planted group module, negative planted anti module
        tp_pairs = self._table("cross_view_corr_top_transcript__vs__protein.tsv")
        self.assertGreater(float(tp_pairs["pearson_r"].max()), 0.5)
        tm_pairs = self._table("cross_view_corr_top_transcript__vs__metabolite.tsv")
        self.assertLess(float(tm_pairs["pearson_r"].min()), -0.4)
        planted = tp_pairs[
            tp_pairs["feature_a"].isin(truth["group_genes"]) & tp_pairs["feature_b"].isin(truth["group_genes"])
        ]
        self.assertGreaterEqual(len(planted), 1)
        self.assertTrue((planted["pearson_r"] > 0.3).all())
        # Differential interaction network uses planted labels/directions
        edges = self._table("interaction_network_edges.tsv")
        self.assertGreater(len(edges), 0)
        self.assertGreater(float(edges["pearson_r"].abs().max()), 0.3)
        self.assertTrue(set(edges["direction_pattern"]).issubset({"same", "opposite"}))
        # Pathway mapping / common pathways / GSVA
        cov = self._table("pathway_mapping_coverage.tsv").set_index("view")
        self.assertEqual(cov.loc["transcript", "status"], "ok")
        self.assertEqual(cov.loc["protein", "status"], "ok")
        self.assertEqual(cov.loc["metabolite", "status"], "insufficient_mapping")
        self.assertEqual(cov.loc["microbiome", "status"], "insufficient_mapping")
        common = self._enrich("common_pathways.tsv")
        self.assertGreaterEqual(len(common), 10)
        self.assertEqual(int(km["pathway"]["n_mappable_views"]), 2)
        gsva = self._enrich("cross_omics_pathway_scores.tsv")
        self.assertGreater(len(gsva), 0)
        conc = self._enrich("cross_omics_pathway_concordance.tsv")
        self.assertGreater(len(conc), 0)
        self.assertGreater(float(km["gsva"]["first_pair_mean_gsva_correlation"]), 0.2)
        # Reference comparison against independent base R (+ optional mixOmics)
        ref = self.manifest["summary"]["reference"]
        if RSCRIPT and (REPO_ROOT / "scripts" / "references" / "multiomics_deep_ref.R").is_file():
            self.assertEqual(ref["status"], "ok", ref.get("reason"))
            diffs = ref["max_abs_diffs"]
            for key in ("pca_variance_pct_max_abs_diff", "cca_correlation_max_abs_diff",
                        "joint_svd_singular_max_abs_diff", "joint_svd_variance_max_abs_diff",
                        "corr_pearson_max_abs_diff", "corr_spearman_max_abs_diff",
                        "wgcna_module_trait_r_max_abs_diff", "wgcna_module_trait_p_max_abs_diff"):
                self.assertIn(key, diffs)
                self.assertLess(float(diffs[key]), 1e-6, key)
            self.assertTrue((self.pkg / "4.Differential" / "deep" / "tables" / "reference_sample_comparison.tsv").is_file())
            if ref.get("mixomics_status") == "ok":
                self.assertTrue((self.pkg / "0.SupFile" / "multiomics_deep_reference" / "sample" /
                                 "mixomics_diablo_selected.tsv").is_file())
                mth = self._table("diablo_method_status.tsv")
                self.assertEqual(str(mth.iloc[0]["r_mixomics_status"]), "ok")
            else:
                self.assertIn(ref.get("mixomics_status"), ("not_available", "error", "not_run"))
        else:
            self.assertIn(ref["status"], ("r_not_available", "skipped"))

    def test_sample_determinism(self) -> None:
        pkg2 = self.tmp / "pkg2"
        manifest2 = run_multiomics_deep(pkg2, views=self.views, labels=self.labels,
                                        seed=7, alpha=0.05, top_n=20)
        self.assertEqual(self.manifest["summary"]["status"], manifest2["summary"]["status"])
        h1 = _file_hashes(self.pkg)
        h2 = _file_hashes(pkg2)
        self.assertEqual(set(h1), set(h2))
        diffs = [k for k in h1 if h1[k] != h2[k]]
        self.assertEqual(diffs, [])
        for rel in list(h1.keys()):
            if rel.endswith(".pdf") or rel.endswith(".tsv") or rel.endswith("manifest.json"):
                self.assertEqual(h1[rel], h2[rel], rel)


class TestDegraded(unittest.TestCase):
    def test_empty_package_degrades_honestly(self) -> None:
        with tempfile.TemporaryDirectory(prefix="multiomics_deep_empty_") as td:
            pkg = Path(td)
            manifest = run_multiomics_deep(pkg, seed=1)
            self.assertEqual(manifest["family"], "multiomics_deep")
            self.assertEqual(manifest["mode"], "sample_level_multiomics")
            self.assertEqual(manifest["summary"]["status"], "degraded")
            self.assertEqual(manifest["figures"], [])
            self.assertEqual(manifest["tables"], [])
            self.assertTrue((pkg / "0.SupFile" / "multiomics_deep_manifest.json").is_file())
            raw = (pkg / "0.SupFile" / "multiomics_deep_manifest.json").read_text(encoding="utf-8")
            self.assertNotIn(str(pkg.resolve()), raw)

    def test_empty_dataframe_view_degrades(self) -> None:
        with tempfile.TemporaryDirectory(prefix="multiomics_deep_emptyview_") as td:
            pkg = Path(td)
            manifest = run_multiomics_deep(pkg, views={"transcript": pd.DataFrame()}, seed=1)
            self.assertEqual(manifest["summary"]["status"], "degraded")
            self.assertTrue((pkg / "0.SupFile" / "multiomics_deep_manifest.json").is_file())
            tables = manifest["tables"]
            self.assertGreaterEqual(len(tables), 1)
            for t in tables:
                p = pkg / t["path"]
                self.assertTrue(p.is_file())
                self.assertGreater(len(p.read_text(encoding="utf-8").strip().splitlines()), 1)

    def test_disjoint_samples_degrade(self) -> None:
        with tempfile.TemporaryDirectory(prefix="multiomics_deep_disjoint_") as td:
            pkg = Path(td)
            rng = np.random.default_rng(0)
            s1 = [f"A{i}" for i in range(6)]
            s2 = [f"B{i}" for i in range(6)]
            f1 = pd.DataFrame(rng.normal(size=(5, 6)), index=[f"g{i}" for i in range(5)], columns=s1)
            f2 = pd.DataFrame(rng.normal(size=(5, 6)), index=[f"m{i}" for i in range(5)], columns=s2)
            manifest = run_multiomics_deep(pkg, views={"transcript": f1, "metabolite": f2}, seed=2)
            self.assertEqual(manifest["summary"]["status"], "degraded")
            self.assertEqual(manifest["figures"], [])
            self.assertTrue((pkg / "0.SupFile" / "multiomics_deep_manifest.json").is_file())

    def test_single_view_without_labels_degrades_gracefully(self) -> None:
        with tempfile.TemporaryDirectory(prefix="multiomics_deep_single_") as td:
            pkg = Path(td)
            rng = np.random.default_rng(3)
            samples = [f"S{i:02d}" for i in range(14)]
            X = rng.normal(size=(10, 14))
            view = pd.DataFrame(X, index=[f"G{i:02d}" for i in range(10)], columns=samples)
            manifest = run_multiomics_deep(pkg, views={"transcript": view}, labels=None, seed=3)
            self.assertEqual(manifest["summary"]["status"], "ok")
            self.assertEqual(manifest["mode"], "sample_level_multiomics")
            self.assertGreater(len(manifest["figures"]), 0)
            self.assertGreater(len(manifest["tables"]), 0)
            raw = json.dumps(manifest, ensure_ascii=False)
            self.assertNotIn(str(pkg.resolve()), raw)
            # sample-level-only analyses are honestly marked as not applicable
            joined = " ".join(manifest["summary"]["not_applicable"]).lower()
            self.assertIn("diablo", joined)
            self.assertIn("interaction", joined)
            for entry in manifest["tables"]:
                p = pkg / entry["path"]
                self.assertTrue(p.is_file())
                self.assertGreater(len(p.read_text(encoding="utf-8").strip().splitlines()), 1)

    def test_gene_mode_insufficient_rows_degrades(self) -> None:
        with tempfile.TemporaryDirectory(prefix="multiomics_deep_gene_deg_") as td:
            pkg = Path(td)
            _write_gene_package(pkg, pd.DataFrame({"sym": ["A", "B"], "z_rnaseq": [0.1, 0.2], "score_array": [0.3, 0.4]}))
            manifest = run_multiomics_deep(pkg, seed=1)
            self.assertEqual(manifest["mode"], "gene_level_concordance")
            self.assertEqual(manifest["summary"]["status"], "degraded")
            self.assertEqual(manifest["figures"], [])
            self.assertTrue((pkg / "0.SupFile" / "multiomics_deep_manifest.json").is_file())


if __name__ == "__main__":
    unittest.main()
