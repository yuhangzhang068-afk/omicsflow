"""Known-truth, independent-R-reference and contract tests for the immune module."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow.rnaseq_immune import run_immune

ROOT = Path(__file__).resolve().parents[1]
REF_SCRIPT = ROOT / "scripts" / "references" / "immune_ref.R"
MARKERS = ROOT / "omicsflow" / "datasets" / "immune_markers.json"
SEED = 20261219
_ZH = re.compile(r"[\u4e00-\u9fff]")


def _mouse_symbol(marker: str) -> str:
    """Emulate mouse Title-case symbols, including common human/mouse ortholog aliases."""
    aliases = {"CD8B": "Cd8b1", "FCGR3A": "Fcgr3", "LYZ": "Lyz2"}
    if marker in aliases:
        return aliases[marker]
    return marker.capitalize()


def make_synthetic(seed: int = SEED, *, n_samples: int = 16, n_background: int = 260,
                   only_panel: str | None = None) -> tuple[dict, pd.DataFrame, list[str]]:
    rng = np.random.default_rng(seed)
    panel_def = json.loads(MARKERS.read_text(encoding="utf-8"))
    panels = panel_def["panels"]
    if only_panel is not None:
        panels = [p for p in panels if p["id"] == only_panel]
    markers: list[tuple[str, str]] = []
    seen: set[str] = set()
    for panel in panels:
        for marker in panel["markers"]:
            sym = _mouse_symbol(marker)
            if sym not in seen:
                seen.add(sym)
                markers.append((marker, sym))
    checkpoints = [_mouse_symbol(m) for m in panel_def["checkpoints"]["markers"]]
    background = [f"Gene{i:03d}" for i in range(1, n_background + 1)]
    genes = list(dict.fromkeys([sym for _, sym in markers] + checkpoints + background))
    samples = [f"S{i:02d}" for i in range(1, n_samples + 1)]
    n_ctrl = n_samples // 2
    group_values = ["Control"] * n_ctrl + ["Treated"] * (n_samples - n_ctrl)
    x = rng.normal(8.0, 1.0, size=(len(genes), n_samples))
    gene_pos = {g: i for i, g in enumerate(genes)}
    nk_markers = [_mouse_symbol(m) for m in
                  next(p["markers"] for p in panel_def["panels"] if p["id"] == "NK_cells")]
    for sym in nk_markers:
        if sym in gene_pos:
            x[gene_pos[sym], n_ctrl:] += 2.2
    # plant weak checkpoint-age-like co-variation so checkpoint correlation is non-trivial
    latent = rng.normal(0, 1, n_samples)
    for sym in checkpoints[:4]:
        x[gene_pos[sym], :] += 0.35 * latent
    vst = pd.DataFrame(x, index=genes, columns=samples)
    vst.index.name = "gene_id"
    gene_names = pd.Series(genes, index=genes, name="gene_name")
    ctx = {
        "vst": vst,
        "gene_names": gene_names,
        "groups": pd.Series(group_values, index=samples, name="treatment"),
        "observations": pd.DataFrame({"sample": samples, "treatment": group_values}),
        "samplesheet": pd.DataFrame({"sample": samples, "treatment": group_values}),
        "contrasts": [{"id": "treatment_Control_Treated", "variable": "treatment",
                       "reference": "Control", "target": "Treated"}],
        "organism": "mouse",
        "alpha": 0.05,
        "seed": seed,
        "reproducible": True,
    }
    return ctx, vst, samples


@unittest.skipUnless(shutil.which("Rscript") is not None, "需要 Rscript 运行独立免疫参考实现")
class ImmuneModuleTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls._tmp = tempfile.TemporaryDirectory(prefix="omicsflow_immune_test_")
        cls.root = Path(cls._tmp.name)
        cls.ctx, cls.vst, cls.samples = make_synthetic()
        cls.pkg1 = cls.root / "pkg1"
        cls.pkg2 = cls.root / "pkg2"
        cls.res1 = run_immune(cls.pkg1, cls.ctx)
        cls.res2 = run_immune(cls.pkg2, cls.ctx)
        cls.out1 = cls.pkg1 / "9.Advanced" / "immune"

    @classmethod
    def tearDownClass(cls) -> None:
        cls._tmp.cleanup()

    def _table(self, table_id: str) -> pd.DataFrame:
        for entry in self.res1["tables"]:
            if entry["id"] == table_id:
                return pd.read_csv(self.pkg1 / entry["path"], sep="\t")
        self.fail(f"table id not found: {table_id}")

    def _figure(self, figure_id: str) -> dict:
        for entry in self.res1["figures"]:
            if entry["id"] == figure_id:
                return entry
        self.fail(f"figure id not found: {figure_id}")

    def test_manifest_contract_and_files(self) -> None:
        self.assertEqual(self.res1["family"], "immune")
        self.assertFalse(self.res1.get("skipped", False), msg=self.res1.get("error"))
        self.assertFalse(self.res1.get("error"))
        self.assertGreaterEqual(len(self.res1["figures"]), 10)
        self.assertGreaterEqual(len(self.res1["tables"]), 10)
        self.assertEqual(len({f["id"] for f in self.res1["figures"]}), len(self.res1["figures"]))
        self.assertEqual(len({t["id"] for t in self.res1["tables"]}), len(self.res1["tables"]))

        manifest_path = self.out1 / "manifest.json"
        self.assertTrue(manifest_path.is_file())
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        self.assertEqual(manifest["family"], "immune")
        self.assertGreaterEqual(len(manifest["figures"]), 10)
        self.assertGreaterEqual(len(manifest["tables"]), 10)
        self.assertEqual(manifest["summary"]["n_samples"], len(self.samples))
        self.assertIn("not CIBERSORT", manifest["summary"]["method"])
        self.assertIn("not implemented", manifest["summary"]["cibersort"])

        for fig in self.res1["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            self.assertTrue(fig["title"].strip())
            self.assertTrue(fig["caption"].strip())
            self.assertTrue(fig["how_to"].strip())
            self.assertTrue(fig["method"].strip())
            self.assertTrue(_ZH.search(fig["caption"]), fig["id"])
            self.assertTrue(_ZH.search(fig["how_to"]), fig["id"])
            self.assertTrue(_ZH.search(fig["method"]), fig["id"])
            self.assertTrue(fig["png"].startswith("9.Advanced/immune/figures/"))
            self.assertTrue(fig["pdf"].startswith("9.Advanced/immune/figures/"))
            self.assertFalse(fig["png"].startswith("/"))
            self.assertNotIn("..", fig["png"].split("/"))
            png = self.pkg1 / fig["png"]
            pdf = self.pkg1 / fig["pdf"]
            self.assertTrue(png.is_file(), fig["png"])
            self.assertTrue(pdf.is_file(), fig["pdf"])
            self.assertEqual(png.stem, pdf.stem)
            self.assertGreater(png.stat().st_size, 1000, fig["png"])
            self.assertGreater(pdf.stat().st_size, 500, fig["pdf"])
            pdf_bytes = pdf.read_bytes()
            self.assertTrue(pdf_bytes.startswith(b"%PDF"))
            self.assertNotIn(b"CreationDate", pdf_bytes, fig["pdf"])
            self.assertNotIn(b"ModDate", pdf_bytes, fig["pdf"])
        for tab in self.res1["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertTrue(tab["path"].startswith("9.Advanced/immune/tables/"))
            self.assertGreater(tab["rows"], 0, tab["id"])
            self.assertGreater(tab["columns"], 0, tab["id"])
            path = self.pkg1 / tab["path"]
            self.assertTrue(path.is_file(), tab["path"])
            self.assertGreater(path.stat().st_size, 0, tab["path"])
            self.assertFalse(tab["path"].startswith("/"))

    def test_planted_nk_signal_is_highest_and_directional(self) -> None:
        z = self._table("T02_immune_scores_zscore")
        self.assertEqual(len(z), len(self.samples))
        cell_cols = [c for c in z.columns if c not in ("sample", "group")]
        self.assertIn("NK_cells", cell_cols)
        means_treated = z[z["group"] == "Treated"][cell_cols].mean()
        self.assertEqual(means_treated.idxmax(), "NK_cells",
                         msg=f"treated means: {means_treated.sort_values(ascending=False).round(3).to_dict()}")
        means_ctrl = z[z["group"] == "Control"][cell_cols].mean()
        self.assertGreater(means_treated["NK_cells"], means_ctrl["NK_cells"] + 0.3)

        diff = self._table("T05_group_difference")
        nk_row = diff[(diff["cell_type"] == "NK_cells") & (diff["comparison"] == "Treated_vs_Control")]
        self.assertEqual(len(nk_row), 1)
        self.assertGreater(float(nk_row["delta_mean"].iloc[0]), 0.0)
        self.assertGreater(float(nk_row["rank_biserial"].iloc[0]), 0.5)
        self.assertLess(float(nk_row["padj"].iloc[0]), 0.05)
        self.assertEqual(str(nk_row["direction"].iloc[0]), "higher_in_target")

        overall = self._table("T06_immune_score_group_association")
        mw = overall[overall["test"] == "mann_whitney"]
        self.assertEqual(len(mw), 1)
        self.assertEqual(int(mw["n1"].iloc[0]), 8)
        self.assertEqual(int(mw["n2"].iloc[0]), 8)
        self.assertTrue(np.isfinite(float(mw["p_value"].iloc[0])))
        self.assertTrue(np.isfinite(float(mw["delta_mean"].iloc[0])))

    def test_marker_coverage_and_checkpoint_tables(self) -> None:
        cov = self._table("T03_marker_panel_coverage")
        self.assertEqual(len(cov), 12)
        self.assertTrue((cov["n_matched"] >= 4).all())
        self.assertTrue(((cov["coverage"] > 0) & (cov["coverage"] <= 1)).all())
        self.assertTrue(cov["source"].str.len().gt(0).all())
        # alias handling: mouse Cd8b1 matches human CD8B marker
        gm = self._table("T04_marker_gene_map")
        cd8b = gm[(gm["cell_type"] == "CD8_T_cells") & (gm["marker"] == "CD8B")]
        self.assertEqual(len(cd8b), 1)
        self.assertTrue(bool(cd8b["matched"].iloc[0]))
        self.assertEqual(str(cd8b["matched_symbol"].iloc[0]), "Cd8b1")

        cp_corr = self._table("T09_checkpoint_immune_correlation")
        self.assertIn("PDCD1", set(cp_corr["checkpoint"]))
        self.assertIn("Overall_immune_score", set(cp_corr["score"]))
        self.assertTrue(np.isfinite(cp_corr["rho"].to_numpy(dtype=float)).all())
        self.assertTrue(np.isfinite(cp_corr["p_value"].to_numpy(dtype=float)).all())
        comp = self._table("T10_estimated_composition")
        cell_cols = [c for c in comp.columns if c not in ("sample", "group")]
        np.testing.assert_allclose(comp[cell_cols].sum(axis=1), 1.0, atol=1e-9)

    def test_independent_r_reference_matches(self) -> None:
        ref_dir = self.root / "ref_immune"
        ref_dir.mkdir(parents=True, exist_ok=True)
        expr = self.ctx["vst"].copy()
        expr.index.name = "gene"
        expr_path = ref_dir / "expr.tsv"
        expr.to_csv(expr_path, sep="\t")
        # build GMT from matched markers using the same case-insensitive rule as Python
        panel_def = json.loads(MARKERS.read_text(encoding="utf-8"))
        symbols_upper = {g.upper(): g for g in self.ctx["vst"].index.astype(str)}
        aliases = {k.upper(): [a.upper() for a in v]
                   for k, v in panel_def["ortholog_aliases"].items()}
        lines = []
        for panel in panel_def["panels"]:
            genes = []
            for marker in panel["markers"]:
                mu = marker.upper()
                keys = [mu] + aliases.get(mu, [])
                hit = next((symbols_upper[k] for k in keys if k in symbols_upper), None)
                if hit:
                    genes.append(hit)
            if genes:
                genes = list(dict.fromkeys(genes))
                lines.append("\t".join([panel["id"], "desc"] + genes))
        gmt_path = ref_dir / "panels.gmt"
        gmt_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
        out_path = ref_dir / "scores.tsv"
        proc = subprocess.run(
            ["Rscript", str(REF_SCRIPT), "--expr", str(expr_path), "--gmt", str(gmt_path),
             "--out", str(out_path)],
            capture_output=True, text=True, timeout=180,
        )
        self.assertEqual(proc.returncode, 0, msg=proc.stdout[-500:] + proc.stderr[-500:])
        ref = pd.read_csv(out_path, sep="\t", index_col=0)
        ours = self._table("T01_immune_scores_ssgsea").set_index("sample")
        panel_cols = [c for c in ours.columns if c not in ("group", "sample")]
        self.assertEqual(set(ref.columns), set(panel_cols))
        self.assertEqual(list(ref.index.astype(str)), list(ours.index.astype(str)))
        np.testing.assert_allclose(ref[panel_cols].to_numpy(dtype=float),
                                   ours[panel_cols].to_numpy(dtype=float),
                                   atol=1e-6, rtol=1e-8)

    def test_repeated_runs_are_byte_identical(self) -> None:
        self.assertEqual(len(self.res1["tables"]), len(self.res2["tables"]))
        for tab in self.res1["tables"]:
            p1 = self.pkg1 / tab["path"]
            p2 = self.pkg2 / tab["path"]
            self.assertTrue(p2.is_file(), tab["path"])
            self.assertEqual(p1.read_bytes(), p2.read_bytes(), msg=f"table not deterministic: {tab['path']}")
        m1 = (self.out1 / "manifest.json").read_bytes()
        m2 = (self.pkg2 / "9.Advanced" / "immune" / "manifest.json").read_bytes()
        self.assertEqual(m1, m2)
        for fig in self.res1["figures"]:
            pdf1 = (self.pkg1 / fig["pdf"]).read_bytes()
            pdf2 = (self.pkg2 / fig["pdf"]).read_bytes()
            self.assertEqual(pdf1, pdf2, msg=f"PDF not deterministic: {fig['pdf']}")

    def test_no_absolute_paths_or_sample_names_in_manifest(self) -> None:
        forbidden = [str(self.root), str(self.pkg1), str(ROOT), "/Users/", "/tmp/", "/private/", "/var/"]
        manifest_text = (self.out1 / "manifest.json").read_text(encoding="utf-8")
        for token in forbidden:
            self.assertNotIn(token, manifest_text)
        for sample in self.samples:
            self.assertNotIn(sample, manifest_text)
        serialized = json.dumps(self.res1, ensure_ascii=False)
        for token in forbidden:
            self.assertNotIn(token, serialized)
        for sample in self.samples:
            self.assertNotIn(sample, serialized)
        for tab in self.res1["tables"]:
            text = (self.pkg1 / tab["path"]).read_text(encoding="utf-8")
            for token in forbidden:
                self.assertNotIn(token, text, msg=tab["path"])

    def test_single_panel_dataset_is_handled(self) -> None:
        ctx, _, samples = make_synthetic(seed=SEED + 1, only_panel="NK_cells")
        with tempfile.TemporaryDirectory() as tmp:
            res = run_immune(Path(tmp) / "pkg", ctx)
        self.assertFalse(res.get("skipped", False), msg=res.get("error"))
        self.assertIn("NK_cells", res["summary"]["cell_types"])
        self.assertLessEqual(res["summary"]["n_cell_types"], 2)
        self.assertGreaterEqual(len(res["figures"]), 10)
        self.assertGreaterEqual(len(res["tables"]), 10)

    def test_insufficient_input_returns_skipped_structure(self) -> None:
        fives = {
            "vst": pd.DataFrame(
                np.ones((5, 4)),
                index=pd.Index([f"G{i}" for i in range(5)], name="gene_id"),
                columns=["S1", "S2", "S3", "S4"],
            ),
            "groups": pd.Series(["A", "A", "B", "B"], index=["S1", "S2", "S3", "S4"], name="group"),
        }
        with tempfile.TemporaryDirectory() as tmp:
            res = run_immune(Path(tmp) / "pkg", fives)
        self.assertEqual(res["family"], "immune")
        self.assertEqual(res["figures"], [])
        self.assertEqual(res["tables"], [])
        self.assertTrue(res.get("skipped", False))
        self.assertTrue(str(res.get("error", "")).strip())
        self.assertEqual(res["summary"], {})
        with tempfile.TemporaryDirectory() as tmp:
            missing = run_immune(Path(tmp) / "pkg", {})
        self.assertTrue(missing.get("skipped", False))
        self.assertEqual(missing["family"], "immune")


if __name__ == "__main__":
    unittest.main()
