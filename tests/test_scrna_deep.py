"""Tests for the scRNA deep delivery module (omicsflow.scrna.deep).

The synthetic fixture has 630 cells x 200 genes, three planted cell types
(CD4 T / B / CD14 Mono), three groups (ctrl / stimA / stimB) x three samples
and three batches, implanted marker genes, interferon-stimulated genes,
up/down group DE genes, a continuous planted pseudotime gradient, curated
ligand/receptor genes and TF genes.

The upstream exploratory DPT on tiny synthetic kNN graphs can be disconnected
(many ``inf`` pseudotime cells), so the fixture supplies the planted known
pseudotime values in ``11.Trajectory/pseudotime.tsv`` as controlled ground
truth for validating the deep trajectory calculations.  The deep module
itself honestly filters/excludes non-finite pseudotime values.
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import shutil
import subprocess
import tempfile
import time
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
R_REF = ROOT / "scripts" / "references" / "scrna_deep_ref.R"
LEVELS = [
    "02.QC", "03.Normalization_HVG", "04.Integration",
    "05.DimReduction_Clustering", "06.MarkerGenes", "07.CellAnnotation",
    "08.DifferentialExpression", "09.Composition", "10.Enrichment",
    "11.Trajectory", "12.CellCellCommunication",
]
PANEL = {
    "CD4 T": ["CD3D", "CD3E", "CD3G", "CD4", "IL7R", "CCR7", "TCF7", "LEF1"],
    "B": ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "CD22"],
    "CD14 Mono": ["CD14", "S100A8", "S100A9", "VCAN", "FCN1", "CLEC4E",
                  "SERPINA1", "LYZ", "CTSB", "CD68", "LGALS3"],
}
IMPLANT = {
    "CD4 T": ["MARK_T1", "MARK_T2", "MARK_T3"],
    "B": ["MARK_B1", "MARK_B2", "MARK_B3"],
    "CD14 Mono": ["MARK_M1", "MARK_M2", "MARK_M3"],
}
ISGS = ["ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "IRF7", "STAT1",
        "GBP1", "IFITM3", "OAS2", "IFI6"]
DE_UP = [f"DE_UP{i}" for i in range(1, 11)]
DE_DN = [f"DE_DN{i}" for i in range(1, 6)]
TRAJ = [f"TRAJ_{i}" for i in range(1, 13)]
TFS = ["SPI1", "CEBPB", "RUNX1", "PAX5", "GATA1", "IRF1"]
LR_GENES = ["CCL5", "CCR1", "CCR5", "CD2", "CD58", "ICAM1", "ITGAL", "ITGB2",
            "CD74", "MIF", "HLA-DRA", "HLA-A", "CD8A", "SPP1", "CD44", "CSF1",
            "CSF1R", "TNF", "TNFRSF1A", "IL1B", "IL1R1", "LGALS9", "HAVCR2",
            "CXCL8", "CXCR1", "CXCL12", "CXCR4"]
LR_HIGH = {
    "CD4 T": ["CCL5", "CD2", "CD4"],
    "B": ["CD74", "HLA-DRA", "CD22"],
    "CD14 Mono": ["ICAM1", "SPP1", "IL1B", "CSF1", "TNF", "CXCL8"],
}
LR_MOD = {
    "CD4 T": ["IL7R", "CD58", "HLA-A", "ITGAL", "ITGB2", "CD44", "CCR5", "CCR1",
              "TNFRSF1A", "IL1R1", "CXCR4", "MIF", "CXCL12", "CSF1R"],
    "B": ["CD58", "HLA-A", "ITGAL", "ITGB2", "CD44", "CCR5", "CCR1",
          "TNFRSF1A", "IL1R1", "CXCR4", "MIF", "CD74", "HLA-DRA", "CSF1R"],
    "CD14 Mono": ["CD58", "HLA-A", "ITGAL", "ITGB2", "CD44", "CCR5", "CCR1",
                  "CD74", "HLA-DRA", "TNFRSF1A", "IL1R1", "CXCR4", "MIF",
                  "CSF1R", "CCL5", "CXCL12"],
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _nan_inf_tokens(text: str) -> bool:
    return bool(re.search(r"(?i)(^|[\t\n,])\s*[+-]?(?:nan|inf(?:inity)?)\s*($|[\t\n,])", text))


def _make_synthetic_input(path: Path) -> None:
    import anndata as ad
    import scipy.sparse as sp

    rng = np.random.default_rng(20240119)
    genes: list[str] = []
    seen: set[str] = set()
    for group_vals in (list(PANEL.values()), list(IMPLANT.values())):
        for gs in group_vals:
            for g in gs:
                if g not in seen:
                    genes.append(g)
                    seen.add(g)
    for g in ISGS + DE_UP + DE_DN + TRAJ + TFS + LR_GENES:
        if g not in seen:
            genes.append(g)
            seen.add(g)
    i = 1
    while len(genes) < 200:
        g = f"GENE_{i:03d}"
        i += 1
        if g not in seen:
            genes.append(g)
            seen.add(g)
    genes = genes[:200]
    gene_idx = {g: j for j, g in enumerate(genes)}

    layout = {
        "ctrl": {"CD4 T": 30, "B": 20, "CD14 Mono": 20},
        "stimA": {"CD4 T": 20, "B": 30, "CD14 Mono": 20},
        "stimB": {"CD4 T": 20, "B": 20, "CD14 Mono": 30},
    }
    cells: list[str] = []
    meta: list[tuple[str, str, str, str]] = []
    for group_name in ("ctrl", "stimA", "stimB"):
        for rep in range(1, 4):
            sample = f"{group_name}_rep{rep}"
            batch = f"batch{rep}"
            for cell_type, n_cell in layout[group_name].items():
                for k in range(n_cell):
                    cell = f"{sample}_{cell_type.replace(' ', '')}_{k:02d}"
                    cells.append(cell)
                    meta.append((sample, group_name, batch, cell_type))

    lambdas: list[np.ndarray] = []
    true_t: list[float] = []
    base = np.full(len(genes), 0.25, dtype=float)
    for cell, (sample, group_name, batch, cell_type) in zip(cells, meta):
        lam = base.copy() * max(0.3, 1.0 + 0.15 * rng.normal())
        for other_gs in PANEL.values():
            for g in other_gs:
                lam[gene_idx[g]] = 0.06
        for g in PANEL[cell_type]:
            if cell_type == "CD4 T":
                lam[gene_idx[g]] = 4.0 if g in ("CD3D", "CD3E", "CD3G") else 22.0
            else:
                lam[gene_idx[g]] = 12.0
        for other_gs in IMPLANT.values():
            for g in other_gs:
                lam[gene_idx[g]] = 0.05
        for g in IMPLANT[cell_type]:
            lam[gene_idx[g]] = 8.0
        for g in ISGS:
            lam[gene_idx[g]] = 6.0 if cell_type == "B" else 0.1
        for g in DE_UP:
            lam[gene_idx[g]] = 4.0 if group_name in ("stimA", "stimB") else 0.3
        for g in DE_DN:
            lam[gene_idx[g]] = 4.0 if group_name == "ctrl" else 0.35
        center = {"CD4 T": 0.15, "B": 0.5, "CD14 Mono": 0.85}[cell_type]
        t = float(np.clip(rng.normal(center, 0.22), 0.0, 1.0))
        true_t.append(t)
        for j, g in enumerate(TRAJ):
            lam[gene_idx[g]] = 0.4 + 22.0 * t * (0.8 + 0.04 * j)
        for g in LR_GENES:
            lam[gene_idx[g]] = 0.15
        for g in LR_HIGH[cell_type]:
            lam[gene_idx[g]] = 7.0
        for g in LR_MOD[cell_type]:
            lam[gene_idx[g]] = 4.0
        for g in TFS:
            if g in ("SPI1", "CEBPB") and cell_type == "CD14 Mono":
                lam[gene_idx[g]] = 1.2
            elif g == "PAX5" and cell_type == "B":
                lam[gene_idx[g]] = 1.2
            elif g == "RUNX1" and cell_type == "CD4 T":
                lam[gene_idx[g]] = 1.0
            else:
                lam[gene_idx[g]] = 0.5
        lambdas.append(lam)

    counts = np.vstack([rng.poisson(lam) for lam in lambdas]).astype(np.float32)
    obs = pd.DataFrame(
        {
            "sample": [m[0] for m in meta],
            "group": [m[1] for m in meta],
            "batch": [m[2] for m in meta],
            "true_cell_type": [m[3] for m in meta],
            "true_t": true_t,
        },
        index=cells,
    )
    # continuous planted pseudotime independent of cell-type marker offsets:
    # demeaning true_t within cell type removes marker/pseudotime confounding.
    obs["planted_pseudotime"] = (
        obs["true_t"] - obs.groupby("true_cell_type")["true_t"].transform("mean")
    )
    adata = ad.AnnData(X=sp.csr_matrix(counts), obs=obs,
                       var=pd.DataFrame(index=genes))
    path.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(path)


class TestScrnaDeepSynthetic(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        try:
            import anndata  # noqa: F401
            import scanpy  # noqa: F401
            import scipy  # noqa: F401
        except ImportError as exc:  # pragma: no cover
            raise unittest.SkipTest(f"scanpy/anndata/scipy unavailable: {exc}")

        cls.tmpdir = Path(tempfile.mkdtemp(prefix="scrna_deep_test_"))
        cls.input_path = cls.tmpdir / "input.h5ad"
        _make_synthetic_input(cls.input_path)
        cls.pkg = cls.tmpdir / "pkg"

        from omicsflow.scrna.run import run_scrna

        run_scrna(
            str(cls.input_path), str(cls.pkg), name="synthetic",
            group_column="group", sample_column="sample", batch_column="batch",
            reference="ctrl", target="stimA", seed=123,
            do_enrichment=False, do_tsne=True, stability_repeats=1,
        )
        cls._write_planted_trajectory()

        from omicsflow.scrna.deep import run_scrna_deep
        cls.run_deep = staticmethod(run_scrna_deep)
        t0 = time.time()
        cls.manifest = run_scrna_deep(cls.pkg, seed=123, alpha=0.05, top_n=30,
                                      max_cells_plot=2000)
        cls.deep_elapsed = time.time() - t0

        cls.rscript = shutil.which("Rscript")
        cls.orgdb_ok = False
        if cls.rscript:
            chk = subprocess.run(
                [cls.rscript, "-e",
                 'suppressPackageStartupMessages(library(org.Hs.eg.db)); cat("ok")'],
                capture_output=True, text=True, timeout=120,
            )
            cls.orgdb_ok = chk.returncode == 0 and "ok" in chk.stdout

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmpdir, ignore_errors=True)

    @classmethod
    def _write_planted_trajectory(cls) -> None:
        import anndata as ad

        adata = ad.read_h5ad(cls.input_path)
        clusters = pd.read_csv(cls.pkg / "05.DimReduction_Clustering" / "clusters.tsv", sep="\t")
        t_col = "planted_pseudotime" if "planted_pseudotime" in adata.obs.columns else "true_t"
        tmap = adata.obs[t_col].to_dict()
        pt = clusters[["cell", "cluster"]].copy()
        pt["dpt_pseudotime"] = [float(tmap.get(str(c), 0.0)) for c in pt["cell"]]
        trajdir = cls.pkg / "11.Trajectory"
        trajdir.mkdir(parents=True, exist_ok=True)
        pt.to_csv(trajdir / "pseudotime.tsv", sep="\t", index=False)
        paga_path = trajdir / "paga_connectivities.tsv"
        need_paga = True
        if paga_path.is_file() and paga_path.stat().st_size > 0:
            try:
                pg = pd.read_csv(paga_path, sep="\t")
                if not pg.empty:
                    vals = pg.drop(columns=["cluster"], errors="ignore").apply(
                        pd.to_numeric, errors="coerce").fillna(0.0)
                    need_paga = bool((vals.to_numpy() > 0).any())
            except Exception:  # noqa: BLE001
                need_paga = True
        if need_paga:
            cl_order = sorted(pt["cluster"].astype(str).unique(),
                              key=lambda x: (float(pd.to_numeric(x, errors="coerce"))
                                             if str(x).replace(".", "", 1).isdigit() else 1e9, str(x)))
            names = [f"cluster_{c}" for c in cl_order]
            mat = np.zeros((len(names), len(names)), dtype=float)
            for i in range(len(names) - 1):
                mat[i, i + 1] = 0.5
                mat[i + 1, i] = 0.5
            df = pd.DataFrame(mat, columns=names)
            df.insert(0, "cluster", names)
            df.to_csv(paga_path, sep="\t", index=False)

    # ---- helpers
    def read_table(self, level: str, name: str, pkg: Path | None = None) -> pd.DataFrame:
        p = (pkg or self.pkg) / level / "deep" / "tables" / f"{name}.tsv"
        self.assertTrue(p.is_file(), f"missing deep table {p}")
        return pd.read_csv(p, sep="\t")

    def cluster_truth(self) -> pd.DataFrame:
        import anndata as ad

        adata = ad.read_h5ad(self.input_path)
        clusters = pd.read_csv(self.pkg / "05.DimReduction_Clustering" / "clusters.tsv", sep="\t")
        clusters["true_cell_type"] = clusters["cell"].map(adata.obs["true_cell_type"]).astype(str)
        t_col = "planted_pseudotime" if "planted_pseudotime" in adata.obs.columns else "true_t"
        clusters["true_t"] = clusters["cell"].map(adata.obs[t_col]).astype(float)
        return clusters

    def cluster_majority(self, clusters: pd.DataFrame, col: str) -> dict[str, str]:
        out = {}
        for cl, sub in clusters.groupby(clusters["cluster"].astype(str), sort=True):
            out[str(cl)] = str(sub[col].astype(str).value_counts().index[0])
        return out

    def _call_r(self, *args: str) -> pd.DataFrame:
        if not self.rscript:
            self.skipTest("Rscript not available; independent R reference checks skipped")
        self.assertTrue(R_REF.is_file(), f"missing R reference script: {R_REF}")
        out_path = Path(args[-1])
        proc = subprocess.run([self.rscript, str(R_REF), *args],
                              capture_output=True, text=True, timeout=180)
        self.assertEqual(proc.returncode, 0, f"R reference failed: {proc.stderr[:500]}")
        return pd.read_csv(out_path, sep="\t")

    def _export_counts(self, directory: Path) -> tuple[Path, Path]:
        import anndata as ad

        adata = ad.read_h5ad(self.input_path)
        clusters = pd.read_csv(self.pkg / "05.DimReduction_Clustering" / "clusters.tsv", sep="\t")
        keep = clusters["cell"].astype(str).tolist()
        sub = adata[keep]
        X = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
        counts = pd.DataFrame(np.asarray(X, dtype=float),
                              columns=[str(g) for g in sub.var_names])
        counts.insert(0, "cell", keep)
        counts_path = directory / "counts.tsv"
        clusters_path = directory / "clusters_ref.tsv"
        counts.to_csv(counts_path, sep="\t", index=False)
        clusters[["cell", "cluster"]].to_csv(clusters_path, sep="\t", index=False)
        return counts_path, clusters_path

    # ---- tests
    def test_manifest_contract_floors_and_files(self) -> None:
        m = self.manifest
        self.assertEqual(m.get("family"), "scrna_deep")
        self.assertEqual(set(m.keys()) >= {"family", "figures", "tables", "summary"}, True)
        self.assertGreaterEqual(len(m["figures"]), 80)
        self.assertGreaterEqual(len(m["tables"]), 50)
        self.assertLess(self.deep_elapsed, 120.0)

        fig_ids = [f["id"] for f in m["figures"]]
        tab_ids = [t["id"] for t in m["tables"]]
        self.assertEqual(len(fig_ids), len(set(fig_ids)))
        self.assertEqual(len(tab_ids), len(set(tab_ids)))
        for lv in LEVELS:
            lv_sum = m["summary"]["levels"].get(lv, {})
            self.assertGreaterEqual(lv_sum.get("figures", 0), 1, f"{lv} has no deep figures")
            self.assertGreaterEqual(lv_sum.get("tables", 0), 1, f"{lv} has no deep tables")
            self.assertTrue(any(f["level"] == lv for f in m["figures"]))
            self.assertTrue(any(t["level"] == lv for t in m["tables"]))

        manifest_path = self.pkg / "98.SupFile" / "scrna_deep_manifest.json"
        self.assertTrue(manifest_path.is_file())
        raw_manifest = manifest_path.read_text(encoding="utf-8")
        manifest_obj = json.loads(raw_manifest)
        self.assertEqual(manifest_obj["family"], "scrna_deep")
        low = raw_manifest.lower()
        for forbidden in ("/users/", "/tmp/", "/home/", "pbmc3k", "sc_pbmc"):
            self.assertNotIn(forbidden, low)
        self.assertFalse(re.search(r'"(?:png|pdf|path)"\s*:\s*"/', raw_manifest))

        for f in m["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, f)
            for field in ("title", "caption", "how_to", "method"):
                text = str(f.get(field, ""))
                self.assertTrue(text.strip(), f"empty {field} in {f.get('id')}")
                self.assertRegex(text, r"[\u4e00-\u9fff]", f"non-Chinese {field} in {f.get('id')}")
                if field in ("caption", "how_to", "method"):
                    self.assertRegex(text, r"\d", f"no real number in {field} of {f.get('id')}")
            png_rel, pdf_rel = f["png"], f["pdf"]
            for rel in (png_rel, pdf_rel):
                self.assertFalse(rel.startswith("/"), rel)
                self.assertNotIn("\\", rel)
                self.assertNotIn("..", rel.split("/"))
                self.assertTrue((self.pkg / rel).is_file(), f"missing {rel}")
            self.assertEqual(Path(png_rel).with_suffix(""), Path(pdf_rel).with_suffix(""))
            pdf_bytes = (self.pkg / pdf_rel).read_bytes()
            self.assertNotIn(b"CreationDate", pdf_bytes)
            self.assertNotIn(b"ModDate", pdf_bytes)
            from PIL import Image

            with Image.open(self.pkg / png_rel) as im:
                dpi = im.info.get("dpi", (0, 0))
                self.assertTrue(all(abs(float(v) - 300.0) < 1.5 for v in dpi),
                                f"unexpected dpi {dpi} for {png_rel}")

        for t in m["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, t)
            text = str(t.get("caption", ""))
            self.assertRegex(text, r"[\u4e00-\u9fff]")
            self.assertRegex(text, r"\d")
            rel = t["path"]
            self.assertFalse(rel.startswith("/"), rel)
            self.assertNotIn("..", rel.split("/"))
            tp = self.pkg / rel
            self.assertTrue(tp.is_file(), f"missing table {rel}")
            raw_text = tp.read_text(encoding="utf-8")
            self.assertFalse(_nan_inf_tokens(raw_text), f"NaN/Inf token in {rel}")
            df = pd.read_csv(tp, sep="\t", dtype=str, keep_default_na=False)
            self.assertEqual(len(df), int(t["rows"]), f"row count mismatch {rel}")
            self.assertEqual(list(df.columns), [str(c) for c in t["columns"]], f"columns mismatch {rel}")
            self.assertGreater(len(df), 0, f"empty table {rel}")
            self.assertGreater(len(df.columns), 0, f"no columns {rel}")
            for cell in df.to_numpy().ravel():
                low_cell = str(cell).strip().lower()
                self.assertNotIn(low_cell, ("nan", "inf", "-inf", "infinity", "-infinity"),
                                 f"NaN/Inf value in {rel}")

        # distinct png bytes (no duplicated figures) and delivery floors
        png_files = sorted(self.pkg.glob("*/deep/figures/*.png"))
        png_hashes = [_sha256(p) for p in png_files]
        self.assertEqual(len(png_hashes), len(set(png_hashes)), "duplicated deep PNG bytes")
        all_png_stems = {p.with_suffix("").as_posix() for p in self.pkg.rglob("*.png")}
        all_tables = [p for p in self.pkg.rglob("*.tsv")]
        all_files = [p for p in self.pkg.rglob("*") if p.is_file()]
        self.assertGreaterEqual(len(all_files), 150, "total package files below floor")
        self.assertGreaterEqual(len(all_png_stems), 80, "distinct figure stems below floor")
        self.assertGreaterEqual(len(all_tables), 50, "distinct tables below floor")

    def test_markers_annotation_auc_and_composition_truth(self) -> None:
        clusters = self.cluster_truth()
        maj_truth = self.cluster_majority(clusters, "true_cell_type")
        purity = {str(cl): float(sub["true_cell_type"].value_counts(normalize=True).iloc[0])
                  for cl, sub in clusters.groupby(clusters["cluster"].astype(str))}
        markers = self.read_table("06.MarkerGenes", "marker_top_expression")
        markers["cluster"] = markers["cluster"].astype(str)
        for ct, implant_genes in IMPLANT.items():
            matched = [cl for cl, t in maj_truth.items() if t == ct and purity[cl] >= 0.7]
            self.assertTrue(matched, f"no pure cluster for planted type {ct}")
            for cl in matched:
                sub = markers[markers["cluster"] == cl]
                for g in implant_genes:
                    row = sub[sub["gene"] == g]
                    self.assertEqual(len(row), 1, f"planted marker {g} missing in cluster {cl}")
                    r = row.iloc[0]
                    self.assertLessEqual(int(float(r["rank"])), 30, f"{g} rank too low in {cl}")
                    self.assertLess(float(r["padj"]), 0.05, f"{g} not significant in {cl}")
                    self.assertGreater(float(r["pct_in_group"]), 0.8, f"{g} pct low in {cl}")
                    self.assertGreater(float(r["mean_in_group"]), float(r["mean_in_rest"]))

        panel_val = self.read_table("06.MarkerGenes", "marker_panel_validation")
        self.assertEqual(len(panel_val), 8)
        for ct in ("B", "CD14 Mono", "CD4 T"):
            row = panel_val[panel_val["panel_cell_type"] == ct]
            self.assertEqual(len(row), 1)
            r = row.iloc[0]
            self.assertEqual(str(r["status"]), "panel_covered")
            self.assertGreaterEqual(float(r["hit_rate"]), 0.8, f"panel hit rate low for {ct}")
            self.assertGreaterEqual(int(float(r["n_matched_markers"])), 5)

        # annotation reference labels and final types against planted truth
        ann = self.read_table("07.CellAnnotation", "annotation_reference_agreement")
        ann["cluster"] = ann["cluster"].astype(str)
        ann["truth"] = ann["cluster"].map(maj_truth)
        pure = ann[ann["cluster"].map(purity) >= 0.7]
        ref_agree = (pure["reference_label"].astype(str) == pure["truth"].astype(str))
        self.assertGreaterEqual(float(ref_agree.mean()), 0.7, "reference label agreement too low")
        for ct in IMPLANT:
            self.assertTrue((pure.loc[pure["truth"] == ct, "reference_label"].astype(str) == ct).any(),
                            f"no reference label matches planted type {ct}")
        for ct in ("B", "CD14 Mono"):
            sub = pure[pure["truth"] == ct]
            self.assertTrue((sub["cell_type"].astype(str) == ct).all(),
                            f"final annotation mismatch for planted type {ct}")
        ann_summary = self.read_table("07.CellAnnotation", "annotation_summary")
        self.assertEqual(int(ann_summary["n_cells"].sum()), len(clusters))

        # transcriptomic AUC of planted panels (independent of deep annotations)
        import anndata as ad
        from scipy.stats import rankdata

        adata = ad.read_h5ad(self.input_path)
        X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
        X = np.asarray(X, dtype=float)
        lib = X.sum(axis=1)
        lib[lib <= 0] = 1.0
        lognorm = np.log1p(X / lib[:, None] * 1e4)
        gene_idx = {str(g): j for j, g in enumerate(adata.var_names)}
        truth_labels = adata.obs["true_cell_type"].astype(str).to_numpy()
        for ct, panel_genes in PANEL.items():
            present = [g for g in panel_genes if g in gene_idx]
            self.assertGreaterEqual(len(present), 5)
            score = lognorm[:, [gene_idx[g] for g in present]].mean(axis=1)
            pos_label = (truth_labels == ct)
            n_pos, n_neg = int(pos_label.sum()), int((~pos_label).sum())
            ranks = rankdata(score)
            auc = (ranks[pos_label].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)
            self.assertGreater(auc, 0.95, f"planted panel AUC too low for {ct}: {auc}")

        # composition truth: planted B proportion increases in stimA vs ctrl
        comp_test = self.read_table("09.Composition", "composition_test_deep")
        b_row = comp_test[comp_test["cell_type"].astype(str) == "B"]
        self.assertEqual(len(b_row), 1)
        br = b_row.iloc[0]
        self.assertEqual(int(float(br["tested"])), 1)
        self.assertLess(float(br["padj"]), 0.05)
        self.assertGreater(float(br["log2_fold_change"]), 0.0)
        self.assertGreater(float(br["mean_prop_target"]), float(br["mean_prop_ref"]))

    def test_de_enrichment_tf_cnv(self) -> None:
        de_status = self.read_table("08.DifferentialExpression", "de_status")
        pb = de_status[de_status["analysis"] == "pseudobulk_between_group"]
        self.assertEqual(len(pb), 1)
        self.assertEqual(int(float(pb.iloc[0]["tested"])), 1)
        self.assertGreaterEqual(int(float(pb.iloc[0]["n_significant"])), 15)

        sig = self.read_table("08.DifferentialExpression", "de_significant_genes")
        sig["gene"] = sig["gene"].astype(str)
        self.assertIn("stimA_vs_ctrl", set(sig["contrast"].astype(str)))
        for g in DE_UP:
            rows = sig[sig["gene"] == g]
            self.assertGreaterEqual(len(rows), 1, f"DE_UP gene {g} not significant")
            self.assertTrue((rows["direction"].astype(str) == "up").all(), f"{g} direction wrong")
            self.assertTrue((pd.to_numeric(rows["log2FoldChange"]) > 0).all())
            self.assertTrue((pd.to_numeric(rows["padj"]) < 0.05).all())
        for g in DE_DN:
            rows = sig[sig["gene"] == g]
            self.assertGreaterEqual(len(rows), 1, f"DE_DN gene {g} not significant")
            self.assertTrue((rows["direction"].astype(str) == "down").all(), f"{g} direction wrong")
            self.assertTrue((pd.to_numeric(rows["log2FoldChange"]) < 0).all())
            self.assertTrue((pd.to_numeric(rows["padj"]) < 0.05).all())

        pair = self.read_table("08.DifferentialExpression", "multi_group_pairwise_groups")
        self.assertEqual(len(pair), 3)
        pairs = {(str(r["group_a"]), str(r["group_b"])): r for _, r in pair.iterrows()}
        self.assertIn(("ctrl", "stimA"), pairs)
        self.assertIn(("ctrl", "stimB"), pairs)
        self.assertIn(("stimA", "stimB"), pairs)
        ca = pairs[("ctrl", "stimA")]
        self.assertGreaterEqual(int(float(ca["n_down_a"])), 5)
        self.assertTrue(str(ca["top_gene"]).startswith("DE_UP"))
        self.assertLess(float(ca["top_gene_log2fc"]), 0.0)
        self.assertGreater(float(ca["max_abs_mean_diff"]), 1.5)
        self.assertLess(float(pairs[("stimA", "stimB")]["max_abs_mean_diff"]),
                        float(ca["max_abs_mean_diff"]) / 3.0)
        trend = self.read_table("08.DifferentialExpression", "multi_group_trend_matrix")
        self.assertGreaterEqual(len(trend), 2)
        self.assertTrue(any(g in trend.columns for g in DE_UP))
        inter = self.read_table("08.DifferentialExpression", "multi_group_intersections")
        self.assertGreaterEqual(len(inter), 1)
        self.assertGreaterEqual(int(inter["n_genes"].max()), 5)
        membership = self.read_table("08.DifferentialExpression", "multi_group_gene_membership")
        self.assertGreaterEqual(len(membership), 5)
        self.assertTrue((pd.to_numeric(membership["n_sets"]) >= 2).any())

        # pathway enrichment + planted ISGs in B cells
        ora = self.read_table("10.Enrichment", "enrichment_ora_hallmark")
        self.assertGreater(len(ora), 0)
        hit = ora[ora["term"].astype(str).str.contains("INTERFERON_GAMMA_RESPONSE", na=False)]
        self.assertGreaterEqual(len(hit), 1)
        self.assertLess(float(pd.to_numeric(hit["padj"]).min()), 0.05)
        self.assertTrue(hit["genes"].astype(str).str.contains("ISG15|IFIT1|IFIT3", regex=True).any())
        avail = self.read_table("10.Enrichment", "enrichment_collection_availability")
        self.assertGreaterEqual(len(avail), 3)
        self.assertIn("hallmark", set(avail.iloc[:, 0].astype(str)) |
                      set(avail.apply(lambda r: " ".join(map(str, r.values)), axis=1)))
        gsea = self.read_table("10.Enrichment", "enrichment_gsea_hallmark")
        self.assertGreater(len(gsea), 0)
        self.assertGreater(len(self.read_table("10.Enrichment", "enrichment_cluster_top_terms")), 0)

        # TF activity (AUCell-style; CollecTRI cache or built-in fallback)
        tf_status = self.read_table("10.Enrichment", "tf_activity_status")
        tf_sum = self.read_table("10.Enrichment", "tf_activity_summary")
        tf_cell = self.read_table("10.Enrichment", "tf_activity_cell_scores")
        self.assertIn(str(tf_status.iloc[0]["status"]), ("ok", "fallback_builtin"))
        self.assertGreaterEqual(len(tf_sum), 5)
        self.assertGreaterEqual(len(tf_cell), 10)
        cap_tf = self.manifest["summary"]["capabilities"].get("tf_activity", {})
        self.assertIn(cap_tf.get("status"), ("ok", "fallback_proxy"))
        self.assertGreaterEqual(int(cap_tf.get("n_tfs", 0)), 5)

        # CNV (inferCNV-style) status/capability
        cnv_status = self.read_table("07.CellAnnotation", "cnv_status")
        self.assertEqual(len(cnv_status), 1)
        cnv_cap = self.manifest["summary"]["capabilities"].get("cnv", {})
        self.assertIn("status", cnv_cap, "CNV capability missing from manifest summary")
        if self.orgdb_ok:
            self.assertEqual(str(cnv_status.iloc[0]["status"]), "computed")
            self.assertEqual(cnv_cap["status"], "computed")
            self.assertGreaterEqual(int(cnv_cap.get("n_windows", 0)), 2)
            self.assertGreaterEqual(len(self.read_table("07.CellAnnotation", "cnv_window_scores")), 1)
            self.assertGreaterEqual(len(self.read_table("07.CellAnnotation", "cnv_cluster_summary")), 3)
        else:
            self.assertEqual(str(cnv_status.iloc[0]["status"]), "NOT_APPLICABLE")
            self.assertEqual(cnv_cap["status"], "NOT_APPLICABLE")
            self.assertTrue(str(cnv_status.iloc[0].get("reason", "")).strip())

    def test_ccc_and_planted_trajectory(self) -> None:
        status = self.read_table("12.CellCellCommunication", "ccc_status")
        self.assertEqual(str(status.iloc[0]["status"]), "ok")
        self.assertEqual(int(float(status.iloc[0]["expression_used"])), 1)
        self.assertGreaterEqual(int(float(status.iloc[0]["n_pairs_tested"])), 5)
        top = self.read_table("12.CellCellCommunication", "lr_top_pairs")
        self.assertGreaterEqual(len(top), 10)
        top_pairs = set(top["pair_id"].astype(str))
        expected = {"CD2-CD58", "CCL5-CCR5", "CCL5-CCR1", "HLA-DRA-CD4"}
        self.assertGreaterEqual(len(top_pairs & expected), 2, f"expected LR pairs not found: {top_pairs}")
        t0 = top.iloc[0]
        self.assertGreater(float(t0["score"]), 0.0)
        self.assertGreater(float(t0["ligand_mean"]), 0.0)
        self.assertGreater(float(t0["receptor_mean"]), 0.0)
        self.assertAlmostEqual(float(t0["score"]),
                               float(t0["ligand_mean"]) * float(t0["receptor_mean"]), places=3)
        n_clusters = int(pd.read_csv(self.pkg / "05.DimReduction_Clustering" / "clusters.tsv",
                                     sep="\t")["cluster"].nunique())
        cl_sum = self.read_table("12.CellCellCommunication", "ccc_cluster_summary")
        self.assertEqual(len(cl_sum), n_clusters)
        inter = self.read_table("12.CellCellCommunication", "lr_cluster_interactions")
        self.assertEqual(len(inter), n_clusters * n_clusters)
        self.assertGreaterEqual(len(self.read_table("12.CellCellCommunication", "lr_pair_summary")), 5)
        self.assertGreaterEqual(len(self.read_table("12.CellCellCommunication", "lr_pair_scores")), 10)

        # planted pseudotime trajectory
        order = self.read_table("11.Trajectory", "pseudotime_cluster_order")
        self.assertEqual(len(order), n_clusters)
        self.assertTrue(pd.to_numeric(order["median_pseudotime"]).notna().all())
        clusters = self.cluster_truth()
        expected_medians = (clusters.groupby(clusters["cluster"].astype(str))["true_t"]
                            .median().sort_values(kind="mergesort"))
        self.assertEqual(order["cluster"].astype(str).tolist(), expected_medians.index.tolist())
        trend = self.read_table("11.Trajectory", "trajectory_gene_trend")
        self.assertGreaterEqual(len(trend), 10)
        top_genes = trend["gene"].astype(str).tolist()
        self.assertGreaterEqual(len(set(top_genes[:30]) & set(TRAJ)), 8,
                                f"planted gradient genes not enriched in trajectory trend: {top_genes[:15]}")
        first = trend.iloc[0]
        self.assertGreater(float(first["pearson_r"]), 0.35)
        bins = self.read_table("11.Trajectory", "trajectory_gene_bins")
        self.assertGreater(len(bins), 0)
        net = self.read_table("11.Trajectory", "paga_cluster_network")
        self.assertGreater(int(pd.to_numeric(net["is_edge"]).sum()), 0)
        tstatus = self.read_table("11.Trajectory", "trajectory_status")
        self.assertEqual(str(tstatus.iloc[0]["status"]), "ok")
        self.assertEqual(int(float(tstatus.iloc[0]["n_unreachable_cells"])), 0)

    def test_determinism_bytes(self) -> None:
        table_files = sorted(self.pkg.glob("*/deep/tables/*.tsv"))
        pdf_files = sorted(self.pkg.glob("*/deep/figures/*.pdf"))
        manifest_path = self.pkg / "98.SupFile" / "scrna_deep_manifest.json"
        before = {str(p.relative_to(self.pkg)): _sha256(p)
                  for p in table_files + pdf_files + [manifest_path]}
        before_count = (len(table_files), len(pdf_files))
        self.assertGreater(before_count[0], 0)
        t0 = time.time()
        m2 = self.run_deep(self.pkg, seed=123, alpha=0.05, top_n=30, max_cells_plot=2000)
        elapsed = time.time() - t0
        self.assertLess(elapsed, 120.0)
        self.assertEqual(len(m2["figures"]), len(self.manifest["figures"]))
        self.assertEqual(len(m2["tables"]), len(self.manifest["tables"]))
        after = {str(p.relative_to(self.pkg)): _sha256(p)
                 for p in table_files + pdf_files + [manifest_path]}
        self.assertEqual(before.keys(), after.keys())
        changed = [k for k in before if before[k] != after[k]]
        self.assertEqual(changed, [], f"non-deterministic outputs: {changed[:10]}")
        self.assertEqual(json.loads(manifest_path.read_text(encoding="utf-8"))["summary"],
                         self.manifest["summary"])

    def test_r_reference_marker_diff_correlation_contingency(self) -> None:
        if not self.rscript:
            self.skipTest("Rscript not available; independent R reference checks skipped")
        ref_dir = self.tmpdir / "r_ref"
        ref_dir.mkdir(parents=True, exist_ok=True)
        counts_path, clusters_path = self._export_counts(ref_dir)

        # 1) marker cluster means vs base R log-normalised computation
        markers = self.read_table("06.MarkerGenes", "marker_top_expression")
        genes = list(dict.fromkeys(markers["gene"].astype(str).head(25).tolist()))
        r_means = self._call_r(
            "marker_means", str(counts_path), str(clusters_path),
            ",".join(genes), str(ref_dir / "r_marker_means.tsv"),
        )
        r_means["cluster"] = r_means["cluster"].astype(str)
        r_means["gene"] = r_means["gene"].astype(str)
        marker_sub = markers[markers["gene"].astype(str).isin(genes)].copy()
        marker_sub["cluster"] = marker_sub["cluster"].astype(str)
        marker_sub["gene"] = marker_sub["gene"].astype(str)
        piv = r_means.pivot(index="gene", columns="cluster", values="mean_lognorm")
        max_diff = 0.0
        n_checked = 0
        for _, r in marker_sub.iterrows():
            cl, g = str(r["cluster"]), str(r["gene"])
            if g not in piv.index or cl not in piv.columns:
                continue
            r_in = float(piv.loc[g, cl])
            max_diff = max(max_diff, abs(float(r["mean_in_group"]) - r_in))
            others = [float(piv.loc[g, c]) for c in piv.columns if c != cl]
            if others:
                max_diff = max(max_diff, abs(float(r["mean_in_rest"]) - float(np.mean(others))))
            n_checked += 1
        self.assertGreater(n_checked, 20)
        self.assertLess(max_diff, 2e-5, f"R marker mean mismatch {max_diff}")

        # 2) differential summary vs base R cluster mean difference / Wilcoxon
        clusters = self.cluster_truth()
        maj_truth = self.cluster_majority(clusters, "true_cell_type")
        maj_group = self.cluster_majority(clusters, "group")
        b_clusters = [cl for cl, t in maj_truth.items() if t == "B"]
        stim_b = [cl for cl in b_clusters if maj_group.get(cl) in ("stimA", "stimB")]
        ctrl_b = [cl for cl in b_clusters if maj_group.get(cl) == "ctrl"]
        self.assertTrue(stim_b and ctrl_b, "need stimulated and control B clusters")
        cl_a, cl_b = stim_b[0], ctrl_b[0]
        import anndata as ad
        all_genes = [str(g) for g in ad.read_h5ad(self.input_path).var_names]
        r_diff = self._call_r(
            "pairwise_diff", str(counts_path), str(clusters_path),
            ",".join(all_genes), cl_a, cl_b, str(ref_dir / "r_pairwise_diff.tsv"),
        )
        deep_pairs = self.read_table("08.DifferentialExpression", "de_pairwise_comparison")
        deep_row = deep_pairs[(deep_pairs["group_a"].astype(str) == cl_a) &
                              (deep_pairs["group_b"].astype(str) == cl_b)]
        self.assertEqual(len(deep_row), 1)
        dr = deep_row.iloc[0]
        r_top = r_diff.loc[pd.to_numeric(r_diff["mean_diff"]).abs().idxmax()]
        self.assertEqual(str(dr["top_gene"]), str(r_top["gene"]))
        self.assertAlmostEqual(float(dr["top_gene_log2fc"]), float(r_top["mean_diff"]), places=4)
        up1 = r_diff[r_diff["gene"] == "DE_UP1"].iloc[0]
        dn1 = r_diff[r_diff["gene"] == "DE_DN1"].iloc[0]
        self.assertGreater(float(up1["mean_diff"]), 0.0)
        self.assertLess(float(up1["wilcox_p"]), 0.01)
        self.assertLess(float(dn1["mean_diff"]), 0.0)
        self.assertLess(float(dn1["wilcox_p"]), 0.01)

        # 3) correlation (pearson/spearman/kendall) vs base R
        qc = pd.read_csv(self.pkg / "02.QC" / "cell_qc.tsv", sep="\t")
        xy = qc[["n_feature", "n_count"]].apply(pd.to_numeric, errors="coerce")
        xy_path = ref_dir / "qc_xy.tsv"
        xy.to_csv(xy_path, sep="\t", index=False)
        r_corr = self._call_r("correlation", str(xy_path), str(ref_dir / "r_corr.tsv"))
        deep_corr = self.read_table("02.QC", "qc_metric_correlations")
        dcorr = deep_corr[(deep_corr["metric_a"] == "n_feature") &
                          (deep_corr["metric_b"] == "n_count")].iloc[0]
        for method, col_stat, col_p in (
            ("pearson", "pearson", "pearson_pvalue"),
            ("spearman", "spearman", "spearman_pvalue"),
            ("kendall", "kendall_tau", "kendall_pvalue"),
        ):
            rr = r_corr[r_corr["method"] == method].iloc[0]
            self.assertAlmostEqual(float(dcorr[col_stat]), float(rr["statistic"]), places=6)
            self.assertTrue(math.isclose(float(dcorr[col_p]), float(rr["pvalue"]),
                                         rel_tol=1e-4, abs_tol=1e-300),
                            f"{method} pvalue mismatch: {dcorr[col_p]} vs {rr['pvalue']}")

        # 4) composition chi-square / Fisher vs base R
        ct_map = pd.read_csv(self.pkg / "07.CellAnnotation" / "cell_types.tsv", sep="\t")
        obs = clusters.merge(ct_map[["cell", "cell_type"]], on="cell", how="left")
        obs["cell_type"] = obs["cell_type"].fillna("未注释").astype(str)
        cont = self.read_table("09.Composition", "composition_contingency_test")

        sample_ct = obs.groupby(["sample", "cell_type"]).size().unstack(fill_value=0)
        sample_ct = sample_ct.loc[:, sample_ct.sum(axis=0) > 0]
        sample_mat = sample_ct.copy()
        sample_mat.insert(0, "sample", sample_mat.index)
        sample_path = ref_dir / "sample_ct.tsv"
        sample_mat.to_csv(sample_path, sep="\t", index=False)
        r_sample = self._call_r("contingency", str(sample_path), str(ref_dir / "r_cont_sample.tsv"))
        d_sample = cont[cont["test_type"] == "chi_square_sample_by_cell_type"].iloc[0]
        r_sample_chi = r_sample[r_sample["test"] == "chi_square"].iloc[0]
        self.assertAlmostEqual(float(d_sample["statistic"]), float(r_sample_chi["statistic"]), places=5)
        self.assertEqual(int(float(d_sample["dof"])), int(float(r_sample_chi["dof"])))
        self.assertTrue(math.isclose(float(d_sample["pvalue"]), float(r_sample_chi["pvalue"]),
                                     rel_tol=1e-6, abs_tol=1e-10))

        group_ct = obs.groupby(["group", "cell_type"]).size().unstack(fill_value=0)
        group_ct = group_ct.loc[:, group_ct.sum(axis=0) > 0]
        group_mat = group_ct.copy()
        group_mat.insert(0, "group", group_mat.index)
        group_path = ref_dir / "group_ct.tsv"
        group_mat.to_csv(group_path, sep="\t", index=False)
        r_group = self._call_r("contingency", str(group_path), str(ref_dir / "r_cont_group.tsv"))
        d_group = cont[cont["test_type"] == "chi_square_group_by_cell_type"].iloc[0]
        r_group_chi = r_group[r_group["test"] == "chi_square"].iloc[0]
        self.assertAlmostEqual(float(d_group["statistic"]), float(r_group_chi["statistic"]), places=5)
        self.assertTrue(math.isclose(float(d_group["pvalue"]), float(r_group_chi["pvalue"]),
                                     rel_tol=1e-6, abs_tol=1e-10))

        frow = cont[(cont["test_type"] == "fisher_group_pair_cell_type") &
                    (cont["comparison"] == "ctrl_vs_stimA") &
                    (cont["cell_type"] == "B")].iloc[0]
        a = obs[obs["group"].astype(str) == "ctrl"]
        b = obs[obs["group"].astype(str) == "stimA"]
        a_ct = int((a["cell_type"] == "B").sum())
        b_ct = int((b["cell_type"] == "B").sum())
        table = np.array([[a_ct, len(a) - a_ct], [b_ct, len(b) - b_ct]], dtype=float)
        sample_or = float((table[0, 0] * table[1, 1]) / max(table[0, 1] * table[1, 0], 1e-12))
        fish_mat = pd.DataFrame(table, columns=["B", "other"])
        fish_mat.insert(0, "group", ["ctrl", "stimA"])
        fish_path = ref_dir / "fisher_2x2.tsv"
        fish_mat.to_csv(fish_path, sep="\t", index=False)
        r_fish = self._call_r("contingency", str(fish_path), str(ref_dir / "r_cont_fisher.tsv"))
        r_fish_row = r_fish[r_fish["test"] == "fisher_exact"].iloc[0]
        self.assertTrue(math.isclose(float(frow["pvalue"]), float(r_fish_row["pvalue"]),
                                     rel_tol=1e-6, abs_tol=1e-10))
        self.assertAlmostEqual(float(frow["odds_ratio"]), sample_or, places=5)
        self.assertLess(abs(float(frow["odds_ratio"]) - float(r_fish_row["odds_ratio"])) /
                        max(float(frow["odds_ratio"]), 1e-9), 0.1)

    def test_degradation_empty_and_missing_inputs(self) -> None:
        from omicsflow.scrna.deep import run_scrna_deep

        # 1) completely empty package directory
        empty = self.tmpdir / "empty_pkg"
        empty.mkdir(parents=True, exist_ok=True)
        m_empty = run_scrna_deep(empty, seed=123, alpha=0.05, top_n=30)
        self.assertEqual(m_empty.get("family"), "scrna_deep")
        self.assertEqual(m_empty["summary"]["expression_input"]["available"], False)
        for lv in LEVELS:
            self.assertGreaterEqual(m_empty["summary"]["levels"].get(lv, {}).get("figures", 0), 1)
            self.assertGreaterEqual(m_empty["summary"]["levels"].get(lv, {}).get("tables", 0), 1)
        for f in m_empty["figures"]:
            self.assertTrue((empty / f["png"]).is_file())
            self.assertTrue((empty / f["pdf"]).is_file())
            self.assertFalse(f["png"].startswith("/"))
            self.assertRegex(f["caption"], r"[\u4e00-\u9fff]")
            self.assertRegex(f["caption"], r"\d")
        for t in m_empty["tables"]:
            self.assertTrue((empty / t["path"]).is_file())
            self.assertFalse(t["path"].startswith("/"))
            raw_text = (empty / t["path"]).read_text(encoding="utf-8")
            self.assertFalse(_nan_inf_tokens(raw_text), f"NaN/Inf in degraded table {t['path']}")
            df = pd.read_csv(empty / t["path"], sep="\t", dtype=str, keep_default_na=False)
            self.assertGreater(len(df), 0)

        # 2) single-group + single-sample package with missing raw matrix/QC/trajectory
        pkg2 = self.tmpdir / "degraded_single_group"
        if pkg2.exists():
            shutil.rmtree(pkg2, ignore_errors=True)

        def _ignore(_dirname: str, names: list[str]) -> set[str]:
            return {n for n in names if n == "deep" or n == "scrna_deep_manifest.json"}

        shutil.copytree(self.pkg, pkg2, ignore=_ignore)
        # point raw manifest to a nonexistent file and ensure no raw matrix in package
        im_path = pkg2 / "01.RawData" / "input_manifest.json"
        if im_path.is_file():
            im = json.loads(im_path.read_text(encoding="utf-8"))
            im["source_pointer"] = str(pkg2 / "does_not_exist.h5ad")
            im["observations_pointer"] = None
            im_path.write_text(json.dumps(im, ensure_ascii=False, indent=2), encoding="utf-8")
        for h5 in pkg2.rglob("*.h5ad"):
            h5.unlink()
        # constant group and sample
        cl_path = pkg2 / "05.DimReduction_Clustering" / "clusters.tsv"
        cl = pd.read_csv(cl_path, sep="\t")
        cl["group"] = "ctrl"
        cl["sample"] = "all"
        cl.to_csv(cl_path, sep="\t", index=False)
        # single-sample composition and descriptive-only test table
        comp_path = pkg2 / "09.Composition" / "composition.tsv"
        comp = pd.read_csv(comp_path, sep="\t")
        agg = comp.groupby("cell_type", as_index=False)["n_cells"].sum()
        agg["sample"] = "all"
        agg["group"] = "ctrl"
        agg["proportion"] = agg["n_cells"] / max(float(agg["n_cells"].sum()), 1.0)
        agg[["sample", "group", "cell_type", "n_cells", "proportion"]].to_csv(
            comp_path, sep="\t", index=False)
        ct_test_path = pkg2 / "09.Composition" / "composition_test.tsv"
        pd.DataFrame([{"cell_type": "all", "n_samples": 1, "tested": "False",
                       "pvalue": "", "note": "descriptive only (single group)"}]).to_csv(
            ct_test_path, sep="\t", index=False)
        for rel in ("02.QC/cell_qc.tsv", "11.Trajectory/pseudotime.tsv",
                    "11.Trajectory/paga_connectivities.tsv"):
            p = pkg2 / rel
            if p.is_file():
                p.unlink()
        base_hash_before = {rel: _sha256(pkg2 / rel) for rel in (
            "05.DimReduction_Clustering/clusters.tsv",
            "06.MarkerGenes/markers.tsv",
            "07.CellAnnotation/cell_types.tsv",
        ) if (pkg2 / rel).is_file()}

        m2 = run_scrna_deep(pkg2, seed=123, alpha=0.05, top_n=30)
        self.assertEqual(m2["summary"]["expression_input"]["available"], False)
        self.assertIn(str(m2["summary"]["expression_input"]["status"]),
                      ("missing_raw_matrix", "not_found"))
        # base files untouched by deep
        for rel, before_hash in base_hash_before.items():
            self.assertEqual(_sha256(pkg2 / rel), before_hash, f"deep modified base file {rel}")
        # all levels still produce manifest entries and files
        for lv in LEVELS:
            self.assertGreaterEqual(m2["summary"]["levels"].get(lv, {}).get("figures", 0), 1)
            self.assertGreaterEqual(m2["summary"]["levels"].get(lv, {}).get("tables", 0), 1)
        for f in m2["figures"]:
            self.assertTrue((pkg2 / f["png"]).is_file())
            self.assertTrue((pkg2 / f["pdf"]).is_file())
            self.assertFalse(f["png"].startswith("/"))
            self.assertRegex(f["caption"], r"[\u4e00-\u9fff]")
            self.assertRegex(f["caption"], r"\d")
        # QC degraded, trajectory not applicable, no expression-based tests
        qc_ids = [t["path"] for t in m2["tables"] if t["level"] == "02.QC"]
        self.assertTrue(any("degraded" in p for p in qc_ids), f"QC not degraded: {qc_ids}")
        traj_status = pd.read_csv(pkg2 / "11.Trajectory" / "deep" / "tables" / "trajectory_status.tsv",
                                  sep="\t", keep_default_na=False)
        self.assertIn("NOT_APPLICABLE", " ".join(traj_status.astype(str).values.ravel()))
        m2_tables = {Path(t["path"]).stem: t for t in m2["tables"]}
        comp_test2 = pd.read_csv(pkg2 / "09.Composition" / "deep" / "tables" / "composition_test_deep.tsv",
                                 sep="\t", keep_default_na=False)
        self.assertTrue((pd.to_numeric(comp_test2["tested"], errors="coerce").fillna(0) == 0).all())
        self.assertTrue(comp_test2["note"].astype(str).str.contains("descriptive").any())
        cont2 = pd.read_csv(pkg2 / "09.Composition" / "deep" / "tables" / "composition_contingency_test.tsv",
                            sep="\t", keep_default_na=False)
        self.assertTrue((pd.to_numeric(cont2["tested"], errors="coerce").fillna(0) == 0).all())
        self.assertIn("not_applicable", set(cont2["test_type"].astype(str)))
        pair2 = pd.read_csv(pkg2 / "08.DifferentialExpression" / "deep" / "tables" / "multi_group_pairwise_groups.tsv",
                            sep="\t", keep_default_na=False)
        self.assertEqual(str(pair2.iloc[0]["comparison_type"]), "not_applicable")
        cnv2 = pd.read_csv(pkg2 / "07.CellAnnotation" / "deep" / "tables" / "cnv_status.tsv",
                           sep="\t", keep_default_na=False)
        self.assertEqual(str(cnv2.iloc[0]["status"]), "NOT_APPLICABLE")
        self.assertEqual(m2["summary"]["capabilities"]["cnv"]["status"], "NOT_APPLICABLE")
        tfstat2 = pd.read_csv(pkg2 / "10.Enrichment" / "deep" / "tables" / "tf_activity_status.tsv",
                              sep="\t", keep_default_na=False)
        self.assertIn(str(tfstat2.iloc[0]["status"]).lower(), ("not_applicable", "fallback_proxy"))
        ccc2 = pd.read_csv(pkg2 / "12.CellCellCommunication" / "deep" / "tables" / "ccc_status.tsv",
                           sep="\t", keep_default_na=False)
        self.assertNotEqual(str(ccc2.iloc[0]["status"]), "ok")
        self.assertEqual(int(float(ccc2.iloc[0]["expression_used"])), 0)
        self.assertLessEqual(len(m2["tables"]), len(self.manifest["tables"]) + 5)
        self.assertIn("enrichment_summary_deep", m2_tables)


if __name__ == "__main__":
    unittest.main()
