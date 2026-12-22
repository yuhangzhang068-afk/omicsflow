"""Known-truth, degradation, determinism and R-reference tests for spatial deep delivery."""

from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.sparse as sp
from anndata import AnnData

from omicsflow.spatial.deep import (
    CNS_MARKER_PANELS,
    LIGAND_RECEPTOR_PAIRS,
    run_spatial_deep,
)
from omicsflow.spatial.pipeline import run_spatial

ROOT = Path(__file__).resolve().parents[1]
R_SCRIPT = ROOT / "scripts" / "references" / "spatial_deep_ref.R"
HALLMARK_GMT = ROOT / "omicsflow" / "datasets" / "h.all.v2023.2.Hs.symbols.gmt"
LEVELS = (
    "02.QC",
    "03.Normalization",
    "04.Clustering_SpatialDomains",
    "05.SpatiallyVariableGenes",
    "06.Neighborhood_CoOccurrence",
    "07.Markers_Overlay",
    "08.LigandReceptor",
    "09.Deconvolution",
)


def _file_digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _read_gmt() -> dict[str, list[str]]:
    out: dict[str, list[str]] = {}
    for line in HALLMARK_GMT.read_text(encoding="utf-8").splitlines():
        parts = line.split("\t")
        if len(parts) >= 3:
            out[parts[0]] = [g for g in parts[2:] if g]
    return out


def _make_synthetic(tmp: Path, seed: int = 17) -> dict:
    """Create a 240-spot x 150-gene synthetic spatial dataset with planted structure."""
    rng = np.random.default_rng(seed)
    ncols, nrows = 16, 15
    spots, coords, layers = [], [], []
    idx = 0
    for row in range(nrows):
        for col in range(ncols):
            spots.append(f"SP{idx:04d}")
            jx, jy = rng.uniform(-0.08, 0.08, size=2)
            coords.append([col + jx, row + jy])
            layers.append("L0" if col < 5 else ("L1" if col < 10 else "L2"))
            idx += 1
    coords_arr = np.asarray(coords, dtype=float)
    n_spots = len(spots)
    used: set[str] = set()
    base_extra: list[str] = []

    def add_base(gene: str) -> None:
        if gene not in used:
            used.add(gene)
            base_extra.append(gene)

    # 1) domain-defining CNS panels (high in their domain)
    layer_by_panel = {
        "Excitatory_neurons": "L0",
        "Inhibitory_neurons": "L1",
        "Astrocytes": "L2",
    }
    domain_high: dict[str, list[str]] = {"L0": [], "L1": [], "L2": []}
    panel_markers = {pid: list(markers) for pid, _label, markers, _src in CNS_MARKER_PANELS}
    for pid, layer in layer_by_panel.items():
        for gene in panel_markers[pid]:
            if gene not in used:
                used.add(gene)
                domain_high[layer].append(gene)

    # 2) immune macrophage markers high in L1 (also confirms immune_markers.json path)
    for gene in ("CD68", "CD163", "MRC1", "MSR1", "C1QA", "C1QB"):
        if gene not in used:
            used.add(gene)
            domain_high["L1"].append(gene)

    # 3) ligand-receptor genes planted in known domain directions
    lr_truth = [
        ("TGFB1", "TGFBR1", "L0", "L1"),
        ("CXCL12", "CXCR4", "L2", "L0"),
    ]
    for gene, layer in (("TGFB1", "L0"), ("TGFBR1", "L1"), ("TGFBR2", "L2"),
                        ("CXCL12", "L2"), ("CXCR4", "L0")):
        if gene not in used:
            used.add(gene)
            domain_high[layer].append(gene)

    # 4) Hallmark blocks high in one domain (known GSEA / ORA / tumour truth)
    gmt = _read_gmt()
    hallmark_truth: dict[str, str] = {}

    def pick_block(term: str, layer: str, n: int = 10) -> None:
        picked = []
        for gene in gmt.get(term, []):
            if gene in used:
                continue
            used.add(gene)
            domain_high[layer].append(gene)
            picked.append(gene)
            if len(picked) >= n:
                break
        hallmark_truth[term] = layer

    pick_block("HALLMARK_ANGIOGENESIS", "L0", 10)
    pick_block("HALLMARK_HYPOXIA", "L1", 10)
    pick_block("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "L2", 10)

    # 5) baseline markers from remaining CNS / immune panels (not domain-elevated)
    for pid in ("Oligodendrocytes", "OPC", "Microglia", "Endothelial", "Pericytes_SMC", "Ependymal"):
        for gene in panel_markers[pid][:3]:
            add_base(gene)
    for gene in ("CD8A", "CD8B", "CD3D"):
        add_base(gene)

    # 6) spatially graded genes
    grad_genes = [f"GRAD{i}" for i in range(1, 9)]
    for gene in grad_genes:
        used.add(gene)
    # 7) mitochondrial genes (low fraction)
    mt_genes = ["MT-ND1", "MT-CO1"]
    for gene in mt_genes:
        used.add(gene)
    # 8) fill remaining with neutral synthetic genes
    fill_genes: list[str] = []
    k = 1
    while len(used) < 150:
        gene = f"SYN{k:03d}"
        k += 1
        if gene in used:
            continue
        used.add(gene)
        fill_genes.append(gene)

    all_genes = (
        [g for lay in ("L0", "L1", "L2") for g in domain_high[lay]]
        + base_extra
        + grad_genes
        + mt_genes
        + fill_genes
    )
    # unique while preserving order
    all_genes = list(dict.fromkeys(all_genes))
    assert len(all_genes) == 150, len(all_genes)
    gene_index = {g: i for i, g in enumerate(all_genes)}
    high_by_layer = {lay: [gene_index[g] for g in domain_high[lay] if g in gene_index] for lay in domain_high}
    grad_idx = [gene_index[g] for g in grad_genes]
    mt_idx = [gene_index[g] for g in mt_genes]
    fill_idx = [gene_index[g] for g in fill_genes]

    base_log = rng.normal(0.25, 0.35, size=len(all_genes))
    for gi in mt_idx:
        base_log[gi] = -1.0
    for gi in fill_idx:
        base_log[gi] = rng.normal(0.1, 0.25)
    base_rate = np.exp(base_log)
    lib = np.clip(np.exp(rng.normal(0.0, 0.18, size=n_spots)), 0.55, 1.8)
    rates = base_rate[None, :] * lib[:, None]
    layer_arr = np.asarray(layers)
    for lay, inds in high_by_layer.items():
        rows_mask = layer_arr == lay
        rates[np.ix_(rows_mask, np.asarray(inds, dtype=int))] *= np.exp(2.3)
    # smooth spatial gradient along x (major) and y (minor)
    x_norm = (coords_arr[:, 0] - (ncols - 1) / 2.0) / (ncols - 1)
    y_norm = (coords_arr[:, 1] - (nrows - 1) / 2.0) / (nrows - 1)
    grad_effect = 2.6 * (0.75 * x_norm + 0.25 * y_norm)
    rates[:, np.asarray(grad_idx, dtype=int)] *= np.exp(grad_effect)[:, None]
    counts = rng.poisson(rates).astype(np.float32)
    assert int((counts > 0).sum(axis=0).min()) >= 3
    raw_df = pd.DataFrame(counts, index=spots, columns=all_genes)
    ad = AnnData(
        X=sp.csr_matrix(counts),
        obs=pd.DataFrame({"in_tissue": np.ones(n_spots, dtype=int), "layer": layers}, index=spots),
        var=pd.DataFrame(index=all_genes),
    )
    ad.obsm["spatial"] = coords_arr
    h5ad = tmp / "synthetic_spatial.h5ad"
    ad.write_h5ad(h5ad)
    return {
        "h5ad": h5ad,
        "raw_df": raw_df,
        "spots": spots,
        "coords": coords_arr,
        "layers": layers,
        "genes": all_genes,
        "domain_high": {k: set(v) for k, v in domain_high.items()},
        "grad_genes": set(grad_genes),
        "fill_genes": set(fill_genes),
        "hallmark_truth": hallmark_truth,
        "lr_truth": lr_truth,
    }


@unittest.skipUnless(importlib.util.find_spec("scanpy") is not None and importlib.util.find_spec("squidpy") is not None, "需要 scanpy 与 squidpy 运行空间深度测试")
class SpatialDeepSyntheticTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = Path(tempfile.mkdtemp(prefix="omicsflow_spatial_deep_test_"))
        cls.truth = _make_synthetic(cls._tmp)
        cls.base_pkg = cls._tmp / "base_pkg"
        run_spatial(
            cls.truth["h5ad"],
            cls.base_pkg,
            name="synthetic_spatial",
            n_clusters=3,
            seed=123,
            marker_genes="SLC17A7,SATB2,MBP,PLP1,GFAP,SNAP25",
            n_top_genes=2000,
            n_pcs=20,
        )
        cls.pkg = cls._tmp / "pkg_deep"
        shutil.copytree(cls.base_pkg, cls.pkg, symlinks=True)
        cls.manifest = run_spatial_deep(cls.pkg, seed=123, alpha=0.05)
        cls.manifest_file = json.loads(
            (cls.pkg / "0.SupFile" / "spatial_deep_manifest.json").read_text(encoding="utf-8")
        )
        dom = pd.read_csv(cls.pkg / "04.Clustering_SpatialDomains" / "spatial_domains.tsv", sep="\t")
        cls.domains = dom
        cls.layer_cluster: dict[str, str] = {}
        for lay, sub in dom.groupby("layer"):
            cls.layer_cluster[str(lay)] = str(sub["spatial_cluster"].astype(str).value_counts().idxmax())
        cls.cluster_layer = {v: k for k, v in cls.layer_cluster.items()}

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls._tmp, ignore_errors=True)

    def _table(self, level: str, name: str) -> pd.DataFrame:
        return pd.read_csv(self.pkg / level / "deep" / "tables" / f"{name}.tsv", sep="\t")

    def _reconstruct_expr(self) -> tuple[pd.DataFrame, list[str]]:
        """Recompute the delivered log-normalized expression matrix in package spot order."""
        raw = self.truth["raw_df"]
        spots = self.domains["spot"].astype(str).tolist()
        counts = raw.reindex(index=spots)
        keep = (counts > 0).sum(axis=0) >= (3 if len(spots) >= 100 else 1)
        genes = [g for g, flag in zip(counts.columns, keep.to_numpy()) if flag]
        X = counts.loc[:, genes].to_numpy(dtype=np.float64).T  # genes x spots
        X = X / np.maximum(X.sum(axis=0, keepdims=True), 1e-9) * 1e4
        X = np.log1p(X)
        return pd.DataFrame(X, index=genes, columns=spots), spots

    # ------------------------------------------------------------ contract
    def test_manifest_contract_and_coverage(self):
        m = self.manifest
        self.assertEqual(m["family"], "spatial_deep")
        self.assertEqual(set(m.keys()), {"family", "figures", "tables", "summary"})
        self.assertEqual(m, self.manifest_file)
        self.assertGreaterEqual(len(m["figures"]), 60)
        self.assertGreaterEqual(len(m["tables"]), 45)
        fig_ids = [f["id"] for f in m["figures"]]
        tab_ids = [t["id"] for t in m["tables"]]
        self.assertEqual(len(fig_ids), len(set(fig_ids)))
        self.assertEqual(len(tab_ids), len(set(tab_ids)))
        png_digests = set()
        for fig in m["figures"]:
            for key in ("id", "title", "caption", "how_to", "png", "pdf", "method", "params"):
                self.assertIn(key, fig)
            for key in ("png", "pdf"):
                self.assertFalse(Path(fig[key]).is_absolute())
                self.assertNotIn("\\", fig[key])
            self.assertEqual(Path(fig["png"]).stem, Path(fig["pdf"]).stem)
            png_path = self.pkg / fig["png"]
            pdf_path = self.pkg / fig["pdf"]
            self.assertTrue(png_path.is_file(), fig["png"])
            self.assertTrue(pdf_path.is_file(), fig["pdf"])
            self.assertIn(fig["png"].split("/")[0], LEVELS)
            self.assertIn("/deep/figures/", fig["png"])
            self.assertIn("/deep/figures/", fig["pdf"])
            digest = _file_digest(png_path)
            self.assertNotIn(digest, png_digests, f"duplicate PNG content: {fig['id']}")
            png_digests.add(digest)
            self.assertRegex(fig["caption"], r"[\u4e00-\u9fff]")
            self.assertRegex(fig["method"], r"[\u4e00-\u9fff]")
            self.assertRegex(fig["how_to"], r"[\u4e00-\u9fff]")
            self.assertRegex(fig["caption"], r"\d")
            pdf_bytes = pdf_path.read_bytes()
            self.assertNotIn(b"CreationDate", pdf_bytes)
            self.assertNotIn(b"ModDate", pdf_bytes)
        for tab in m["tables"]:
            for key in ("id", "path", "title", "caption", "rows", "columns"):
                self.assertIn(key, tab)
            self.assertFalse(Path(tab["path"]).is_absolute())
            self.assertIn("/deep/tables/", tab["path"])
            self.assertTrue((self.pkg / tab["path"]).is_file())
            self.assertGreater(tab["rows"], 0)
            self.assertGreater(len(tab["columns"]), 0)
            df = pd.read_csv(self.pkg / tab["path"], sep="\t")
            self.assertEqual(len(df), tab["rows"])
        text = json.dumps(m, ensure_ascii=False)
        self.assertNotIn("/Users/", text)
        self.assertNotIn("/private/", text)
        self.assertNotIn(str(self._tmp), text)
        self.assertNotIn("synthetic_spatial", text)
        self.assertEqual(m["summary"]["n_figures"], len(m["figures"]))
        self.assertEqual(m["summary"]["n_tables"], len(m["tables"]))
        self.assertEqual(m["summary"]["modules"].get("qc"), "ok")
        self.assertEqual(m["summary"]["modules"].get("normalization"), "ok")
        self.assertEqual(m["summary"]["modules"].get("spatial_domains"), "ok")
        self.assertEqual(m["summary"]["modules"].get("neighborhood"), "ok")
        self.assertEqual(m["summary"]["modules"].get("markers"), "ok")
        self.assertEqual(m["summary"]["modules"].get("ligand_receptor"), "ok")
        self.assertEqual(m["summary"]["modules"].get("deconvolution"), "ok")
        self.assertEqual(m["summary"]["modules"].get("svg"), "ok")
        for lvl in LEVELS:
            self.assertGreater(m["summary"]["levels"][lvl]["figures"], 0, lvl)
            self.assertGreater(m["summary"]["levels"][lvl]["tables"], 0, lvl)
            deep_dir = self.pkg / lvl / "deep"
            self.assertTrue((deep_dir / "readme.txt").is_file())
            self.assertTrue((deep_dir / "figures").is_dir())
            self.assertTrue((deep_dir / "tables").is_dir())
        self.assertGreaterEqual(m["summary"]["counts"]["figure_files_png_pdf"], 120)

    # ------------------------------------------------------------ known truth
    def test_domain_svg_marker_and_trajectory_truth(self):
        dom = self.domains
        # base spatial domains align with planted layers and deep uses the same delivered spots
        self.assertEqual(len(self.layer_cluster), 3)
        self.assertEqual(len(set(self.layer_cluster.values())), 3)
        ari_like = float(
            (dom["spatial_cluster"].astype(str) == dom["layer"].astype(str).map(
                {k: v for k, v in self.layer_cluster.items()})).mean()
        )
        self.assertGreaterEqual(ari_like, 0.75)
        self.assertEqual(int(self.manifest["summary"]["inputs"]["n_spots"]), len(dom))
        self.assertEqual(int(self.manifest["summary"]["inputs"]["n_domains"]), 3)
        self.assertTrue(self.manifest["summary"]["inputs"]["has_coordinates"])
        self.assertTrue(self.manifest["summary"]["inputs"]["has_expression_matrix"])
        # deep tables respect delivered spot count
        comp = self._table("04.Clustering_SpatialDomains", "domain_composition_by_layer")
        self.assertEqual(set(comp["category"].astype(str)), {"L0", "L1", "L2"})
        # markers: planted genes are enriched in their corresponding spatial clusters
        markers = pd.read_csv(self.pkg / "07.Markers_Overlay" / "markers.tsv", sep="\t")
        for layer, cluster in self.layer_cluster.items():
            top = markers[markers["cluster"].astype(str) == cluster].sort_values("rank", kind="mergesort").head(20)
            planted = self.truth["domain_high"][layer]
            self.assertGreaterEqual(len(set(top["gene"].astype(str)) & planted), 2, layer)
        # SVG: planted gradient genes are spatially structured and permutation-significant
        svg_top = self._table("05.SpatiallyVariableGenes", "svg_top")
        self.assertGreaterEqual(len(set(svg_top["gene"].astype(str)).intersection(self.truth["grad_genes"])), 2)
        perm = self._table("05.SpatiallyVariableGenes", "svg_permutation")
        grad_perm = perm[perm["gene"].astype(str).isin(self.truth["grad_genes"])]
        self.assertGreater(len(grad_perm), 0)
        self.assertTrue(grad_perm["significant_perm"].astype(bool).all())
        self.assertTrue((grad_perm["observed_moran_i"].astype(float) > 0.15).all())
        # trajectory: finite pseudotime and gradient genes track it
        pt = self._table("04.Clustering_SpatialDomains", "trajectory_pseudotime")
        self.assertEqual(len(pt), len(dom))
        self.assertTrue(np.isfinite(pt["pseudotime"].astype(float)).all())
        self.assertAlmostEqual(float(pt["pseudotime"].min()), 0.0, places=6)
        self.assertAlmostEqual(float(pt["pseudotime"].max()), 1.0, places=6)
        tc = self._table("04.Clustering_SpatialDomains", "trajectory_gene_correlations")
        grad_corr = tc[tc["gene"].astype(str).isin(self.truth["grad_genes"])]
        self.assertGreater(len(grad_corr), 0)
        self.assertGreater(float(grad_corr["spearman_rho"].abs().max()), 0.35)
        self.assertIn(
            str(grad_corr.loc[grad_corr["spearman_rho"].abs().idxmax(), "gene"]),
            set(tc.sort_values("spearman_rho", key=lambda s: s.abs(), ascending=False).head(20)["gene"].astype(str)),
        )

    def test_enrichment_tumor_cnv_lr_deconv_truth(self):
        cl = self.layer_cluster
        # ORA: planted Hallmark programs are enriched in the matching domain marker sets
        ora = self._table("07.Markers_Overlay", "enrichment_ora_top")
        hall = ora[ora["collection"].astype(str) == "hallmark"]
        for term, layer in self.truth["hallmark_truth"].items():
            sub = hall[(hall["gene_set"].astype(str) == cl[layer]) & (hall["term"].astype(str) == term)]
            self.assertEqual(len(sub), 1, (term, layer, sub))
            row = sub.iloc[0]
            self.assertGreaterEqual(int(row["n_hit"]), 3, term)
            self.assertLess(float(row["pvalue"]), 0.05, term)
            self.assertTrue(bool(row["significant"]), term)
        # GSEA: matching Hallmark terms have positive NES and small permutation p
        gsea = self._table("07.Markers_Overlay", "enrichment_gsea_hallmark")
        for term, layer in self.truth["hallmark_truth"].items():
            sub = gsea[(gsea["domain"].astype(str) == cl[layer]) & (gsea["term"].astype(str) == term)]
            self.assertEqual(len(sub), 1, term)
            row = sub.iloc[0]
            self.assertGreater(float(row["nes"]), 1.0, term)
            self.assertLess(float(row["pvalue_perm"]), 0.10, term)
            self.assertEqual(str(row["direction"]), "enriched_in_domain")
        # tumor signatures: definitions include tumour-related Hallmark categories, scores track plantings
        defs = self._table("07.Markers_Overlay", "tumor_signature_definitions")
        scored = defs[(defs["scored"].astype(bool)) & (defs["tumor_related"].astype(bool))]
        self.assertIn("HALLMARK_HYPOXIA", set(scored["signature"]))
        self.assertIn("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", set(scored["signature"]))
        ts = self._table("07.Markers_Overlay", "tumor_signature_spot_scores")
        self.assertEqual(len(ts), len(self.domains))
        for col in ("HALLMARK_HYPOXIA", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "HALLMARK_ANGIOGENESIS"):
            self.assertIn(col, ts.columns)
            self.assertTrue(np.isfinite(ts[col].astype(float)).all())
            self.assertTrue((ts[col].astype(float).abs() <= 1.0001).all())
        ds = self._table("07.Markers_Overlay", "tumor_signature_domain_scores")
        for term, layer in (
            ("HALLMARK_HYPOXIA", "L1"),
            ("HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "L2"),
            ("HALLMARK_ANGIOGENESIS", "L0"),
        ):
            sub = ds[ds["signature"].astype(str) == term].set_index("domain")["mean_score"].astype(float)
            self.assertGreater(float(sub.loc[cl[layer]]), float(sub.drop(cl[layer]).mean()), (term, layer, sub))
        # CNV: honest status, either real mapped windows or explicit NOT_APPLICABLE
        cnv = self._table("07.Markers_Overlay", "cnv_status")
        self.assertIn(str(cnv["status"].iloc[0]), {"ok", "NOT_APPLICABLE"})
        fig_names = {f["id"].rsplit(".", 1)[-1] for f in self.manifest["figures"]}
        if str(cnv["status"].iloc[0]) == "ok":
            ws = self._table("07.Markers_Overlay", "cnv_window_summary")
            self.assertGreater(len(ws), 0)
            self.assertIn("cnv_window_heatmap", fig_names)
        else:
            self.assertNotIn("cnv_window_heatmap", fig_names)
            self.assertNotIn("cnv_burden_spatial_map", fig_names)
        # ligand-receptor: curated pairs include planted TGFB1/TGFBR1 and permutation z is high
        lr_status = self._table("08.LigandReceptor", "lr_status")
        self.assertEqual(str(lr_status["status"].iloc[0]), "ok")
        lim = " ".join(lr_status["limitation"].astype(str)).lower()
        self.assertIn("no protein", lim)
        self.assertIn("exploratory", lim)
        lr = self._table("08.LigandReceptor", "lr_scores")
        for lig, rec, src_layer, tgt_layer in self.truth["lr_truth"]:
            sub = lr[
                (lr["ligand"].astype(str) == lig)
                & (lr["receptor"].astype(str) == rec)
                & (lr["source_domain"].astype(str) == cl[src_layer])
                & (lr["target_domain"].astype(str) == cl[tgt_layer])
            ]
            self.assertEqual(len(sub), 1, (lig, rec, src_layer, tgt_layer))
            row = sub.iloc[0]
            self.assertGreater(float(row["z_perm"]), 2.0, (lig, rec))
            self.assertLess(float(row["pvalue_enrichment"]), 0.05, (lig, rec))
            self.assertGreater(float(row["score_product"]), float(row["null_mean"]))
        # deconvolution: marker-based relative proportions, planted cell types track domains
        deconv_status = self._table("09.Deconvolution", "deconv_status")
        self.assertEqual(str(deconv_status["status"].iloc[0]), "ok")
        self.assertFalse(bool(deconv_status["reference_used"].iloc[0]))
        self.assertIn("relative", str(deconv_status["method"].iloc[0]).lower())
        self.assertIn("not absolute", str(deconv_status["limitation"].iloc[0]).lower())
        panels = self._table("09.Deconvolution", "celltype_panels")
        for pid in ("Excitatory_neurons", "Inhibitory_neurons", "Astrocytes", "Macrophages"):
            self.assertIn(pid, set(panels["panel_id"]))
        spot_scores = self._table("09.Deconvolution", "deconv_spot_scores")
        prop_cols = [c for c in spot_scores.columns if c.startswith("prop_")]
        self.assertGreaterEqual(len(prop_cols), 4)
        prop_sum = spot_scores[prop_cols].astype(float).sum(axis=1)
        self.assertTrue(np.allclose(prop_sum.to_numpy(), 1.0, atol=2e-5))
        dom_comp = self._table("09.Deconvolution", "deconv_domain_composition")
        dmap = dom_comp.set_index("domain")
        self.assertEqual(str(dmap.loc[cl["L0"], "dominant_label"]), "Excitatory neurons")
        self.assertIn(str(dmap.loc[cl["L1"], "dominant_label"]), {"Inhibitory neurons", "Macrophages", "Microglia"})
        self.assertEqual(str(dmap.loc[cl["L2"], "dominant_label"]), "Astrocytes")
        for layer, pid in (("L0", "Excitatory_neurons"), ("L1", "Inhibitory_neurons"),
                           ("L1", "Macrophages"), ("L2", "Astrocytes")):
            vals = dmap[f"prop_{pid}"].astype(float)
            self.assertGreater(float(vals.loc[cl[layer]]), float(vals.drop(cl[layer]).mean()), (layer, pid, vals))
        # spot annotation honest confidence strata
        ann = self._table("09.Deconvolution", "deconv_spot_scores")
        self.assertEqual(len(ann), len(self.domains))
        self.assertTrue(set(ann["confidence"].astype(str)) <= {"high", "moderate", "low"})

    # ------------------------------------------------------------ determinism
    def test_byte_identical_repeat(self):
        pkg2 = self._tmp / "pkg_repeat"
        shutil.copytree(self.base_pkg, pkg2, symlinks=True)
        m2 = run_spatial_deep(pkg2, seed=123, alpha=0.05)
        self.assertEqual(self.manifest, m2)
        mf1 = self.pkg / "0.SupFile" / "spatial_deep_manifest.json"
        mf2 = pkg2 / "0.SupFile" / "spatial_deep_manifest.json"
        self.assertEqual(_file_digest(mf1), _file_digest(mf2))
        for fig in self.manifest["figures"]:
            for key in ("png", "pdf"):
                p1, p2 = self.pkg / fig[key], pkg2 / fig[key]
                self.assertTrue(p1.is_file())
                self.assertEqual(_file_digest(p1), _file_digest(p2), f"{fig['id']} {key} differs")
        for tab in self.manifest["tables"]:
            p1, p2 = self.pkg / tab["path"], pkg2 / tab["path"]
            self.assertTrue(p1.is_file())
            self.assertEqual(_file_digest(p1), _file_digest(p2), f"{tab['id']} differs")

    # ------------------------------------------------------------ R reference
    def test_r_reference_matches(self):
        if not shutil.which("Rscript") or not R_SCRIPT.is_file():
            self.skipTest("Rscript unavailable")
        out_dir = self._tmp / "r_ref"
        out_dir.mkdir(exist_ok=True)
        prefix = out_dir / "ref"
        expr_df, spots = self._reconstruct_expr()
        genes_upper = {g.upper() for g in expr_df.index}
        expr_path = out_dir / "expr.tsv"
        expr_df.to_csv(expr_path, sep="\t", index_label="gene", float_format="%.10g")
        spots_df = self.domains[["spot", "x", "y", "spatial_cluster"]].copy()
        spots_df = spots_df.rename(columns={"spatial_cluster": "domain"})
        pt = self._table("04.Clustering_SpatialDomains", "trajectory_pseudotime")
        spots_df = spots_df.merge(pt[["spot", "pseudotime"]], on="spot", how="left")
        spots_path = out_dir / "spots.tsv"
        spots_df.to_csv(spots_path, sep="\t", index=False)
        # Hallmark gene sets mapped to the synthetic universe
        gmt = _read_gmt()
        gs_rows = []
        for term, members in gmt.items():
            mapped = [g for g in members if g.upper() in genes_upper]
            if 5 <= len(set(g.upper() for g in mapped)) <= 500:
                for g in mapped:
                    gs_rows.append({"collection": "hallmark", "term": term, "gene": g})
        gs_path = out_dir / "gene_sets.tsv"
        pd.DataFrame(gs_rows).to_csv(gs_path, sep="\t", index=False)
        # marker sets replicated from package marker/svg tables using deep's top-30 rule
        markers = pd.read_csv(self.pkg / "07.Markers_Overlay" / "markers.tsv", sep="\t")
        rank_col = "rank" if "rank" in markers.columns else "score"
        marker_sets: dict[str, set[str]] = {}
        for d, sub in markers.groupby(markers["cluster"].astype(str), sort=True):
            sub = sub.copy()
            sub["_rank"] = pd.to_numeric(sub[rank_col], errors="coerce")
            sub["_padj"] = pd.to_numeric(sub["padj"], errors="coerce") if "padj" in sub.columns else np.nan
            sub = sub.sort_values(["_padj", "_rank"], ascending=[True, True], na_position="last", kind="mergesort")
            sel = sub.head(60)
            genes = [str(g).upper() for g in sel["gene"].astype(str) if str(g).upper() in genes_upper]
            if len(genes) < min(10, len(sub)):
                genes = [str(g).upper() for g in sub["gene"].astype(str)[:50] if str(g).upper() in genes_upper]
            if genes:
                marker_sets[str(d)] = set(genes[:30])
        svg = pd.read_csv(self.pkg / "05.SpatiallyVariableGenes" / "svg_moran.tsv", sep="\t")
        svg["_padj"] = pd.to_numeric(svg["padj"], errors="coerce") if "padj" in svg.columns else np.nan
        svg = svg.sort_values("_padj", kind="mergesort")
        svg_genes = [str(g).upper() for g in svg["gene"].astype(str).head(60) if str(g).upper() in genes_upper]
        if len(svg_genes) >= 3:
            marker_sets["SVG_top"] = set(svg_genes[:50])
        ms_rows = [{"gene_set": k, "gene": g} for k in sorted(marker_sets) for g in sorted(marker_sets[k])]
        ms_path = out_dir / "marker_sets.tsv"
        pd.DataFrame(ms_rows).to_csv(ms_path, sep="\t", index=False)
        # panels: qualified panels from deep output and their present markers
        panels_tab = self._table("09.Deconvolution", "celltype_panels")
        spot_scores = self._table("09.Deconvolution", "deconv_spot_scores")
        qualified = [c[len("score_"):] for c in spot_scores.columns if c.startswith("score_")]
        pn_rows = []
        for pid in qualified:
            row = panels_tab[panels_tab["panel_id"].astype(str) == pid]
            if not len(row):
                continue
            present = [g for g in str(row["present_markers"].iloc[0]).split(";") if g]
            for g in present:
                pn_rows.append({"panel_id": pid, "gene": g})
        panels_path = out_dir / "panels.tsv"
        pd.DataFrame(pn_rows).to_csv(panels_path, sep="\t", index=False)
        # signatures: planted tumour Hallmark signatures present in the output
        sig_terms = ["HALLMARK_HYPOXIA", "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                     "HALLMARK_ANGIOGENESIS", "HALLMARK_E2F_TARGETS"]
        tumor_spot = self._table("07.Markers_Overlay", "tumor_signature_spot_scores")
        sig_rows = []
        for sig in sig_terms:
            if sig not in tumor_spot.columns:
                continue
            for g in gmt.get(sig, []):
                if g.upper() in genes_upper:
                    sig_rows.append({"signature": sig, "gene": g})
        sig_path = out_dir / "signatures.tsv"
        pd.DataFrame(sig_rows).to_csv(sig_path, sep="\t", index=False)
        # ligand-receptor pairs present in deep output
        lr = pd.read_csv(self.pkg / "08.LigandReceptor" / "deep" / "tables" / "lr_scores.tsv", sep="\t")
        pairs = lr[["ligand", "receptor"]].drop_duplicates().reset_index(drop=True)
        pairs_path = out_dir / "pairs.tsv"
        pairs.to_csv(pairs_path, sep="\t", index=False)
        cp = subprocess.run(
            [
                "Rscript", str(R_SCRIPT),
                "--expr", str(expr_path), "--spots", str(spots_path),
                "--out-prefix", str(prefix),
                "--gene-sets", str(gs_path), "--marker-sets", str(ms_path),
                "--panels", str(panels_path), "--signatures", str(sig_path),
                "--pairs", str(pairs_path), "--alpha", "0.05",
            ],
            capture_output=True, text=True, timeout=180,
        )
        self.assertEqual(cp.returncode, 0, cp.stderr[-2000:])
        # 1) Moran's I vs deep 6-NN permutation observed values
        r_moran = pd.read_csv(str(prefix) + "_moran.tsv", sep="\t")
        d_perm = self._table("05.SpatiallyVariableGenes", "svg_permutation")
        merged = d_perm.merge(r_moran, on="gene", suffixes=("_deep", "_r"))
        self.assertEqual(len(merged), len(d_perm))
        self.assertTrue(np.allclose(merged["observed_moran_i"], merged["moran_i"],
                                    rtol=1e-5, atol=1e-5))
        # 2) domain means vs base delivery table
        r_dom = pd.read_csv(str(prefix) + "_domain_means.tsv", sep="\t")
        base_dm = pd.read_csv(self.pkg / "04.Clustering_SpatialDomains" / "domain_mean_expression.tsv", sep="\t")
        base_long = base_dm.melt(id_vars=base_dm.columns[0], var_name="domain", value_name="mean_base")
        base_long = base_long.rename(columns={base_dm.columns[0]: "gene"})
        merged = r_dom.merge(base_long, on=["gene", "domain"], suffixes=("_r", "_base"))
        self.assertEqual(len(merged), len(r_dom))
        self.assertTrue(np.allclose(merged["mean_expression"], merged["mean_base"], atol=2e-4))
        # 3) ORA hypergeometric p and BH padj for Hallmark
        if (Path(str(prefix) + "_ora.tsv")).is_file():
            r_ora = pd.read_csv(str(prefix) + "_ora.tsv", sep="\t")
            d_ora = self._table("07.Markers_Overlay", "enrichment_ora_top")
            dh = d_ora[d_ora["collection"].astype(str) == "hallmark"]
            self.assertGreater(len(dh), 0)
            merged = dh.merge(r_ora, on=["gene_set", "collection", "term"], suffixes=("_deep", "_r"))
            self.assertEqual(len(merged), len(dh))
            self.assertTrue(np.allclose(merged["pvalue_deep"], merged["pvalue_r"], rtol=1e-6, atol=1e-10))
            self.assertTrue(np.allclose(merged["padj_deep"], merged["padj_r"], rtol=1e-5, atol=1e-10))
        # 4) marker-panel scores and softmax relative proportions
        r_panel = pd.read_csv(str(prefix) + "_panels.tsv", sep="\t")
        d_long = spot_scores.melt(
            id_vars=["spot"], value_vars=[f"score_{p}" for p in qualified],
            var_name="panel_col", value_name="score_deep",
        )
        d_long["panel_id"] = d_long["panel_col"].str[len("score_"):]
        d_prop = spot_scores.melt(
            id_vars=["spot"], value_vars=[f"prop_{p}" for p in qualified],
            var_name="panel_col", value_name="prop_deep",
        )
        d_prop["panel_id"] = d_prop["panel_col"].str[len("prop_"):]
        merged = r_panel.merge(d_long[["spot", "panel_id", "score_deep"]],
                               on=["spot", "panel_id"], suffixes=("_r", "_deep"))
        merged = merged.merge(d_prop[["spot", "panel_id", "prop_deep"]], on=["spot", "panel_id"])
        self.assertEqual(len(merged), len(r_panel))
        self.assertTrue(np.allclose(merged["score"], merged["score_deep"], atol=2e-5))
        self.assertTrue(np.allclose(merged["relative_proportion"], merged["prop_deep"], atol=2e-5))
        # 5) rank-based tumour signature scores
        if sig_rows and (Path(str(prefix) + "_signatures.tsv")).is_file():
            r_sig = pd.read_csv(str(prefix) + "_signatures.tsv", sep="\t")
            sigs = sorted(r_sig["signature"].unique())
            d_sig = tumor_spot.melt(id_vars=["spot"], value_vars=sigs,
                                    var_name="signature", value_name="score_deep")
            merged = r_sig.merge(d_sig, on=["spot", "signature"])
            self.assertEqual(len(merged), len(r_sig))
            self.assertTrue(np.allclose(merged["score"], merged["score_deep"], atol=2e-5))
        # 6) ligand-receptor domain product scores
        r_pairs = pd.read_csv(str(prefix) + "_pairs.tsv", sep="\t")
        merged = lr.merge(r_pairs, on=["ligand", "receptor", "source_domain", "target_domain"],
                          suffixes=("_deep", "_r"))
        self.assertEqual(len(merged), len(r_pairs))
        for col in ("ligand_mean", "receptor_mean", "score_product"):
            self.assertTrue(np.allclose(merged[f"{col}_deep"], merged[f"{col}_r"], atol=3e-5))
        # 7) trajectory Spearman correlations
        if (Path(str(prefix) + "_trajectory.tsv")).is_file():
            r_tr = pd.read_csv(str(prefix) + "_trajectory.tsv", sep="\t")
            d_tr = self._table("04.Clustering_SpatialDomains", "trajectory_gene_correlations")
            merged = d_tr.merge(r_tr, on="gene", suffixes=("_deep", "_r"))
            self.assertGreater(len(merged), 10)
            self.assertTrue(np.allclose(merged["spearman_rho_deep"], merged["spearman_rho_r"], atol=2e-5))
            self.assertTrue(np.allclose(merged["pvalue_deep"], merged["pvalue_r"], rtol=1e-4, atol=1e-12))

    # ------------------------------------------------------------ degradation
    def test_empty_package_degrades_without_crash(self):
        pkg = self._tmp / "empty_pkg"
        pkg.mkdir(exist_ok=True)
        m = run_spatial_deep(pkg, seed=123)
        self.assertEqual(m["family"], "spatial_deep")
        self.assertIn(m["summary"]["status"], {"NOT_APPLICABLE", "degraded"})
        self.assertTrue((pkg / "0.SupFile" / "spatial_deep_manifest.json").is_file())
        self.assertNotIn(str(self._tmp), json.dumps(m, ensure_ascii=False))
        for tab in m["tables"]:
            self.assertTrue((pkg / tab["path"]).is_file())
            self.assertGreater(tab["rows"], 0)
        for fig in m["figures"]:
            self.assertTrue((pkg / fig["png"]).is_file())
            self.assertTrue((pkg / fig["pdf"]).is_file())
        self.assertNotEqual(m["summary"]["modules"].get("deconvolution"), "ok")
        self.assertNotEqual(m["summary"]["modules"].get("ligand_receptor"), "ok")
        self.assertNotEqual(m["summary"]["modules"].get("svg"), "ok")
        # no fabricated marker deconvolution/tumour figures
        fig_names = {f["id"].rsplit(".", 1)[-1] for f in m["figures"]}
        self.assertNotIn("deconv_domain_heatmap", fig_names)
        self.assertNotIn("tumor_signature_heatmap", fig_names)
        self.assertNotIn("lr_domain_pair_heatmap", fig_names)

    def test_no_expression_and_no_coordinates_degrade_honestly(self):
        # 1) no expression input (remove SupFile/params and raw input manifest)
        pkg_noexpr = self._tmp / "noexpr" / "pkg"
        shutil.copytree(self.base_pkg, pkg_noexpr, symlinks=True)
        alias = pkg_noexpr / "0.SupFile"
        if alias.is_symlink() or alias.is_file():
            alias.unlink()
        shutil.rmtree(pkg_noexpr / "98.SupFile", ignore_errors=True)
        shutil.rmtree(pkg_noexpr / "01.RawData", ignore_errors=True)
        m = run_spatial_deep(pkg_noexpr, seed=123)
        self.assertFalse(m["summary"]["inputs"]["has_expression_matrix"])
        self.assertNotIn("ERROR", set(m["summary"]["modules"].values()))
        self.assertNotIn(str(self._tmp), json.dumps(m, ensure_ascii=False))
        deconv = pd.read_csv(pkg_noexpr / "09.Deconvolution/deep/tables/deconv_status.tsv", sep="\t")
        self.assertEqual(str(deconv["status"].iloc[0]), "NOT_APPLICABLE")
        tumor = pd.read_csv(pkg_noexpr / "07.Markers_Overlay/deep/tables/tumor_signature_status.tsv", sep="\t")
        self.assertEqual(str(tumor["status"].iloc[0]), "NOT_APPLICABLE")
        lr = pd.read_csv(pkg_noexpr / "08.LigandReceptor/deep/tables/lr_status.tsv", sep="\t")
        self.assertEqual(str(lr["status"].iloc[0]), "NOT_APPLICABLE")
        fig_names = {f["id"].rsplit(".", 1)[-1] for f in m["figures"]}
        for forbidden in ("deconv_domain_heatmap", "tumor_signature_heatmap", "lr_domain_pair_heatmap",
                          "deconv_spatial_panel_grid"):
            self.assertNotIn(forbidden, fig_names)
        self.assertIn("deconvolution", {x["analysis"] for x in m["summary"]["not_applicable"]})
        self.assertIn("tumor_signature", {x["analysis"] for x in m["summary"]["not_applicable"]})
        self.assertIn("ligand_receptor", {x["analysis"] for x in m["summary"]["not_applicable"]})
        # 2) no coordinates: spatial maps/trajectory/CNV spatial degrade, non-spatial tables still work
        pkg_nocoord = self._tmp / "nocoord" / "pkg"
        shutil.copytree(self.base_pkg, pkg_nocoord, symlinks=True)
        dom_path = pkg_nocoord / "04.Clustering_SpatialDomains" / "spatial_domains.tsv"
        dom = pd.read_csv(dom_path, sep="\t").drop(columns=[c for c in ("x", "y") if c in pd.read_csv(dom_path, sep="\t", nrows=0).columns])
        dom.to_csv(dom_path, sep="\t", index=False)
        m2 = run_spatial_deep(pkg_nocoord, seed=123)
        self.assertFalse(m2["summary"]["inputs"]["has_coordinates"])
        self.assertNotIn("ERROR", set(m2["summary"]["modules"].values()))
        self.assertIn("trajectory", {x["analysis"] for x in m2["summary"]["not_applicable"]})
        traj_status = pd.read_csv(pkg_nocoord / "04.Clustering_SpatialDomains/deep/tables/trajectory_status.tsv", sep="\t")
        self.assertEqual(str(traj_status["status"].iloc[0]), "NOT_APPLICABLE")
        fig_names2 = {f["id"].rsplit(".", 1)[-1] for f in m2["figures"]}
        for forbidden in ("trajectory_spatial_map", "domain_spatial_map_a", "svg_top_spatial_grid",
                          "deconv_confidence_spatial_map"):
            self.assertNotIn(forbidden, fig_names2)
        # non-spatial expression analyses still produce real tables
        self.assertGreater(len(pd.read_csv(pkg_nocoord / "07.Markers_Overlay/deep/tables/enrichment_ora_top.tsv", sep="\t")), 0)
        self.assertGreater(len(pd.read_csv(pkg_nocoord / "07.Markers_Overlay/deep/tables/tumor_signature_spot_scores.tsv", sep="\t")), 0)
        self.assertNotIn(str(self._tmp), json.dumps(m2, ensure_ascii=False))


if __name__ == "__main__":
    unittest.main()
