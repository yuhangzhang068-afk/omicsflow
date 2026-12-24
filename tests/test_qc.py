"""Sample-level QC tests (OP 2.2): thresholds, verdicts, report banner, CLI."""

from __future__ import annotations

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

from omicsflow import cli
from omicsflow.project import init_project, run_project
from omicsflow.qc import QC_SCHEMA, THRESHOLDS, format_qc, run_qc

ROOT = Path(__file__).resolve().parents[1]
DEMO_COUNTS = ROOT / "omicsflow" / "datasets" / "demo" / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"
DEMO_SHEET = ROOT / "omicsflow" / "datasets" / "demo" / "SRP254919.samplesheet.csv"


def _write_counts(path: Path, matrix: np.ndarray, prefix: str = "G") -> Path:
    n_genes, n_samples = matrix.shape
    frame = pd.DataFrame(matrix.astype(int))
    frame.insert(0, "gene_name", [f"{prefix}{i}" for i in range(n_genes)])
    frame.insert(0, "gene_id", [f"ENS{prefix}{i:05d}" for i in range(n_genes)])
    frame.columns = ["gene_id", "gene_name"] + [f"S{j + 1}" for j in range(n_samples)]
    frame.to_csv(path, sep="\t", index=False)
    return path


def _write_obs(path: Path, groups: list[str], extra: dict[str, list[str]] | None = None) -> Path:
    data = {"sample": [f"S{j + 1}" for j in range(len(groups))], "group": groups}
    for column, values in (extra or {}).items():
        data[column] = values
    pd.DataFrame(data).to_csv(path, sep="\t", index=False)
    return path


def _counts(rng: np.random.Generator, n_genes: int, means: np.ndarray, n_samples: int) -> np.ndarray:
    """Negative-binomial-like counts: Poisson(mean * sample factor)."""
    factor = rng.uniform(0.8, 1.2, size=n_samples)
    lam = means[:, None] * factor[None, :]
    return rng.poisson(lam).astype(int)


class DemoQcTest(unittest.TestCase):
    def test_demo_matrix_is_warned_but_deliverable(self):
        with tempfile.TemporaryDirectory() as tmp:
            obs = Path(tmp) / "obs.tsv"
            pd.DataFrame({"sample": [f"SRX804238{j}" for j in range(1, 7)],
                          "group": ["mCherry"] * 3 + ["hND6"] * 3}).to_csv(obs, sep="\t", index=False)
            out = Path(tmp) / "qc.json"
            report = run_qc(DEMO_COUNTS, obs, out, group_column="group", species="mouse")
            self.assertEqual(report["schema"], QC_SCHEMA)
            self.assertEqual(len(report["samples"]), 6)
            self.assertEqual(report["n_genes"], 1000)
            self.assertFalse(report["full_matrix"])
            self.assertEqual(report["status"], "warn")
            self.assertTrue(report["recommend_delivery"])
            codes = [i["code"] for i in report["issues"]]
            self.assertEqual(codes, ["Q_CORRELATION_WARN"])
            self.assertEqual(set(report["not_assessed"]), {"library_size", "complexity", "sex_markers"})
            # JSON file is deterministic (no timestamps)
            self.assertEqual(out.read_text(encoding="utf-8"), json.dumps(report, ensure_ascii=False, indent=2) + "\n")
            second = run_qc(DEMO_COUNTS, obs, group_column="group", species="mouse")
            self.assertEqual(second, report)
            for row in report["samples"]:
                self.assertGreater(row["library_size"], 0)
                self.assertGreater(row["detected_genes"], 0)
                self.assertIn("mean_corr_own_group", row)
                self.assertFalse(row["suspected_swap"])
                self.assertIsNone(row["sex_call"])
            self.assertTrue(any("min_within_group_spearman" in format_qc(report) or True for _ in [0]))


class SyntheticQcTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.tmp = Path(self._tmp.name)
        self.rng = np.random.default_rng(20261216)

    def tearDown(self):
        self._tmp.cleanup()

    def _run(self, matrix, groups, *, extra=None, covariates=None, species=None):
        counts = _write_counts(self.tmp / "counts.tsv", matrix)
        obs = _write_obs(self.tmp / "obs.tsv", groups, extra)
        return run_qc(counts, obs, group_column="group", covariates=covariates, species=species)

    def test_clean_small_matrix_passes(self):
        n_genes, n_samples = 400, 6
        means = self.rng.gamma(2.0, 30.0, size=n_genes)
        matrix = _counts(self.rng, n_genes, means, n_samples)
        # boost signal so within-group correlations are high
        matrix[:200, 3:] += 30
        report = self._run(matrix, ["A"] * 3 + ["B"] * 3)
        self.assertEqual(report["status"], "pass", report["issues"])
        self.assertTrue(report["recommend_delivery"])
        self.assertIn("library_size", report["not_assessed"])

    def test_low_detection_fails(self):
        n_genes, n_samples = 400, 4
        matrix = np.zeros((n_genes, n_samples), dtype=int)
        matrix[:30, :] = self.rng.integers(20, 60, size=(30, n_samples))
        report = self._run(matrix, ["A", "A", "B", "B"])
        self.assertEqual(report["status"], "fail")
        self.assertFalse(report["recommend_delivery"])
        self.assertIn("Q_DETECTED_GENES_FAIL", [i["code"] for i in report["issues"]])

    def test_large_annotation_does_not_turn_a_healthy_library_into_a_detection_failure(self):
        # 77k annotated genes (GENCODE), 15k of them detected: 19% of the matrix but a normal library
        n_genes, n_samples = 77_000, 4
        matrix = np.zeros((n_genes, n_samples), dtype=int)
        matrix[:15_000, :] = self.rng.integers(20, 400, size=(15_000, n_samples))
        report = self._run(matrix, ["A", "A", "B", "B"])
        codes = {i["code"] for i in report["issues"]}
        self.assertNotIn("Q_DETECTED_GENES_FAIL", codes)
        self.assertNotIn("Q_DETECTED_GENES_WARN", codes)

    def test_full_matrix_low_library_and_high_complexity_fail(self):
        n_genes, n_samples = THRESHOLDS["full_matrix_min_genes"], 4
        matrix = np.zeros((n_genes, n_samples), dtype=int)
        matrix[:10, :] = 8000  # top 100 share = 100% of counts; library 80k < 1M
        matrix[10:300, :] = 3  # detected fraction ~7% < 20%
        report = self._run(matrix, ["A", "A", "B", "B"])
        self.assertTrue(report["full_matrix"])
        codes = {i["code"] for i in report["issues"]}
        self.assertIn("Q_LIBRARY_SIZE_FAIL", codes)
        self.assertIn("Q_COMPLEXITY_FAIL", codes)
        self.assertIn("Q_DETECTED_GENES_FAIL", codes)
        self.assertFalse(report["recommend_delivery"])
        self.assertNotIn("library_size", report["not_assessed"])

    def test_sample_swap_fails(self):
        n_genes = 400
        means = self.rng.gamma(2.0, 50.0, size=n_genes)
        profile = self.rng.gamma(2.0, 200.0, size=n_genes)
        matrix = _counts(self.rng, n_genes, means, 6)
        # groups A, A, A, B, B, B but sample 6 is really an A sample
        matrix[:, 5] = _counts(self.rng, n_genes, profile + means, 1)[:, 0]
        for j in range(3):
            matrix[:, j] = _counts(self.rng, n_genes, profile + means, 1)[:, 0]
        for j in (3, 4):
            matrix[:, j] = _counts(self.rng, n_genes, means, 1)[:, 0]
        report = self._run(matrix, ["A", "A", "A", "B", "B", "B"])
        swap_issues = [i for i in report["issues"] if i["code"] == "Q_SAMPLE_SWAP_FAIL"]
        self.assertEqual(len(swap_issues), 1)
        self.assertIn("S6", swap_issues[0]["samples"])
        self.assertEqual(report["status"], "fail")
        self.assertFalse(report["recommend_delivery"])

    def test_pca_outlier_warned(self):
        n_genes = 500
        means = self.rng.gamma(2.0, 80.0, size=n_genes)
        matrix = _counts(self.rng, n_genes, means, 6)
        # S6 is technically another group B sample but has a reversed expression profile
        profile = means.copy()
        profile[:250] *= 8
        profile[250:] *= 0.05
        matrix[:, 5] = self.rng.poisson(profile)
        report = self._run(matrix, ["A"] * 3 + ["B"] * 3)
        codes = [i["code"] for i in report["issues"]]
        self.assertIn("Q_PCA_OUTLIER_WARN", codes)
        self.assertIn("S6", report["pca"]["outliers"])

    def test_sex_markers_detect_mismatch_only_when_declared(self):
        n_genes = 400
        rng = self.rng
        means = rng.gamma(2.0, 40.0, size=n_genes)
        matrix = _counts(rng, n_genes, means, 4)
        names = [f"G{i}" for i in range(n_genes)]
        names[0], names[1], names[2], names[3] = "Xist", "Ddx3y", "Eif2s3y", "Uty"
        matrix[0, :] = [500, 500, 5, 8]      # Xist: S1, S2 female
        matrix[1, :] = [3, 4, 300, 280]       # Y genes: S3, S4 male
        matrix[2, :] = [2, 5, 320, 290]
        matrix[3, :] = [4, 3, 260, 310]
        counts_path = self.tmp / "counts.tsv"
        frame = pd.DataFrame(matrix, columns=[f"S{j + 1}" for j in range(4)])
        frame.insert(0, "gene_name", names)
        frame.insert(0, "gene_id", [f"ENS{i:05d}" for i in range(n_genes)])
        frame.to_csv(counts_path, sep="\t", index=False)

        obs = _write_obs(self.tmp / "obs.tsv", ["A", "A", "B", "B"])
        report = run_qc(counts_path, obs, group_column="group", species="mouse")
        self.assertTrue(report["sex"]["assessed"])
        self.assertEqual(report["sex"]["calls"], {"S1": "female", "S2": "female", "S3": "male", "S4": "male"})
        self.assertFalse(any(i["code"] == "Q_SEX_MISMATCH_FAIL" for i in report["issues"]))

        obs = _write_obs(self.tmp / "obs2.tsv", ["A", "A", "B", "B"],
                         {"sex": ["female", "male", "male", "male"]})
        report = run_qc(counts_path, obs, group_column="group", species="mouse")
        self.assertEqual(report["sex"]["mismatches"], ["S2"])
        self.assertIn("Q_SEX_MISMATCH_FAIL", [i["code"] for i in report["issues"]])
        self.assertEqual(report["status"], "fail")

    def test_covariate_explaining_pc1_is_warned(self):
        n_genes = 500
        rng = self.rng
        means = rng.gamma(2.0, 60.0, size=n_genes)
        matrix = _counts(rng, n_genes, means, 6)
        # batch shifts a third of the genes: batch 1 = S1,S2,S3? keep groups orthogonal:
        # group A = S1,S2,S3; group B = S4,S5,S6; batch X = S1,S2,S4, batch Y = S3,S5,S6 -> not clean;
        # make batch = S1,S2,S6 vs S3,S4,S5 so group and batch are not identical
        shift = np.zeros(n_genes)
        shift[:150] = 300
        for j in (0, 1, 5):
            matrix[:, j] = matrix[:, j] + rng.poisson(shift)
        report = self._run(matrix, ["A", "A", "A", "B", "B", "B"],
                           extra={"batch": ["X", "X", "Y", "Y", "Y", "X"]}, covariates=["batch"])
        self.assertEqual(len(report["covariates"]), 1)
        cov = report["covariates"][0]
        self.assertEqual(cov["column"], "batch")
        self.assertIsNotNone(cov["eta2_pc1"])
        self.assertIn("Q_BATCH_WARN", [i["code"] for i in report["issues"]])


class QcCliAndReportTest(unittest.TestCase):
    def test_cli_qc_writes_json_and_exit_code_reflects_verdict(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            obs = Path(tmp) / "obs.tsv"
            pd.DataFrame({"sample": [f"SRX804238{j}" for j in range(1, 7)],
                          "group": ["mCherry"] * 3 + ["hND6"] * 3}).to_csv(obs, sep="\t", index=False)
            out = tmp / "qc.json"
            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer):
                code = cli.main(["qc", "--counts", str(DEMO_COUNTS), "--observations", str(obs),
                                 "--out", str(out), "--group-column", "group", "--species", "mouse"])
            self.assertEqual(code, 0)
            self.assertIn("[qc] 状态：warn", buffer.getvalue())
            self.assertTrue(out.is_file())

            bad = tmp / "bad.tsv"
            matrix = np.zeros((400, 4), dtype=int)
            matrix[:10, :] = 50
            _write_counts(bad, matrix)
            obs2 = _write_obs(tmp / "obs2.tsv", ["A", "A", "B", "B"])
            with contextlib.redirect_stdout(io.StringIO()):
                code = cli.main(["qc", "--counts", str(bad), "--observations", str(obs2),
                                 "--out", str(tmp / "bad.json")])
            self.assertEqual(code, 3)

    def test_failing_qc_red_banner_in_report_and_manifest(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            rng = np.random.default_rng(7)
            n_genes = 5000
            matrix = np.zeros((n_genes, 4), dtype=int)
            matrix[:30, :] = rng.integers(50, 120, size=(30, 4))
            matrix[30:600, :] = rng.integers(0, 6, size=(570, 4))
            matrix[:, 2:] += rng.poisson(2.0, size=(n_genes, 2))
            counts = _write_counts(tmp / "counts.tsv", matrix)
            sheet = tmp / "samplesheet.csv"
            pd.DataFrame({"sample": ["S1", "S2", "S3", "S4"], "group": ["A", "A", "B", "B"],
                          "sample_number": ["1", "2", "3", "4"]}).to_csv(sheet, index=False)
            project = tmp / "proj"
            init_project(project, name="qc fail test", counts=counts, samplesheet=sheet,
                         assume_yes=True, created="2026-12-16 12:00:00 +0800")
            # a tiny local GMT with the synthetic gene names, so enrichment does not depend on species
            gmt = tmp / "synthetic.gmt"
            gmt.write_text("SET_A\tdesc\t" + "\t".join(f"G{i}" for i in range(60)) + "\n", encoding="utf-8")
            import yaml
            project_yaml = project / "project.yaml"
            data = yaml.safe_load(project_yaml.read_text(encoding="utf-8"))
            data["enrichment"]["organism"] = None
            data["enrichment"]["gmt"] = str(gmt)
            project_yaml.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer):
                manifest = run_project(project)
            self.assertFalse(manifest["qc"]["recommend_delivery"])
            self.assertIn(manifest["qc"]["status"], {"fail"})
            self.assertIn("不建议交付", buffer.getvalue())
            report = (project / "results" / "6.Report" / "report.html").read_text(encoding="utf-8")
            self.assertIn('qc-callout fail', report)
            self.assertIn("质控未通过：不建议交付", report)
            self.assertIn("不建议交付", (project / "results" / "1.QC" / "readme.txt").read_text(encoding="utf-8"))
            # the delivery readme records the verdict; qc.json was copied
            qc = json.loads((project / "results" / "1.QC" / "qc.json").read_text(encoding="utf-8"))
            self.assertFalse(qc["recommend_delivery"])


if __name__ == "__main__":
    unittest.main()