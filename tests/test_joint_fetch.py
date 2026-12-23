"""Tests for the joint-analysis raw-data manifest and fetch script (no network access)."""

from __future__ import annotations

import hashlib
import json
import tempfile
import unittest
from pathlib import Path

try:
    import statsmodels  # noqa: F401  (analysis environment only)
except ImportError as exc:
    raise unittest.SkipTest("joint tests run in the analysis environment (.venv-sc)") from exc

from omicsflow.joint.common import LEVELS, MODALITY
from omicsflow.joint.fetch_data import SOURCES, fetch_all, sha256_file, verify_file, write_manifest
from omicsflow.joint.rawdata import prepare_rawdata


class JointFetchTests(unittest.TestCase):
    def test_sources_are_complete_and_unique(self):
        files = [s["file"] for s in SOURCES]
        self.assertEqual(len(files), len(set(files)))
        expectations = {
            "pancreas_refseq_rpkms_counts_3514sc.txt":
                "e51b72df9bbb4a5a6aed46ffb3345783dbce5b03d4718ca35b3ac45ce54e38c3",
            "E-MTAB-5061.sdrf.txt":
                "65161475631723b384fcacdb2bbcdfbcfcb93fcdfe25c58fa23f474e95e5572b",
            "E-MTAB-5061.idf.txt":
                "8a2569933ddcd91399c53923c71fdbe22c0940205c401f032cb72a05c13d0201",
            "GSE50244bulkeset.rds":
                "f69d2da109da630e0654b736bbe5ddaa1bb834288901d087ffedf9b3165c2db3",
        }
        for spec in SOURCES:
            self.assertEqual(spec["sha256"], expectations[spec["file"]])
            self.assertTrue(spec["url"].startswith("https://"))
            self.assertFalse(spec["redistributable"])
            self.assertRegex(spec["sha256"], r"^[0-9a-f]{64}$")

    def test_verify_and_manifest(self):
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            spec = {"file": "x.txt", "bytes": 3, "sha256": hashlib.sha256(b"abc").hexdigest()}
            target = d / "x.txt"
            target.write_bytes(b"abc")
            ok, detail = verify_file(target, spec)
            self.assertTrue(ok, detail)
            target.write_bytes(b"abd")
            ok, _ = verify_file(target, spec)
            self.assertFalse(ok)
            for item in SOURCES:
                (d / item["file"]).write_bytes(b"abc")
            write_manifest(d, fetch_all(d, check_only=True))
            manifest = json.loads((d / "data_sources.json").read_text())
            self.assertEqual(manifest["schema"], "omicsflow.joint.data_sources/1")
            self.assertFalse(manifest["files"][0]["redistributable"])
            sums = (d / "sha256sums.txt").read_text()
            self.assertIn(spec["sha256"], sums)

    def test_rawdata_stage_fails_cleanly_when_files_missing(self):
        from omicsflow.joint.common import JointError
        with tempfile.TemporaryDirectory() as td:
            with self.assertRaises(JointError):
                prepare_rawdata(Path(td) / "raw", Path(td) / "pkg")

    def test_levels_layout(self):
        self.assertEqual(MODALITY, "joint")
        for lv in ("01.RawData", "02.Deconvolution", "03.KnownTruth", "04.BulkCellMapping",
                   "05.PseudobulkDE", "98.SupFile", "99.Report"):
            self.assertIn(lv, LEVELS)


if __name__ == "__main__":
    unittest.main()
