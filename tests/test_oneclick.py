import csv
import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np
import pandas as pd

from omicsflow.oneclick import OneClickError, run_oneclick


class OneClickTest(unittest.TestCase):
    def _fixture(self, root: Path):
        rng = np.random.default_rng(7)
        from omicsflow.genesets import resolve_gene_set
        gmt = Path(resolve_gene_set("hallmark", "mouse")["path"])
        symbols: list[str] = []
        for line in gmt.read_text(encoding="utf-8").splitlines():
            parts = line.split("\t")
            for gene in parts[2:]:
                if gene and gene not in symbols:
                    symbols.append(gene)
        genes = symbols[:300]
        samples = ["c1", "c2", "c3", "t1", "t2", "t3"]
        counts = rng.poisson(120, size=(len(genes), len(samples)))
        counts[:12, 3:] += 300  # implanted treatment effect
        frame = pd.DataFrame(counts, columns=samples)
        frame.insert(0, "gene_id", genes)
        matrix = root / "counts.tsv"
        frame.to_csv(matrix, sep="\t", index=False)
        meta = root / "metadata.csv"
        with meta.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.writer(fh)
            writer.writerow(["sample", "treatment", "sex"])
            for s in samples:
                writer.writerow([s, "control" if s.startswith("c") else "treated",
                                 "M" if s.endswith("1") else "F"])
        return matrix, meta

    def test_oneclick_delivery_off_deep_for_small_fixture(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, meta = self._fixture(root)
            out = root / "delivery"
            with mock.patch.dict(os.environ, {"OMICSFLOW_DEEP": "off"}):
                summary = run_oneclick(matrix, meta, out=out, name="demo", organism="mouse")
            self.assertEqual(summary["out"], str(out))
            self.assertTrue((out / "delivery.json").is_file())
            self.assertTrue((out / "4.Differential" / "differential" / "treatment_control_treated.tsv").is_file())
            prov = json.loads((out / "0.SupFile" / "oneclick" / "oneclick.json").read_text(encoding="utf-8"))
            self.assertEqual(prov["design"]["group_column"], "treatment")
            self.assertEqual(prov["design"]["contrasts"][0]["reference"], "control")
            self.assertEqual(prov["design"]["contrasts"][0]["target"], "treated")
            self.assertFalse(prov["deep_enabled"])
            self.assertTrue((out / "6.Report" / "report.html").is_file())
            self.assertTrue((out / "8.WGCNA").is_dir())
            self.assertTrue((out / "9.Advanced").is_dir())

    def test_oneclick_rejects_missing_group_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            matrix, meta = self._fixture(root)
            with self.assertRaises(OneClickError):
                run_oneclick(matrix, meta, out=root / "out", group_column="no_such_column")


if __name__ == "__main__":
    unittest.main()
