"""当量公式（P1 附录第 2 节）与 floors.json 冻结测试。"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "floor_calc.py"
PARITY = REPO / "docs" / "parity"
MODALITIES = ("rnaseq", "amplicon", "metabolomics", "scrna", "spatial", "multi_omics")


def _run(*args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args], capture_output=True, text=True)


class FloorCalcTest(unittest.TestCase):
    def test_formula_math_from_reference_design(self):
        with tempfile.TemporaryDirectory() as tmp:
            pdir = Path(tmp)
            spec = {
                "schema": "omicsflow.parity.items/1",
                "modality": "rnaseq",
                "display_name": "synthetic",
                "reference_design": {"groups": 3, "samples_per_group": 6, "samples": 18,
                                     "pairwise_comparisons": 3, "clusters": 12},
                "measured": {"files": 100, "distinct_figures": 20, "distinct_tables": 10},
                "items": [
                    {"id": "A", "name": "g", "tool": "x", "base": 5,
                     "outputs": {"figures": 1, "tables": 1}, "multiplier": "global"},
                    {"id": "B", "name": "s", "tool": "x", "base": 5,
                     "outputs": {"figures": 1, "tables": 1}, "multiplier": "per_sample"},
                    {"id": "C", "name": "c", "tool": "x", "base": 5,
                     "outputs": {"figures": 1, "tables": 1}, "multiplier": "per_comparison"},
                    {"id": "D", "name": "cl", "tool": "x", "base": 5,
                     "outputs": {"figures": 1, "tables": 1}, "multiplier": "per_cluster"},
                ],
            }
            (pdir / "items_rnaseq.yaml").write_text(yaml.safe_dump(spec), encoding="utf-8")
            out = pdir / "out.json"
            proc = _run("--parity-dir", str(pdir), "--modality", "rnaseq", "--json", str(out))
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            data = json.loads(out.read_text(encoding="utf-8"))["rnaseq"]
            # 1 global + 18 per_sample + 3 per_comparison + 12 per_cluster = 34 units
            self.assertEqual(data["formula"], {"files": 34 * 5, "distinct_figures": 34, "distinct_tables": 34})
            # floor = max(measured, formula) 逐项取大
            self.assertEqual(data["floor"], {"files": 170, "distinct_figures": 34, "distinct_tables": 34})

    def test_base_below_four_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            pdir = Path(tmp)
            spec = {
                "modality": "rnaseq", "reference_design": {"groups": 3, "samples": 18,
                "pairwise_comparisons": 3, "clusters": 12},
                "items": [{"id": "A", "name": "x", "tool": "t", "base": 3,
                           "outputs": {"figures": 1, "tables": 0}, "multiplier": "global"}],
            }
            (pdir / "items_rnaseq.yaml").write_text(yaml.safe_dump(spec), encoding="utf-8")
            proc = _run("--parity-dir", str(pdir), "--modality", "rnaseq")
            self.assertNotEqual(proc.returncode, 0)

    def test_modality_must_not_lower_standard_floors(self):
        computed = {}
        for modality in MODALITIES:
            out_json = Path(tempfile.mkdtemp()) / "out.json"
            proc = _run("--json", str(out_json))
            self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
            computed.update(json.loads(out_json.read_text(encoding="utf-8")))
        rna = computed["rnaseq"]
        self.assertEqual(rna["floor"], {"files": 2123, "distinct_figures": 786, "distinct_tables": 243})
        amp = computed["amplicon"]
        self.assertGreaterEqual(amp["analysis_items"], 70)
        # max(实测 122/60/86, 公式)
        self.assertEqual(amp["floor"]["files"], max(122, amp["formula"]["files"]))
        self.assertEqual(amp["floor"]["distinct_figures"], max(60, amp["formula"]["distinct_figures"]))
        self.assertEqual(amp["floor"]["distinct_tables"], max(86, amp["formula"]["distinct_tables"]))
        for modality in ("metabolomics", "scrna", "spatial", "multi_omics"):
            self.assertEqual(computed[modality]["floor"], computed[modality]["formula"])
            self.assertGreater(computed[modality]["analysis_items"], 0)

    def test_floors_json_matches_registry(self):
        proc = _run("--check")
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        floors = json.loads((PARITY / "floors.json").read_text(encoding="utf-8"))
        self.assertEqual(floors["rnaseq"]["floor"], {"files": 2123, "distinct_figures": 786, "distinct_tables": 243})
        self.assertNotIn("上游", floors.get("excluded_note_markers", []))
        for modality in MODALITIES:
            self.assertIn(modality, floors)
            self.assertTrue((PARITY / f"items_{modality}.yaml").is_file())


if __name__ == "__main__":
    unittest.main()
