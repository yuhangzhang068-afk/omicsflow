"""Parity ledger and floor checker tests (synthetic packages only; no real data)."""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "parity_check.py"
PARITY_DIR = REPO / "docs" / "parity"

COLUMNS = [
    "modality", "level", "sublevel", "di_level",
    "novogene_files", "novogene_distinct_figures", "novogene_distinct_tables",
    "our_module", "our_status",
    "our_files", "our_distinct_figures", "our_distinct_tables",
    "source", "notes",
]


def _write_tree(base: Path, files: dict[str, str]) -> Path:
    pkg = base / "delivery"
    for rel, content in files.items():
        path = pkg / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
    return pkg


def _write_ledger(path: Path, rows: list[dict]) -> None:
    with path.open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=COLUMNS)
        writer.writeheader()
        for row in rows:
            writer.writerow({c: row.get(c, "") for c in COLUMNS})


def _write_floors(path: Path, floors: dict) -> None:
    path.write_text(json.dumps(floors, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _default_row(level: str, sublevel: str, status: str, notes: str = "核心下游") -> dict:
    return {
        "modality": "rnaseq", "level": level, "sublevel": sublevel,
        "di_level": level, "our_status": status, "notes": notes,
    }


class ParityCheckTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory(prefix="parity_test_")
        self.base = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def _run(self, *args: str):
        return subprocess.run([sys.executable, str(SCRIPT), *args], cwd=REPO,
                              capture_output=True, text=True)

    def _fixture(self) -> tuple[Path, Path, Path]:
        pkg = _write_tree(self.base, {
            "0.SupFile/tab.tsv": "a", "0.SupFile/tab.csv": "b",
            "3.Quant/fig.png": "a", "3.Quant/fig.pdf": "b", "3.Quant/fig.svg": "c",
            "3.Quant/other.jpg": "a", "3.Quant/other.jpeg": "b",
            "4.Differential/deg.xls": "a", "4.Differential/deg.xlsx": "b",
            "4.Differential/plot.PDF": "a",
            "5.Enrichment/explain.txt": "a",
            "readme.md": "a",
        })
        floors = {
            "excluded_note_markers": ["上游", "说明文件"],
            "rnaseq": {
                "display_name": "bulk RNA-seq",
                "floor": {"files": 12, "distinct_figures": 3, "distinct_tables": 2},
                "required_levels": ["0.SupFile", "3.Quant", "4.Differential", "5.Enrichment"],
                "verified": True,
            },
        }
        floors_path = self.base / "floors.json"
        _write_floors(floors_path, floors)
        ledger_path = self.base / "rnaseq.csv"
        _write_ledger(ledger_path, [
            _default_row("0.SupFile", "root", "有"),
            _default_row("3.Quant", "corr", "有"),
            _default_row("4.Differential", "deg", "有"),
            _default_row("5.Enrichment", "explain", "无", notes="说明文件，不计入"),
        ])
        return pkg, ledger_path, floors_path

    def test_stats_dedup_and_levels_pass(self):
        pkg, ledger_path, floors_path = self._fixture()
        out_json = self.base / "out.json"
        result = self._run("--modality", "rnaseq", "--package", str(pkg),
                           "--ledger", str(ledger_path), "--floor-file", str(floors_path),
                           "--json", str(out_json))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("达标", result.stdout)
        payload = json.loads(out_json.read_text(encoding="utf-8"))
        stats = payload["stats"]["total"]
        self.assertEqual(stats["files"], 12)
        self.assertEqual(stats["distinct_figures"], 3)
        self.assertEqual(stats["distinct_tables"], 2)
        by_level = payload["stats"]["by_level"]
        self.assertEqual(by_level["3.Quant"]["files"], 5)
        self.assertEqual(by_level["3.Quant"]["distinct_figures"], 2)
        self.assertEqual(by_level["4.Differential"]["distinct_figures"], 1)
        self.assertEqual(by_level["4.Differential"]["distinct_tables"], 1)
        self.assertEqual(payload["stats"]["root_files"], 1)
        self.assertEqual(payload["coverage"]["required_rows"], 3)
        self.assertEqual(payload["coverage"]["status_counts"], {"有": 3})

    def test_below_floor_exits_2(self):
        pkg, ledger_path, floors_path = self._fixture()
        data = json.loads(floors_path.read_text(encoding="utf-8"))
        data["rnaseq"]["floor"]["files"] = 13
        data["rnaseq"]["floor"]["distinct_figures"] = 4
        _write_floors(floors_path, data)
        result = self._run("--modality", "rnaseq", "--package", str(pkg),
                           "--ledger", str(ledger_path), "--floor-file", str(floors_path))
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("未达标", result.stdout)
        self.assertNotIn("95", result.stdout)  # synthetic package, not demo baseline
        self.assertIn("12 / 地板 ≥ 13", result.stdout)

    def test_coverage_gap_exits_2_and_upstream_excluded(self):
        pkg, ledger_path, floors_path = self._fixture()
        _write_ledger(ledger_path, [
            _default_row("0.SupFile", "root", "有"),
            _default_row("3.Quant", "corr", "无", notes="核心下游缺口"),
        ])
        result = self._run("--modality", "rnaseq", "--package", str(pkg),
                           "--ledger", str(ledger_path), "--floor-file", str(floors_path))
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("覆盖缺口", result.stdout)
        self.assertIn("3.Quant/corr", result.stdout)

        _write_ledger(ledger_path, [
            _default_row("0.SupFile", "root", "有"),
            _default_row("3.Quant", "raw", "无", notes="上游，不做"),
        ])
        result = self._run("--modality", "rnaseq", "--package", str(pkg),
                           "--ledger", str(ledger_path), "--floor-file", str(floors_path))
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)

    def test_missing_required_level_exits_2(self):
        pkg, ledger_path, floors_path = self._fixture()
        data = json.loads(floors_path.read_text(encoding="utf-8"))
        data["rnaseq"]["required_levels"].append("8.WGCNA")
        _write_floors(floors_path, data)
        result = self._run("--modality", "rnaseq", "--package", str(pkg),
                           "--ledger", str(ledger_path), "--floor-file", str(floors_path))
        self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
        self.assertIn("必需编号目录缺失或为空：8.WGCNA", result.stdout)

    def test_missing_package_or_ledger_errors(self):
        pkg, ledger_path, floors_path = self._fixture()
        result = self._run("--modality", "rnaseq", "--package", str(self.base / "nope"),
                           "--ledger", str(ledger_path), "--floor-file", str(floors_path))
        self.assertEqual(result.returncode, 2)
        result = self._run("--modality", "rnaseq", "--package", str(pkg),
                           "--ledger", str(self.base / "missing.csv"), "--floor-file", str(floors_path))
        self.assertEqual(result.returncode, 2)

    def test_self_test_flag(self):
        result = self._run("--self-test")
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("parity_check self-test: OK", result.stdout)

    def test_docs_ledgers_and_floors_schema(self):
        self.assertTrue(PARITY_DIR.is_dir())
        modalities = ("rnaseq", "amplicon", "metabolomics", "scrna", "spatial", "multi_omics")
        for modality in modalities:
            path = PARITY_DIR / f"{modality}.csv"
            self.assertTrue(path.is_file(), path)
            with path.open(encoding="utf-8-sig", newline="") as fh:
                reader = csv.DictReader(fh)
                self.assertEqual(reader.fieldnames, COLUMNS, modality)
                rows = list(reader)
            self.assertGreater(len(rows), 0, modality)
            for row in rows:
                self.assertEqual(row["modality"], modality)
                self.assertIn(row["our_status"], ("有", "部分", "无"), row)
                self.assertNotIn("/" + "Users" + "/", path.read_text(encoding="utf-8"))
        floors = json.loads((PARITY_DIR / "floors.json").read_text(encoding="utf-8"))
        for modality in modalities:
            self.assertIn(modality, floors)
            floor = floors[modality]["floor"]
            for key in ("files", "distinct_figures", "distinct_tables"):
                self.assertIsInstance(floor[key], int)
                self.assertGreater(floor[key], 0)
        self.assertEqual(floors["rnaseq"]["floor"],
                         {"files": 2123, "distinct_figures": 786, "distinct_tables": 243})
        self.assertTrue(floors["rnaseq"]["verified"])
        self.assertTrue(floors["amplicon"]["verified"])
        self.assertNotIn("上游", floors.get("excluded_note_markers", []))
        for modality in modalities:
            self.assertIn("formula", floors[modality])
            self.assertIn("analysis_items", floors[modality])


if __name__ == "__main__":
    unittest.main()
