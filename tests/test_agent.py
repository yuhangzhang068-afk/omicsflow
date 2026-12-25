"""Analysis agent: design review traps, audit tamper detection, custom-step sandbox.

Design traps are small synthetic sample sheets (built here, not public data) because a real
dataset with a known confound cannot be kept under version control; the pairing case uses the
real GSE52778 sample sheet kept in datasets/.
"""

from __future__ import annotations

import csv
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from omicsflow.agent import cmd_agent
from omicsflow.agent_audit import audit_package, find_provenio
from omicsflow.agent_design import plan_design

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "deliverables" / "demo"


def _sheet(tmp: Path, rows: list[dict], name="sheet.csv") -> Path:
    path = tmp / name
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    return path


def _codes(card):
    return {f["code"] for f in card["findings"]}


class DesignTraps(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def test_clean_design_proceeds(self):
        rows = [{"sample": f"s{i}", "group": "A" if i < 3 else "B", "batch": "x" if i % 2 else "y"} for i in range(6)]
        card = plan_design(_sheet(self.tmp, rows), group_column="group", reference="A")
        self.assertEqual(card["verdict"], "PROCEED", card["findings"])

    def test_perfect_confound_blocks(self):
        rows = [{"sample": f"s{i}", "group": "ctl" if i < 3 else "trt", "batch": "b1" if i < 3 else "b2"} for i in range(6)]
        card = plan_design(_sheet(self.tmp, rows), group_column="group", reference="ctl")
        self.assertEqual(card["verdict"], "BLOCK")
        self.assertIn("E_CONFOUNDED", _codes(card))

    def test_near_confound_recommends_covariate(self):
        grp = ["ctl"] * 10 + ["trt"] * 10
        batch = ["b1"] * 9 + ["b2"] + ["b2"] * 9 + ["b1"]
        rows = [{"sample": f"s{i}", "group": g, "batch": b} for i, (g, b) in enumerate(zip(grp, batch))]
        card = plan_design(_sheet(self.tmp, rows), group_column="group", reference="ctl")
        self.assertIn("W_NEAR_CONFOUNDED", _codes(card))
        self.assertEqual(card["recommended"].get("batch_column"), "batch")

    def test_single_replicate_blocks(self):
        rows = [{"sample": "a", "group": "ctl"}, {"sample": "b", "group": "trt"}, {"sample": "c", "group": "trt"}]
        card = plan_design(_sheet(self.tmp, rows), group_column="group", reference="ctl")
        self.assertEqual(card["verdict"], "BLOCK")
        self.assertIn("E_REPLICATE_ONE", _codes(card))

    def test_pseudoreplication_one_subject_per_group_blocks(self):
        # 3 libraries from one animal per group: n = 1 per group in biological terms
        rows = [{"sample": f"a{i}", "group": "ctl", "animal": "m1"} for i in range(3)] + \
               [{"sample": f"b{i}", "group": "trt", "animal": "m2"} for i in range(3)]
        card = plan_design(_sheet(self.tmp, rows), group_column="group", reference="ctl")
        self.assertEqual(card["verdict"], "BLOCK")
        self.assertTrue(_codes(card) & {"E_PSEUDOREPLICATION", "E_CONFOUNDED"})

    def test_repeated_subjects_warn(self):
        rows = []
        for g, animals in (("ctl", ["m1", "m2", "m3"]), ("trt", ["m4", "m5", "m6"])):
            for a in animals:
                rows += [{"sample": f"{a}_1", "group": g, "animal": a}, {"sample": f"{a}_2", "group": g, "animal": a}]
        card = plan_design(_sheet(self.tmp, rows), group_column="group", reference="ctl")
        self.assertIn("W_PSEUDOREPLICATION", _codes(card))
        self.assertNotEqual(card["verdict"], "PROCEED")

    def test_duplicate_count_columns_block(self):
        rows = [{"sample": f"s{i}", "group": "A" if i < 3 else "B"} for i in range(6)]
        sheet = _sheet(self.tmp, rows)
        import random
        rnd = random.Random(1)
        genes = [[rnd.randint(1, 500) for _ in range(5)] for _ in range(200)]
        with (self.tmp / "counts.tsv").open("w") as handle:
            handle.write("gene\t" + "\t".join(f"s{i}" for i in range(6)) + "\n")
            for k, g in enumerate(genes):
                handle.write(f"g{k}\t" + "\t".join(map(str, g + [g[0]])) + "\n")  # s5 is a copy of s0
        card = plan_design(sheet, group_column="group", reference="A", matrix=self.tmp / "counts.tsv")
        self.assertIn("W_NEAR_DUPLICATE_SAMPLES", _codes(card))
        self.assertEqual(card["verdict"], "BLOCK")

    def test_real_gse52778_pairing_is_found(self):
        card = plan_design(ROOT / "datasets" / "gse52778" / "samplesheet.csv", group_column="treatment",
                           reference="untreated")
        self.assertIn("W_PAIRING_NOT_MODELLED", _codes(card))
        self.assertEqual(card["recommended"], {"batch_column": "donor"})
        modelled = plan_design(ROOT / "datasets" / "gse52778" / "samplesheet.csv", group_column="treatment",
                               reference="untreated", batch_column="donor")
        self.assertEqual(modelled["verdict"], "PROCEED")


@unittest.skipUnless(DEMO.is_dir(), "demo delivery package not present")
class AuditTamper(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.pkg = self.tmp / "pkg"
        shutil.copytree(DEMO, self.pkg)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _status(self, result, prefix):
        return [c["status"] for c in result["checks"] if c["id"].startswith(prefix)]

    def test_clean_package_passes(self):
        result = audit_package(self.pkg, use_crosscheck=False)
        self.assertEqual(result["verdict"], "PASS", result["checks"])

    def test_flipped_direction_is_caught(self):
        table = self.pkg / "4.Differential" / "differential" / "treatment_mCherry_hND6.tsv"
        lines = table.read_text().splitlines()
        header = lines[0].split("\t")
        col = header.index("log2FoldChange")
        out = [lines[0]]
        for line in lines[1:]:
            cells = line.split("\t")
            try:
                cells[col] = str(-float(cells[col]))
            except ValueError:
                pass
            out.append("\t".join(cells))
        table.write_text("\n".join(out) + "\n")
        result = audit_package(self.pkg, use_crosscheck=False)
        self.assertEqual(result["verdict"], "FAIL")
        self.assertIn("FAIL", self._status(result, "direction"))

    @unittest.skipUnless(find_provenio(), "Provenio checkout not present")
    def test_edited_result_after_baseline_is_caught(self):
        audit_package(self.pkg, use_crosscheck=False)  # baseline
        table = self.pkg / "4.Differential" / "differential" / "treatment_mCherry_hND6.tsv"
        table.write_text(table.read_text().replace("ENSMUSG", "ENSMUSX", 1))
        result = audit_package(self.pkg, use_crosscheck=False)
        self.assertIn("FAIL", self._status(result, "lineage"))

    def test_report_sentence_must_match_recomputed_counts(self):
        report = self.pkg / "6.Report" / "report.html"
        for stated, expected in (("5 个（上调 5，下调 0）", "PASS"), ("7 个（上调 4，下调 3）", "FAIL")):
            report.write_text(f"<p>满足 padj &lt; 0.1 的基因 {stated}；</p>", encoding="utf-8")
            result = audit_package(self.pkg, use_crosscheck=False)
            self.assertEqual(self._status(result, "report:"), [expected])

    def test_wrong_significant_count_is_caught(self):
        path = self.pkg / "4.Differential" / "engine.json"
        data = json.loads(path.read_text())
        data["contrasts"][0]["n_significant"] += 3
        path.write_text(json.dumps(data))
        result = audit_package(self.pkg, use_crosscheck=False)
        self.assertIn("FAIL", self._status(result, "counts:treatment"))


@unittest.skipUnless(DEMO.is_dir(), "demo delivery package not present")
class CustomSandbox(unittest.TestCase):
    def setUp(self):
        self.tmp = Path(tempfile.mkdtemp())
        self.pkg = self.tmp / "pkg"
        shutil.copytree(DEMO, self.pkg)

    def tearDown(self):
        shutil.rmtree(self.tmp, ignore_errors=True)

    def _run(self, body: str) -> int:
        script = self.tmp / "step.py"
        script.write_text("import argparse, pathlib\np=argparse.ArgumentParser();p.add_argument('--package');p.add_argument('--out')\n"
                          "a=p.parse_args()\n" + body)
        import argparse
        ns = argparse.Namespace(agent_command="custom", custom_action="run", package=str(self.pkg), script=str(script), task=None)
        return cmd_agent(ns)

    def test_script_writing_inside_custom_passes(self):
        code = self._run("pathlib.Path(a.out, 'top.tsv').write_text('gene\\tvalue\\nx\\t1\\n')\n")
        self.assertEqual(code, 0)
        record = json.loads((self.pkg / "9.Custom" / "custom_run.json").read_text())
        self.assertEqual(record["changed_outside_custom"], [])
        self.assertEqual(len(record["script_sha256"]), 64)

    def test_script_touching_results_fails(self):
        code = self._run("pathlib.Path(a.package, '4.Differential', 'engine.json').write_text('{}')\n"
                         "pathlib.Path(a.out, 'ok.txt').write_text('x')\n")
        self.assertEqual(code, 1)
        record = json.loads((self.pkg / "9.Custom" / "custom_run.json").read_text())
        self.assertIn("4.Differential/engine.json", record["changed_outside_custom"])


if __name__ == "__main__":
    unittest.main()
