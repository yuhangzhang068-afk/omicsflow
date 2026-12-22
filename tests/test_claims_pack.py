"""Claims pack tests: the numbers come from the package data, and the TSV→CSV copy is verbatim.

The integration test at the end runs the real crosscheck when it is vendored under
``.cache/vendor/agent-crosscheck``; in a clean clone it is skipped.
"""

import csv
import hashlib
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

from omicsflow.claims_pack import (
    CLAIMS_SCHEMA,
    DIFFERENTIAL_CSV,
    MANIFEST_SCHEMA,
    SAMPLES_CSV,
    STANDARD_COLUMNS,
    ClaimsPackError,
    build_pack,
)
from omicsflow.deliver import deliver
from tests.test_deliver import _fake_engine_dir, _fake_enrichment_dir

ROOT = Path(__file__).resolve().parent.parent
VENDOR = ROOT / ".cache" / "vendor" / "agent-crosscheck"

DESIGN_YAML = """project: unit-test
group_column: treatment
levels: [ctrl, treat]
batch_column: null
sample_id_column: sample
contrasts:
  - id: c1
    variable: treatment
    reference: ctrl
    target: treat
"""


def _fake_inputs_dir(tmp: Path) -> Path:
    out = tmp / "inputs"
    out.mkdir(parents=True, exist_ok=True)
    (out / "observations.tsv").write_text("sample\ttreatment\nS1\tctrl\nS2\ttreat\n", encoding="utf-8")
    (out / "design.yaml").write_text(DESIGN_YAML, encoding="utf-8")
    return out


def _package(tmp: Path) -> Path:
    package = tmp / "package"
    deliver(package, differential=_fake_engine_dir(tmp), enrichment=_fake_enrichment_dir(tmp),
            inputs=_fake_inputs_dir(tmp), project="unit-test")
    return package


def _claims(pack: Path) -> list[dict]:
    return json.loads((pack / "claims.json").read_text(encoding="utf-8"))["claims"]


def _read_csv(path: Path) -> tuple[list[str], list[dict]]:
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), [dict(row) for row in reader]


class ClaimsPackTest(unittest.TestCase):
    def test_csv_files_are_a_verbatim_copy_of_the_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = _package(Path(tmp))
            pack = Path(build_pack(package)["pack"])

            header, rows = _read_csv(pack / SAMPLES_CSV)
            self.assertEqual(header, ["sample", "group"])
            self.assertEqual(rows, [{"sample": "S1", "group": "ctrl"}, {"sample": "S2", "group": "treat"}])

            header, rows = _read_csv(pack / DIFFERENTIAL_CSV)
            self.assertEqual(header, list(STANDARD_COLUMNS) + ["significant"])
            with open(package / "4.Differential" / "differential" / "c1.tsv", encoding="utf-8") as handle:
                tsv_rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), len(tsv_rows))
            for row, tsv_row in zip(rows, tsv_rows):
                for column in STANDARD_COLUMNS:
                    self.assertEqual(row[column], tsv_row[column], column)
                self.assertEqual(row["significant"], "yes")  # padj 0.01 < alpha 0.1

    def test_numbers_follow_the_data_and_the_context(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = _package(tmp_path)
            first = Path(build_pack(package, tmp_path / "pack_a")["pack"])
            text_a = (first / "report.md").read_text(encoding="utf-8")
            self.assertIn("共 2 个样本。", text_a)
            self.assertIn("log2FoldChange 为 2.000。", text_a)

            # change the data and the context, rebuild: sentence, data claim and text claim follow
            table = package / "4.Differential" / "differential" / "c1.tsv"
            table.write_text(table.read_text(encoding="utf-8").replace("\t2.0\t", "\t3.5\t"),
                             encoding="utf-8")
            (package / "0.SupFile" / "inputs" / "observations.tsv").write_text(
                "sample\ttreatment\nS1\tctrl\nS2\ttreat\nS3\ttreat\n", encoding="utf-8")
            engine_path = package / "4.Differential" / "engine.json"
            engine = json.loads(engine_path.read_text(encoding="utf-8"))
            engine["n_samples"] = 3
            engine_path.write_text(json.dumps(engine), encoding="utf-8")

            second = Path(build_pack(package, tmp_path / "pack_b")["pack"])
            text_b = (second / "report.md").read_text(encoding="utf-8")
            self.assertIn("共 3 个样本。", text_b)
            self.assertIn("log2FoldChange 为 3.500。", text_b)
            self.assertNotIn("log2FoldChange 为 2.000。", text_b)

            cell = [c for c in _claims(second) if c["kind"] == "csv_cell"][0]
            self.assertEqual(cell["params"]["expected"], 3.5)
            total = [c for c in _claims(second) if c["kind"] == "sample_n" and "where" not in c["params"]][0]
            self.assertEqual(total["params"]["expected"], 3)

    def test_duplicate_gene_id_gets_no_csv_cell_claim(self):
        # csv_cell needs exactly one matching row, so a repeated gene ID is skipped as a claim
        # while the CSV copy stays verbatim. (The occurrence count is what the scale run found
        # to be quadratic; it is now counted in one pass.)
        with tempfile.TemporaryDirectory() as tmp:
            package = _package(Path(tmp))
            table = package / "4.Differential" / "differential" / "c1.tsv"
            table.write_text(
                "gene_id\tgene_name\tbaseMean\tlog2FoldChange\tlfcSE\tstat\tpvalue\tpadj\n"
                "G1\tgene1\t100.0\t2.0\t0.3\t6.0\t0.001\t0.01\n"
                "G1\tgene1b\t50.0\t-1.0\t0.2\t-4.0\t0.01\t0.5\n", encoding="utf-8")
            pack = Path(build_pack(package)["pack"])
            self.assertEqual([c for c in _claims(pack) if c["kind"] == "csv_cell"], [])
            _, rows = _read_csv(pack / DIFFERENTIAL_CSV)
            self.assertEqual(len(rows), 2)

    def test_every_claim_can_be_recomputed_from_the_written_pack(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = _package(Path(tmp))
            pack = Path(build_pack(package)["pack"])
            report = (pack / "report.md").read_text(encoding="utf-8")
            tables = {name: _read_csv(pack / name) for name in (SAMPLES_CSV, DIFFERENTIAL_CSV)}

            for claim in _claims(pack):
                params = claim["params"]
                self.assertTrue(claim["locator"].startswith("report.md#L"), claim["id"])
                if claim["kind"] == "file_hash":
                    digest = hashlib.sha256((pack / params["file"]).read_bytes()).hexdigest()
                    self.assertEqual(params["sha256"], digest, claim["id"])
                elif claim["kind"] == "sample_n":
                    _, rows = tables[params["file"]]
                    where = params.get("where") or {}
                    matched = [r for r in rows if all(r[k] == v for k, v in where.items())]
                    self.assertEqual(len(matched), params["expected"], claim["id"])
                elif claim["kind"] == "csv_shape":
                    header, rows = tables[params["file"]]
                    self.assertEqual(len(rows), params["rows"], claim["id"])
                    self.assertEqual(len(header), params["cols"], claim["id"])
                elif claim["kind"] == "csv_cell":
                    _, rows = tables[params["file"]]
                    matched = [r for r in rows if all(r[k] == v for k, v in params["where"].items())]
                    self.assertEqual(len(matched), 1, claim["id"])
                    self.assertEqual(float(matched[0][params["column"]]), params["expected"], claim["id"])
                elif claim["kind"] == "text_number":
                    self.assertIn(params["quote"], report, claim["id"])
                    self.assertIn(str(params["value"]), params["quote"], claim["id"])
                else:
                    self.fail(f"unexpected kind {claim['kind']}")

            manifest = json.loads((pack / "manifest.json").read_text(encoding="utf-8"))
            self.assertEqual(manifest["schema"], MANIFEST_SCHEMA)
            self.assertEqual(sorted(manifest["files"]), sorted(["report.md", SAMPLES_CSV, DIFFERENTIAL_CSV]))
            for name, digest in manifest["files"].items():
                self.assertEqual(hashlib.sha256((pack / name).read_bytes()).hexdigest(), digest, name)
            self.assertEqual(json.loads((pack / "claims.json").read_text(encoding="utf-8"))["schema"],
                             CLAIMS_SCHEMA)

    def test_package_without_a_design_is_refused(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = tmp_path / "package"
            deliver(package, differential=_fake_engine_dir(tmp_path), project="unit-test")
            with self.assertRaises(ClaimsPackError):
                build_pack(package)

    @unittest.skipUnless((VENDOR / "crosscheck" / "__main__.py").is_file(),
                         "agent-crosscheck is not vendored under .cache/vendor")
    def test_crosscheck_verifies_the_pack(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = _package(Path(tmp))
            pack = Path(build_pack(package)["pack"])
            env = dict(os.environ, PYTHONPATH=str(VENDOR))
            verify = subprocess.run([sys.executable, "-m", "crosscheck", "verify", str(pack)],
                                    cwd=VENDOR, env=env, capture_output=True, text=True)
            self.assertEqual(verify.returncode, 0, verify.stdout + verify.stderr)
            self.assertIn("0 REFUTED, 0 UNVERIFIABLE, 0 INVALID", verify.stdout)
            heuristic = subprocess.run([sys.executable, "-m", "crosscheck", "heuristic-baseline", str(pack)],
                                       cwd=VENDOR, env=env, capture_output=True, text=True)
            self.assertEqual(heuristic.returncode, 0, heuristic.stdout + heuristic.stderr)
            self.assertIn("0 finding(s)", heuristic.stdout)

            # the claims must also satisfy crosscheck's own JSON Schema
            spec = importlib.util.spec_from_file_location("minischema", VENDOR / "tests" / "minischema.py")
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            schema = json.loads((VENDOR / "schemas" / "claims.schema.json").read_text(encoding="utf-8"))
            # The vendored schema predates the wave-5 structured fields required by
            # agent-crosscheck docs/CONTRACTS.md §4 (comparison/unit/asserts_direction/design).
            # Extend the vendored copy in-test so this validation covers the current contract.
            claim_props = schema["$defs"]["claim"]["properties"]
            claim_props.update({
                "comparison": {"type": ["object", "null"]},
                "unit": {"type": "string"},
                "asserts_direction": {"enum": ["up", "down", "flat", None]},
                "design": {"enum": ["observational", "interventional"]},
                "statistic": {"type": ["string", "null"]},
                # display spec (crosscheck 0.2.0 schemas/claims.schema.json $defs.display):
                # declared printed form of a numeric claim (proportion/percent + decimals).
                "display": {
                    "type": ["object", "null"],
                    "additionalProperties": False,
                    "required": ["as"],
                    "properties": {
                        "as": {"enum": ["percent", "proportion"]},
                        "decimals": {"type": "integer", "minimum": 0, "maximum": 12},
                    },
                },
            })
            errors = module.validate(json.loads((pack / "claims.json").read_text(encoding="utf-8")), schema)
            self.assertEqual(errors, [])


if __name__ == "__main__":
    unittest.main()
