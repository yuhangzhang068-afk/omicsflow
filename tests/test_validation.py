"""Input validation tests (OP 1.3): 15+ deliberately broken inputs, each with a clear error."""

from __future__ import annotations

import contextlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path

import yaml

from omicsflow import cli
from omicsflow.inputs import InputError
from omicsflow.project import init_project, run_project
from omicsflow.validation import ERROR, validate_project

DEMO = Path(__file__).resolve().parents[1] / "omicsflow" / "datasets" / "demo"
COUNTS = DEMO / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"
SAMPLESHEET = DEMO / "SRP254919.samplesheet.csv"
CREATED = "2026-12-16 12:00:00 +0800"


def _edit_yaml(directory: Path, change) -> None:
    path = directory / "project.yaml"
    data = yaml.safe_load(path.read_text(encoding="utf-8"))
    change(data)
    path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")


def _edit_samplesheet(directory: Path, change) -> None:
    path = directory / "inputs" / SAMPLESHEET.name
    lines = path.read_text(encoding="utf-8").splitlines()
    lines = change(lines)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _edit_counts(directory: Path, change) -> None:
    path = directory / "inputs" / COUNTS.name
    lines = path.read_text(encoding="utf-8").splitlines()
    lines = change(lines)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


class ValidationTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.base = Path(cls._tmp.name) / "base"
        init_project(cls.base, name="vtest", counts=COUNTS, samplesheet=SAMPLESHEET,
                     assume_yes=True, created=CREATED)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def setUp(self):
        self._work = tempfile.TemporaryDirectory()
        self.dir = Path(self._work.name) / "proj"
        shutil.copytree(self.base, self.dir)

    def tearDown(self):
        self._work.cleanup()

    def codes(self, report=None) -> set[str]:
        report = report or validate_project(self.dir)
        return {issue.code for issue in report.issues}

    # -- the clean baseline -------------------------------------------
    def test_clean_project_passes(self):
        report = validate_project(self.dir)
        self.assertTrue(report.ok)
        self.assertEqual(report.errors, [])
        # the bundled demo counts are rounded non-integers -> one warning is expected
        self.assertIn("W_COUNTS_NON_INTEGER", self.codes(report))

    # -- project.yaml --------------------------------------------------
    def test_bad_01_missing_project_yaml(self):
        (self.dir / "project.yaml").unlink()
        report = validate_project(self.dir)
        self.assertFalse(report.ok)
        self.assertEqual(self.codes(report), {"E_PROJECT_YAML"})

    def test_bad_02_unknown_field_in_project_yaml(self):
        _edit_yaml(self.dir, lambda d: d.__setitem__("alpha_typo", 0.05))
        report = validate_project(self.dir)
        self.assertEqual(self.codes(report), {"E_PROJECT_FIELD"})
        self.assertIn("alpha_typo", report.errors[0].message)

    def test_bad_03_project_yaml_not_yaml(self):
        (self.dir / "project.yaml").write_text("schema: [unclosed\n", encoding="utf-8")
        report = validate_project(self.dir)
        self.assertFalse(report.ok)
        self.assertEqual(self.codes(report), {"E_PROJECT_YAML"})

    # -- samplesheet ---------------------------------------------------
    def test_bad_04_missing_samplesheet(self):
        (self.dir / "inputs" / SAMPLESHEET.name).unlink()
        report = validate_project(self.dir)
        self.assertIn("E_SAMPLESHEET_MISSING", self.codes(report))

    def test_bad_05_samplesheet_header_only(self):
        _edit_samplesheet(self.dir, lambda lines: lines[:1])
        report = validate_project(self.dir)
        self.assertIn("E_SAMPLESHEET_EMPTY", self.codes(report))

    def test_bad_06_samplesheet_missing_group_column(self):
        _edit_yaml(self.dir, lambda d: d["design"].__setitem__("group_column", "genotype_col"))
        report = validate_project(self.dir)
        self.assertIn("E_SAMPLESHEET_COLUMN", self.codes(report))
        self.assertIn("genotype_col", report.errors[0].message)

    def test_bad_07_empty_sample_id(self):
        def clear_first_id(lines):
            for index in range(1, len(lines)):
                cells = lines[index].split(",")
                cells[0] = ""
                lines[index] = ",".join(cells)
                break
            return lines

        _edit_samplesheet(self.dir, clear_first_id)
        report = validate_project(self.dir)
        self.assertIn("E_SAMPLE_ID_EMPTY", self.codes(report))

    def test_bad_08_duplicate_sample_with_conflicting_group(self):
        def duplicate_with_other_group(lines):
            cells = lines[1].split(",")
            header = lines[0].split(",")
            group_index = header.index("treatment")
            cells[group_index] = "hND6" if cells[group_index] == "mCherry" else "mCherry"
            return lines + [",".join(cells)]

        _edit_samplesheet(self.dir, duplicate_with_other_group)
        report = validate_project(self.dir)
        self.assertIn("E_SAMPLE_DUPLICATE_CONFLICT", self.codes(report))

    def test_duplicate_sample_with_same_design_is_only_a_warning(self):
        _edit_samplesheet(self.dir, lambda lines: lines + [lines[1]])
        report = validate_project(self.dir)
        self.assertTrue(report.ok)
        self.assertIn("W_SAMPLE_DUPLICATE_MERGED", self.codes(report))

    def test_bad_09_empty_group_value(self):
        def blank_group(lines):
            header = lines[0].split(",")
            group_index = header.index("treatment")
            cells = lines[1].split(",")
            cells[group_index] = ""
            lines[1] = ",".join(cells)
            return lines

        _edit_samplesheet(self.dir, blank_group)
        report = validate_project(self.dir)
        self.assertIn("E_GROUP_EMPTY", self.codes(report))

    def test_bad_10_unknown_group_level(self):
        def rename_group(lines):
            header = lines[0].split(",")
            group_index = header.index("treatment")
            cells = lines[1].split(",")
            cells[group_index] = "mystery"
            lines[1] = ",".join(cells)
            return lines

        _edit_samplesheet(self.dir, rename_group)
        report = validate_project(self.dir)
        self.assertIn("E_GROUP_LEVEL_UNKNOWN", self.codes(report))

    def test_bad_11_single_replicate_is_refused(self):
        def keep_one_hnd6(lines):
            header = lines[0].split(",")
            sample_index = header.index("sample")
            group_index = header.index("treatment")
            drop = None
            for index in range(1, len(lines)):
                cells = lines[index].split(",")
                if cells[group_index] == "hND6":
                    if drop is None:
                        drop = index
                    else:
                        lines[index] = None
            return [lines[0]] + [line for line in lines[1:] if line is not None]

        _edit_samplesheet(self.dir, keep_one_hnd6)
        report = validate_project(self.dir)
        self.assertIn("E_REPLICATE_ONE", self.codes(report))
        self.assertFalse(report.ok)

    def test_two_replicates_warn_but_pass(self):
        def keep_two_hnd6(lines):
            header = lines[0].split(",")
            group_index = header.index("treatment")
            kept = 0
            for index in range(1, len(lines)):
                cells = lines[index].split(",")
                if cells[group_index] == "hND6":
                    kept += 1
                    if kept > 2:
                        lines[index] = None
            return [lines[0]] + [line for line in lines[1:] if line is not None]

        _edit_samplesheet(self.dir, keep_two_hnd6)
        report = validate_project(self.dir)
        self.assertTrue(report.ok)
        self.assertIn("W_LOW_REPLICATE", self.codes(report))

    # -- design ---------------------------------------------------------
    def test_bad_12_contrast_reference_equals_target(self):
        _edit_yaml(self.dir, lambda d: d["design"]["contrasts"][0].__setitem__("target", "mCherry"))
        report = validate_project(self.dir)
        self.assertIn("E_CONTRAST_SAME_LEVEL", self.codes(report))

    def test_bad_13_contrast_level_not_in_levels(self):
        _edit_yaml(self.dir, lambda d: d["design"]["contrasts"][0].__setitem__("target", "nope"))
        report = validate_project(self.dir)
        self.assertIn("E_CONTRAST_UNKNOWN_LEVEL", self.codes(report))

    def test_bad_14_design_rank_deficient_covariate(self):
        # two covariates with identical values (A,A,B,B,A,B): neither is constant and neither
        # is confounded with the group, yet their dummies are collinear -> rank deficient.
        def add_twin_columns(lines):
            header = lines[0].split(",")
            header += ["site", "centre"]
            values = ["A", "A", "B", "B", "A", "B"]
            out = [",".join(header)]
            for index, line in enumerate(lines[1:]):
                value = values[index % len(values)]
                out.append(f"{line},{value},{value}")
            return out

        _edit_samplesheet(self.dir, add_twin_columns)
        _edit_yaml(self.dir, lambda d: d["design"].__setitem__("covariates", ["site", "centre"]))
        report = validate_project(self.dir)
        self.assertIn("E_DESIGN_RANK", self.codes(report))

    def test_bad_15_covariate_confounded_with_group(self):
        def add_block_column(lines):
            header = lines[0].split(",")
            sample_index = header.index("sample")
            group_index = header.index("treatment")
            header.append("block")
            out = [",".join(header)]
            for line in lines[1:]:
                cells = line.split(",")
                cells.append(cells[group_index])
                out.append(",".join(cells))
            return out

        _edit_samplesheet(self.dir, add_block_column)
        _edit_yaml(self.dir, lambda d: d["design"].__setitem__("covariates", ["block"]))
        report = validate_project(self.dir)
        self.assertIn("E_DESIGN_CONFOUNDED", self.codes(report))

    # -- parameters -------------------------------------------------------
    def test_bad_16_alpha_out_of_range(self):
        _edit_yaml(self.dir, lambda d: d["differential"].__setitem__("alpha", 1.5))
        report = validate_project(self.dir)
        self.assertIn("E_ALPHA_RANGE", self.codes(report))

    def test_bad_17_enrichment_size_order(self):
        _edit_yaml(self.dir, lambda d: d["enrichment"].update({"min_size": 600, "max_size": 500}))
        report = validate_project(self.dir)
        self.assertIn("E_ENRICH_SIZE_ORDER", self.codes(report))

    def test_bad_18_enrichment_permutations_too_small(self):
        _edit_yaml(self.dir, lambda d: d["enrichment"].__setitem__("permutations", 5))
        report = validate_project(self.dir)
        self.assertIn("E_ENRICH_PERMUTATIONS", self.codes(report))

    def test_bad_19_gmt_file_missing(self):
        _edit_yaml(self.dir, lambda d: d["enrichment"].update({"organism": None, "gmt": "sets/missing.gmt"}))
        report = validate_project(self.dir)
        self.assertIn("E_GMT_MISSING", self.codes(report))

    def test_bad_20_output_package_escapes_project(self):
        _edit_yaml(self.dir, lambda d: d["output"].__setitem__("package", "../outside"))
        report = validate_project(self.dir)
        self.assertIn("E_OUTPUT_PATH", self.codes(report))

    # -- counts matrix ----------------------------------------------------
    def test_bad_21_missing_counts(self):
        (self.dir / "inputs" / COUNTS.name).unlink()
        report = validate_project(self.dir)
        self.assertIn("E_COUNTS_MISSING", self.codes(report))

    def test_bad_22_counts_shape_too_few_columns(self):
        def keep_two_columns(lines):
            return ["\t".join(line.split("\t")[:2]) for line in lines]

        _edit_counts(self.dir, keep_two_columns)
        report = validate_project(self.dir)
        self.assertIn("E_COUNTS_SHAPE", self.codes(report))

    def test_bad_23_duplicate_gene_id(self):
        _edit_counts(self.dir, lambda lines: lines + [lines[1]])
        report = validate_project(self.dir)
        self.assertIn("E_GENE_ID_DUPLICATE", self.codes(report))

    def test_bad_24_negative_count(self):
        def negative_cell(lines):
            cells = lines[1].split("\t")
            cells[2] = "-3"
            lines[1] = "\t".join(cells)
            return lines

        _edit_counts(self.dir, negative_cell)
        report = validate_project(self.dir)
        self.assertIn("E_COUNTS_NEGATIVE", self.codes(report))

    def test_bad_25_nan_in_counts(self):
        def nan_cell(lines):
            cells = lines[1].split("\t")
            cells[3] = "NaN"
            lines[1] = "\t".join(cells)
            return lines

        _edit_counts(self.dir, nan_cell)
        report = validate_project(self.dir)
        self.assertIn("E_COUNTS_MISSING_VALUE", self.codes(report))

    def test_bad_26_non_numeric_in_counts(self):
        def text_cell(lines):
            cells = lines[1].split("\t")
            cells[4] = "abc"
            lines[1] = "\t".join(cells)
            return lines

        _edit_counts(self.dir, text_cell)
        report = validate_project(self.dir)
        self.assertIn("E_COUNTS_NON_NUMERIC", self.codes(report))

    def test_bad_27_sample_in_sheet_missing_from_counts(self):
        def rename_column(lines):
            header = lines[0].split("\t")
            header[2] = "OTHER_SAMPLE"
            lines[0] = "\t".join(header)
            return lines

        _edit_counts(self.dir, rename_column)
        report = validate_project(self.dir)
        self.assertIn("E_SAMPLE_NOT_IN_COUNTS", self.codes(report))
        self.assertIn("W_EXTRA_SAMPLE_COLUMN", self.codes(report))

    # -- several problems in one pass --------------------------------------
    def test_all_problems_are_reported_in_one_pass(self):
        _edit_yaml(self.dir, lambda d: (d["differential"].__setitem__("alpha", 2.0),
                                        d["enrichment"].__setitem__("permutations", 3)))
        _edit_counts(self.dir, lambda lines: lines + [lines[1]])
        report = validate_project(self.dir)
        codes = self.codes(report)
        self.assertTrue({"E_ALPHA_RANGE", "E_ENRICH_PERMUTATIONS", "E_GENE_ID_DUPLICATE"} <= codes)
        self.assertGreaterEqual(len(report.errors), 3)

    # -- CLI: clear message, graded exit code, no traceback ------------------
    def test_cli_prints_issue_list_and_returns_3_without_traceback(self):
        _edit_yaml(self.dir, lambda d: d["differential"].__setitem__("alpha", 2.0))
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cli.main(["validate", "--dir", str(self.dir)])
        output = buffer.getvalue()
        self.assertEqual(status, 3)
        self.assertIn("E_ALPHA_RANGE", output)
        self.assertIn("错误", output)
        self.assertIn("不通过", output)
        self.assertNotIn("Traceback", output)

        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cli.main(["project", "validate", "--dir", str(self.dir)])
        self.assertEqual(status, 3)

    def test_cli_returns_0_on_clean_project(self):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cli.main(["validate", "--dir", str(self.dir)])
        self.assertEqual(status, 0)
        self.assertIn("通过", buffer.getvalue())

    def test_run_project_refuses_invalid_input(self):
        _edit_yaml(self.dir, lambda d: d["differential"].__setitem__("alpha", 2.0))
        with self.assertRaises(InputError) as ctx:
            run_project(self.dir)
        self.assertIn("输入校验未通过", str(ctx.exception))
        self.assertIn("E_ALPHA_RANGE", str(ctx.exception))
        self.assertFalse((self.dir / "results").exists())


if __name__ == "__main__":
    unittest.main()