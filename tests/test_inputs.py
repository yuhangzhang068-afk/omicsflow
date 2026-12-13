"""Input layer: deduplication by sample ID, column checks, contrast file shape, init defaults."""

import argparse
import tempfile
import unittest
from pathlib import Path

import yaml

from omicsflow.inputs import (
    Contrast,
    Design,
    InputError,
    build_contrasts,
    build_observations,
    cmd_init,
    prepare_inputs,
    read_table,
)

FIXTURES = Path(__file__).resolve().parent / "fixtures"
DAY1 = FIXTURES / "day1_samplesheet.csv"
DEMO_SAMPLESHEET = Path(__file__).resolve().parents[1] / "omicsflow" / "datasets" / "demo" / "SRP254919.samplesheet.csv"


def day1_design() -> Design:
    return Design(
        project="day1",
        sample_id_column="sample",
        group_column="group",
        levels=["WT", "RAP1_UNINDUCED", "RAP1_IAA_30M"],
        contrasts=[Contrast(id="WT_vs_IAA", variable="group", reference="WT", target="RAP1_IAA_30M")],
    )


class DeduplicationTest(unittest.TestCase):
    def test_duplicate_sample_rows_are_merged(self):
        rows = read_table(DAY1)
        self.assertEqual(len(rows), 7)  # WT_REP1 and RAP1_UNINDUCED_REP2 each take two rows
        observations, notes = build_observations(day1_design(), rows, source="day1_samplesheet.csv")
        self.assertEqual(len(observations), 5)
        self.assertEqual([o["sample"] for o in observations],
                         ["WT_REP1", "WT_REP2", "RAP1_UNINDUCED_REP1", "RAP1_UNINDUCED_REP2",
                          "RAP1_IAA_30M_REP1"])
        self.assertTrue(any("去重" in note for note in notes))

    def test_conflicting_duplicate_is_an_error(self):
        rows = read_table(DAY1)
        rows[1]["group"] = "RAP1_IAA_30M"  # second WT_REP1 row now disagrees with the first
        with self.assertRaises(InputError) as ctx:
            build_observations(day1_design(), rows, source="day1_samplesheet.csv")
        self.assertIn("WT_REP1", str(ctx.exception))

    def test_only_design_columns_are_kept(self):
        observations, _ = build_observations(day1_design(), read_table(DAY1))
        self.assertEqual(set(observations[0]), {"sample", "group"})


class ColumnCheckTest(unittest.TestCase):
    def test_missing_group_column_raises(self):
        design = day1_design()
        design.group_column = "condition"
        with self.assertRaises(InputError) as ctx:
            build_observations(design, read_table(DAY1), source="day1_samplesheet.csv")
        self.assertIn("缺少列", str(ctx.exception))
        self.assertIn("condition", str(ctx.exception))

    def test_missing_sample_id_column_raises(self):
        design = day1_design()
        design.sample_id_column = "name"
        with self.assertRaises(InputError):
            build_observations(design, read_table(DAY1))

    def test_level_not_declared_raises(self):
        design = day1_design()
        design.levels = ["WT", "RAP1_UNINDUCED"]  # RAP1_IAA_30M is present in the sheet
        with self.assertRaises(InputError) as ctx:
            build_observations(design, read_table(DAY1))
        self.assertIn("RAP1_IAA_30M", str(ctx.exception))

    def test_empty_group_value_raises(self):
        rows = read_table(DAY1)
        rows[0]["group"] = ""
        with self.assertRaises(InputError):
            build_observations(day1_design(), rows)

    def test_design_validate_rejects_foreign_variable(self):
        design = day1_design()
        design.contrasts[0].variable = "batch"
        with self.assertRaises(InputError):
            design.validate()


class ContrastFileTest(unittest.TestCase):
    def test_shape_matches_differentialabundance(self):
        data = build_contrasts(day1_design())
        self.assertEqual(data["contrasts"], [
            {"id": "WT_vs_IAA", "comparison": ["group", "WT", "RAP1_IAA_30M"]},
        ])

    def test_blocking_factor_is_written_when_batch_is_set(self):
        design = day1_design()
        design.batch_column = "batch"
        data = build_contrasts(design)
        self.assertEqual(data["contrasts"][0]["blocking_factors"], ["batch"])


class PrepareInputsTest(unittest.TestCase):
    def test_writes_observations_and_contrasts(self):
        with tempfile.TemporaryDirectory() as tmp:
            summary = prepare_inputs(day1_design(), DAY1, tmp)
            self.assertEqual(summary["samples"], 5)
            observations = Path(summary["observations"]).read_text(encoding="utf-8").splitlines()
            self.assertEqual(observations[0], "sample\tgroup")
            self.assertEqual(len(observations), 6)  # header + 5 samples
            contrasts = yaml.safe_load(Path(summary["contrasts"]).read_text(encoding="utf-8"))
            self.assertEqual(contrasts["contrasts"][0]["comparison"], ["group", "WT", "RAP1_IAA_30M"])


class InitTest(unittest.TestCase):
    def test_yes_uses_defaults_on_the_demo_samplesheet(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "design.yaml"
            args = argparse.Namespace(samplesheet=str(DEMO_SAMPLESHEET), out=str(out), yes=True)
            self.assertEqual(cmd_init(args), 0)
            design = Design.from_yaml(out)
            self.assertEqual(design.sample_id_column, "sample")
            self.assertEqual(design.group_column, "treatment")
            self.assertEqual(design.levels, ["mCherry", "hND6"])  # order of first appearance
            self.assertIsNone(design.batch_column)
            self.assertEqual(len(design.contrasts), 1)
            contrast = design.contrasts[0]
            self.assertEqual((contrast.variable, contrast.reference, contrast.target),
                             ("treatment", "mCherry", "hND6"))

    def test_yes_on_day1_fixture_picks_the_group_column(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "design.yaml"
            args = argparse.Namespace(samplesheet=str(DAY1), out=str(out), yes=True)
            self.assertEqual(cmd_init(args), 0)
            design = Design.from_yaml(out)
            self.assertEqual(design.group_column, "group")
            self.assertEqual(design.levels, ["WT", "RAP1_UNINDUCED", "RAP1_IAA_30M"])
            self.assertEqual(len(design.contrasts), 2)  # every non-reference level vs WT

    def test_without_samplesheet_writes_a_placeholder_design(self):
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "design.yaml"
            args = argparse.Namespace(samplesheet=None, out=str(out), yes=True)
            self.assertEqual(cmd_init(args), 0)
            design = Design.from_yaml(out)
            self.assertEqual(design.contrasts[0].reference, "control")


if __name__ == "__main__":
    unittest.main()
