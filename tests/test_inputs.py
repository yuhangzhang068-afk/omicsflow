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
    design_formula,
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


class CovariateTest(unittest.TestCase):
    """Covariates: they reach the formula, and a design that cannot be fitted is refused early."""

    ROWS = [
        {"sample": "S1", "treatment": "Control", "time": "1H", "batch": "b1"},
        {"sample": "S2", "treatment": "Control", "time": "16H", "batch": "b1"},
        {"sample": "S3", "treatment": "Treated", "time": "1H", "batch": "b2"},
        {"sample": "S4", "treatment": "Treated", "time": "16H", "batch": "b2"},
    ]

    def _design(self, covariates=("time",), batch=None, levels=("Control", "Treated"),
                rows=None):
        design = Design(project="p", sample_id_column="sample", group_column="treatment",
                        levels=list(levels), batch_column=batch, covariates=list(covariates),
                        contrasts=[Contrast(id="c1", variable="treatment",
                                            reference=levels[0], target=levels[1])])
        design.validate(rows)
        return design

    def test_covariates_reach_the_formula_and_the_contrast_file(self):
        design = self._design()
        self.assertEqual(design.all_covariates, ["time"])
        self.assertEqual(design_formula("treatment", design.all_covariates), "~ time + treatment")
        self.assertEqual(build_contrasts(design)["contrasts"][0]["blocking_factors"], ["time"])
        observations, _ = build_observations(design, self.ROWS)
        self.assertEqual(set(observations[0]), {"sample", "treatment", "time"})
        self.assertEqual(observations[0]["time"], "1H")

    def test_batch_column_stays_first(self):
        design = self._design(batch="batch")
        self.assertEqual(design.all_covariates, ["batch", "time"])
        self.assertEqual(design_formula("treatment", design.all_covariates), "~ batch + time + treatment")

    def test_design_yaml_round_trips_covariates(self):
        design = self._design()
        data = design.to_dict()
        self.assertEqual(data["covariates"], ["time"])
        self.assertEqual(Design.from_dict(data).covariates, ["time"])
        self.assertEqual(Design.from_dict({"group_column": "treatment", "covariates": "time",
                                           "contrasts": [{"id": "c", "reference": "a", "target": "b"}]
                                           }).covariates, ["time"])

    def test_missing_covariate_column_raises(self):
        rows = [{k: v for k, v in row.items() if k != "time"} for row in self.ROWS]
        with self.assertRaises(InputError) as ctx:
            self._design(rows=rows)
        self.assertIn("协变量", str(ctx.exception))
        self.assertIn("time", str(ctx.exception))

    def test_missing_covariate_value_raises(self):
        rows = [dict(row) for row in self.ROWS]
        rows[2]["time"] = ""
        with self.assertRaises(InputError) as ctx:
            self._design(rows=rows)
        self.assertIn("缺失", str(ctx.exception))
        self.assertIn("S3", str(ctx.exception))

    def test_constant_covariate_raises(self):
        rows = [dict(row, time="1H") for row in self.ROWS]
        with self.assertRaises(InputError) as ctx:
            self._design(rows=rows)
        self.assertIn("只有 1 个取值", str(ctx.exception))

    def test_covariate_that_predicts_the_group_raises(self):
        rows = [dict(row) for row in self.ROWS]
        rows[0]["time"], rows[1]["time"] = "1H", "1H"      # Control only at 1H
        rows[2]["time"], rows[3]["time"] = "16H", "16H"    # Treated only at 16H
        with self.assertRaises(InputError) as ctx:
            self._design(rows=rows)
        message = str(ctx.exception)
        self.assertIn("完全混杂", message)
        self.assertIn("1H → Control", message)

    def test_covariate_determined_by_the_group_raises(self):
        rows = [
            {"sample": "S1", "treatment": "A", "time": "1H"},
            {"sample": "S2", "treatment": "A", "time": "1H"},
            {"sample": "S3", "treatment": "B", "time": "1H"},
            {"sample": "S4", "treatment": "B", "time": "1H"},
            {"sample": "S5", "treatment": "C", "time": "16H"},
            {"sample": "S6", "treatment": "C", "time": "16H"},
        ]
        with self.assertRaises(InputError) as ctx:
            self._design(levels=("A", "B"), rows=rows)
        self.assertIn("完全混杂", str(ctx.exception))
        self.assertIn("C → 16H", str(ctx.exception))

    def test_two_collinear_covariates_raise(self):
        rows = [dict(row, batch=row["time"]) for row in self.ROWS]  # batch is a copy of time
        with self.assertRaises(InputError) as ctx:
            self._design(covariates=("time", "batch"), rows=rows)
        self.assertIn("不满秩", str(ctx.exception))

    def test_covariate_must_differ_from_group_and_id(self):
        with self.assertRaises(InputError) as ctx:
            self._design(covariates=("treatment",))
        self.assertIn("与分组列相同", str(ctx.exception))
        with self.assertRaises(InputError) as ctx:
            self._design(covariates=("sample",))
        self.assertIn("样本 ID 列", str(ctx.exception))
        with self.assertRaises(InputError) as ctx:
            self._design(covariates=("time", "time"))
        self.assertIn("重复", str(ctx.exception))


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
