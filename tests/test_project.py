"""Project model tests (OP 1.1): project.yaml, standard layout, run manifest, byte-identical reruns."""

from __future__ import annotations

import argparse
import contextlib
import io
import json
import shutil
import tempfile
import unittest
from pathlib import Path

from omicsflow import __version__, cli
from omicsflow.inputs import InputError
from omicsflow.project import (
    PROJECT_FILE,
    STAGES,
    Project,
    _swap_dir,
    init_project,
    run_project,
    sha256_file,
    utc_iso,
)

DEMO = Path(__file__).resolve().parents[1] / "omicsflow" / "datasets" / "demo"
COUNTS = DEMO / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"
SAMPLESHEET = DEMO / "SRP254919.samplesheet.csv"
CREATED = "2026-12-16 12:00:00 +0800"


def _init(directory: Path) -> Path:
    init_project(directory, name="unit project", counts=COUNTS, samplesheet=SAMPLESHEET,
                 assume_yes=True, created=CREATED)
    return directory


def _tree(root: Path) -> dict[str, bytes]:
    return {p.relative_to(root).as_posix(): p.read_bytes()
            for p in sorted(root.rglob("*")) if p.is_file()}


def _strip_timings(manifest: dict) -> dict:
    """The manifest minus wall-clock fields (everything else must match between reruns)."""
    stripped = json.loads(json.dumps(manifest))
    for key in ("started", "completed", "total_seconds"):
        stripped.pop(key, None)
    for stage in stripped["stages"].values():
        for key in ("started", "finished", "seconds"):
            stage.pop(key, None)
    return stripped


class ProjectModelTest(unittest.TestCase):
    def test_init_creates_standard_layout_and_project_yaml(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = _init(Path(tmp) / "proj")
            self.assertTrue((directory / PROJECT_FILE).is_file())
            self.assertTrue((directory / "inputs" / COUNTS.name).is_file())
            self.assertTrue((directory / "inputs" / SAMPLESHEET.name).is_file())
            text = (directory / PROJECT_FILE).read_text(encoding="utf-8")
            self.assertIn("schema: omicsflow.project/1", text)
            self.assertIn("project: unit project", text)
            self.assertIn("organism: mouse", text)
            project = Project.load(directory)
            self.assertEqual(project.project, "unit project")
            self.assertEqual(project.design.levels, ["mCherry", "hND6"])
            self.assertEqual(project.design.contrasts[0].target, "hND6")
            self.assertEqual(project.inputs.counts, f"inputs/{COUNTS.name}")
            self.assertTrue(project.reproducible)
            design = project.to_design()
            self.assertEqual(design.contrasts[0].variable, "treatment")

    def test_project_yaml_roundtrip(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = _init(Path(tmp) / "proj")
            project = Project.load(directory)
            again = directory / "again.yaml"
            project.write_yaml(again)
            self.assertEqual(Project.load(again).to_dict(), project.to_dict())

    def test_unknown_field_is_rejected_with_chinese_message(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = _init(Path(tmp) / "proj")
            path = directory / PROJECT_FILE
            path.write_text(path.read_text(encoding="utf-8") + "alpha_typo: 0.05\n", encoding="utf-8")
            with self.assertRaises(InputError) as ctx:
                Project.load(directory)
            message = str(ctx.exception)
            self.assertIn("project.yaml 字段错误", message)
            self.assertIn("alpha_typo", message)

    def test_bad_created_timestamp_is_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = _init(Path(tmp) / "proj")
            path = directory / PROJECT_FILE
            text = path.read_text(encoding="utf-8").replace(CREATED, "昨天下午")
            path.write_text(text, encoding="utf-8")
            with self.assertRaises(InputError) as ctx:
                Project.load(directory)
            self.assertIn("created", str(ctx.exception))

    def test_enrichment_requires_exactly_one_gene_set(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = _init(Path(tmp) / "proj")
            path = directory / PROJECT_FILE
            original = path.read_text(encoding="utf-8")

            path.write_text(original.replace("gmt: null", "gmt: sets.gmt"), encoding="utf-8")
            with self.assertRaises(InputError) as ctx:
                Project.load(directory)
            self.assertIn("只能填一个", str(ctx.exception))

            path.write_text(original.replace("organism: mouse", "organism: null"), encoding="utf-8")
            with self.assertRaises(InputError) as ctx:
                Project.load(directory)
            self.assertIn("必须填一个", str(ctx.exception))

    def test_missing_project_yaml_is_a_clear_error(self):
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(InputError) as ctx:
                Project.load(Path(tmp))
            self.assertIn("project.yaml", str(ctx.exception))
            self.assertIn("project init", str(ctx.exception))

    def test_utc_iso_matches_crosscheck_receipt_shape(self):
        self.assertEqual(utc_iso("2026-12-16 12:00:00 +0800"), "2026-12-16T04:00:00Z")


class SwapDirTest(unittest.TestCase):
    def test_failed_builder_keeps_previous_output(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "stage"
            target.mkdir()
            (target / "old.txt").write_text("old", encoding="utf-8")

            def failing(tmp_dir: Path):
                (tmp_dir / "new.txt").write_text("new", encoding="utf-8")
                raise RuntimeError("boom")

            with self.assertRaises(RuntimeError):
                _swap_dir(target, failing)
            self.assertEqual((target / "old.txt").read_text(encoding="utf-8"), "old")
            self.assertFalse((target / "new.txt").exists())
            self.assertFalse(target.with_name("stage.tmp").exists())

    def test_after_swap_callback_runs_on_final_target(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "stage"
            seen: list[Path] = []

            def builder(tmp_dir: Path):
                (tmp_dir / "a.txt").write_text("a", encoding="utf-8")
                return lambda final: seen.append(final)

            _swap_dir(target, builder)
            self.assertEqual(seen, [target])
            self.assertEqual((target / "a.txt").read_text(encoding="utf-8"), "a")


class ProjectRunTest(unittest.TestCase):
    def test_run_manifest_fields_and_reproducible_rerun(self):
        with tempfile.TemporaryDirectory() as tmp:
            first = _init(Path(tmp) / "p1")
            second = Path(tmp) / "p2"
            shutil.copytree(first, second)

            manifest_a = run_project(first)
            manifest_b = run_project(second)

            # required manifest content: version, parameters, hashes, time, environment
            self.assertEqual(manifest_a["omicsflow_version"], __version__)
            self.assertEqual(manifest_a["parameters"], Project.load(first).to_dict())
            self.assertEqual(manifest_a["inputs"]["counts"]["sha256"], sha256_file(COUNTS))
            self.assertEqual(manifest_a["inputs"]["samplesheet"]["sha256"], sha256_file(SAMPLESHEET))
            self.assertEqual(manifest_a["created"], CREATED)
            self.assertTrue(manifest_a["reproducible"])
            for key in ("omicsflow", "python", "platform", "machine", "cpu_count", "packages", "r"):
                self.assertIn(key, manifest_a["environment"])
            self.assertEqual(set(manifest_a["stages"]), set(STAGES))
            for stage in manifest_a["stages"].values():
                self.assertIn("seconds", stage)
            self.assertTrue(manifest_a["outputs"]["work"])
            self.assertTrue(manifest_a["outputs"]["results"])

            # the whole output trees are byte-identical, even from two different directories
            self.assertEqual(_tree(first / "work"), _tree(second / "work"))
            self.assertEqual(_tree(first / "results"), _tree(second / "results"))
            # and the manifests agree on everything except wall-clock times
            self.assertEqual(_strip_timings(manifest_a), _strip_timings(manifest_b))
            self.assertEqual(manifest_a["outputs"], manifest_b["outputs"])

            # output hashes in the manifest match the files on disk
            results = first / "results"
            for relative, meta in manifest_a["outputs"]["results"].items():
                path = results / relative
                self.assertTrue(path.is_file(), relative)
                self.assertEqual(sha256_file(path), meta["sha256"])
                self.assertEqual(path.stat().st_size, meta["bytes"])

            # reproducible mode pins the timestamps written into the package
            delivery = json.loads((results / "delivery.json").read_text(encoding="utf-8"))
            self.assertEqual(delivery["created"], CREATED)
            self.assertEqual(delivery["refreshed"], CREATED)
            report = (results / "6.Report" / "report.html").read_text(encoding="utf-8")
            self.assertIn(CREATED, report)
            record = json.loads((results / "0.SupFile" / "crosscheck_run.json").read_text(encoding="utf-8"))
            self.assertEqual(record["recorded"], CREATED)

    def test_cli_project_init_and_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            directory = Path(tmp) / "proj"
            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer):
                status = cli.main(["project", "init", "--dir", str(directory), "--name", "cli proj",
                                   "--counts", str(COUNTS), "--samplesheet", str(SAMPLESHEET), "--yes"])
            self.assertEqual(status, 0)
            self.assertIn("[project init]", buffer.getvalue())
            self.assertTrue((directory / PROJECT_FILE).is_file())

            buffer = io.StringIO()
            with contextlib.redirect_stdout(buffer):
                status = cli.main(["project", "run", "--dir", str(directory)])
            self.assertEqual(status, 0)
            output = buffer.getvalue()
            self.assertIn("[project run]", output)
            for name in STAGES:
                self.assertIn(name, output)
            self.assertTrue((directory / "run_manifest.json").is_file())
            self.assertTrue((directory / "results" / "delivery.json").is_file())

    def test_project_command_without_operation_prints_usage(self):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cli.main(["project"])
        self.assertEqual(status, 2)
        self.assertIn("project", buffer.getvalue())


if __name__ == "__main__":
    unittest.main()