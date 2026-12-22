"""Resume / idempotency / structured log / graded errors tests (OP 1.4)."""

from __future__ import annotations

import contextlib
import io
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import yaml

from omicsflow import cli
from omicsflow.errors import (
    SEVERITY_EXIT_CODES,
    OmicsFlowError,
    Severity,
)
from omicsflow.inputs import InputError
from omicsflow.project import (
    PROJECT_FILE,
    STAGES,
    init_project,
    project_status,
    read_checkpoint,
    run_project,
    tree_hashes,
)
from omicsflow.runlog import read_log

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "omicsflow" / "datasets" / "demo"
COUNTS = DEMO / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"
SAMPLESHEET = DEMO / "SRP254919.samplesheet.csv"
CREATED = "2026-12-16 12:00:00 +0800"


def _run_cli_subprocess(directory: Path, *, interrupt: str | None = None) -> int:
    """Run the CLI in a child process; returns its exit code.

    Output goes to files rather than pipes: the killed child dies with ``os._exit`` while
    pydeseq2 worker processes may still hold inherited descriptors, and a pipe would make
    ``subprocess.run`` wait for them to close.
    """
    env = dict(os.environ)
    if interrupt:
        env["OMICSFLOW_INTERRUPT"] = interrupt
    else:
        env.pop("OMICSFLOW_INTERRUPT", None)
    log = directory.parent / (directory.name + ".subprocess.txt")
    with open(log, "w", encoding="utf-8") as handle:
        proc = subprocess.run(
            [sys.executable, "-m", "omicsflow", "project", "run", "--dir", str(directory)],
            cwd=ROOT, env=env, stdout=handle, stderr=subprocess.STDOUT, timeout=600,
        )
    return proc.returncode


def _snapshot_after_kill(directory: Path) -> dict:
    return {
        "checkpoints": {name: read_checkpoint(directory, name) is not None for name in STAGES},
        "has_inputs": (directory / "work" / "inputs" / "observations.tsv").is_file(),
        "has_results": (directory / "results").exists(),
        "has_manifest": (directory / "run_manifest.json").exists(),
        "has_tmp": (directory / "work" / "differential.tmp").is_dir(),
        "has_differential": (directory / "work" / "differential").exists(),
    }


def _quiet_run_project(directory: Path, resume: bool = False) -> dict:
    with contextlib.redirect_stdout(io.StringIO()):
        return run_project(directory, resume=resume)


class ResumeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        tmp = Path(cls._tmp.name)
        base = tmp / "base"
        init_project(base, name="resume test", counts=COUNTS, samplesheet=SAMPLESHEET,
                     assume_yes=True, created=CREATED)

        # one-shot reference run
        cls.reference = tmp / "reference"
        shutil.copytree(base, cls.reference)
        cls.reference_manifest = _quiet_run_project(cls.reference)
        cls.reference_work = tree_hashes(cls.reference / "work")
        cls.reference_results = tree_hashes(cls.reference / "results")

        # killed right after the prepare checkpoint, then resumed
        cls.killed = tmp / "killed"
        shutil.copytree(base, cls.killed)
        cls.killed_code = _run_cli_subprocess(cls.killed, interrupt="after:prepare")
        cls.killed_snapshot = _snapshot_after_kill(cls.killed)
        cls.resumed_manifest = _quiet_run_project(cls.killed, resume=True)

        # killed inside the differential build (tmp built, not swapped), then resumed
        cls.killed_during = tmp / "killed_during"
        shutil.copytree(base, cls.killed_during)
        cls.killed_during_code = _run_cli_subprocess(cls.killed_during, interrupt="during:differential")
        cls.killed_during_snapshot = _snapshot_after_kill(cls.killed_during)
        cls.killed_during_manifest = _quiet_run_project(cls.killed_during, resume=True)

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def _copy_of_reference(self, name: str) -> Path:
        target = Path(self._tmp.name) / name
        shutil.copytree(self.reference, target)
        return target

    # -- the kill / resume acceptance ----------------------------------------
    def test_killed_after_prepare_leaves_a_checkpoint_and_resume_matches_one_shot(self):
        self.assertEqual(self.killed_code, 75)
        snap = self.killed_snapshot
        self.assertEqual(snap["checkpoints"], {"prepare": True, "differential": False,
                                               "enrichment": False, "package": False})
        self.assertTrue(snap["has_inputs"])
        self.assertFalse(snap["has_results"])
        self.assertFalse(snap["has_manifest"])
        # the kill was abrupt: no run_done event was ever written for that process
        events = read_log(self.killed)
        first_run = events[:next(i for i, r in enumerate(events) if r["event"] == "run_start"
                                 and i > 0)]
        self.assertNotIn("run_done", [r["event"] for r in first_run])

        # after resume: every output byte is identical to the one-shot run
        self.assertEqual(tree_hashes(self.killed / "work"), self.reference_work)
        self.assertEqual(tree_hashes(self.killed / "results"), self.reference_results)
        stages = self.resumed_manifest["stages"]
        self.assertEqual(stages["prepare"]["status"], "skipped")
        for name in ("differential", "enrichment", "package"):
            self.assertEqual(stages[name]["status"], "done", name)

        events = read_log(self.killed)
        skipped = [r for r in events if r["event"] == "stage_skip"]
        self.assertEqual([r["stage"] for r in skipped], ["prepare"])
        self.assertTrue(any(r["event"] == "run_done" for r in events))

    def test_killed_during_stage_leaves_tmp_only_and_resume_cleans_it(self):
        self.assertEqual(self.killed_during_code, 75)
        snap = self.killed_during_snapshot
        self.assertTrue(snap["has_tmp"])
        self.assertFalse(snap["has_differential"])
        self.assertEqual(snap["checkpoints"], {"prepare": True, "differential": False,
                                               "enrichment": False, "package": False})
        self.assertFalse(snap["has_results"])

        self.assertEqual(tree_hashes(self.killed_during / "work"), self.reference_work)
        self.assertEqual(tree_hashes(self.killed_during / "results"), self.reference_results)
        self.assertFalse((self.killed_during / "work" / "differential.tmp").exists())
        statuses = {row["stage"]: row["status"] for row in project_status(self.killed_during)}
        self.assertEqual(set(statuses.values()), {"current"})

    # -- idempotency / skip ---------------------------------------------------
    def test_resume_with_nothing_changed_skips_every_stage(self):
        directory = self._copy_of_reference("no_change")
        before = len(read_log(directory))
        manifest = _quiet_run_project(directory, resume=True)
        for name in STAGES:
            self.assertEqual(manifest["stages"][name]["status"], "skipped", name)
        self.assertTrue(manifest["resumed"])
        self.assertEqual(tree_hashes(directory / "work"), self.reference_work)
        self.assertEqual(tree_hashes(directory / "results"), self.reference_results)
        new_events = read_log(directory)[before:]
        self.assertEqual([e["stage"] for e in new_events if e["event"] == "stage_skip"], list(STAGES))
        self.assertFalse(any(e["event"] == "stage_done" for e in new_events))

    def test_resume_reruns_downstream_stages_after_parameter_change(self):
        directory = self._copy_of_reference("alpha_change")
        path = directory / PROJECT_FILE
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
        data["differential"]["alpha"] = 0.05
        path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")

        manifest = _quiet_run_project(directory, resume=True)
        statuses = {name: manifest["stages"][name]["status"] for name in STAGES}
        self.assertEqual(statuses, {"prepare": "skipped", "differential": "done",
                                    "enrichment": "done", "package": "done"})
        # the differential table really was rebuilt with the new alpha
        engine = json.loads((directory / "work" / "differential" / "engine.json").read_text(encoding="utf-8"))
        self.assertEqual(engine["alpha"], 0.05)
        self.assertNotEqual(tree_hashes(directory / "work" / "differential"),
                            {k: v for k, v in self.reference_work.items() if k.startswith("differential/")})

    def test_resume_rebuilds_a_stage_whose_output_was_touched(self):
        directory = self._copy_of_reference("tampered")
        target = directory / "work" / "differential" / "engine.json"
        target.write_text(target.read_text(encoding="utf-8") + " ", encoding="utf-8")
        manifest = _quiet_run_project(directory, resume=True)
        # differential was rebuilt; its rebuilt output is byte-identical to the recorded
        # one, so enrichment and package still see unchanged inputs and stay skipped
        statuses = {name: manifest["stages"][name]["status"] for name in STAGES}
        self.assertEqual(statuses, {"prepare": "skipped", "differential": "done",
                                    "enrichment": "skipped", "package": "skipped"})
        self.assertEqual(tree_hashes(directory / "work"), self.reference_work)
        self.assertEqual(tree_hashes(directory / "results"), self.reference_results)

    def test_status_reports_missing_and_current(self):
        fresh = Path(self._tmp.name) / "fresh_status"
        shutil.copytree(self.reference, fresh)
        shutil.rmtree(fresh / ".stages")
        rows = {row["stage"]: row["status"] for row in project_status(fresh)}
        self.assertEqual(set(rows.values()), {"missing"})
        rows = {row["stage"]: row["status"] for row in project_status(self.reference)}
        self.assertEqual(set(rows.values()), {"current"})

    # -- structured log -----------------------------------------------------
    def test_run_log_is_jsonl_with_required_fields(self):
        path = self.reference / "logs" / "run.jsonl"
        self.assertTrue(path.is_file())
        lines = [line for line in path.read_text(encoding="utf-8").splitlines() if line.strip()]
        records = [json.loads(line) for line in lines]
        self.assertEqual(len(records), len(lines))
        for record in records:
            for key in ("ts", "level", "event", "message"):
                self.assertIn(key, record)
            self.assertRegex(record["ts"], r"^\d{4}-\d{2}-\d{2}T\d{2}:\d{2}:\d{2}\.\d{3}Z$")
        events = [r["event"] for r in records]
        for expected in ("run_start", "stage_start", "stage_done", "run_done"):
            self.assertIn(expected, events)
        self.assertEqual(events.count("stage_done"), 4)
        done = [r for r in records if r["event"] == "stage_done"]
        for record in done:
            self.assertIn("stage", record)
            self.assertIn("seconds", record)
            self.assertIn("fingerprint", record)

    # -- graded errors ------------------------------------------------------
    def test_error_classes_carry_code_severity_and_exit_code(self):
        self.assertEqual(SEVERITY_EXIT_CODES[Severity.NEEDS_HUMAN], 3)
        self.assertEqual(SEVERITY_EXIT_CODES[Severity.RECOVERABLE], 4)
        self.assertEqual(SEVERITY_EXIT_CODES[Severity.FATAL], 5)
        error = InputError("坏输入")
        self.assertEqual(error.code, "E_INPUT")
        self.assertEqual(error.severity, Severity.NEEDS_HUMAN)
        self.assertEqual(error.exit_code, 3)
        self.assertTrue(error.hint)
        self.assertEqual(error.to_dict()["severity_label"], "需人工")
        self.assertIsInstance(error, OmicsFlowError)

        from omicsflow.claims_pack import ClaimsPackError
        from omicsflow.crosscheck import CrosscheckError
        from omicsflow.deliver import DeliveryError
        from omicsflow.demo import DemoError
        from omicsflow.engine_pydeseq2 import EngineError
        from omicsflow.enrichment import EnrichmentError
        from omicsflow.report import ReportError

        expected = {
            EngineError: ("E_ENGINE", Severity.NEEDS_HUMAN),
            EnrichmentError: ("E_ENRICHMENT", Severity.NEEDS_HUMAN),
            DeliveryError: ("E_DELIVERY", Severity.NEEDS_HUMAN),
            ReportError: ("E_REPORT", Severity.NEEDS_HUMAN),
            ClaimsPackError: ("E_CLAIMS_PACK", Severity.NEEDS_HUMAN),
            CrosscheckError: ("E_CROSSCHECK", Severity.RECOVERABLE),
            DemoError: ("E_DEMO", Severity.RECOVERABLE),
        }
        for cls, (code, severity) in expected.items():
            instance = cls("x")
            self.assertEqual(instance.code, code)
            self.assertEqual(instance.severity, severity)
            self.assertEqual(instance.exit_code, SEVERITY_EXIT_CODES[severity])

    def test_cli_prints_graded_error_without_traceback(self):
        directory = self._copy_of_reference("bad_for_cli")
        path = directory / PROJECT_FILE
        data = yaml.safe_load(path.read_text(encoding="utf-8"))
        data["inputs"]["counts"] = "inputs/missing.tsv"
        path.write_text(yaml.safe_dump(data, allow_unicode=True, sort_keys=False), encoding="utf-8")
        stdout, stderr = io.StringIO(), io.StringIO()
        with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
            code = cli.main(["project", "run", "--dir", str(directory)])
        self.assertEqual(code, 3)
        self.assertIn("错误（需人工）[E_INPUT]", stderr.getvalue())
        self.assertIn("建议：", stderr.getvalue())
        self.assertNotIn("Traceback", stderr.getvalue())

    def test_cli_fatal_error_returns_5_and_debug_shows_traceback(self):
        stderr = io.StringIO()
        with mock.patch("omicsflow.environment.cmd_env", side_effect=RuntimeError("boom")), \
                contextlib.redirect_stderr(stderr):
            code = cli.main(["env"])
        self.assertEqual(code, 5)
        self.assertIn("错误（致命）[E_INTERNAL]", stderr.getvalue())
        self.assertIn("boom", stderr.getvalue())
        self.assertNotIn("Traceback", stderr.getvalue())

        with mock.patch("omicsflow.environment.cmd_env", side_effect=RuntimeError("boom")):
            with self.assertRaises(RuntimeError):
                cli.main(["--debug", "env"])

    def test_cli_keyboard_interrupt_is_recoverable(self):
        stderr = io.StringIO()
        with mock.patch("omicsflow.environment.cmd_env", side_effect=KeyboardInterrupt), \
                contextlib.redirect_stderr(stderr):
            code = cli.main(["env"])
        self.assertEqual(code, 4)
        self.assertIn("可恢复", stderr.getvalue())
        self.assertIn("--resume", stderr.getvalue())

    def test_cli_project_status(self):
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cli.main(["project", "status", "--dir", str(self.reference)])
        self.assertEqual(status, 0)
        self.assertIn("有效", buffer.getvalue())
        self.assertIn("differential", buffer.getvalue())


if __name__ == "__main__":
    unittest.main()