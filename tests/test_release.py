"""Version single-source, CHANGELOG, release check and the read-only local API (OP 1.5)."""

from __future__ import annotations

import contextlib
import io
import json
import shutil
import subprocess
import sys
import tempfile
import threading
import tomllib
import unittest
import urllib.error
import urllib.request
from pathlib import Path

import omicsflow
from omicsflow import __version__, cli
from omicsflow.errors import InputError
from omicsflow.project import init_project, run_project
from omicsflow.serve import ENDPOINTS, make_server

ROOT = Path(__file__).resolve().parents[1]
DEMO = ROOT / "omicsflow" / "datasets" / "demo"
COUNTS = DEMO / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"
SAMPLESHEET = DEMO / "SRP254919.samplesheet.csv"


class VersionTest(unittest.TestCase):
    def test_version_is_semver(self):
        parts = __version__.split(".")
        self.assertEqual(len(parts), 3)
        self.assertTrue(all(p.isdigit() for p in parts), __version__)
        self.assertEqual(__version__, "0.3.0")

    def test_pyproject_reads_version_dynamically(self):
        data = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))
        self.assertNotIn("version", data["project"])
        self.assertIn("version", data["project"]["dynamic"])
        self.assertEqual(data["tool"]["setuptools"]["dynamic"]["version"]["attr"], "omicsflow.__version__")

    def test_installed_metadata_matches(self):
        import importlib.metadata
        self.assertEqual(importlib.metadata.version("omicsflow"), __version__)

    def test_changelog_has_current_version_first(self):
        text = (ROOT / "CHANGELOG.md").read_text(encoding="utf-8")
        released = [line for line in text.splitlines()
                    if line.startswith("## [") and not line.startswith("## [Unreleased]")]
        self.assertTrue(released)
        self.assertTrue(released[0].startswith(f"## [{__version__}] - "), released[0])
        self.assertRegex(released[0], r"^## \[\d+\.\d+\.\d+\] - \d{4}-\d{2}-\d{2}$")

    def test_release_check_script_passes(self):
        proc = subprocess.run([sys.executable, str(ROOT / "scripts" / "release_check.py")],
                              cwd=ROOT, capture_output=True, text=True, timeout=120)
        self.assertEqual(proc.returncode, 0, proc.stdout + proc.stderr)
        self.assertIn("release_check: ok", proc.stdout)
        self.assertIn(__version__, proc.stdout)

    def test_release_check_detects_a_broken_changelog(self):
        tmp = Path(self._tmpdir())
        for name in ("omicsflow", "pyproject.toml", "CHANGELOG.md"):
            src = ROOT / name
            if src.is_dir():
                shutil.copytree(src, tmp / name, ignore=shutil.ignore_patterns("__pycache__"))
            else:
                shutil.copy2(src, tmp / name)
        (tmp / "CHANGELOG.md").write_text("# 变更记录\n\n## [0.0.1] - 2020-01-01\n", encoding="utf-8")
        sys.path.insert(0, str(ROOT / "scripts"))
        try:
            import release_check
        finally:
            sys.path.pop(0)
        results = release_check.check(tmp)
        self.assertTrue(any(not ok and "CHANGELOG" in msg for ok, msg in results))
        shutil.rmtree(tmp)

    def _tmpdir(self) -> str:
        holder = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, holder, ignore_errors=True)
        return holder

    def test_cli_version(self):
        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["version"]), 0)
        self.assertIn(f"omicsflow {__version__}", out.getvalue())

        out = io.StringIO()
        with contextlib.redirect_stdout(out):
            self.assertEqual(cli.main(["version", "--json"]), 0)
        payload = json.loads(out.getvalue())
        self.assertEqual(payload["omicsflow"], __version__)
        self.assertEqual(payload["api"], "omicsflow.api/1")


class VersionConsistencyTest(unittest.TestCase):
    """A real run: manifest, delivery.json and report.html all report the same version."""

    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.project = Path(cls._tmp.name) / "proj"
        init_project(cls.project, name="release test", counts=COUNTS, samplesheet=SAMPLESHEET,
                     assume_yes=True, created="2026-12-16 12:00:00 +0800")
        with contextlib.redirect_stdout(io.StringIO()):
            cls.manifest = run_project(cls.project)
        cls.results = cls.project / "results"

    @classmethod
    def tearDownClass(cls):
        cls._tmp.cleanup()

    def test_manifest_delivery_and_report_agree_with_version(self):
        self.assertEqual(self.manifest["omicsflow_version"], __version__)
        self.assertEqual(self.manifest["environment"]["omicsflow"], __version__)

        delivery = json.loads((self.results / "delivery.json").read_text(encoding="utf-8"))
        self.assertEqual(delivery["omicsflow_version"], __version__)

        report = self.results / "6.Report" / "report.html"
        self.assertTrue(report.is_file())
        html = report.read_text(encoding="utf-8")
        self.assertIn(f"OmicsFlow {__version__}", html)
        self.assertIn(f"OmicsFlow {__version__}", html)


class ServeTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls._tmp = tempfile.TemporaryDirectory()
        cls.project = Path(cls._tmp.name) / "proj"
        init_project(cls.project, name="serve test", counts=COUNTS, samplesheet=SAMPLESHEET,
                     assume_yes=True, created="2026-12-16 12:00:00 +0800")
        cls.server = make_server(cls.project, host="127.0.0.1", port=0)
        cls.base = f"http://127.0.0.1:{cls.server.server_address[1]}"
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.server.server_close()
        cls.thread.join(timeout=5)
        cls._tmp.cleanup()

    def _get(self, path: str):
        try:
            with urllib.request.urlopen(self.base + path, timeout=10) as response:
                return response.status, json.loads(response.read().decode("utf-8")), dict(response.headers)
        except urllib.error.HTTPError as error:
            return error.code, json.loads(error.read().decode("utf-8")), dict(error.headers)

    def test_bound_to_loopback_only(self):
        self.assertEqual(self.server.server_address[0], "127.0.0.1")
        with self.assertRaises(InputError):
            make_server(self.project, host="0.0.0.0", port=0)

    def test_health_and_version(self):
        status, payload, _ = self._get("/health")
        self.assertEqual(status, 200)
        self.assertEqual(payload, {"status": "ok", "service": "omicsflow", "version": __version__})
        status, payload, _ = self._get("/version")
        self.assertEqual(status, 200)
        self.assertEqual(payload["omicsflow"], __version__)
        self.assertEqual(payload["api"], "omicsflow.api/1")

    def test_validate_status_and_manifest(self):
        status, payload, _ = self._get("/validate")
        self.assertEqual(status, 200)
        self.assertEqual(payload["errors"], 0)
        self.assertGreaterEqual(payload["warnings"], 1)
        self.assertTrue(payload["ok"])

        status, payload, _ = self._get("/status")
        self.assertEqual(status, 200)
        self.assertEqual([row["stage"] for row in payload["stages"]], ["prepare", "differential",
                                                                         "enrichment", "package"])
        self.assertEqual({row["status"] for row in payload["stages"]}, {"missing"})

        status, payload, _ = self._get("/manifest")
        self.assertEqual(status, 404)

    def test_unknown_path_and_read_only_methods(self):
        status, payload, _ = self._get("/nope")
        self.assertEqual(status, 404)
        self.assertEqual(payload["endpoints"], list(ENDPOINTS))
        request = urllib.request.Request(self.base + "/run", data=b"{}", method="POST")
        with self.assertRaises(urllib.error.HTTPError) as caught:
            urllib.request.urlopen(request, timeout=10)
        self.assertEqual(caught.exception.code, 405)
        self.assertEqual(caught.exception.headers.get("Allow"), "GET")

    def test_project_is_untouched_by_serving(self):
        before = sorted(str(p.relative_to(self.project)) for p in self.project.rglob("*"))
        self._get("/validate")
        self._get("/status")
        after = sorted(str(p.relative_to(self.project)) for p in self.project.rglob("*"))
        self.assertEqual(before, after)


if __name__ == "__main__":
    unittest.main()