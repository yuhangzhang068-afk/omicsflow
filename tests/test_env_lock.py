"""Environment lock tests (OP 1.2): hash-pinned Python lock, renv.lock, bootstrap scripts."""

from __future__ import annotations

import contextlib
import io
import json
import os
import re
import unittest
from pathlib import Path

from omicsflow import __version__, cli
from omicsflow.environment import environment_info, r_version

ROOT = Path(__file__).resolve().parents[1]


def _parse_frozen(path: Path) -> dict[str, str]:
    result = {}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        match = re.match(r"^([A-Za-z0-9_.\-\[\]]+)==([^\s\\]+)", line)
        if match:
            result[match.group(1).lower().replace("_", "-")] = match.group(2)
    return result


def _parse_lock(path: Path) -> dict[str, dict]:
    """requirements.lock -> {name: {"version": ..., "hashes": [...]}}"""
    text = path.read_text(encoding="utf-8")
    entries: dict[str, dict] = {}
    current = None
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        header = re.match(r"^([A-Za-z0-9_.\-]+)==([^\s\\]+)", line)
        if header:
            current = header.group(1).lower().replace("_", "-")
            entries[current] = {"version": header.group(2), "hashes": []}
            continue
        digest = re.search(r"--hash=sha256:([0-9a-f]{64})", line)
        if digest and current:
            entries[current]["hashes"].append(digest.group(1))
    return entries


class EnvLockTest(unittest.TestCase):
    def test_requirements_lock_covers_every_frozen_package_with_hashes(self):
        frozen = _parse_frozen(ROOT / "requirements.txt")
        locked = _parse_lock(ROOT / "requirements.lock")
        self.assertEqual(set(locked), set(frozen))
        for name, version in frozen.items():
            self.assertEqual(locked[name]["version"], version, name)
            self.assertTrue(locked[name]["hashes"], f"{name} 没有 --hash")
        self.assertGreaterEqual(len(locked), 50)

    def test_renv_lock_records_r_and_renv(self):
        lock = json.loads((ROOT / "renv.lock").read_text(encoding="utf-8"))
        self.assertRegex(lock["R"]["Version"], r"^\d+\.\d+\.\d+$")
        self.assertIn("renv", lock["Packages"])
        self.assertRegex(lock["Packages"]["renv"]["Version"], r"^\d+\.\d+\.\d+$")
        self.assertEqual(lock["Packages"]["renv"]["License"], "MIT + file LICENSE")

    def test_bootstrap_scripts_present_and_wired(self):
        shell = (ROOT / "scripts" / "bootstrap.sh").read_text(encoding="utf-8")
        self.assertIn("--require-hashes", shell)
        self.assertIn("requirements.lock", shell)
        self.assertIn("bootstrap_r.R", shell)
        self.assertTrue(os.access(ROOT / "scripts" / "bootstrap.sh", os.X_OK))
        r_script = (ROOT / "scripts" / "bootstrap_r.R").read_text(encoding="utf-8")
        self.assertIn("renv::restore", r_script)
        self.assertIn("renv.lock", r_script)

    def test_environment_snapshot_fields_and_cli(self):
        info = environment_info()
        for key in ("omicsflow", "python", "platform", "machine", "cpu_count", "r", "packages"):
            self.assertIn(key, info)
        self.assertEqual(info["omicsflow"], __version__)
        self.assertEqual(info["packages"]["pydeseq2"], "0.7.0")
        if info["r"] is not None:
            self.assertRegex(info["r"], r"^\d+\.\d+\.\d+$")
        buffer = io.StringIO()
        with contextlib.redirect_stdout(buffer):
            status = cli.main(["env"])
        self.assertEqual(status, 0)
        parsed = json.loads(buffer.getvalue())
        self.assertEqual(parsed["omicsflow"], __version__)
        self.assertEqual(parsed["python"], environment_info()["python"])

    def test_r_version_is_none_or_semver(self):
        version = r_version()
        if version is not None:
            self.assertRegex(version, r"^\d+\.\d+\.\d+$")

    def test_environment_doc_exists(self):
        text = (ROOT / "docs" / "ENVIRONMENT.md").read_text(encoding="utf-8")
        self.assertIn("./scripts/bootstrap.sh", text)
        self.assertIn("requirements.lock", text)
        self.assertIn("renv.lock", text)


if __name__ == "__main__":
    unittest.main()