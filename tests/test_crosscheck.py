"""Optional crosscheck integration: detection, version, run record — and one real run if vendored."""

import json
import os
import tempfile
import unittest
from pathlib import Path
from unittest import mock

from omicsflow import crosscheck
from omicsflow.claims_pack import build_pack
from tests.test_claims_pack import VENDOR, _package


def _fake_checkout(tmp: Path, version: str = "9.9.9") -> Path:
    root = tmp / "checkout"
    (root / "crosscheck").mkdir(parents=True)
    (root / "crosscheck" / "__main__.py").write_text("", encoding="utf-8")
    (root / "crosscheck" / "__init__.py").write_text(f'__version__ = "{version}"\n', encoding="utf-8")
    return root


class CrosscheckTest(unittest.TestCase):
    def test_detection_prefers_explicit_then_environment(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            explicit = _fake_checkout(tmp_path / "a")
            env = _fake_checkout(tmp_path / "b", "1.2.3")
            empty = tmp_path / "empty"
            empty.mkdir()

            self.assertEqual(crosscheck.find_crosscheck(explicit), explicit.resolve())
            with mock.patch.dict(os.environ, {"CROSSCHECK_DIR": str(env)}):
                self.assertEqual(crosscheck.find_crosscheck(), env.resolve())
                self.assertEqual(crosscheck.find_crosscheck(empty), env.resolve())

    def test_tool_version_is_read_without_importing_the_tool(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = _fake_checkout(Path(tmp))
            info = crosscheck.tool_version(root)
            self.assertEqual(info["name"], "agent-crosscheck")
            self.assertEqual(info["version"], "9.9.9")
            self.assertTrue(info["commit"] is None or len(info["commit"]) == 40)

    def test_run_record_states_that_the_step_did_not_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = Path(tmp) / "package"
            (package / "0.SupFile").mkdir(parents=True)
            path = crosscheck.write_run_record(package, {"ran": False, "reason": "未检测到 crosscheck",
                                                        "claims": 24, "sentences": 11})
            self.assertEqual(path, package / "0.SupFile" / "crosscheck_run.json")
            record = json.loads(path.read_text(encoding="utf-8"))
            self.assertIs(record["ran"], False)
            self.assertEqual(record["pack"], "0.SupFile/crosscheck_pack")
            self.assertEqual(record["claims"], 24)
            self.assertIn("未检测到", record["reason"])

    @unittest.skipUnless((VENDOR / "crosscheck" / "__main__.py").is_file(),
                         "agent-crosscheck is not vendored under .cache/vendor")
    def test_a_tampered_data_file_is_refuted(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            package = _package(tmp_path)
            pack = Path(build_pack(package)["pack"])
            self.assertEqual(crosscheck.run(pack, VENDOR)["verify"]["summary"]["refuted"], 0)

            table = pack / "data" / "differential.csv"
            table.write_text(table.read_text(encoding="utf-8").replace(",2.0,", ",9.0,"), encoding="utf-8")
            result = crosscheck.run(pack, VENDOR)
            self.assertEqual(result["verify"]["exit_code"], 1)
            self.assertGreaterEqual(result["verify"]["summary"]["refuted"], 1)
            self.assertEqual(result["tool"]["version"], "0.1.0")
            self.assertIsNotNone(result["heuristic"]["findings"])


if __name__ == "__main__":
    unittest.main()
