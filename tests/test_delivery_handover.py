"""交付收尾的快速回归：MD5 清单可核对、repro/run.sh 能在任意位置执行且拦得住被改过的输入。"""
import hashlib
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from omicsflow.package_contract import finalize_package


def _package(root: Path) -> Path:
    pkg = root / "pkg"
    (pkg / "0.SupFile" / "inputs").mkdir(parents=True)
    (pkg / "0.SupFile" / "inputs" / "counts.tsv").write_text("gene\ts1\ng1\t5\n", encoding="utf-8")
    (pkg / "delivery.json").write_text(json.dumps(
        {"project": "pkg", "created": "2026-01-01 00:00:00 +0000", "repro_command": "true"}),
        encoding="utf-8")
    finalize_package(pkg, "rnaseq")
    return pkg


@unittest.skipUnless(shutil.which("shasum"), "需要 shasum")
class HandoverTest(unittest.TestCase):
    def test_md5_manifest_is_real_md5_and_complete(self):
        with tempfile.TemporaryDirectory() as tmp:
            pkg = _package(Path(tmp))
            listed = dict(line.split("  ", 1)[::-1]
                          for line in (pkg / "MD5.txt").read_text(encoding="utf-8").splitlines())
            actual = {p.relative_to(pkg).as_posix() for p in pkg.rglob("*") if p.is_file()} - {"MD5.txt"}
            self.assertEqual(set(listed), actual)
            for rel, digest in listed.items():
                self.assertEqual(hashlib.md5((pkg / rel).read_bytes()).hexdigest(), digest, rel)

    def test_repro_script_checks_inputs_from_any_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            pkg = _package(Path(tmp))
            run = lambda: subprocess.run(["bash", str(pkg / "repro" / "run.sh")], cwd=tmp,
                                         capture_output=True).returncode
            self.assertEqual(run(), 0)
            (pkg / "0.SupFile" / "inputs" / "counts.tsv").write_text("gene\ts1\ng1\t6\n", encoding="utf-8")
            self.assertNotEqual(run(), 0)


if __name__ == "__main__":
    unittest.main()
