"""The pre-commit gate must pass on a clean checkout and must reject the things it guards."""

import subprocess
import sys
import unittest
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "scripts" / "precommit_check.py"


class PrecommitCheckTest(unittest.TestCase):
    def _run(self, *args):
        return subprocess.run([sys.executable, str(SCRIPT), *args], cwd=REPO,
                              capture_output=True, text=True)

    def test_clean_tree_passes(self):
        result = self._run()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("precommit_check: ok", result.stdout)

    def test_detects_home_path_email_and_secret(self):
        # The patterns are exercised directly: a real leak must never reach a commit.
        source = SCRIPT.read_text(encoding="utf-8")
        namespace: dict = {}
        exec(compile(source.split("def files_to_check")[0], str(SCRIPT), "exec"), namespace)  # noqa: S102
        home, email, allowed, secrets = (
            namespace["HOME_PATH"], namespace["EMAIL"], namespace["EMAIL_ALLOWED"], namespace["SECRETS"]
        )
        self.assertTrue(home.search("path = " + "/" + "Users" + "/someone/repo"))
        self.assertFalse(home.search("relative/path/to/file"))
        self.assertTrue(email.search("contact me at someone@" + "example.org"))
        self.assertFalse(allowed.search("someone@" + "example.org"))
        # the two noreply forms the project itself uses are the only exceptions
        self.assertTrue(allowed.search("noreply@bot.invalid"))
        self.assertTrue(allowed.search("someone@users.noreply.github.com"))
        self.assertTrue(secrets["GitHub token"].search("ghp_" + "a" * 30))
        self.assertTrue(secrets["private key block"].search("-----BEGIN " + "RSA PRIVATE KEY" + "-----"))
        self.assertFalse(secrets["assigned secret"].search("token = 'short'"))


if __name__ == "__main__":
    unittest.main()
