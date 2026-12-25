"""Guards the provenance configuration: it must stay pinned, dual-format and honestly labelled.

The configuration itself has never been applied to a real run (that needs the full rnaseq image
set), so this test only checks that the file exists, pins the plugin version, asks for both
provenance formats, and that both READMEs still say it is unverified.
"""

import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
CONFIG = ROOT / "workflows" / "config" / "provenance.config"


class ProvenanceConfigTest(unittest.TestCase):
    def test_config_pins_the_plugin_and_requests_both_formats(self):
        text = CONFIG.read_text(encoding="utf-8")
        self.assertIn("id 'nf-prov@1.7.0'", text)
        self.assertIn("enabled = true", text)
        self.assertIn("bco {", text)
        self.assertIn("file = 'bco.json'", text)
        self.assertIn("wrroc {", text)
        self.assertIn("file = 'ro-crate-metadata.json'", text)
        self.assertIn("26.04.9", text)  # the Nextflow version this project pins
        self.assertIn("END TO END NOT VERIFIED", text)

    def test_readmes_state_that_it_is_unverified(self):
        for name in ("docs/README_FULL.md", "README.zh-CN.md"):
            text = (ROOT / name).read_text(encoding="utf-8")
            self.assertIn("provenance.config", text, name)
            self.assertIn("unverified" if name.endswith("FULL.md") else "未验证", text, name)


if __name__ == "__main__":
    unittest.main()
