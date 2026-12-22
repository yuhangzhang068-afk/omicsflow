import csv
import unittest
from pathlib import Path


class RDependencies(unittest.TestCase):
    def test_source_catalog(self):
        with open("scripts/r_sources.csv") as f:
            records = list(csv.DictReader(f))
        names = {r["package"]: r for r in records}
        self.assertEqual(len(names), len(records))
        self.assertFalse(set("SVA Harmony MsigDB BANKSY SNF RUV RPCA oma".split()) & names.keys())
        self.assertTrue(set("sva harmony msigdb Banksy SNFtool RUVSeq mia".split()) <= names.keys())
        github = set("hdWGCNA immunedeconv MetaboAnalystR xCell MCPcounter ggClusterNet CellChat DoubletFinder SPARK scType scMetabolism SCENIC nichenetr qiime2R Tax4Fun2 monocle3 SPATA2".split())
        self.assertTrue(github <= {p for p, r in names.items() if r["source"] == "GitHub"})
        for r in records:
            if r["source"] == "GitHub":
                self.assertRegex(r["commit"],r"^[0-9a-f]{40}$")
                self.assertIn(r["commit"],r["evidence"])
        for name in ("doctor", "install_r_packages"):
            self.assertIn("r_catalog.R", Path("scripts/"+name+".R").read_text())

    def test_github_descriptions(self):
        import json
        with open('scripts/r_sources.csv') as f:
            targets = {r['package']:r for r in csv.DictReader(f) if r['source']=='GitHub'
                       and r['kind']=='package' and 'UNRESOLVED' not in r['license']}
        evidence=json.loads(Path('docs/evidence/r-github-before.json').read_text())
        self.assertEqual(set(targets),set(evidence))
        for name,row in evidence.items():
            self.assertIn(targets[name]['commit'],row['url'][0])
            self.assertTrue(row['url'][0].endswith('/DESCRIPTION'))
            self.assertRegex(row['sha256'][0],r'^[0-9a-f]{64}$')
            self.assertFalse(set(row['registry']) & set(row['other']))

    def test_installed_revisions(self):
        with open('scripts/r_sources.csv') as stream:
            expected={row['package']:row['commit'] for row in csv.DictReader(stream) if row['source']=='GitHub'}
        with open('docs/evidence/r-github-commits.csv') as stream:
            checked=list(csv.DictReader(stream))
        self.assertEqual({row['package']:row['expected'] for row in checked},expected)
        for row in checked:
            if row['kind']=='package' and row['verified']=='TRUE':
                self.assertEqual(row['actual'],row['expected'])
