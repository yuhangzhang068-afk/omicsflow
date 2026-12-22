from pathlib import Path
import unittest
import yaml


class AnalysisEnvironments(unittest.TestCase):
    def test_resolution_preserves_inputs(self):
        root = Path("environments")
        full = yaml.safe_load((root/"analysis.yml").read_text())["dependencies"]
        expected = [name for name in full if isinstance(name,str)]
        found = []
        for lock in root.glob("*-linux-64.lock.yml"):
            group = lock.name.removesuffix("-linux-64.lock.yml")
            inputs = yaml.safe_load((root/(group+'.yml')).read_text())
            resolved = yaml.safe_load(lock.read_text())
            self.assertEqual(inputs["name"],resolved["name"])
            pkgs = set()
            for line in resolved['dependencies']:
                self.assertRegex(line, r'^(conda-forge|bioconda)/(linux-64|noarch)::[^=]+==[^=]+=.+$')
                pkgs.add(line.split('::')[1].split('=')[0])
            for name in inputs['dependencies']:
                self.assertIn(name.split('=')[0],pkgs)
                found.append(name)
        self.assertCountEqual(found,expected)
