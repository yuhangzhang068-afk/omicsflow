from pathlib import Path
import csv
import unittest

from scripts.doctor import python_probe, read_catalog


class Tools(unittest.TestCase):
    def test_matrix(self):
        tools = read_catalog()
        self.assertGreaterEqual(len(tools),216)
        with open('scripts/r_sources.csv') as stream:
            sources = {r["package"]: r for r in csv.DictReader(stream)}
        self.assertEqual(set(sources), {r["实现"] for r in tools if r["核对层级"]=="R"})
        for r in tools:
            self.assertTrue(r['许可依据'].startswith('https://'))
            self.assertNotIn('待核实',r['许可证'])
            if r['核对层级']=='R':
                self.assertEqual(r['提交号'],sources[r['实现']]['commit'])

    def test_python_imports_only(self):
        self.assertEqual(python_probe('python -c "from scvi.external import CellAssign"'),
                         'from scvi.external import CellAssign')
        for unsafe in ('python -c "import os; os.remove(1)"','python -c "exec(1)"'):
            with self.assertRaises(ValueError):
                python_probe(unsafe)
