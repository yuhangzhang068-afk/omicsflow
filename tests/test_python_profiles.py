import csv
import unittest
from pathlib import Path
import yaml
from scripts.python_profiles import profiles, requirement


class Profiles(unittest.TestCase):
    def test_matrix_and_analysis(self):
        with open('docs/TOOLING_MATRIX.csv') as stream:
            matrix=[r for r in csv.DictReader(stream) if r['类型']=='PyPI']
        expected=set(r['工具名'] for r in matrix)
        actual=[k for p in profiles().values() for k in p['tools']]
        self.assertCountEqual(expected,actual)
        inputs=yaml.safe_load(Path('environments/analysis.yml').read_text())['dependencies']
        pip=next(x['pip'] for x in inputs if isinstance(x,dict))
        self.assertTrue(set(pip)<=set(v.split('==')[0].split(' @ ')[0].lower() for p in profiles().values() for v in p['requirements']))

    def test_unpinned_source_rejected(self):
        row={'实现':'xyz','核对版本':'','提交号':'main','许可依据':'https://github.com/foo/pkg/blob/main/LICENSE'}
        with self.assertRaises(ValueError):
            requirement(row)

    def test_conflicting_numeric_stacks(self):
        plan=profiles()
        for first,second in [('MS2Query','pyOpenMS'),('infercnvpy','scVelo')]:
            self.assertFalse(any({first,second}<=set(g['tools']) for g in plan.values()))
        self.assertEqual(plan['ms2']['python'],'3.11')
        for group in ('copy-number','squidpy','scanpy'):
            self.assertEqual(plan[group]['python'],'3.13')

    def test_spectripy_onload(self):
        self.assertEqual(set(profiles()['matchms']['requirements']),
                         {'matchms>=0.32','spectrum_utils>=0.3.2','numpy>=2.2.0'})
