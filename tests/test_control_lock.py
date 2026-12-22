from unittest import TestCase
from scripts.verify_control import compare


class Control(TestCase):
    def test_exact_build(self):
        locked=['conda-forge/osx-arm64::pkg==1.0=abc']
        pkg=dict(name='pkg',version='1.0',build='abc',subdir='osx-arm64',
                 url='https://conda.anaconda.org/conda-forge/osx-arm64/pkg-1.0-abc.conda',sha256='e'*64)
        self.assertEqual(list(compare(locked,[pkg])),locked)
        for bad in [[],[dict(pkg,version='1.1')],[dict(pkg,build='abc2')],[dict(pkg,subdir='linux-64')],
                    [dict(pkg,url='https://example.org/pkg.conda')],[dict(pkg,sha256='')],[pkg,pkg]]:
            with self.assertRaises(ValueError):
                compare(locked,bad)
