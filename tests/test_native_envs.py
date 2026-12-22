import unittest
from scripts.native_envs import groups, command, snapshot
from pathlib import Path
import tempfile
import json


class NativeEnvs(unittest.TestCase):
    def test_group_coverage(self):
        import yaml
        data=yaml.safe_load(Path('environments/analysis.yml').read_text())
        requested=[x for x in data['dependencies'] if isinstance(x,str)]
        self.assertCountEqual([p for pkgs in groups().values() for p in pkgs], requested)
        args=command(Path('/sample'),'read-qc',['fastqc'])
        self.assertIn('osx-arm64',args)
        self.assertIn('--use-index-cache',args)
        self.assertIn('repodata.json',args)
        self.assertIn('/sample/native-read-qc',args)
        self.assertNotIn('defaults',args)

    def test_wrong_target_or_missing_direct_dependency(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            meta=root/'conda-meta'
            meta.mkdir()
            rec=dict(name='a',version='1',build='b',subdir='linux-64',sha256='a'*64,
                     url='https://conda.anaconda.org/bioconda/linux-64/a-1-b.conda')
            (meta/'a.json').write_text(json.dumps(rec))
            with self.assertRaises(ValueError):
                snapshot(root,['a'])
            rec.update(subdir='osx-arm64',url=rec['url'].replace('linux-64','osx-arm64'))
            (meta/'a.json').write_text(json.dumps(rec))
            with self.assertRaises(ValueError):
                snapshot(root,['missing'])
            self.assertEqual(len(snapshot(root,['a'])),1)

    def test_supplement_separate_from_original_requirements(self):
        from scripts.native_envs import supplement
        import csv
        with open('docs/TOOLING_MATRIX.csv') as stream:
            tools={r['实现'].lower() for r in csv.DictReader(stream) if r['类型']=='conda'}
        original={v.split('=')[0] for group in groups().values() for v in group}
        extra=[name for batch in supplement().values() for name in batch]
        self.assertEqual(len(extra),len(set(extra)))
        self.assertFalse(set(extra)&original)
        self.assertFalse(set(extra)-tools-{'jags','xorg-libxrender','xorg-libsm','xorg-libice','xorg-libx11','xorg-libxext','pkg-config'})
