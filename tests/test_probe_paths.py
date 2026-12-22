from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase
from scripts.doctor import native_executable


class ProbePaths(TestCase):
    def test_prefix_resolution(self):
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            for suffix in ['core','alignment','bad']:
                bin_dir=root/('native-'+suffix)/'bin'
                bin_dir.mkdir(parents=True)
                (bin_dir/'samtools').touch(mode=0o755)
            data={'core':{'core':dict(status='installed',requested=['python'])},
                  'alignment':{'alignment':dict(status='installed',requested=['samtools'])},
                  'bad':{'bad':dict(status='install failed',requested=['samtools'])}}
            self.assertEqual(native_executable(root,data,'samtools','samtools'), root/'native-alignment/bin/samtools')
            self.assertIsNone(native_executable(root,data,'samtools','absent'))
            with self.assertRaises(ValueError):
                native_executable(root,data,'samtools','../unexpected')

    def test_python_missing_environment_is_not_implicitly_passed(self):
        from scripts.doctor import python_executable
        data={'spatial':{'tools':['Squidpy'],'status':'installed'}}
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            self.assertIsNone(python_executable(root,data,'Squidpy'))
            exe=root/'spatial/bin/python'
            exe.parent.mkdir(parents=True)
            exe.touch(mode=0o755)
            self.assertEqual(python_executable(root,data,'Squidpy'),exe)
            data['spatial']['status']='failed'
            self.assertIsNone(python_executable(root,data,'Squidpy'))

    def test_requested_version_requires_installed_artifact(self):
        import json
        with TemporaryDirectory() as tmp:
            root=Path(tmp)
            exe=root/'native-a/bin/foo'
            exe.parent.mkdir(parents=True)
            exe.touch(mode=0o755)
            builds={'conda-forge/osx-arm64::foo==1=build':{'sha256':'f'*64}}
            groups={'core':{'a':dict(status='installed',requested=['foo=1'],builds=builds)}}
            with self.assertRaisesRegex(ValueError,'expected 2, found 1'):
                native_executable(root,groups,'foo','foo','2')
            self.assertIsNone(native_executable(root,groups,'foo','foo','1'))
            meta=exe.parents[1]/'conda-meta/foo-1-build.json'
            meta.parent.mkdir()
            meta.write_text(json.dumps(dict(version='1',sha256='e'*64)))
            self.assertIsNone(native_executable(root,groups,'foo','foo','1'))
            meta.write_text(json.dumps(dict(version='1',sha256='f'*64)))
            self.assertEqual(native_executable(root,groups,'foo','foo','1'),exe)
