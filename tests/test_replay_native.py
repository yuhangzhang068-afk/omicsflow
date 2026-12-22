import json
from pathlib import Path
import tempfile
import unittest
from scripts.replay_native import explicit, manifests, verify


class Replay(unittest.TestCase):
    def test_entire_available_inventory(self):
        for key,builds in manifests():
            with self.subTest(key=key):
                text=explicit(builds)
                self.assertEqual(text.splitlines()[0],'@EXPLICIT')
                self.assertEqual(len(text.splitlines())-1,len(builds))

    def test_closed_on_untrusted_or_redirected_artifact(self):
        key='conda-forge/noarch::foo==1=b'
        url='https://conda.anaconda.org/conda-forge/noarch/foo-1-b.conda'
        for bad in (url+'\n',url.replace('foo','bar'),url.replace('https','http'),url+'?x'):
            with self.assertRaises(ValueError):
                explicit({key:dict(url=bad,sha256='a'*64)})
        with self.assertRaises(ValueError):
            explicit({key:dict(url=url,sha256='none')})

    def test_missing_drift_and_tampering(self):
        with tempfile.TemporaryDirectory() as temp:
            prefix=Path(temp)
            meta=prefix/'conda-meta'
            meta.mkdir()
            (meta/'history').touch()
            key='conda-forge/noarch::foo==1=b'
            lock={key:dict(url='https://conda.anaconda.org/conda-forge/noarch/foo-1-b.conda',sha256='e'*64)}
            record=dict(name='foo',version='1',build='b',subdir='noarch',**lock[key])
            with self.assertRaises(ValueError):
                verify(prefix,lock)
            for changes in ({'version':'2'},{'sha256':'a'*64},{'subdir':'linux-64'}):
                (meta/'foo.json').write_text(json.dumps(dict(record,**changes)))
                with self.assertRaises(ValueError):
                    verify(prefix,lock)
            (meta/'foo.json').write_text(json.dumps(record))
            self.assertEqual(verify(prefix,lock),1)
