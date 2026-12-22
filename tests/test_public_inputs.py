import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
from scripts.public_inputs import validate, verify


class PublicInputs(unittest.TestCase):
    def test_catalog(self):
        data=json.loads(Path('datasets/public_inputs.json').read_text())
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp).resolve()
            seen=set()
            for group in data.values():
                self.assertTrue(group['terms'] and Path(group['source']).exists())
                for item in group['files']:
                    file=validate(item,base)
                    self.assertNotIn(file,seen)
                    seen.add(file)
            self.assertGreaterEqual(len(seen),29)

    def test_traversal_mismatch_and_source(self):
        with tempfile.TemporaryDirectory() as tmp:
            base=Path(tmp).resolve()
            item=dict(path='data',urls=['https://cf.10xgenomics.com/test'],
                      bytes=2,sha256=hashlib.sha256(b'ok').hexdigest())
            for change in ({'path':'../escape'},{'path':'/absolute'},{'urls':['http://localhost/']},
                           {'urls':['https://cdn.jsdelivr.net@localhost/x']},{'sha256':'bad'}):
                with self.assertRaises(ValueError):
                    validate(dict(item,**change),base)
            (base/'data').write_bytes(b'xx')
            with patch('scripts.public_inputs.subprocess.run') as run:
                self.assertEqual(verify(base,item,True)[0],'cache mismatch')
                run.assert_not_called()
            self.assertEqual((base/'data').read_bytes(),b'xx')
            (base/'data').write_bytes(b'ok')
            self.assertEqual(verify(base,item)[0],'cached')

    def test_evidence_matches_inventory(self):
        catalog=json.loads(Path('datasets/public_inputs.json').read_text())
        report=json.loads(Path('docs/evidence/public-inputs.json').read_text())
        expected={(k,i['path']):i for k,g in catalog.items() for i in g['files']}
        for key,status in [('online','verified'),('offline','cached')]:
            self.assertCountEqual([(r['dataset'],r['path']) for r in report[key]],expected.keys())
            for row in report[key]:
                src=expected[row['dataset'],row['path']]
                self.assertEqual(row['status'],status)
                self.assertEqual((row['bytes'],row['sha256']),(src['bytes'],src['sha256']))
                if key=='online':
                    self.assertIn(row['source'],src['urls'])
