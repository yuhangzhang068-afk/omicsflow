import csv
import json
from pathlib import Path
from unittest import TestCase


class RSnapshot(TestCase):
    def test_snapshot_coverage(self):
        with open('scripts/r_sources.csv') as f:
            catalog={r['package']:r for r in csv.DictReader(f)}
        lock=json.loads(Path('environments/renv-installed.lock').read_text())
        manifest=json.loads(Path('docs/evidence/r-coverage.json').read_text())
        self.assertEqual(lock['Bioconductor']['Version'],'3.23')
        self.assertEqual(lock['R']['Version'],'4.6.1')
        records=lock['Packages']
        self.assertGreater(len(records),len(catalog))
        self.assertEqual(set(manifest), set(catalog))
        for name,info in manifest.items():
            self.assertEqual(info['expected'],catalog[name]['version'])
            if info['status']=='pinned':
                self.assertEqual(info['actual'],records[name]['Version'])
                if catalog[name]['source']=='GitHub':
                    self.assertEqual(records[name]['RemoteSha'],catalog[name]['commit'])
                else:
                    self.assertEqual(info['actual'].replace('-','.'),info['expected'].replace('-','.'))
            else:
                self.assertIn(info['status'],['scripts','missing','version mismatch','revision mismatch'])
        for name,record in records.items():
            self.assertEqual(name,record['Package'])
            self.assertTrue(record['Version'])
            self.assertNotIn('Path',record)

    def test_artifacts(self):
        binary=json.loads(Path('docs/evidence/r-arm64.json').read_text())
        self.assertTrue(binary)
        lock=json.loads(Path('environments/renv-installed.lock').read_text())
        for row in binary:
            pkg=lock['Packages'][row['name']]
            self.assertTrue(row['url'].endswith('/'+row['name']+'_'+pkg['Version']+'.tgz'))
            self.assertRegex(row['sha256'],'^[a-f0-9]{64}$')
