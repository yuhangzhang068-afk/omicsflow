import unittest
from scripts.r_archives import filename


class Archive(unittest.TestCase):
    def test_allowlist_and_exact_version(self):
        row=dict(Package='a',Version='1.2',URL='https://cloud.r-project.org/bin/macosx/sonoma-arm64/contrib/4.6/a_1.2.tgz',MD5sum='1'*32)
        self.assertEqual(filename(row),'a_1.2.tgz')
        for bad in [dict(row,URL='https://example.org/a_1.2.tgz'),dict(row,Version='1.1'),
                    dict(row,MD5sum=''),dict(row,Package='../a')]:
            with self.assertRaises(ValueError):
                filename(bad)

    def test_committed_closure(self):
        import json
        from pathlib import Path
        rows=json.loads(Path('environments/r-macos-4.6.archives.json').read_text())
        available=set()
        for row in rows:
            filename(row)
            self.assertEqual(row['status'],'verified')
            self.assertRegex(row['sha256'],r'^[a-f0-9]{64}$')
            self.assertTrue(set(row['requires'].split())<=available)
            self.assertNotIn(row['Package'],available)
            available.add(row['Package'])
        self.assertEqual(len(available),129)

    def test_install_receipt_and_smoke_are_separate(self):
        import json
        from pathlib import Path
        records=json.loads(Path('environments/r-macos-4.6.archives.json').read_text())
        installed=json.loads(Path('docs/evidence/r-batch-installed.json').read_text())
        self.assertEqual(set(installed),{r['Package'] for r in records})
        self.assertTrue(all(v=='installed' for v in installed.values()))
        lines=Path('docs/evidence/r-smoke.txt').read_text().splitlines()
        self.assertEqual(sum(l.startswith(('OK ','FAIL ')) for l in lines),121)
        self.assertFalse(any(len(l)>180 or '/Users/' in l for l in lines))
