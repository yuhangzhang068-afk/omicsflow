import json
import subprocess
import sys
import unittest
import tempfile
import shutil
from pathlib import Path


class Acceptance(unittest.TestCase):
    def test_quick_cannot_approve_missing_runs(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            (root/'scripts').mkdir()
            subprocess.run(['git','init','-q',tmp],check=True)
            subprocess.run(['git','-c','user.name=test','-c','user.email=test@users.noreply.github.com','commit','--allow-empty','-qm','init'],cwd=root,check=True)
            shutil.copy('scripts/accept.py',root/'scripts')
            p = subprocess.run([sys.executable, 'scripts/accept.py', '--quick'], cwd=root,capture_output=True)
            self.assertEqual(p.returncode, 1)
            report = json.loads((root/'accept.json').read_text())
        ids = [g['id'] for g in report['gates']]
        self.assertTrue(set(['O9a', 'G-RESEARCH'] + [f'O{x}' for x in range(1,17)]) <= set(ids))
        self.assertEqual(len(ids),len(set(ids)))
        self.assertTrue(any(g['status']=='FAIL' for g in report['gates']))
        for row in report['gates']:
            self.assertTrue({'cmd','exit','started','ended','evidence','summary'} <= row.keys())
            if row['exit'] is None:
                self.assertEqual(row['status'],'FAIL')
