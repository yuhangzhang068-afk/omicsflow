import json
import unittest
from pathlib import Path
from collections import Counter
from scripts.native_envs import groups


class InstalledEnvironments(unittest.TestCase):
    def test_no_dependency_dropped_on_split(self):
        inventory=json.loads(Path('environments/native-osx-arm64.json').read_text())
        plan=groups()
        self.assertEqual(set(plan),set(inventory))
        for group,parts in inventory.items():
            requested=Counter()
            for key,entry in parts.items():
                self.assertTrue(key==group or key.startswith(group+'-'))
                requested.update(entry['requested'])
                if entry['status']=='installed':
                    names={k.split('::')[1].split('==')[0] for k in entry['builds']}
                    self.assertTrue(all(k.split('=')[0] in names for k in entry['requested']))
                    for build,row in entry['builds'].items():
                        self.assertRegex(build,r'^(conda-forge|bioconda)/(osx-arm64|noarch)::')
                        self.assertRegex(row['sha256'],r'^[0-9a-f]{64}$')
                else:
                    self.assertNotIn('builds',entry)
            self.assertEqual(requested,Counter(plan[group]))

    def test_github_prerequisites(self):
        rows=json.loads(Path('environments/r-github-prerequisites.json').read_text())
        report=json.loads(Path('docs/evidence/r-github-prerequisites.json').read_text())
        self.assertEqual(len(rows),117)
        self.assertEqual({r['Package'] for r in rows},set(report))
        seen=set()
        for r in rows:
            self.assertEqual(report[r['Package']],'installed')
            self.assertEqual(r['status'],'verified')
            self.assertRegex(r['sha256'],'^[0-9a-f]{64}$')
            self.assertTrue(set(r['requires'].split())<=seen)
            seen.add(r['Package'])
