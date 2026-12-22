import json
import unittest
from scripts.verify_dossier import DOC, digest, norm, parse


class Dossier(unittest.TestCase):
    def test_verified_excerpts(self):
        doc = DOC.read_text()
        report = json.loads(DOC.with_name("QUOTE_AUDIT.json").read_text())
        self.assertEqual(report["dossier_sha256"], digest(doc))
        self.assertEqual(parse(doc), [(r['id'], r['quote'], r['url'], r['date']) for r in report['quotes']])
        self.assertTrue(all(r['status']=='MATCH' and r['offset']>=0 for r in report['quotes']))
        self.assertEqual(len({r['url'] for r in report['quotes'] if r['method']=='Chrome innerText'}),5)
        self.assertGreaterEqual(report['counts']['S1_S2'],20)
        self.assertGreaterEqual(report['counts']['sources'],40)
        self.assertGreaterEqual(report['counts']['extra'],4)

    def test_controlled_normalization(self):
        self.assertEqual(norm('Ａ&amp;Ｂ　“`alpha`”'),norm('A&B "alpha"'))
        self.assertNotIn(norm('a ... b'),norm('a different b'))
        with self.assertRaises(ValueError):
            parse(DOC.read_text().replace('> URL:', 'bad',1))

    def test_second_matcher_coverage(self):
        text = DOC.read_text()
        for mode in ("SNAPSHOTS", "HTTP"):
            report = json.loads(DOC.with_name(f"CROSSCHECK_{mode}.json").read_text())
            self.assertEqual(report["dossier_sha256"], digest(text))
            self.assertEqual([(r['id'],r['quote'],r['urls']) for r in report['entries']],
                             [('E-'+i,q,[url]) for i,q,url,_ in parse(text)])
            if mode == "SNAPSHOTS":
                self.assertTrue(all(e['status']=='VERBATIM' for e in report['entries']))
                for e in report['entries']:
                    self.assertRegex(report['snapshot_sha256'][e['url']],r'^[a-f0-9]{64}$')
                    if 'reddit.sentinel-team.org' in e['url']:
                        self.assertEqual(e['via'],'Chrome innerText')
