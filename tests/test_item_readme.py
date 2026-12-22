from pathlib import Path
import tempfile
import unittest

from omicsflow.item_readme import render


class ItemReadme(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.table = self.root/'depth.tsv'
        self.table.write_text("sample\tdepth\nA\t32\n")
        self.record = dict(id='SC01',method='过滤后按样本汇总',versions={'scanpy':'1.12.6'},
                           params={'seed':123},inputs=['counts'],references=['Wolf et al., 2018'],
                           files={'depth.tsv':{'title':'样本读数','columns':{'sample':'样本名','depth':'总读数'}}})

    def test_read_from_disk(self):
        text=render(self.root,'scrna',self.record)
        self.assertIn('  - `depth` 总读数',text)
        self.assertIn('1.12.6',text)
        self.assertIn('123',text)
        self.assertNotIn('{{',text)
        self.assertNotIn('SC01_qc_per_sample',text)

    def test_missing_evidence(self):
        for k in ('params','inputs','versions','method','references','files'):
            with self.assertRaises(ValueError):
                render(self.root,'scrna',{**self.record,k:None})
        self.table.write_text("sample\treads\nA\t32\n")
        with self.assertRaises(ValueError):
            render(self.root,'scrna',self.record)

    def test_unlisted_files_and_links(self):
        (self.root/'extra.txt').write_text('data')
        with self.assertRaises(ValueError):
            render(self.root,'scrna',self.record)
        with self.assertRaises(ValueError):
            render(self.root,'scrna',{**self.record,'files':{'../bad':{'title':'escape'}}})
        (self.root/'extra.txt').unlink()
        (self.root/'alias').symlink_to(self.table)
        with self.assertRaises(ValueError):
            render(self.root,'scrna',self.record)

    def test_all_templates_compile_with_runtime_fields(self):
        from omicsflow.item_readme import TEMPLATES
        from omicsflow.package_contract import check_readmes
        templates = list(TEMPLATES.glob('*/*.md'))
        self.assertGreaterEqual(len(templates),336)
        for template in templates:
            with self.subTest(item=template.stem):
                text = render(self.root,template.parent.name,dict(self.record,id=template.stem))
                self.assertNotIn('{{',text)
                self.assertNotIn('待核实',text)
                (self.root/'README.md').write_text(text)
                self.assertEqual(check_readmes(self.root)['problems'],[])
