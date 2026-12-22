from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from omicsflow.package_contract import check_readmes


class DirectoryReadme(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        (self.root/'sample.tsv').write_text('id\tdepth\na\t121\n')
        self.doc = self.root/'README.md'
        self.content = """# 数据说明
## 1. 目的
核对测序深度。
## 2. 方法
fastp 1.4.0，质量阈值 15。
## 3. 文件清单
- `sample.tsv`
  - `id` 样本标识
  - `depth` 过滤后读数
## 4. 结果解读指南
按样本比较读数。
## 5. 注意事项与局限
文库总量无法判断污染。
## 6. 引用文献
Chen et al., Bioinformatics, 2018
"""
        self.doc.write_text(self.content)

    def test_good_and_bad_lists(self):
        self.assertEqual(check_readmes(self.root)['problems'],[])
        for name in ('absent.tsv','sample.tsv'):
            self.doc.write_text(self.content.replace('## 4.',f'- `{name}`\n## 4.'))
            self.assertFalse(check_readmes(self.root)['passed'])

    def test_missing_or_placeholder(self):
        for phrase in ('', 'TODO', '{{version}}', '待实现时填写'):
            self.doc.write_text(self.content.replace('文库总量无法判断污染。',phrase))
            self.assertFalse(check_readmes(self.root)['passed'])
        self.doc.write_text(self.content.replace('  - `depth` 过滤后读数',''))
        self.assertFalse(check_readmes(self.root)['passed'])

    def test_changed_header_and_nested_files(self):
        (self.root/'sample.tsv').write_text('id\tnew\na\t121\n')
        self.assertFalse(check_readmes(self.root)['passed'])
        sub = self.root/'results'
        sub.mkdir()
        (sub/'output.txt').write_text('value')
        self.assertTrue(any('results' in p for p in check_readmes(self.root)['problems']))

    def test_empty_delivery_and_links(self):
        with TemporaryDirectory() as d:
            self.assertFalse(check_readmes(Path(d))['passed'])
        (self.root/'hidden').symlink_to(self.root/'sample.tsv')
        self.assertFalse(check_readmes(self.root)['passed'])
