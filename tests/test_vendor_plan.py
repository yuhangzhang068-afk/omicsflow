import unittest
import json
from scripts.vendor_plan import headings, REPORT, check, render, GUIDE


class VendorPlan(unittest.TestCase):
    def test_reports(self):
        data=json.loads(REPORT.read_text())
        check(data)
        self.assertEqual([len(d['entries']) for d in data],[9,10,23,19])
        self.assertEqual(GUIDE.read_text(), render(data))
        data[2]['entries'][0]['items']=['SC01']
        with self.assertRaises(ValueError):
            check(data)

    def test_nav_and_parent_titles_excluded(self):
        html='<p>导航</p><div class="content-content"><p>差异基因展示</p><p>图一</p><!--<p>其他</p>--><div class="footer "><p>尾注</p>'
        self.assertEqual(headings(html),['图一'])
