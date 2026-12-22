import unittest

from omicsflow.claims_pack import _Book
from omicsflow.scrna.crosscheck import PackBook


class ClaimsFieldTest(unittest.TestCase):
    def test_text_statistic_and_display(self):
        book = _Book()
        data = {"kind": "csv_shape", "type": "numeric", "text": "样本表 3 行",
                "params": {"file": "data/samples.csv", "rows": 3}, "direction": None}
        book.sentence("样本表共 3 行。", data, "3", 3, statistic="shape",
                      text_statistic="count")
        self.assertEqual(book.claims[0]["statistic"], "shape")
        self.assertEqual(book.claims[1]["statistic"], "count")
        book.claim("csv_cell", "numeric", "log2FoldChange = 0.530", 1,
                   {"file": "d", "where": {}, "column": "x", "expected": 0.530149, "tol": 0},
                   comparison={"column": "group", "numerator": "T", "reference": "C"},
                   unit="", statistic="log2_fold_change",
                   display={"as": "proportion", "decimals": 3})
        self.assertEqual(book.claims[-1]["display"]["decimals"], 3)
        self.assertEqual(book.claims[-1]["comparison"]["column"], "group")

    def test_scrna_claim_normalises_schema_values(self):
        book = PackBook("t", "intro")
        cid = book._claim("csv_cell", "numeric", "x", 3,
                          {"file": "f", "where": {}, "column": "value", "expected": 1, "tol": 0},
                          direction="higher", unit="count",
                          comparison={"operator": "<=", "tolerance": 0})
        claim = next(c for c in book.claims if c["id"] == cid)
        self.assertIsNone(claim["asserts_direction"])
        self.assertIsNone(claim["comparison"])
        self.assertEqual(claim["unit"], "count")

    def test_scrna_sentence_claim_uses_zero_tolerance_and_null_comparison(self):
        book = PackBook("t", "intro")
        book.sentence_claim("共 2 个。", file="data/x.csv", where={"sample": "a"},
                            column="value", shown="2", numeric=True, decimals=0,
                            quote="2", metric_key="k", unit="个", direction="higher")
        data_claim, text_claim = book.claims[-2], book.claims[-1]
        self.assertEqual(data_claim["params"]["tol"], 0)
        self.assertIsNone(data_claim["comparison"])
        self.assertIsNone(text_claim["asserts_direction"])
        self.assertEqual(text_claim["unit"], "个")


if __name__ == "__main__":
    unittest.main()
