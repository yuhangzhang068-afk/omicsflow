import unittest

import numpy as np
import pandas as pd

from omicsflow.scrna.hvg_axes import positive_pairs


class HVGAxesTest(unittest.TestCase):
    def test_log_domain_requires_jointly_valid_points(self):
        table = pd.DataFrame({"means": [0, 1, 2, np.inf], "variances": [1, -1, np.nan, 1]})
        self.assertTrue(positive_pairs(table).empty)
        self.assertTrue(positive_pairs(table.drop(columns="variances")).empty)
        table.loc[5] = [2, 3]
        self.assertEqual(positive_pairs(table).index.tolist(), [5])
        self.assertEqual(len(table), 5)
