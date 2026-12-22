import unittest

from omicsflow.entity_ids import claim_id, dataset_id, figure_id, project_id, run_id


class EntityIdsTest(unittest.TestCase):
    def test_ids_are_stable_and_sanitized(self):
        self.assertEqual(project_id("RNASEQ O19/a"), "project:rnaseq-o19-a")
        self.assertEqual(dataset_id("sc_pbmc3k"), "dataset:sc_pbmc3k")
        a = run_id("proj", "2026-12-18T01:02:03Z", ["b" * 64, "a" * 64])
        b = run_id("proj", "2026-12-18T01:02:03Z", ["a" * 64, "b" * 64])
        self.assertEqual(a, b)
        self.assertTrue(a.startswith("run:proj:2026-12-18T01:02:03Z:"))
        self.assertEqual(len(a.rsplit(":", 1)[1]), 8)
        self.assertEqual(figure_id("sc_pbmc3k", "qc_violin_features_counts"),
                         "fig:sc_pbmc3k:qc_violin_features_counts")
        self.assertEqual(claim_id("rnaseq_o19", "C003"), "claim:rnaseq_o19:C003")
        self.assertEqual(claim_id("rnaseq-o19", "3"), "claim:rnaseq-o19:C003")


if __name__ == "__main__":
    unittest.main()
