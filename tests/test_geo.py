import csv
import gzip
import json
import tempfile
import unittest
from pathlib import Path

from omicsflow import geo


FIXTURE = """!Series_title\t"Airway smooth muscle response to dexamethasone"
!Series_geo_accession\t"GSE52778"
!Series_platform_id\t"GPL18573"
!Sample_title\t"untreated1"\t"untreated2"\t"untreated3"\t"untreated4"\t"dex1"\t"dex2"\t"dex3"\t"dex4"
!Sample_geo_accession\t"GSM1275909"\t"GSM1275910"\t"GSM1275911"\t"GSM1275912"\t"GSM1275913"\t"GSM1275914"\t"GSM1275915"\t"GSM1275916"
!Sample_source_name_ch1\t"airway"\t"airway"\t"airway"\t"airway"\t"airway"\t"airway"\t"airway"\t"airway"
!Sample_organism_ch1\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"\t"Homo sapiens"
!Sample_library_strategy\t"RNA-Seq"\t"RNA-Seq"\t"RNA-Seq"\t"RNA-Seq"\t"RNA-Seq"\t"RNA-Seq"\t"RNA-Seq"\t"RNA-Seq"
!Sample_characteristics_ch1\t"treatment: untreated"\t"treatment: untreated"\t"treatment: untreated"\t"treatment: untreated"\t"treatment: dexamethasone"\t"treatment: dexamethasone"\t"treatment: dexamethasone"\t"treatment: dexamethasone"
!Sample_characteristics_ch1\t"sex: M"\t"sex: F"\t"sex: M"\t"sex: F"\t"sex: M"\t"sex: F"\t"sex: M"\t"sex: F"
"""


class GeoTest(unittest.TestCase):
    def test_parse_series_matrix_and_suggest_design(self):
        parsed = geo.parse_series_matrix(FIXTURE)
        self.assertEqual(parsed.series["geo_accession"], "GSE52778")
        self.assertEqual(len(parsed.samples), 8)
        self.assertEqual(parsed.samples[0]["treatment"], "untreated")
        self.assertEqual(parsed.samples[4]["treatment"], "dexamethasone")
        self.assertEqual(parsed.samples[1]["sex"], "F")
        suggestions = geo.suggest_design(parsed.samples)
        cols = [item["column"] for item in suggestions]
        self.assertIn("treatment", cols)
        self.assertIn("sex", cols)
        treatment = next(item for item in suggestions if item["column"] == "treatment")
        self.assertEqual(treatment["counts"]["untreated"], 4)
        self.assertEqual(treatment["priority"], 0)

    def test_fetch_writes_samplesheet_and_metadata(self):
        raw = gzip.compress(FIXTURE.encode("utf-8"))
        seen = {}

        def fetcher(url, timeout):
            seen["url"] = url
            seen["timeout"] = timeout
            return raw

        with tempfile.TemporaryDirectory() as tmp:
            info = geo.fetch_geo_series("GSE52778", tmp, timeout=7, fetcher=fetcher)
            self.assertIn("GSE52nnn/GSE52778/matrix/GSE52778_series_matrix.txt.gz", seen["url"])
            self.assertEqual(seen["timeout"], 7)
            self.assertEqual(info["n_samples"], 8)
            out = Path(tmp)
            self.assertTrue((out / "samplesheet.csv").is_file())
            self.assertTrue((out / "GSE52778_series_matrix.txt.gz").is_file())
            meta = json.loads((out / "geo.json").read_text(encoding="utf-8"))
            self.assertEqual(meta["accession"], "GSE52778")
            treatment_meta = next(item for item in meta["design_suggestions"] if item["column"] == "treatment")
            self.assertEqual(treatment_meta["recommended_reference"], "untreated")
            self.assertEqual(treatment_meta["recommended_target"], "dexamethasone")
            with (out / "samplesheet.csv").open(encoding="utf-8") as fh:
                rows = list(csv.DictReader(fh))
            self.assertEqual(len(rows), 8)
            self.assertEqual(rows[0]["sample"], "GSM1275909")
            self.assertEqual(rows[0]["treatment"], "untreated")

    def test_bad_accession_rejected(self):
        with self.assertRaises(ValueError):
            geo.series_matrix_url("not-a-geo")


if __name__ == "__main__":
    unittest.main()
