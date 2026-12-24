"""Alignment layer: rMATS summaries, optional delivery levels and the contig choice for variant calling."""

from __future__ import annotations

import json
import tempfile
import unittest
from pathlib import Path

import pandas as pd

from omicsflow import alignment, deliver

MATS = ["ID", "GeneID", "geneSymbol", "chr", "strand", "IJC_SAMPLE_1", "SJC_SAMPLE_1", "IJC_SAMPLE_2", "SJC_SAMPLE_2",
        "IncFormLen", "SkipFormLen", "PValue", "FDR", "IncLevel1", "IncLevel2", "IncLevelDifference"]


def _write_rmats(directory: Path) -> None:
    rows = [
        [1, "g1", "Geneone", "chr1", "+", "10,12", "90,88", "80,85", "20,15", 100, 50, 1e-9, 1e-8, "0.1,0.12", "0.8,0.85", -0.7],
        [2, "g2", "Genetwo", "chr2", "-", "50,52", "50,48", "48,50", "52,50", 100, 50, 0.8, 0.9, "0.5,0.52", "0.48,0.5", 0.02],
        [3, "g3", "Genethree", "chr3", "+", "70,72", "30,28", "20,22", "80,78", 100, 50, 1e-7, 1e-6, "0.7,0.72", "0.2,0.22", 0.5],
    ]
    for kind in alignment.AS_TYPES:
        pd.DataFrame(rows, columns=MATS).to_csv(directory / f"{kind}.MATS.JC.txt", sep="\t", index=False)


class AlignmentTests(unittest.TestCase):
    def test_as_summary_counts_and_direction(self):
        with tempfile.TemporaryDirectory() as tmp:
            source, package = Path(tmp) / "rmats", Path(tmp) / "pkg"
            source.mkdir()
            _write_rmats(source)
            summary = alignment.write_as(package, "t_vs_r", source, "ref", "tgt")
            table = pd.read_csv(package / "6.AS" / "1.daslist" / "t_vs_r" / "event_summary.tsv", sep="\t")
            se = table[table["event_type"] == "SE"].iloc[0]
            self.assertEqual((se["tested"], se["significant"], se["higher_in_target"], se["lower_in_target"]), (3, 2, 1, 1))
            # rMATS reports sample1 - sample2; the delivery reports target - reference
            events = pd.read_csv(package / "6.AS" / "1.daslist" / "t_vs_r" / "significant_events.tsv", sep="\t")
            first = events[(events["event_type"] == "SE") & (events["geneSymbol"] == "Geneone")].iloc[0]
            self.assertAlmostEqual(first["delta_psi_target_minus_reference"], 0.7)
            self.assertEqual(summary["genes"], 2)
            manifest = json.loads((package / "6.AS" / "2.dasplot" / "t_vs_r" / "figures_manifest.json").read_text())
            self.assertIn("as_volcano", {m["id"] for m in manifest})
            self.assertTrue((package / "6.AS" / "2.dasplot" / "t_vs_r" / "as_volcano.png").is_file())

    def test_optional_levels_follow_the_package(self):
        with tempfile.TemporaryDirectory() as tmp:
            package = Path(tmp)
            self.assertEqual(deliver.present_levels(package), deliver.LEVEL_NAMES)
            (package / "6.AS").mkdir()
            self.assertIn("6.AS", deliver.present_levels(package))
            self.assertNotIn("7.SNP", deliver.present_levels(package))

    def test_star_log_parsing(self):
        with tempfile.TemporaryDirectory() as tmp:
            log = Path(tmp) / "Log.final.out"
            log.write_text("  Number of input reads |\t1000\n  Average input read length |\t100\n"
                           "  Uniquely mapped reads % |\t92.50%\n  Number of splices: Total |\t400\n"
                           "  Number of splices: Annotated (sjdb) |\t390\n")
            parsed = alignment._star_log(log)
            self.assertEqual((parsed["input_reads"], parsed["unique_percent"], parsed["splices_annotated"]), (1000, 92.5, 390))


if __name__ == "__main__":
    unittest.main()
