"""FASTQ entry: input checks, sample merging, transcript map and step resume (no aligner needed)."""

import gzip
import tempfile
import unittest
from pathlib import Path

from omicsflow import fastq


class FastqEntryTest(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory()
        self.dir = Path(self._tmp.name)
        for name in ("a_1.fq.gz", "a_2.fq.gz", "b.fq.gz"):
            (self.dir / name).write_bytes(b"x")

    def tearDown(self):
        self._tmp.cleanup()

    def sheet(self, text):
        path = self.dir / "sheet.csv"
        path.write_text(text)
        return path

    def test_every_input_problem_is_reported_together(self):
        sheet = self.sheet("sample,fastq_1,fastq_2,condition\nA,missing.fq.gz,,x\nB,,,y\nC D,b.fq.gz,,y\n")
        with self.assertRaises(fastq.FastqError) as caught:
            fastq.read_samples(sheet, self.dir)
        for piece in ("missing.fq.gz", "fastq_1 为空", "样本名"):
            self.assertIn(piece, caught.exception.hint)

    def test_the_same_file_cannot_serve_two_samples(self):
        sheet = self.sheet("sample,fastq_1,condition\nA,b.fq.gz,x\nB,b.fq.gz,y\n")
        with self.assertRaises(fastq.FastqError):
            fastq.read_samples(sheet, self.dir)

    def test_runs_of_a_sample_are_grouped_and_the_sheet_merged(self):
        sheet = self.sheet("sample,fastq_1,fastq_2,condition\nA,a_1.fq.gz,a_2.fq.gz,x\nA,b.fq.gz,a_1.fq.gz,x\n")
        with self.assertRaises(fastq.FastqError):  # a_1 is listed twice
            fastq.read_samples(sheet, self.dir)
        sheet = self.sheet("sample,fastq_1,condition\nA,a_1.fq.gz,x\nA,a_2.fq.gz,x\nB,b.fq.gz,y\n")
        self.assertEqual(len(fastq.read_samples(sheet, self.dir)["A"]), 2)
        merged = fastq.write_sample_sheet(sheet, self.dir / "out.csv").read_text()
        self.assertEqual(merged, "sample,condition\nA,x\nB,y\n")

    def test_conflicting_groups_within_a_sample_are_rejected(self):
        sheet = self.sheet("sample,fastq_1,condition\nA,a_1.fq.gz,x\nA,a_2.fq.gz,y\n")
        with self.assertRaises(fastq.FastqError):
            fastq.write_sample_sheet(sheet, self.dir / "out.csv")

    def test_transcript_map_from_gtf(self):
        gtf = self.dir / "genes.gtf.gz"
        with gzip.open(gtf, "wt") as handle:
            handle.write('c\ts\texon\t1\t9\t.\t+\t.\tgene_id "G1"; transcript_id "T1"; gene_name "Abc";\n'
                         'c\ts\texon\t1\t9\t.\t+\t.\tgene_id "G2"; transcript_id "";\n'
                         'c\ts\texon\t1\t9\t.\t+\t.\tgene_id "G3"; transcript_id "T3";\n')
        out = self.dir / "tx2gene.tsv"
        self.assertEqual(fastq.write_tx2gene(gtf, out), 2)
        self.assertIn("T3\tG3\tG3\n", out.read_text())

    def test_finished_step_is_skipped_until_its_inputs_change(self):
        steps = fastq.Steps(self.dir / "work")
        (self.dir / "work").mkdir()
        output = self.dir / "work" / "out.txt"
        command = [["sh", "-c", f"echo run >> '{output}'"]]
        steps.run("one", "key-a", [output], command)
        steps.run("one", "key-a", [output], command)
        self.assertEqual(output.read_text(), "run\n")
        steps.run("one", "key-b", [output], command)
        self.assertEqual(output.read_text(), "run\nrun\n")

    def test_a_failing_step_leaves_no_marker(self):
        steps = fastq.Steps(self.dir / "work")
        (self.dir / "work").mkdir()
        with self.assertRaises(fastq.FastqError):
            steps.run("bad", "k", [], [["sh", "-c", "echo broken; exit 3"]])
        self.assertFalse((self.dir / "work" / "steps" / "bad.json").exists())


if __name__ == "__main__":
    unittest.main()
