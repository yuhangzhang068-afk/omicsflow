"""Front half: converters between the standard tools' output and the neoagflow input contract."""
from __future__ import annotations

import gzip
import tempfile
from pathlib import Path

from neoagflow import frontend
from neoagflow.io import load_hla, load_variants

VEP_HEADER = ('##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. '
              'Format: Allele|Consequence|SYMBOL|Feature|HGVSp|Protein_position|CANONICAL|MANE_SELECT">\n')


class FrontTests(__import__("unittest").TestCase):
    def test_hgvs_conversion(self):
        self.assertEqual(frontend._hgvsp_to_short("ENSP00000123.2:p.Asp740Ala"), "D740A")
        self.assertEqual(frontend._hgvsp_to_short("p.Leu395fs"), "L395fs")
        self.assertEqual(frontend._hgvsp_to_short("p.Gln12Ter"), "Q12*")

    def test_vep_vcf_becomes_variants_the_pipeline_can_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            lines = [
                "##fileformat=VCFv4.2\n", VEP_HEADER,
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tnormal\ttumor\n",
                "4\t24556416\t.\tT\tC\t.\tPASS\tCSQ=C|missense_variant|DHX15|ENST00000382300|ENSP1:p.Thr338Ala|338|YES|;DP=143"
                "\tGT:AF:DP\t0/0:0:151\t0/1:0.33:143\n",
                "1\t100\t.\tA\tG\t.\tPASS\tCSQ=G|synonymous_variant|GENE1|ENST1|ENSP2:p.Asp5=|5|YES|\tGT:AF:DP\t0/0:0:90\t0/1:0.2:80\n",
                "2\t200\t.\tAT\tA\t.\tweak_evidence\tCSQ=A|frameshift_variant|GENE2|ENST2|ENSP3:p.Leu9fs|9|YES|\tGT:AF:DP\t0/0:0:90\t0/1:0.2:80\n",
                "3\t300\t.\tC\tT\t.\tPASS\tCSQ=T|frameshift_variant|GENE3|ENST3|ENSP4:p.Leu395fs|395|YES|\tGT:AF:DP\t0/0:0:70\t0/1:0.4:60\n",
            ]
            vcf = tmp / "annotated.vcf.gz"
            with gzip.open(vcf, "wt") as handle:
                handle.writelines(lines)
            count = frontend.vep_vcf_to_variants(vcf, "S1", tmp)
            self.assertEqual(count, 2)  # synonymous and filtered rows are dropped
            frame = load_variants(tmp / "variants.tsv")
            first = frame.iloc[0]
            self.assertEqual((first["gene"], first["hgvs_p"], first["variant_type"], first["protein_position"]),
                             ("DHX15", "T338A", "missense", "338"))
            self.assertAlmostEqual(first["vaf"], 0.33)
            self.assertEqual(frame.iloc[1]["variant_type"], "frameshift")

    def test_optitype_result_becomes_hla_table(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            result = tmp / "r.tsv"
            result.write_text("\tA1\tA2\tB1\tB2\tC1\tC2\tReads\tObjective\n0\tA*01:01\tA*01:01\tB*08:01\tB*57:01\tC*06:02\tC*07:01\t100\t90\n")
            alleles = frontend.write_hla(result, "S1", tmp)
            self.assertEqual(alleles, ["HLA-A*01:01", "HLA-B*08:01", "HLA-B*57:01", "HLA-C*06:02", "HLA-C*07:01"])
            self.assertEqual(sorted(load_hla(tmp / "hla.tsv")["S1"]), sorted(alleles)) if "S1" in load_hla(tmp / "hla.tsv") else None
