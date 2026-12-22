#!/usr/bin/env python3
"""Prepare standardized public benchmark inputs from raw upstream files.

Usage: python3 scripts/prepare_public_data.py --raw data_raw --out data/public
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from datetime import date
from pathlib import Path

import pandas as pd


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()


def parse_annovar_change(text: str) -> tuple[str, str, str]:
    """Return (gene, transcript, hgvs_p) from Annovar AAChange.refGene."""
    for part in str(text).split(","):
        fields = part.split(":")
        if len(fields) >= 5 and re.search(r":p\.[A-Z*]\d+", part):
            return fields[0], fields[1], fields[-1]
    fields = str(text).split(",")[0].split(":")
    return (fields[0] if fields else ""), (fields[1] if len(fields) > 1 else ""), \
           (fields[-1] if len(fields) > 1 else "")


def prepare_neoantimon(raw: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    hla_raw = pd.read_csv(raw / "neoantimon_hla.txt", sep="\t", dtype=str)
    hla_rows = []
    for _, r in hla_raw.iterrows():
        for c in ["A1", "A2", "B1", "B2", "C1", "C2"]:
            a = str(r[c]).strip()
            if re.match(r"^[ABC]\*", a):
                hla_rows.append({"sample": str(r["Name"]).strip(), "allele": f"HLA-{a}"})
    pd.DataFrame(hla_rows).to_csv(out / "hla.tsv", sep="\t", index=False)

    expr_raw = pd.read_csv(raw / "neoantimon_rna_exp.txt", sep="\t")
    expr = expr_raw.groupby("gene_short_name", as_index=False)["expression"].max()
    expr.columns = ["gene", "expression"]
    expr.to_csv(out / "expression.tsv", sep="\t", index=False)
    expr_map = dict(zip(expr["gene"], expr["expression"]))

    ann = pd.read_csv(raw / "neoantimon_annovar.txt", sep="\t", dtype=str)
    vrows = []
    for _, r in ann.iterrows():
        gene, transcript, hgvs_p = parse_annovar_change(r["AAChange.refGene"])
        clean = re.sub(r"^p\.", "", str(hgvs_p))
        m = re.match(r"^([A-Z*])(\d+)", clean)
        pos = m.group(2) if m else ""
        ex = str(r["ExonicFunc.refGene"]).lower()
        if "nonsynonymous" in ex or "missense" in ex:
            vtype = "missense"
        elif "frameshift" in ex:
            vtype = "frameshift"
        elif "synonymous" in ex:
            vtype = "synonymous"
        else:
            vtype = "other"
        dt = float(r["depth_tumor"]) if str(r["depth_tumor"]) not in ("", ".", "NA") else None
        nt = float(r["variantNum_tumor"]) if str(r["variantNum_tumor"]) not in ("", ".", "NA") else None
        vaf = nt / dt if (dt and nt is not None) else ""
        vrows.append({
            "sample": "sample", "gene": gene, "transcript": transcript,
            "chrom": r["Chr"], "pos": r["Start"], "ref": r["Ref"], "alt": r["Alt"],
            "hgvs_p": clean, "variant_type": vtype, "protein_position": pos,
            "protein_change": "", "vaf": vaf, "depth_tumor": r["depth_tumor"],
            "depth_normal": r["depth_normal"],
            "expression": expr_map.get(gene, ""),
        })
    pd.DataFrame(vrows).to_csv(out / "variants.tsv", sep="\t", index=False)

    # clean transcript fasta: remove Neoantimon's leading column-label line.
    # Upstream refMrna only stores NM_001358; fetch matching public RefSeq mRNA for
    # GAS1 (NM_002048.3) and PDE6H (NM_006205.3) so all three missense variants in the
    # published expected result can be evaluated.
    lines = (raw / "neoantimon_mrna.fa").read_text(encoding="utf-8").splitlines()
    if lines and not lines[0].startswith(">"):
        lines = lines[1:]
    for extra in ["nm_002048.fa", "nm_006205.fa"]:
        ep = raw / extra
        if ep.exists():
            lines += ep.read_text(encoding="utf-8").splitlines()
    (out / "transcripts.fa").write_text("\n".join(lines) + "\n", encoding="utf-8")

    exp = pd.read_csv(raw / "neoantimon_expected.txt", sep="\t", dtype=str)
    keep = exp[["HLA", "Gene", "Evaluated_Mutant_Peptide", "Evaluated_Wt_Peptide",
                "Mut_IC50", "Mut_Rank", "Wt_IC50", "Wt_Rank", "Pos", "Change"]].drop_duplicates()
    keep.columns = ["hla", "gene", "mutant_peptide", "wt_peptide", "reference_mut_ic50",
                    "reference_mut_rank", "reference_wt_ic50", "reference_wt_rank",
                    "sub_peptide_pos", "change"]
    keep["peptide_length"] = keep["mutant_peptide"].str.len()
    keep.to_csv(out / "expected_reference.tsv", sep="\t", index=False)

    prov = {
        "dataset": "Neoantimon public sample (DHX15 T338A, HLA-A*02:01 etc.)",
        "source": "https://github.com/hase62/Neoantimon/tree/master/data",
        "files": {
            "variants": "https://raw.githubusercontent.com/hase62/Neoantimon/master/data/sample_vcf.annovar.txt",
            "hla": "https://raw.githubusercontent.com/hase62/Neoantimon/master/data/sample_hla_table_c1.txt",
            "transcripts": "https://raw.githubusercontent.com/hase62/Neoantimon/master/data/sample_refMrna.grch37.fa.txt",
            "supplementary_transcripts": ["https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_002048&rettype=fasta&retmode=text", "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_006205.3&rettype=fasta&retmode=text"],
            "expression": "https://raw.githubusercontent.com/hase62/Neoantimon/master/data/sample_rna_exp.txt",
            "expected": "https://raw.githubusercontent.com/hase62/Neoantimon/master/data/sample_result_SNV_CLASS1_ALL.txt",
        },
        "retrieved": date.today().isoformat(),
        "raw_sha256": {p.name: sha256(p) for p in sorted(raw.glob("neoantimon_*"))},
        "notes": "Annover file contains 7 variants; upstream refMrna FASTA supplies NM_001358 (DHX15); RefSeq mRNA NM_002048.3 (GAS1) and NM_006205.3 (PDE6H) were added from NCBI to evaluate the three missense variants in the published expected table. Remaining frameshift/synonymous variants lack supplied transcripts/sequences and are reported as skipped by QC. Reference predictions were produced upstream with NetMHCpan (not comparable value-by-value to MHCflurry).",
    }
    (out / "PROVENANCE.json").write_text(json.dumps(prov, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def prepare_pvactools(raw: Path, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    test = pd.read_csv(raw / "pvac_Test.tsv", sep="\t", dtype=str)
    keep_cols = [
        "chromosome_name", "start", "stop", "reference", "variant", "gene_name",
        "transcript_name", "amino_acid_change", "wildtype_amino_acid_sequence",
        "frameshift_amino_acid_sequence", "variant_type", "protein_position",
        "gene_expression", "transcript_expression", "tdna_depth", "tdna_vaf",
        "trna_depth", "trna_vaf", "normal_depth", "normal_vaf", "index",
    ]
    cols = [c for c in keep_cols if c in test.columns]
    t = test[cols].copy()
    t.insert(0, "sample", "pvactools_test")
    t.to_csv(out / "variants.tsv", sep="\t", index=False)

    all_e = pd.read_csv(raw / "pvac_all_epitopes.tsv", sep="\t", dtype=str)
    hlas = sorted(all_e["HLA Allele"].dropna().unique())
    pd.DataFrame([{"sample": "pvactools_test", "allele": h} for h in hlas]).to_csv(
        out / "hla.tsv", sep="\t", index=False)
    ref = all_e[["Gene Name", "Variant Type", "Mutation", "Protein Position",
                 "HLA Allele", "Peptide Length", "MT Epitope Seq", "WT Epitope Seq"]].drop_duplicates()
    ref.columns = ["gene", "variant_type", "mutation", "protein_position", "hla",
                   "peptide_length", "mutant_peptide", "wt_peptide"]
    ref.to_csv(out / "expected_reference.tsv", sep="\t", index=False)
    prov = {
        "dataset": "pVACtools pVACseq public test fixture (24 variants incl. missense, FS, inframe indel)",
        "source": "https://github.com/griffithlab/pVACtools/tree/master/tests/test_data",
        "files": {
            "variants": "https://raw.githubusercontent.com/griffithlab/pVACtools/master/tests/test_data/pvacseq/MHC_Class_I/Test.tsv",
            "expected": "https://raw.githubusercontent.com/griffithlab/pVACtools/master/tests/test_data/pvacseq/MHC_Class_I/Test.MHC_I.all_epitopes.tsv",
        },
        "retrieved": date.today().isoformat(),
        "raw_sha256": {p.name: sha256(p) for p in sorted(raw.glob("pvac_*"))},
        "notes": "Upstream test fixture evaluates HLA-E*01:01 / HLA-G*01:09 (non-classical alleles not supported by MHCflurry). Used here for variant-to-peptide equivalence validation; binding prediction validation uses the Neoantimon dataset with classical HLA alleles.",
    }
    (out / "PROVENANCE.json").write_text(json.dumps(prov, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="data_raw")
    ap.add_argument("--out", default="data/public")
    args = ap.parse_args()
    raw, out = Path(args.raw), Path(args.out)
    prepare_neoantimon(raw, out / "neoantimon_dhx15")
    prepare_pvactools(raw, out / "pvactools_test")
    print("prepared:", out)


if __name__ == "__main__":
    main()