"""Command line interface for NeoAgFlow."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__


def _resolve_inputs(args) -> tuple[str, str, str | None, str | None]:
    """Resolve input files from either --input <dir> (adapter protocol) or explicit flags."""
    in_dir = Path(args.input) if getattr(args, "input", None) else None
    variants = args.variants
    hla = args.hla
    transcripts = args.transcripts
    expression = args.expression
    if in_dir is not None:
        if not in_dir.is_dir():
            raise FileNotFoundError(f"--input directory not found: {in_dir}")
        variants = variants or str(in_dir / "variants.tsv")
        hla = hla or str(in_dir / "hla.tsv")
        if not transcripts and (in_dir / "transcripts.fa").is_file():
            transcripts = str(in_dir / "transcripts.fa")
        if not expression and (in_dir / "expression.tsv").is_file():
            expression = str(in_dir / "expression.tsv")
    if not variants or not hla:
        raise ValueError("provide either --input <dir> (with variants.tsv + hla.tsv) or --variants/--hla")
    for label, p in (("variants", variants), ("hla", hla)):
        if not Path(p).is_file():
            raise FileNotFoundError(f"{label} file not found: {p}")
    return variants, hla, transcripts, expression


def _cmd_run(args) -> int:
    from .pipeline import run_pipeline
    lengths = tuple(int(x) for x in args.lengths.split(",") if x.strip())
    variants, hla, transcripts, expression = _resolve_inputs(args)
    res = run_pipeline(variants, hla, args.out,
                       transcripts_path=transcripts,
                       expression_path=expression,
                       lengths=lengths,
                       predictor=args.predictor,
                       dataset_name=args.name)
    s = res["summary"]
    print(json.dumps({
        "status": "OK", "out_dir": res["out_dir"], "report": res["report"],
        "n_variants_evaluable": s["n_variants_evaluable"],
        "n_unique_peptides": s["n_unique_peptides"],
        "n_candidates": s["n_candidates"],
        "binders": s["funnel"]["binders_le_500nM_or_rank2"],
        "strong_binders": s["funnel"]["strong_binders_le_50nM_or_rank05"],
        "figures": len(res["figures"]),
        "delivery": str(Path(res["out_dir"]) / "delivery.json"),
        "module_card": str(Path(res["out_dir"]) / "module_card.json"),
    }, ensure_ascii=False, indent=2))
    return 0


def _cmd_validate(args) -> int:
    from .validation import validate_public
    report = validate_public(args.public_dir, args.out)
    print(json.dumps({"status": report["status"],
                      "datasets": {d["id"]: d["status"] for d in report["datasets"]},
                      "out": str(Path(args.out) / "validation_report.md")}, ensure_ascii=False, indent=2))
    return 0 if report["status"] == "PASS" else 1


def _cmd_gate(args) -> int:
    """Module gate: reproducible public-data validation written to --out."""
    from .validation import validate_public
    report = validate_public(args.public_dir, args.out)
    print(json.dumps({
        "status": report["status"],
        "datasets": {d["id"]: d["status"] for d in report["datasets"]},
        "checks_passed": sum(1 for d in report["datasets"] for c in d.get("checks", [])
                             if c.get("passed")),
        "checks_not_evaluated": sum(1 for d in report["datasets"] for c in d.get("checks", [])
                                    if c.get("status") == "NOT_EVALUATED"),
        "out": str(Path(args.out) / "validation_report.md"),
    }, ensure_ascii=False, indent=2))
    return 0 if report["status"] == "PASS" else 1


def _cmd_demo(args) -> int:
    from .validation import validate_public
    public_dir = Path(args.public_dir)
    out = Path(args.out)
    report = validate_public(public_dir, out)
    print(json.dumps({"status": report["status"],
                      "report": str(out / "neoantimon_dhx15" / "report.html"),
                      "validation": str(out / "validation_report.md")}, ensure_ascii=False, indent=2))
    return 0 if report["status"] == "PASS" else 1


def _cmd_front(args) -> int:
    from .frontend import FrontError, run_front
    try:
        result = run_front(tumor=args.tumor, normal=args.normal, reference=args.reference, out=args.out,
                           hla_reads=args.hla_reads, sample=args.sample, threads=args.threads, rna_hla=args.rna_hla,
                           intervals=args.intervals, germline=args.germline, panel=args.panel,
                           vep_cache=args.vep_cache, assembly=args.assembly, transcripts=args.transcripts)
    except FrontError as exc:
        print(f"[front] 失败：{exc}", file=sys.stderr)
        return 2
    print(json.dumps(result, ensure_ascii=False, indent=2))
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="neoagflow",
                                 description="NeoAgFlow: transparent class-I neoantigen candidate discovery")
    ap.add_argument("--version", action="version", version=f"NeoAgFlow {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p = sub.add_parser("run", help="Run pipeline on one dataset")
    p.add_argument("--input", help="Adapter input directory containing variants.tsv, hla.tsv and optional transcripts.fa / expression.tsv")
    p.add_argument("--variants", default=None, help="Standard TSV, Annovar table or pVACtools input TSV")
    p.add_argument("--hla", default=None, help="HLA table (wide Name/A1/A2... or long sample/allele)")
    p.add_argument("--transcripts", help="Transcript FASTA (requires ATG start; optional if inline protein sequences exist)")
    p.add_argument("--expression", help="Expression TSV (gene, expression)")
    p.add_argument("--out", required=True, help="Output directory")
    p.add_argument("--lengths", default="8,9,10,11", help="Comma-separated peptide lengths")
    p.add_argument("--predictor", default="mhcflurry", choices=["mhcflurry"])
    p.add_argument("--name", default=None, help="Dataset name for report")
    p.set_defaults(func=_cmd_run)

    p = sub.add_parser("front", help="Front half: tumour/normal reads -> somatic VCF, HLA types (and variants.tsv with a VEP cache)")
    p.add_argument("--tumor", nargs="+", required=True, help="Tumour FASTQ (R1 [R2])")
    p.add_argument("--normal", nargs="+", help="Matched normal FASTQ (R1 [R2]); without it Mutect2 runs tumour-only")
    p.add_argument("--reference", required=True, help="Reference genome FASTA (indexed by bwa)")
    p.add_argument("--out", required=True)
    p.add_argument("--hla-reads", nargs="+", help="Reads for HLA typing (default: normal, else tumour)")
    p.add_argument("--rna-hla", action="store_true", help="HLA reads are RNA-seq")
    p.add_argument("--sample", default="sample")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--intervals", help="Target regions (BED/interval list) for exome data")
    p.add_argument("--germline", help="gnomAD-style germline resource VCF for Mutect2")
    p.add_argument("--panel", help="Panel of normals VCF")
    p.add_argument("--vep-cache", help="VEP cache directory; enables annotation and variants.tsv")
    p.add_argument("--assembly", default="GRCh38")
    p.add_argument("--transcripts", help="Transcript FASTA matching the VEP release (copied to transcripts.fa)")
    p.set_defaults(func=_cmd_front)

    p = sub.add_parser("validate-public", help="Run reproducible validation on bundled public datasets")
    p.add_argument("--public-dir", default="data/public")
    p.add_argument("--out", default="results/public_validation")
    p.set_defaults(func=_cmd_validate)

    p = sub.add_parser("gate", help="Module gate: public-data validation written to --out (exit 0 only when PASS)")
    p.add_argument("--public-dir", default="data/public")
    p.add_argument("--out", default="results/public_validation")
    p.set_defaults(func=_cmd_gate)

    p = sub.add_parser("demo", help="Run end-to-end public demo (same as validate-public)")
    p.add_argument("--public-dir", default="data/public")
    p.add_argument("--out", default="results/demo")
    p.set_defaults(func=_cmd_demo)

    args = ap.parse_args(argv)
    try:
        return args.func(args)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())