"""Front half of the neoantigen workflow: paired sequencing reads -> somatic variants (VCF) and HLA types.

    python -m neoagflow front --tumor T_1.fq.gz T_2.fq.gz --normal N_1.fq.gz N_2.fq.gz --reference genome.fa \
        --out front_out [--hla-reads R1 R2] [--vep-cache DIR --assembly GRCh38 --transcripts cdna.fa.gz]

Steps (each finished step leaves a marker; elapsed time and peak memory come from ``/usr/bin/time``):
bwa-mem -> sort -> GATK MarkDuplicates -> Mutect2 (tumour/normal, or tumour only) -> FilterMutectCalls,
OptiType for HLA class I, and (when a VEP cache is given) VEP annotation converted to ``variants.tsv``.
The outputs ``variants.tsv`` + ``hla.tsv`` (+ ``transcripts.fa``) are the input of ``python -m neoagflow run``.
Tools are found in the conda environments named by ``NEOAG_SOMATIC_ENV`` / ``NEOAG_HLA_ENV`` / ``NEOAG_VEP_ENV``
or on PATH.
"""

from __future__ import annotations

import csv
import gzip
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

ENV_ROOT = Path(os.environ.get("NEOAG_ENV_ROOT", str(Path.home() / ".omicsflow" / "conda" / "envs")))
THREE = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
         "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
         "Tyr": "Y", "Val": "V", "Ter": "*"}


class FrontError(RuntimeError):
    pass


def _bin(name: str, env: str) -> str:
    root = os.environ.get(env) or str(ENV_ROOT / {"NEOAG_SOMATIC_ENV": "neoag-somatic", "NEOAG_HLA_ENV": "neoag-hla",
                                                    "NEOAG_VEP_ENV": "neoag-vep"}[env])
    candidate = Path(root) / "bin" / name
    if candidate.is_file():
        return str(candidate)
    found = shutil.which(name)
    if not found:
        raise FrontError(f"找不到 {name}：请安装到 {root} 或加入 PATH")
    return found


class Steps:
    def __init__(self, out: Path):
        self.out, self.records = out, []
        (out / "work" / "steps").mkdir(parents=True, exist_ok=True)
        (out / "work" / "logs").mkdir(parents=True, exist_ok=True)

    def run(self, name: str, outputs: list[Path], commands: list[list[str]], env: dict | None = None) -> None:
        marker = self.out / "work" / "steps" / f"{name}.json"
        if marker.is_file() and all(p.exists() for p in outputs):
            print(f"[front] {name}：已完成，跳过", flush=True)
            self.records.append(json.loads(marker.read_text()))
            return
        print(f"[front] {name}：运行中", flush=True)
        log = self.out / "work" / "logs" / f"{name}.log"
        seconds, peak = 0.0, 0
        mac = sys.platform == "darwin"
        report = self.out / "work" / "logs" / ".time"
        with log.open("w") as handle:
            for command in commands:
                handle.write("$ " + shlex.join(command) + "\n")
                handle.flush()
                timer = ["/usr/bin/time", "-l" if mac else "-v", "-o", str(report)] if Path("/usr/bin/time").is_file() else []
                start = time.time()
                code = subprocess.run([*timer, *command], stdout=handle, stderr=subprocess.STDOUT,
                                      env={**os.environ, **(env or {})}).returncode
                seconds += time.time() - start
                if timer and report.is_file():
                    text = report.read_text()
                    match = (re.search(r"(\d+)\s+maximum resident set size", text) if mac
                             else re.search(r"Maximum resident set size \(kbytes\): (\d+)", text))
                    if match:
                        peak = max(peak, int(match.group(1)) * (1 if mac else 1024))
                if code != 0:
                    tail = "\n".join(log.read_text(errors="replace").splitlines()[-12:])
                    raise FrontError(f"步骤 {name} 失败（退出码 {code}），日志 {log}：\n{tail}")
        missing = [str(p) for p in outputs if not p.exists()]
        if missing:
            raise FrontError(f"步骤 {name} 结束但缺少输出：{', '.join(missing)}")
        record = {"step": name, "seconds": round(seconds, 1), "peak_rss_mb": round(peak / 1048576, 1)}
        marker.write_text(json.dumps(record))
        self.records.append(record)
        print(f"[front] {name}：{record['seconds']} 秒，峰值内存 {record['peak_rss_mb']} MB", flush=True)


def align(steps: Steps, out: Path, label: str, reads: list[str], reference: Path, threads: int) -> Path:
    bwa, samtools, gatk = _bin("bwa", "NEOAG_SOMATIC_ENV"), _bin("samtools", "NEOAG_SOMATIC_ENV"), _bin("gatk", "NEOAG_SOMATIC_ENV")
    work = out / "work" / label
    work.mkdir(parents=True, exist_ok=True)
    sorted_bam, dedup = work / "sorted.bam", work / "dedup.bam"
    rg = f"@RG\\tID:{label}\\tSM:{label}\\tPL:ILLUMINA\\tLB:{label}"
    steps.run(f"align_{label}", [sorted_bam],
              [["bash", "-o", "pipefail", "-c",
                f"{shlex.quote(bwa)} mem -t {threads} -R '{rg}' {shlex.quote(str(reference))} "
                f"{' '.join(shlex.quote(r) for r in reads)} | {shlex.quote(samtools)} sort -@ 2 -o {shlex.quote(str(sorted_bam))} -"]])
    steps.run(f"markdup_{label}", [dedup, Path(f"{dedup}.bai")],
              [[gatk, "--java-options", "-Xmx4g", "MarkDuplicates", "-I", str(sorted_bam), "-O", str(dedup),
                "-M", str(work / "dup_metrics.txt"), "--CREATE_INDEX", "false"],
               [samtools, "index", str(dedup)]])
    return dedup


def hla_type(steps: Steps, out: Path, reads: list[str], threads: int, sample: str, rna: bool) -> Path:
    optitype = _bin("optitype", "NEOAG_HLA_ENV")
    folder = out / "work" / "optitype"
    result = folder / f"{sample}_result.tsv"
    env = {"PATH": f"{Path(optitype).parent}:{os.environ['PATH']}"}
    steps.run("hla_optitype", [result],
              [[optitype, "run", *sum((["-i", r] for r in reads), []), "--rna" if rna else "--dna", "--solver", "cbc",
                "--threads", str(threads), "-o", str(folder), "-p", sample]], env=env)
    return result


def write_hla(result: Path, sample: str, out: Path) -> list[str]:
    """OptiType result table -> ``hla.tsv`` (sample, allele)."""
    with result.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    alleles: list[str] = []
    for row in rows[:1]:
        for key in ("A1", "A2", "B1", "B2", "C1", "C2"):
            value = (row.get(key) or "").strip()
            if value and value != "None":
                allele = value if value.startswith("HLA-") else f"HLA-{value}"
                if allele not in alleles:
                    alleles.append(allele)
    (out / "hla.tsv").write_text("sample\tallele\n" + "".join(f"{sample}\t{a}\n" for a in alleles))
    return alleles


def somatic(steps: Steps, out: Path, reference: Path, tumor_bam: Path, normal_bam: Path | None, intervals: str | None,
            germline: str | None, panel: str | None) -> Path:
    gatk = _bin("gatk", "NEOAG_SOMATIC_ENV")
    raw, filtered = out / "work" / "mutect2.vcf.gz", out / "somatic.filtered.vcf.gz"
    command = [gatk, "--java-options", "-Xmx6g", "Mutect2", "-R", str(reference), "-I", str(tumor_bam), "-O", str(raw)]
    if normal_bam:
        command += ["-I", str(normal_bam), "-normal", "normal"]
    for flag, value in (("-L", intervals), ("--germline-resource", germline), ("--panel-of-normals", panel)):
        if value:
            command += [flag, value]
    steps.run("mutect2", [raw], [command])
    steps.run("filter_mutect", [filtered], [[gatk, "FilterMutectCalls", "-R", str(reference), "-V", str(raw), "-O", str(filtered)]])
    return filtered


def _hgvsp_to_short(text: str) -> str:
    """``ENSP00000:p.Asp740Ala`` -> ``D740A``; frameshift ``p.Leu395fs`` -> ``L395fs``."""
    text = text.split(":")[-1].removeprefix("p.")
    return re.sub(r"[A-Z][a-z]{2}", lambda m: THREE.get(m.group(0), m.group(0)), text)


def vep_vcf_to_variants(vcf: Path, sample: str, out: Path) -> int:
    """VEP-annotated VCF (``--hgvs --symbol --canonical``) -> ``variants.tsv`` of the evaluable protein changes."""
    opener = gzip.open if str(vcf).endswith(".gz") else open
    fields: list[str] = []
    rows = []
    with opener(vcf, "rt") as handle:
        for line in handle:
            if line.startswith("##INFO=<ID=CSQ"):
                fields = line.split("Format: ")[1].strip().rstrip('">').split("|")
            if line.startswith("#"):
                continue
            chrom, pos, _, ref, alt, _, filt, info, fmt, *samples = line.rstrip("\n").split("\t")
            if filt not in ("PASS", "."):
                continue
            csq = next((v for v in info.split(";") if v.startswith("CSQ=")), "")[4:]
            entries = [dict(zip(fields, e.split("|"))) for e in csq.split(",") if e]
            entries = [e for e in entries if e.get("HGVSp") and any(
                t in e.get("Consequence", "") for t in ("missense", "frameshift", "inframe", "stop_gained"))]
            if not entries:
                continue
            chosen = next((e for e in entries if e.get("CANONICAL") == "YES" or e.get("MANE_SELECT")), entries[0])
            consequence = chosen["Consequence"]
            vtype = ("frameshift" if "frameshift" in consequence else "inframe_ins" if "inframe_insertion" in consequence
                     else "inframe_del" if "inframe_deletion" in consequence else "missense")
            names = fmt.split(":")
            tumor = dict(zip(names, samples[-1].split(":"))) if samples else {}
            normal = dict(zip(names, samples[0].split(":"))) if len(samples) > 1 else {}
            af = tumor.get("AF", "").split(",")[0]
            rows.append({"sample": sample, "gene": chosen.get("SYMBOL", ""), "transcript": chosen.get("Feature", ""),
                         "chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "hgvs_p": _hgvsp_to_short(chosen["HGVSp"]),
                         "variant_type": vtype, "protein_position": chosen.get("Protein_position", "").split("-")[0],
                         "protein_change": "", "vaf": af, "depth_tumor": tumor.get("DP", ""),
                         "depth_normal": normal.get("DP", ""), "expression": ""})
    with (out / "variants.tsv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample", "gene", "transcript", "chrom", "pos", "ref", "alt", "hgvs_p",
                                                    "variant_type", "protein_position", "protein_change", "vaf",
                                                    "depth_tumor", "depth_normal", "expression"], delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    return len(rows)


def annotate(steps: Steps, out: Path, vcf: Path, reference: Path, cache: str, assembly: str) -> Path:
    vep = _bin("vep", "NEOAG_VEP_ENV")
    annotated = out / "somatic.vep.vcf.gz"
    steps.run("vep", [annotated],
              [[vep, "--input_file", str(vcf), "--output_file", str(annotated), "--vcf", "--compress_output", "gzip",
                "--offline", "--cache", "--dir_cache", cache, "--assembly", assembly, "--fasta", str(reference),
                "--symbol", "--hgvs", "--canonical", "--mane", "--protein", "--force_overwrite", "--no_stats",
                "--fork", "2"]])
    return annotated


def run_front(*, tumor: list[str], normal: list[str] | None, reference: str, out: str, hla_reads: list[str] | None = None,
              sample: str = "sample", threads: int = 4, rna_hla: bool = False, intervals: str | None = None,
              germline: str | None = None, panel: str | None = None, vep_cache: str | None = None,
              assembly: str = "GRCh38", transcripts: str | None = None) -> dict:
    out_dir = Path(out).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    ref = Path(reference).resolve()
    if not ref.is_file():
        raise FrontError(f"参考基因组不存在：{reference}")
    for path in [*tumor, *(normal or []), *(hla_reads or [])]:
        if not Path(path).is_file():
            raise FrontError(f"读段文件不存在：{path}")
    steps = Steps(out_dir)
    if not Path(f"{ref}.bwt").is_file() and not Path(f"{ref}.0123").is_file():
        steps.run("bwa_index", [Path(f"{ref}.bwt")], [[_bin("bwa", "NEOAG_SOMATIC_ENV"), "index", str(ref)]])
    if not Path(f"{ref}.fai").is_file():
        subprocess.run([_bin("samtools", "NEOAG_SOMATIC_ENV"), "faidx", str(ref)], check=True)
    if not ref.with_suffix(".dict").is_file():
        subprocess.run([_bin("samtools", "NEOAG_SOMATIC_ENV"), "dict", str(ref), "-o", str(ref.with_suffix(".dict"))], check=True)
    tumor_bam = align(steps, out_dir, "tumor", tumor, ref, threads)
    normal_bam = align(steps, out_dir, "normal", normal, ref, threads) if normal else None
    vcf = somatic(steps, out_dir, ref, tumor_bam, normal_bam, intervals, germline, panel)
    result: dict = {"vcf": str(vcf), "mode": "tumor-normal" if normal_bam else "tumor-only"}
    reads = hla_reads or normal or tumor
    if hla_reads or normal or not rna_hla:
        alleles = write_hla(hla_type(steps, out_dir, reads, threads, sample, rna_hla), sample, out_dir)
        result["hla"] = alleles
    if vep_cache:
        annotated = annotate(steps, out_dir, vcf, ref, vep_cache, assembly)
        result["variants"] = vep_vcf_to_variants(annotated, sample, out_dir)
        if transcripts:
            opener = gzip.open if transcripts.endswith(".gz") else open
            with opener(transcripts, "rt") as src, (out_dir / "transcripts.fa").open("w") as dst:
                shutil.copyfileobj(src, dst)
    else:
        result["annotation"] = "未运行：没有给 --vep-cache，输出到体细胞 VCF 为止"
    (out_dir / "front_half.json").write_text(json.dumps({**result, "steps": steps.records}, ensure_ascii=False, indent=2) + "\n")
    with (out_dir / "steps.tsv").open("w") as handle:
        handle.write("step\tseconds\tpeak_rss_mb\n" + "".join(f"{r['step']}\t{r['seconds']}\t{r['peak_rss_mb']}\n" for r in steps.records))
    return result
