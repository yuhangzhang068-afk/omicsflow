"""FASTQ entry of the bulk RNA-seq delivery: fastp -> salmon -> gene counts -> existing delivery.

``omicsflow deliver --fastq-dir <dir> --metadata <sheet> --reference-dir <ref> --out <dir>``

The sample sheet has ``sample``, ``fastq_1`` and, for paired-end libraries, ``fastq_2``
(file names relative to ``--fastq-dir``; several rows per sample are concatenated) plus the
group columns used by the delivery. Every finished step leaves a marker in the work directory,
so an interrupted run continues where it stopped. Elapsed time and peak memory of each
external step are read from ``/usr/bin/time``.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import time
from pathlib import Path

from .errors import OmicsFlowError, Severity
from .inputs import read_table

ROOT = Path(__file__).resolve().parents[1]
KMER = 31


class FastqError(OmicsFlowError, RuntimeError):
    code = "E_FASTQ"
    severity = Severity.NEEDS_HUMAN
    hint = "核对样本表中的文件名、参考目录内容与工具安装位置"


def fail(message: str) -> None:
    error = FastqError(message)
    error.hint = message
    raise error


def find_tool(name: str) -> str:
    """``OMICSFLOW_<NAME>``, then PATH, then a conda environment under ``CONDA_ENVS_PATH``."""
    explicit = os.environ.get(f"OMICSFLOW_{name.upper()}")
    if explicit:
        if not Path(explicit).is_file():
            fail(f"OMICSFLOW_{name.upper()} 指向的文件不存在：{explicit}")
        return explicit
    found = shutil.which(name)
    if found:
        return found
    roots = [os.environ.get("CONDA_ENVS_PATH"), str((ROOT / ".cache").resolve().parent / "conda" / "envs")]
    for root in filter(None, roots):
        hits = sorted(Path(root).glob(f"*/bin/{name}"))
        if hits:
            return str(hits[0])
    fail(f"找不到 {name}：请安装后加入 PATH，或用环境变量 OMICSFLOW_{name.upper()} 指定")
    return ""


def tool_version(path: str) -> str:
    proc = subprocess.run([path, "--version"], capture_output=True, text=True)
    lines = (proc.stdout or proc.stderr).strip().splitlines()
    return lines[-1].split()[-1] if lines else "unknown"


def read_samples(sheet: Path, fastq_dir: Path) -> dict[str, list[tuple[Path, Path | None]]]:
    """``{sample: [(read1, read2 or None), ...]}``; every problem is reported at once."""
    rows = read_table(sheet)
    if not rows or "sample" not in rows[0] or "fastq_1" not in rows[0]:
        fail(f"样本表需要 sample 与 fastq_1 列（双端另加 fastq_2）：{sheet}")
    samples: dict[str, list[tuple[Path, Path | None]]] = {}
    problems: list[str] = []
    for number, row in enumerate(rows, start=2):
        name = str(row.get("sample", "")).strip()
        if not re.fullmatch(r"[A-Za-z0-9_.\-]+", name):
            problems.append(f"第 {number} 行样本名只能含字母、数字、_ . -：{name!r}")
            continue
        reads: list[Path | None] = []
        for column in ("fastq_1", "fastq_2"):
            value = str(row.get(column, "") or "").strip()
            path = fastq_dir / value if value else None
            if path is not None and not path.is_file():
                problems.append(f"第 {number} 行 {name}：找不到 {column} 文件 {value}")
            elif path is not None and path.stat().st_size == 0:
                problems.append(f"第 {number} 行 {name}：{column} 文件为空 {value}")
            reads.append(path)
        if reads[0] is None:
            problems.append(f"第 {number} 行 {name}：fastq_1 为空")
            continue
        samples.setdefault(name, []).append((reads[0], reads[1]))
    for name, runs in samples.items():
        if len({r2 is None for _, r2 in runs}) > 1:
            problems.append(f"{name}：同一样本混有单端与双端记录")
    used = [p for runs in samples.values() for pair in runs for p in pair if p is not None]
    for path in sorted({p for p in used if used.count(p) > 1}):
        problems.append(f"同一个 FASTQ 被引用了多次：{path.name}")
    if problems:
        fail("输入检查未通过：\n  " + "\n  ".join(problems))
    return samples


def write_sample_sheet(sheet: Path, out: Path) -> Path:
    """One row per sample for the delivery; rows of one sample must agree on every design column."""
    merged: dict[str, dict] = {}
    for row in read_table(sheet):
        name = str(row["sample"]).strip()
        design = {k: str(v).strip() for k, v in row.items() if k not in ("sample", "fastq_1", "fastq_2")}
        if merged.setdefault(name, design) != design:
            fail(f"样本 {name} 的多行记录分组信息不一致")
    if not merged or not next(iter(merged.values())):
        fail("样本表除 sample 与 FASTQ 列外还需要至少一个分组列")
    with out.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample", *next(iter(merged.values()))], lineterminator="\n")
        writer.writeheader()
        writer.writerows({"sample": name, **design} for name, design in merged.items())
    return out


def find_reference(ref_dir: Path | None, explicit: str | None, pattern: str, label: str,
                   required: bool) -> Path | None:
    if explicit:
        path = Path(explicit)
        if not path.is_file():
            fail(f"{label}文件不存在：{explicit}")
        return path.resolve()
    hits = sorted(p for p in ref_dir.iterdir() if re.search(pattern, p.name)) if ref_dir else []
    if len(hits) > 1:
        fail(f"参考目录里有多个{label}文件：{', '.join(p.name for p in hits)}")
    if not hits:
        if required:
            fail(f"参考目录里找不到{label}文件（文件名需匹配 {pattern}）")
        return None
    return hits[0].resolve()


def _open(path: Path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def signature(*parts) -> str:
    """Identity of a step: file names, sizes and modification times plus parameters."""
    items = []
    for part in parts:
        if isinstance(part, Path):
            stat = part.stat()
            items.append([part.name, stat.st_size, int(stat.st_mtime)])
        else:
            items.append(part)
    return hashlib.sha256(json.dumps(items).encode()).hexdigest()


class Steps:
    def __init__(self, work: Path):
        self.work = work
        self.records: list[dict] = []

    def run(self, name: str, key: str, outputs: list[Path], commands: list[list[str]]) -> None:
        marker = self.work / "steps" / f"{name}.json"
        if marker.is_file():
            record = json.loads(marker.read_text())
            if record["key"] == key and all(p.exists() for p in outputs):
                print(f"[fastq] {name}：已完成，跳过", flush=True)
                self.records.append(record)
                return
            marker.unlink()
        print(f"[fastq] {name}：运行中", flush=True)
        log = self.work / "logs" / f"{name}.log"
        log.parent.mkdir(parents=True, exist_ok=True)
        seconds, peak = 0.0, 0
        with log.open("w") as handle:
            for command in commands:
                elapsed, memory, code = timed(command, handle, self.work)
                seconds += elapsed
                peak = max(peak, memory)
                if code != 0:
                    tail = "\n".join(log.read_text(errors="replace").splitlines()[-15:])
                    fail(f"步骤 {name} 失败（退出码 {code}），日志 {log}：\n{tail}")
        missing = [str(p) for p in outputs if not p.exists()]
        if missing:
            fail(f"步骤 {name} 结束但缺少输出：{', '.join(missing)}")
        record = {"step": name, "key": key, "seconds": round(seconds, 1),
                  "peak_rss_mb": round(peak / 1048576, 1)}
        marker.parent.mkdir(parents=True, exist_ok=True)
        marker.write_text(json.dumps(record))
        self.records.append(record)
        print(f"[fastq] {name}：{record['seconds']} 秒，峰值内存 {record['peak_rss_mb']} MB", flush=True)


def timed(command: list[str], handle, work: Path) -> tuple[float, int, int]:
    """Run ``command``; return (seconds, peak resident bytes, exit code)."""
    handle.write("$ " + shlex.join(command) + "\n")
    handle.flush()
    report = work / "logs" / ".time"
    mac = sys.platform == "darwin"
    timer = ["/usr/bin/time", "-l" if mac else "-v", "-o", str(report)] if Path("/usr/bin/time").is_file() else []
    start = time.time()
    code = subprocess.run([*timer, *command], stdout=handle, stderr=subprocess.STDOUT).returncode
    elapsed = time.time() - start
    peak = 0
    if timer and report.is_file():
        text = report.read_text()
        handle.write(text)
        match = (re.search(r"(\d+)\s+maximum resident set size", text) if mac
                 else re.search(r"Maximum resident set size \(kbytes\): (\d+)", text))
        if match:
            peak = int(match.group(1)) * (1 if mac else 1024)
    return elapsed, peak, code


def build_index(steps: Steps, work: Path, salmon: str, transcripts: Path, genome: Path | None,
                threads: int, ram_gb: int) -> Path:
    key = signature(transcripts, genome if genome else "no-decoy", KMER, tool_version(salmon))
    index = work / "index" / key[:16]
    command = [salmon, "index", "-t", str(transcripts), "-i", str(index), "-k", str(KMER),
               "-p", str(threads), "--ramLimit", str(ram_gb), "--gencode", "--no-version-check"]
    if genome:
        # decoy-aware index: genome sequences follow the transcripts and are listed as decoys
        gentrome, decoys = work / "index" / f"{key[:16]}.gentrome.fa.gz", work / "index" / f"{key[:16]}.decoys.txt"
        marker = work / "steps" / "index.json"
        if not (marker.is_file() and json.loads(marker.read_text())["key"] == key and index.exists()):
            gentrome.parent.mkdir(parents=True, exist_ok=True)
            with _open(genome) as handle:
                decoys.write_text("".join(line[1:].split()[0] + "\n" for line in handle if line.startswith(">")))
            with gentrome.open("wb") as out:
                for source in (transcripts, genome):
                    if source.suffix == ".gz":
                        with source.open("rb") as handle:
                            shutil.copyfileobj(handle, out)
                    else:
                        with source.open("rb") as handle, gzip.GzipFile(fileobj=out, mode="wb") as zipped:
                            shutil.copyfileobj(handle, zipped)
        command[command.index("-t") + 1] = str(gentrome)
        command += ["-d", str(decoys)]
    steps.run("index", key, [index], [command])
    if genome:
        gentrome.unlink(missing_ok=True)
    return index


def quantify(steps: Steps, work: Path, fastp: str, salmon: str, index: Path, name: str,
             runs: list[tuple[Path, Path | None]], threads: int) -> dict:
    paired = runs[0][1] is not None
    trimmed, qc = work / "trimmed" / name, work / "fastp" / name
    out = work / "quant" / name
    trimmed.mkdir(parents=True, exist_ok=True)
    qc.mkdir(parents=True, exist_ok=True)
    commands, reads1, reads2, reports = [], [], [], []
    for number, (read1, read2) in enumerate(runs, start=1):
        clean1, clean2 = trimmed / f"run{number}_1.fq.gz", trimmed / f"run{number}_2.fq.gz"
        report = qc / f"run{number}.json"
        command = [fastp, "-i", str(read1), "-o", str(clean1), "-j", str(report),
                   "-h", str(qc / f"run{number}.html"), "-w", str(min(threads, 8))]
        if paired:
            command += ["-I", str(read2), "-O", str(clean2), "--detect_adapter_for_pe"]
            reads2.append(str(clean2))
        commands.append(command)
        reads1.append(str(clean1))
        reports.append(report)
    reads = ["-1", *reads1, "-2", *reads2] if paired else ["-r", *reads1]
    commands.append([salmon, "quant", "-i", str(index), "-l", "A", *reads, "-p", str(threads),
                     "--gcBias", "--seqBias", "-o", str(out)])
    inputs = [p for pair in runs for p in pair if p is not None]
    key = signature(*inputs, index.name, tool_version(fastp), tool_version(salmon), "gcBias,seqBias")
    steps.run(f"quant_{name}", key, [out / "quant.sf", out / "aux_info" / "meta_info.json", *reports], commands)
    shutil.rmtree(trimmed, ignore_errors=True)  # trimmed reads are only an intermediate

    totals = {"raw": 0, "clean": 0, "bases": 0, "q30": 0.0, "adapter": 0}
    for report in reports:
        data = json.loads(report.read_text())
        before, after = data["summary"]["before_filtering"], data["summary"]["after_filtering"]
        totals["raw"] += before["total_reads"]
        totals["clean"] += after["total_reads"]
        totals["bases"] += after["total_bases"]
        totals["q30"] += after["q30_bases"]
        totals["adapter"] += data.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0)
    meta = json.loads((out / "aux_info" / "meta_info.json").read_text())
    formats = out / "lib_format_counts.json"
    library = json.loads(formats.read_text()) if formats.is_file() else {}
    return {
        "sample": name, "layout": "paired" if paired else "single", "runs": len(runs),
        "raw_reads": totals["raw"], "clean_reads": totals["clean"],
        "q30_rate": round(totals["q30"] / totals["bases"], 4) if totals["bases"] else 0.0,
        "adapter_trimmed_reads": totals["adapter"],
        "fragments": meta.get("num_processed"), "mapped": meta.get("num_mapped"),
        "mapping_rate_percent": round(float(meta.get("percent_mapped", 0.0)), 2),
        "decoy_fragments": meta.get("num_decoy_fragments"),
        "library_type": library.get("expected_format") or ",".join(meta.get("library_types", [])),
    }


def write_tx2gene(gtf: Path, out: Path) -> int:
    seen: dict[str, tuple[str, str]] = {}
    attribute = re.compile(r'(\w+) "([^"]*)"')
    with _open(gtf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2] not in ("transcript", "exon"):
                continue
            values = dict(attribute.findall(fields[8]))
            tx, gene = values.get("transcript_id"), values.get("gene_id")
            if tx and gene and tx not in seen:
                seen[tx] = (gene, values.get("gene_name") or gene)
    if not seen:
        fail(f"注释文件里没有 transcript_id / gene_id：{gtf.name}")
    out.write_text("transcript_id\tgene_id\tgene_name\n"
                   + "".join(f"{tx}\t{g}\t{n}\n" for tx, (g, n) in seen.items()))
    return len(seen)


def _write_tsv(path: Path, rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_upstream(*, fastq_dir: str, sheet: str, work: str | Path, reference_dir: str | None = None,
                 transcripts: str | None = None, genome: str | None = None, gtf: str | None = None,
                 decoy: bool = True, threads: int = 8, ram_gb: int = 8, align: bool = False,
                 star_index: str | None = None, star_sparse: int = 2, star_ram_gb: int = 12,
                 design: dict | None = None, organism: str = "mouse") -> tuple[Path, Path, Path]:
    """Run the FASTQ steps; return (gene count matrix, per-sample sheet, directory of package files)."""
    work = Path(work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    directory = Path(reference_dir) if reference_dir else None
    if directory is not None and not directory.is_dir():
        fail(f"参考目录不存在：{reference_dir}")
    if not Path(fastq_dir).is_dir():
        fail(f"FASTQ 目录不存在：{fastq_dir}")
    if not Path(sheet).is_file():
        fail(f"找不到样本表：{sheet}")
    tx = find_reference(directory, transcripts, r"transcript(s|ome)?\.(fa|fasta)(\.gz)?$", "转录本序列", True)
    annotation = find_reference(directory, gtf, r"\.gtf(\.gz)?$", "基因注释（GTF）", True)
    decoy_genome = find_reference(directory, genome, r"genome\.(fa|fasta)(\.gz)?$", "基因组", False) if decoy else None
    samples = read_samples(Path(sheet), Path(fastq_dir).resolve())
    per_sample = write_sample_sheet(Path(sheet), work / "samplesheet.samples.csv")
    salmon, fastp, rscript = find_tool("salmon"), find_tool("fastp"), find_tool("Rscript")

    steps = Steps(work)
    index = build_index(steps, work, salmon, tx, decoy_genome, threads, ram_gb)
    qc_rows = [quantify(steps, work, fastp, salmon, index, name, runs, threads)
               for name, runs in samples.items()]
    low = [r["sample"] for r in qc_rows if r["mapping_rate_percent"] < 50]

    genes = work / "genes"
    genes.mkdir(exist_ok=True)
    write_tx2gene(annotation, genes / "tx2gene.tsv")
    (genes / "samples.tsv").write_text(
        "sample\tquant\n" + "".join(f"{n}\t{work / 'quant' / n / 'quant.sf'}\n" for n in samples))
    library = os.environ.get("OMICSFLOW_R_LIB") or str((ROOT / ".cache").resolve().parent / "Rlibrary")
    counts = genes / "salmon.merged.gene_counts_length_scaled.tsv"
    key = signature(genes / "tx2gene.tsv", *[work / "quant" / n / "quant.sf" for n in samples])
    steps.run("genes", key, [counts, genes / "summary.json"],
              [[rscript, "--vanilla", str(ROOT / "scripts" / "bulkrna" / "tximport_genes.R"),
                str(genes / "samples.tsv"), str(genes / "tx2gene.tsv"), str(genes), library]])

    package = work / "package_files"
    shutil.rmtree(package, ignore_errors=True)
    (package / "0.SupFile" / "upstream").mkdir(parents=True)
    shutil.copy2(sheet, package / "0.SupFile" / "upstream" / f"samplesheet_fastq{Path(sheet).suffix}")
    _write_tsv(package / "1.QC" / "reads" / "reads_qc.tsv",
               [{k: r[k] for k in ("sample", "layout", "runs", "raw_reads", "clean_reads", "q30_rate",
                                   "adapter_trimmed_reads")} for r in qc_rows])
    _write_tsv(package / "2.Mapping" / "salmon" / "mapping_summary.tsv",
               [{k: r[k] for k in ("sample", "fragments", "mapped", "mapping_rate_percent", "decoy_fragments",
                                   "library_type")} for r in qc_rows])
    shutil.copy2(genes / "gene_tpm.tsv", package / "2.Mapping" / "salmon" / "gene_tpm.tsv")
    _write_tsv(package / "0.SupFile" / "upstream" / "steps.tsv",
               [{k: r[k] for k in ("step", "seconds", "peak_rss_mb")} for r in steps.records])
    summary = json.loads((genes / "summary.json").read_text())
    (package / "0.SupFile" / "upstream" / "parameters.json").write_text(json.dumps({
        "salmon": tool_version(salmon), "fastp": tool_version(fastp), "tximport": summary["tximport"],
        "kmer": KMER, "threads": threads, "index_ram_limit_gb": ram_gb, "decoy_aware": decoy_genome is not None,
        "quant_options": "-l A --gcBias --seqBias",
        "gene_summary": "tximport countsFromAbundance=lengthScaledTPM",
        "reference": [{"file": p.name, "bytes": p.stat().st_size}
                      for p in (tx, decoy_genome, annotation) if p is not None],
        "transcripts_quantified": summary["transcripts"],
        "transcripts_without_gene": summary["transcripts_without_gene"],
        "genes": summary["genes"], "samples_below_50_percent_mapping": low,
    }, ensure_ascii=False, indent=2) + "\n")
    from .readqc import write_read_qc
    sheet_rows = read_table(per_sample)
    design_cols = [c for c in sheet_rows[0] if c != "sample"]
    group_col = (design or {}).get("group_column") or (design_cols[0] if design_cols else None)
    write_read_qc(package, work, samples, {str(r["sample"]): str(r[group_col]) for r in sheet_rows} if group_col else None)
    if align:
        from .alignment import run_alignment
        genome_file = find_reference(directory, genome, r"genome\.(fa|fasta)(\.gz)?$", "基因组", True)
        run_alignment(work=work, package=package, samples=samples, qc_rows=qc_rows, per_sample=per_sample,
                      genome=genome_file, gtf=annotation, fastp=fastp, design=design or {}, organism=organism,
                      threads=threads, ram_gb=star_ram_gb, sparse=star_sparse,
                      prebuilt_index=Path(star_index).resolve() if star_index else None)
    return counts, per_sample, package
