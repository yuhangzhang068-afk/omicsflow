#!/usr/bin/env python3
"""Download public bulk RNA-seq inputs: segmented, resumable and verified.

    fetch_public.py urls <outdir> <MD5SUMS-url> <url>...          files with published md5
    fetch_public.py sra <PRJNA> <outdir> [--samples GSM...]        runs as FASTQ

``sra`` lists the runs of a project at ENA, downloads each run object from NCBI's public
S3 mirror, checks the md5 published by NCBI, converts it with sra-tools and requires the
FASTQ read count to equal the read count ENA reports for the run. Re-running continues
from the finished segments and files.
"""

from __future__ import annotations

import argparse
import concurrent.futures as cf
import csv
import gzip
import hashlib
import io
import json
import shutil
import subprocess
from pathlib import Path

ENA = ("https://www.ebi.ac.uk/ena/portal/api/filereport?accession={}&result=read_run&format=tsv"
       "&fields=run_accession,sample_alias,sample_title,library_layout,fastq_bytes,fastq_md5,fastq_ftp,read_count")
SDL = "https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc={}&accept-alternate-locations=yes"
SEGMENT = 16 * 1024 * 1024
CURL = ["curl", "-fsSL", "--retry", "20", "--retry-all-errors", "--retry-delay", "3",
        "--speed-limit", "2000", "--speed-time", "60"]


def text_of(url: str) -> str:
    return subprocess.run([*CURL, "--max-time", "300", url], check=True, capture_output=True, text=True).stdout


def size_of(url: str) -> int:
    headers = subprocess.run([*CURL, "-I", url], check=True, capture_output=True, text=True).stdout
    values = [line.split(":", 1)[1] for line in headers.splitlines() if line.lower().startswith("content-length:")]
    return int(values[-1])


def md5_of(path: Path) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 22), b""):
            digest.update(block)
    return digest.hexdigest()


def segment(url: str, part: Path, first: int, last: int) -> None:
    wanted = last - first + 1
    for _ in range(30):
        have = part.stat().st_size if part.exists() else 0
        if have == wanted:
            return
        if have > wanted:
            part.unlink()
            have = 0
        with part.open("ab") as handle:  # append, so an interrupted segment resumes inside itself
            # -s: a dropped connection is expected here and retried; a segment that never completes raises
            subprocess.run(["curl", "-fL", "--speed-limit", "2000", "--speed-time", "60",
                            "-s", *(["-S"] if _ == 29 else []), "-r", f"{first + have}-{last}", url], stdout=handle)
    raise RuntimeError(f"segment {part.name} of {url} stayed incomplete")


def fetch(url: str, dest: Path, md5: str, pool: cf.Executor, size: int | None = None) -> None:
    mark = dest.with_name(dest.name + ".md5ok")
    if dest.is_file() and mark.is_file() and mark.read_text().strip() == md5:
        return
    size = size or size_of(url)
    parts = dest.with_name(dest.name + ".parts")
    parts.mkdir(parents=True, exist_ok=True)
    jobs = [pool.submit(segment, url, parts / f"{i:05d}", start, min(start + SEGMENT, size) - 1)
            for i, start in enumerate(range(0, size, SEGMENT))]
    for job in jobs:
        job.result()
    with dest.open("wb") as out:
        for part in sorted(parts.iterdir()):
            with part.open("rb") as handle:
                shutil.copyfileobj(handle, out)
    shutil.rmtree(parts)
    got = md5_of(dest)
    if got != md5:
        dest.unlink()
        raise RuntimeError(f"md5 mismatch for {dest.name}: {got} != {md5}")
    mark.write_text(md5 + "\n")
    print(f"ok {dest.name} {size} bytes md5 {md5}", flush=True)


def to_fastq(sra: Path, run: str, paired: bool, expected: int, outdir: Path, dump: str) -> None:
    """Stream the run through compression: sequential I/O only, no uncompressed copy on disk."""
    finals = [outdir / (f"{run}_{n}.fastq.gz") for n in (1, 2)] if paired else [outdir / f"{run}.fastq.gz"]
    record = outdir / f"{run}.verified.json"
    if record.is_file() and all(p.is_file() for p in finals):
        return
    packer = shutil.which("pigz")
    pack = [packer, "-p", "4", "-c"] if packer else ["gzip", "-4", "-c"]
    partials = [final.with_name(final.name + ".part") for final in finals]
    counts = []
    for mate, partial in enumerate(partials, start=1):
        command = [dump, "-Z", str(sra)]
        if paired:  # one pass per mate, keeping the reads whose read index matches
            command = [dump, "-Z", "--skip-technical", "--split-spot", "--defline-seq", "@$ac.$si/$ri",
                       "--defline-qual", "+", str(sra)]
        lines = 0
        with partial.open("wb") as out:
            source = subprocess.Popen(command, stdout=subprocess.PIPE)
            sink = subprocess.Popen(pack, stdin=subprocess.PIPE, stdout=out)
            if paired:
                wanted = f"/{mate}\n".encode()
                while entry := [source.stdout.readline() for _ in range(4)]:
                    if not entry[0]:
                        break
                    if entry[0].endswith(wanted):
                        sink.stdin.write(b"".join(entry))
                        lines += 4
            else:
                for block in iter(lambda: source.stdout.read(1 << 22), b""):
                    lines += block.count(b"\n")
                    sink.stdin.write(block)
            sink.stdin.close()
            if source.wait() or sink.wait():
                raise RuntimeError(f"{run}: conversion failed")
        counts.append(lines // 4)
    if any(count != expected for count in counts):
        raise RuntimeError(f"{run}: {counts} reads after conversion, ENA reports {expected}")
    for partial, final in zip(partials, finals):
        partial.replace(final)
    record.write_text(json.dumps({"run": run, "reads": expected, "files": [p.name for p in finals],
                                  "sra_md5": md5_of(sra)}) + "\n")
    sra.unlink()
    print(f"fastq {run}: {expected} reads, matches ENA", flush=True)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="mode", required=True)
    plain = sub.add_parser("urls")
    plain.add_argument("outdir", type=Path)
    plain.add_argument("md5sums")
    plain.add_argument("urls", nargs="+")
    runs = sub.add_parser("sra")
    runs.add_argument("accession")
    runs.add_argument("outdir", type=Path)
    runs.add_argument("--samples", nargs="*")
    runs.add_argument("--fastq-dump", default=shutil.which("fastq-dump"))
    parser.add_argument("--connections", type=int, default=32)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)

    with cf.ThreadPoolExecutor(args.connections) as pool:
        if args.mode == "urls":
            sums = {}
            for line in text_of(args.md5sums).splitlines():
                digest, _, name = line.partition(" ")
                sums[Path(name.strip().lstrip("*")).name] = digest
            for url in args.urls:
                name = url.rsplit("/", 1)[1]
                fetch(url, args.outdir / name, sums[name], pool)
            print(f"{len(args.urls)}/{len(args.urls)} verified")
            return 0

        if not args.fastq_dump:
            parser.error("fastq-dump not found; pass --fastq-dump")
        text = text_of(ENA.format(args.accession))
        (args.outdir / "ena_runs.tsv").write_text(text)
        rows = list(csv.DictReader(io.StringIO(text), delimiter="\t"))
        if args.samples:
            rows = [r for r in rows if r["sample_alias"] in set(args.samples)]
        with cf.ThreadPoolExecutor(3) as converter:  # convert while the next run downloads
            pending = []
            for row in rows:
                run, paired = row["run_accession"], row["library_layout"] == "PAIRED"
                if (args.outdir / f"{run}.verified.json").is_file():
                    continue
                files = json.loads(text_of(SDL.format(run)))["result"][0]["files"]
                item = next(f for f in files if f["type"] == "sra" and f["name"] == run)
                url = next(l["link"] for l in item["locations"] if "link" in l)
                sra = args.outdir / "sra" / f"{run}.sra"
                sra.parent.mkdir(exist_ok=True)
                fetch(url, sra, item["md5"], pool, int(item["size"]))
                pending.append(converter.submit(to_fastq, sra, run, paired, int(row["read_count"]),
                                                args.outdir, args.fastq_dump))
            for job in pending:
                job.result()
    done = sum((args.outdir / f"{r['run_accession']}.verified.json").is_file() for r in rows)
    print(f"{done}/{len(rows)} verified")
    return 0 if done == len(rows) else 1


if __name__ == "__main__":
    raise SystemExit(main())
