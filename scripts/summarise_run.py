#!/usr/bin/env python3
"""Summarise one nf-core run directory: wall time, per-process time and peak memory, image footprint.

Reads only files inside <run_dir> (timing.tsv, trace.txt, mem_samples.tsv, images_*.tsv,
docker_df_after.txt, nextflow_stdout.log).

usage: summarise_run.py <run_dir>
"""
import collections
import csv
import re
import sys
from pathlib import Path

DUR = re.compile(r"(\d+(?:\.\d+)?)\s*(ms|d|h|m|s)")
UNIT = {"ms": 0.001, "s": 1, "m": 60, "h": 3600, "d": 86400}
SIZE = re.compile(r"(\d+(?:\.\d+)?)\s*([KMGT]?B)?")
SCALE = {"B": 1, "KB": 1e3, "MB": 1e6, "GB": 1e9, "TB": 1e12, None: 1}


def dur_s(text):
    if not text or text.strip() in ("-", ""):
        return None
    return sum(float(v) * UNIT[u] for v, u in DUR.findall(text))


def bytes_(text):
    if not text or text.strip() in ("-", ""):
        return None
    m = SIZE.match(text.strip())
    return float(m.group(1)) * SCALE[m.group(2)] if m else None


def fmt_dur(s):
    if s is None:
        return "-"
    s = int(s)
    return f"{s // 60}m{s % 60:02d}s" if s >= 60 else f"{s}s"


def fmt_gb(b):
    return "-" if b is None else f"{b / 1e9:.2f} GB"


def main(run):
    run = Path(run)
    timing = dict(line.rstrip("\n").split("\t", 1) for line in (run / "timing.tsv").read_text().splitlines())
    print(f"== {timing.get('label')} | {timing.get('pipeline')} {timing.get('revision')} | profiles {timing.get('profiles')}")
    print(f"exit_code={timing.get('exit_code')}  wall={fmt_dur(int(timing.get('wall_seconds', 0)))}  "
          f"started {timing.get('started')}  finished {timing.get('finished')}")

    per = collections.OrderedDict()
    if (run / "trace.txt").exists() and (run / "trace.txt").stat().st_size > 0:
        with open(run / "trace.txt", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                # Older trace layouts have no `process` column; derive it from the full task name.
                proc = row.get("process") or row["name"].split(" (")[0].rsplit(":", 1)[-1]
                p = per.setdefault(proc, {"n": 0, "failed": 0, "realtime": 0.0, "maxdur": 0.0,
                                          "max_rss": 0.0, "max_vmem": 0.0, "containers": set()})
                p["n"] += 1
                p["failed"] += row.get("status") not in ("COMPLETED", "CACHED")
                rt = dur_s(row.get("realtime")) or 0.0
                p["realtime"] += rt
                p["maxdur"] = max(p["maxdur"], dur_s(row.get("duration")) or 0.0)
                p["max_rss"] = max(p["max_rss"], bytes_(row.get("peak_rss")) or 0.0)
                p["max_vmem"] = max(p["max_vmem"], bytes_(row.get("peak_vmem")) or 0.0)
                if row.get("container"):
                    p["containers"].add(row["container"])
    total = sum(p["n"] for p in per.values())
    failed = sum(p["failed"] for p in per.values())
    print(f"tasks={total} failed={failed} processes={len(per)}")
    if per:
        w = max(len(name) for name in per)
        print(f"   {'process':{w}s} {'n':>3s} {'sum_realtime':>12s} {'max_duration':>12s} {'peak_rss':>9s} {'peak_vmem':>9s}")
        for name, p in sorted(per.items(), key=lambda kv: -kv[1]["max_rss"]):
            print(f"   {name:{w}s} {p['n']:>3d} {fmt_dur(p['realtime']):>12s} {fmt_dur(p['maxdur']):>12s} "
                  f"{fmt_gb(p['max_rss']):>9s} {fmt_gb(p['max_vmem']):>9s}")
        print(f"max task peak_rss over all processes: {fmt_gb(max(p['max_rss'] for p in per.values()))}")
        print(f"sum of all task realtime (sequential equivalent): {fmt_dur(sum(p['realtime'] for p in per.values()))}")

    vm, cont = [], collections.defaultdict(float)
    if (run / "mem_samples.tsv").exists():
        for line in (run / "mem_samples.tsv").read_text().splitlines():
            if "|container|" in line:
                f = line.split("|")
                m = re.match(r"([\d.]+)\s*([KMGT]?i?B)", f[3])
                if m:
                    mult = {"B": 1, "KiB": 1024, "MiB": 1024 ** 2, "GiB": 1024 ** 3, "TiB": 1024 ** 4}[m.group(2)]
                    cont[f[2]] = max(cont[f[2]], float(m.group(1)) * mult)
                continue
            f = line.split("\t")
            if len(f) >= 4 and f[1] == "vm":
                vm.append(float(f[3]))
    if vm:
        print(f"VM memory used: max {max(vm):.0f} MiB of ~7922 MiB over {len(vm)} samples")
    for name, used in sorted(cont.items(), key=lambda kv: -kv[1])[:6]:
        print(f"   container sample max: {name[:40]:40s} {used / 1e9:.2f} GB")

    def load(name):
        path = run / name
        return {l.split("\t")[0]: l.rstrip("\n").split("\t") for l in path.read_text().splitlines() if l} if path.exists() else {}
    before_ids = {l.split("\t")[0] for l in (run / "images_before.tsv").read_text().splitlines() if l} if (run / "images_before.tsv").exists() else set()
    detail = [l.rstrip("\n").split("\t") for l in (run / "images_after_detail.tsv").read_text().splitlines() if l] if (run / "images_after_detail.tsv").exists() else []
    after_n = sum(1 for l in (run / "images_after.tsv").read_text().splitlines() if l) if (run / "images_after.tsv").exists() else 0
    new = [v for v in detail if v[-1] not in before_ids]      # arch, size, repo, tag, id
    by_arch = collections.Counter(v[0] for v in new)
    print(f"images: before={len(before_ids)} after={after_n} added_by_this_run={len(new)} by_arch={dict(by_arch)} "
          f"added_disk≈{sum(bytes_(v[1]) or 0 for v in new) / 1e9:.1f} GB")
    for v in sorted(new, key=lambda v: -(bytes_(v[1]) or 0))[:12]:
        print(f"   {v[0]:6s} {v[1]:>8s}  {v[2]}:{v[3]}"[:170])
    for name in ("docker_df_after.txt",):
        if (run / name).exists():
            print((run / name).read_text().strip())
    log = run / "nextflow_stdout.log"
    if log.exists():
        errs = [l for l in log.read_text(errors="replace").splitlines() if "ERROR" in l or "Command error" in l]
        if errs:
            print(f"--- {len(errs)} ERROR lines in nextflow_stdout.log; first 12:")
            for l in errs[:12]:
                print("   " + l[:200])


if __name__ == "__main__":
    main(sys.argv[1])
