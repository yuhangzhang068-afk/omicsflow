"""O19 scale run: `omicsflow demo` steps 2-8 on a full-gene count matrix.

The step order, the called functions and the printed line format are the same as
``omicsflow.demo.cmd_demo``; only the inputs differ (no bundled demo data). Step 1 replaces
the bundled-data check with a sha256 check of the downloaded files.

Usage:
    .venv/bin/python scripts/scale_run.py --out .cache/o19/scale
"""

from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import time
from pathlib import Path

from omicsflow.claims_pack import build_pack
from omicsflow.crosscheck import CrosscheckError, find_crosscheck, write_run_record
from omicsflow.crosscheck import run as run_crosscheck
from omicsflow.deliver import deliver, format_tree
from omicsflow.engine_pydeseq2 import run_differential
from omicsflow.enrichment import run_enrichment
from omicsflow.inputs import Design, cmd_init, prepare_inputs
from omicsflow.report import render_report

STEPS = 8


def _step(index: int, name: str, seconds: float, detail: str = "") -> None:
    suffix = f"；{detail}" if detail else ""
    print(f"[{index}/{STEPS}] {name} … 完成（耗时 {seconds:.2f} 秒）{suffix}", flush=True)


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--counts", default=".cache/o19/data/rnaseq_featurecounts_merged_gene_counts.tsv")
    parser.add_argument("--samplesheet", default=".cache/o19/inputs/samplesheet.csv")
    parser.add_argument("--gmt", default="omicsflow/datasets/demo/mh.all.v2022.1.Mm.symbols.gmt")
    parser.add_argument("--out", default=".cache/o19/scale")
    parser.add_argument("--timings", default=".cache/o19/scale_timings.json")
    parser.add_argument("--covariates", nargs="*", default=[],
                        help="写进 design.yaml 的 covariates（列名必须在样本表里）；不给就是不加协变量")
    args = parser.parse_args()

    counts = Path(args.counts)
    samplesheet = Path(args.samplesheet)
    gmt = Path(args.gmt)
    out = Path(args.out)
    work = out.with_name(out.name + ".work")
    work.mkdir(parents=True, exist_ok=True)
    started = time.time()
    timings: dict[str, float] = {}

    # 1 ---------------------------------------------------------------
    step = time.time()
    for path in (counts, samplesheet, gmt):
        if not path.is_file():
            raise SystemExit(f"缺少输入文件：{path}")
    _step(1, "输入数据", time.time() - step,
          f"counts sha256 {_sha256(counts)[:12]}…，samplesheet sha256 {_sha256(samplesheet)[:12]}…，"
          f"gmt sha256 {_sha256(gmt)[:12]}…")
    timings["inputs"] = round(time.time() - step, 2)

    # 2 ---------------------------------------------------------------
    step = time.time()
    design_path = work / "design.yaml"
    with contextlib.redirect_stdout(io.StringIO()):
        cmd_init(argparse.Namespace(samplesheet=str(samplesheet), out=str(design_path), yes=True))
    design = Design.from_yaml(design_path)
    if args.covariates:
        design.covariates = list(args.covariates)
    design.project = out.name
    design.write_yaml(design_path)
    summary = prepare_inputs(design, samplesheet, work / "inputs", design_path=design_path)
    covariates = f"；协变量 {', '.join(design.all_covariates)}" if design.all_covariates else ""
    _step(2, "实验设计", time.time() - step,
          f"{summary['samples']} 个样本，{len(design.contrasts)} 个对比"
          f"（{design.contrasts[0].target} vs {design.contrasts[0].reference}）{covariates}")
    timings["design"] = round(time.time() - step, 2)

    # 3 ---------------------------------------------------------------
    step = time.time()
    engine = run_differential(counts, work / "inputs" / "observations.tsv",
                              work / "inputs" / "contrasts.yaml", work / "differential")
    significant = sum(c["n_significant"] for c in engine["contrasts"])
    _step(3, "差异分析", time.time() - step,
          f"{engine['engine']} {engine['engine_version']}，{engine['n_genes']} 个基因，"
          f"显著 {significant} 个（padj < {engine['alpha']}）")
    timings["differential"] = round(time.time() - step, 2)

    # 4 ---------------------------------------------------------------
    step = time.time()
    enrichment = run_enrichment(work / "differential", gmt, work / "enrichment")
    tested = sum(c["n_gene_sets_tested"] for c in enrichment["contrasts"])
    enriched = sum(c["n_significant"] for c in enrichment["contrasts"])
    _step(4, "基因集富集", time.time() - step,
          f"检验 {tested} 个基因集，FDR < {enrichment['parameters']['fdr_threshold']} 的 {enriched} 个")
    timings["enrichment"] = round(time.time() - step, 2)

    # 5 ---------------------------------------------------------------
    step = time.time()
    meta = deliver(out, differential=work / "differential", enrichment=work / "enrichment",
                   inputs=work / "inputs", project=out.name)
    files = sum(meta["files"].values())
    _step(5, "交付目录", time.time() - step, f"{out}，共 {files} 个文件")
    timings["deliver"] = round(time.time() - step, 2)

    # 6 ---------------------------------------------------------------
    step = time.time()
    report = render_report(out)
    _step(6, "中文报告", time.time() - step,
          f"{report.relative_to(out)}（{report.stat().st_size / 1024:.1f} KB）")
    timings["report"] = round(time.time() - step, 2)

    # 7 ---------------------------------------------------------------
    step = time.time()
    print()
    print(format_tree(out))
    print()
    _step(7, "目录树与校验", time.time() - step, "每级 readme.txt 含逐文件 sha256")
    timings["tree"] = round(time.time() - step, 2)

    # 8 ---------------------------------------------------------------
    step = time.time()
    pack = build_pack(out)
    root = find_crosscheck()
    record = {"claims": pack["claims"], "sentences": pack["sentences"]}
    if root is None:
        record.update({"ran": False, "reason": "未检测到 crosscheck（环境变量 CROSSCHECK_DIR "
                                               "或 .cache/vendor/agent-crosscheck）"})
        write_run_record(out, record)
        render_report(out)
        print(f"[{STEPS}/{STEPS}] 数值核对 … 未检测到 crosscheck，跳过（可选步骤）", flush=True)
    else:
        try:
            result = run_crosscheck(pack["pack"], root)
        except CrosscheckError as exc:
            record.update({"ran": False, "reason": f"crosscheck 运行失败：{exc}"})
            write_run_record(out, record)
            render_report(out)
            print(f"[{STEPS}/{STEPS}] 数值核对 … crosscheck 运行失败，"
                  f"已记录在 0.SupFile/crosscheck_run.json（可选步骤）", flush=True)
        else:
            record.update({"ran": True, **result})
            write_run_record(out, record)
            render_report(out)
            summary = result["verify"]["summary"]
            _step(8, "数值核对", time.time() - step,
                  f"{summary['verified']}/{summary['total']} VERIFIED，{summary['refuted']} REFUTED，"
                  f"{summary['unverifiable']} UNVERIFIABLE，{summary['invalid']} INVALID；"
                  f"启发式基线 {result['heuristic']['findings']} 条发现；报告已重新渲染")
    timings["crosscheck"] = round(time.time() - step, 2)
    timings["total"] = round(time.time() - started, 2)
    timings["report_bytes_after_crosscheck"] = report.stat().st_size
    Path(args.timings).write_text(json.dumps(timings, ensure_ascii=False, indent=2) + "\n",
                                   encoding="utf-8")
    print(f"\n总耗时 {time.time() - started:.2f} 秒；中间产物在 {work}")
    print(f"打开报告：{report}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
