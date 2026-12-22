"""``omicsflow demo``: one command from the bundled demo data to a finished delivery package.

Steps (one line each on the terminal):

    [1/8] 演示数据   verify the four bundled files against demo_registry.json, download if needed
    [2/8] 实验设计   init --yes + prepare -> design.yaml / observations.tsv / contrasts.yaml
    [3/8] 差异分析   PyDESeq2
    [4/8] 基因集富集 gseapy prerank, offline
    [5/8] 交付目录   numbered package
    [6/8] 中文报告   single-file report.html
    [7/8] 目录树     print the package tree
    [8/8] 数值核对   claims pack + crosscheck verify / heuristic-baseline (optional), report re-rendered

Intermediate outputs go to ``<out>.work`` (a sibling directory) so that the package itself only
contains the seven numbered directories and the two metadata files.
"""

from __future__ import annotations
from .errors import OmicsFlowError, Severity

import argparse
import contextlib
import io
import json
import time
from pathlib import Path

from .claims_pack import build_pack
from .crosscheck import CrosscheckError, find_crosscheck, write_run_record
from .crosscheck import run as run_crosscheck
from .deliver import deliver, format_tree, sha256_file
from .engine_pydeseq2 import run_differential
from .enrichment import run_enrichment
from .inputs import Design, cmd_init, prepare_inputs
from .report import render_report

DATASETS = Path(__file__).resolve().parent / "datasets"
DEMO_DIR = DATASETS / "demo"
REGISTRY = DATASETS / "demo_registry.json"
STEPS = 8


class DemoError(OmicsFlowError, RuntimeError):
    """Raised when a demo step cannot be completed."""

    code = "E_DEMO"
    severity = Severity.RECOVERABLE
    hint = "重跑 omicsflow demo；数据校验失败会重新下载演示数据"


def _step(index: int, name: str, seconds: float, detail: str = "") -> None:
    suffix = f"；{detail}" if detail else ""
    print(f"[{index}/{STEPS}] {name} … 完成（耗时 {seconds:.2f} 秒）{suffix}", flush=True)


def verify_or_fetch_demo_data() -> dict:
    """Check the bundled demo files against the registry; download whatever is missing."""
    registry = json.loads(REGISTRY.read_text(encoding="utf-8"))
    broken = []
    for name, meta in registry["files"].items():
        path = DEMO_DIR / name
        if not path.is_file() or sha256_file(path) != meta["sha256"]:
            broken.append(name)
    if broken:
        from .datasets import fetch_demo_data

        print(f"      演示数据缺失或校验不符（{', '.join(broken)}），重新下载 …", flush=True)
        fetch_demo_data.main(DEMO_DIR)
        still_broken = [name for name, meta in registry["files"].items()
                        if not (DEMO_DIR / name).is_file() or sha256_file(DEMO_DIR / name) != meta["sha256"]]
        if still_broken:
            raise DemoError(f"下载后校验仍不符：{', '.join(still_broken)}")
    return registry


def cmd_demo(args) -> int:
    if getattr(args, "engine", "pydeseq2") != "pydeseq2":
        print("[demo] 引擎 da 需要 Docker，本轮未启用（见 docs/ROADMAP.md）；请用默认的 pydeseq2。")
        return 2

    out = Path(args.out)
    work = Path(args.work) if getattr(args, "work", None) else out.with_name(out.name + ".work")
    work.mkdir(parents=True, exist_ok=True)
    started = time.time()

    # 1 ---------------------------------------------------------------
    step = time.time()
    registry = verify_or_fetch_demo_data()
    samplesheet = DEMO_DIR / "SRP254919.samplesheet.csv"
    counts = DEMO_DIR / "SRP254919.salmon.merged.gene_counts.top1000cov.tsv"
    gmt = DEMO_DIR / "mh.all.v2022.1.Mm.symbols.gmt"
    _step(1, "演示数据", time.time() - step,
          f"{len(registry['files'])} 个文件校验通过（{registry['primary_data']['accession']}）")

    # 2 ---------------------------------------------------------------
    step = time.time()
    design_path = work / "design.yaml"
    # init prints its own summary; the demo keeps one line per step
    with contextlib.redirect_stdout(io.StringIO()):
        cmd_init(argparse.Namespace(samplesheet=str(samplesheet), out=str(design_path), yes=True))
    design = Design.from_yaml(design_path)
    design.project = out.name
    design.write_yaml(design_path)
    summary = prepare_inputs(design, samplesheet, work / "inputs", design_path=design_path)
    from .qc import run_qc

    qc = run_qc(counts, work / "inputs" / "observations.tsv", work / "inputs" / "qc.json",
                sample_column=design.sample_id_column, group_column=design.group_column,
                species="mouse", covariates=design.all_covariates)
    _step(2, "实验设计", time.time() - step,
          f"{summary['samples']} 个样本，{len(design.contrasts)} 个对比"
          f"（{design.contrasts[0].target} vs {design.contrasts[0].reference}）；"
          f"样本级 QC 状态 {qc['status']}（{len(qc['issues'])} 条提示）")

    # 3 ---------------------------------------------------------------
    step = time.time()
    engine = run_differential(counts, work / "inputs" / "observations.tsv",
                              work / "inputs" / "contrasts.yaml", work / "differential")
    significant = sum(c["n_significant"] for c in engine["contrasts"])
    _step(3, "差异分析", time.time() - step,
          f"{engine['engine']} {engine['engine_version']}，{engine['n_genes']} 个基因，"
          f"显著 {significant} 个（padj < {engine['alpha']}）")

    # 4 ---------------------------------------------------------------
    step = time.time()
    enrichment = run_enrichment(work / "differential", gmt, work / "enrichment")
    tested = sum(c["n_gene_sets_tested"] for c in enrichment["contrasts"])
    enriched = sum(c["n_significant"] for c in enrichment["contrasts"])
    _step(4, "基因集富集", time.time() - step,
          f"检验 {tested} 个基因集，FDR < {enrichment['parameters']['fdr_threshold']} 的 {enriched} 个")

    # 5 ---------------------------------------------------------------
    step = time.time()
    meta = deliver(out, differential=work / "differential", enrichment=work / "enrichment",
                   inputs=work / "inputs", project=out.name)
    files = sum(meta["files"].values())
    _step(5, "交付目录", time.time() - step, f"{out}，共 {files} 个文件")

    # 6 ---------------------------------------------------------------
    step = time.time()
    report = render_report(out, lang="both")
    _step(6, "中文报告", time.time() - step, f"{report.relative_to(out)}（{report.stat().st_size / 1024:.1f} KB）")

    # 7 ---------------------------------------------------------------
    step = time.time()
    print()
    print(format_tree(out))
    print()
    _step(7, "目录树与校验", time.time() - step, "每级 readme.txt 含逐文件 sha256")

    # 8 ---------------------------------------------------------------
    step = time.time()
    pack = build_pack(out)
    root = find_crosscheck()
    record = {"claims": pack["claims"], "sentences": pack["sentences"]}
    if root is None:
        record.update({"ran": False, "reason": "未检测到 crosscheck（环境变量 CROSSCHECK_DIR "
                                               "或 .cache/vendor/agent-crosscheck）"})
        write_run_record(out, record)
        render_report(out, lang="both")
        print(f"[{STEPS}/{STEPS}] 数值核对 … 未检测到 crosscheck，跳过（可选步骤）", flush=True)
    else:
        try:
            result = run_crosscheck(pack["pack"], root)
        except CrosscheckError as exc:
            record.update({"ran": False, "reason": f"crosscheck 运行失败：{exc}"})
            write_run_record(out, record)
            render_report(out, lang="both")
            print(f"[{STEPS}/{STEPS}] 数值核对 … crosscheck 运行失败，"
                  f"已记录在 0.SupFile/crosscheck_run.json（可选步骤）", flush=True)
        else:
            record.update({"ran": True, **result})
            write_run_record(out, record)
            render_report(out, lang="both")
            summary = result["verify"]["summary"]
            _step(8, "数值核对", time.time() - step,
                  f"{summary['verified']}/{summary['total']} VERIFIED，{summary['refuted']} REFUTED，"
                  f"{summary['unverifiable']} UNVERIFIABLE，{summary['invalid']} INVALID；"
                  f"启发式基线 {result['heuristic']['findings']} 条发现；报告已重新渲染")
    print(f"\n总耗时 {time.time() - started:.2f} 秒；中间产物在 {work}")
    print(f"打开报告：{report}")
    return 0
