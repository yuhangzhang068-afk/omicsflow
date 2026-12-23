"""Orchestration for the bulk + single-cell joint-analysis modality (CLI: ``omicsflow joint``).

Stages (built and verified step by step):
  raw          -> 01.RawData provenance, download script and SHA-256 manifest
  deconvolution -> 02.Deconvolution (MuSiC + BisqueRNA)
  knowntruth   -> 03.KnownTruth (synthetic pseudo-bulk recovery)
  mapping      -> 04.BulkCellMapping (decoupleR)
  pseudobulk   -> 05.PseudobulkDE (muscat)
  deliver      -> figures/, 98.SupFile/crosscheck pack, 99.Report/, 00.ReadMe.html,
                  result_tree.html, delivery.json, MD5.txt (requires J1/J2 outputs)
"""

from __future__ import annotations

import argparse
from pathlib import Path

from .common import DEFAULT_NAME, MODALITY, JointError, write_json
from .delivery import make_dirs
from .deconvolution import run_deconvolution
from .mapping import run_mapping
from .package import run_deliver
from .pseudobulk import run_pseudobulk
from .rawdata import prepare_rawdata


def run_joint(raw_dir: str, out: str, *, stage: str = "all", name: str | None = None,
              seed: int = 123, work_dir: str | None = None, reference: str = "Normal") -> dict:
    out_root = Path(out).resolve()
    out_root.mkdir(parents=True, exist_ok=True)
    name = name or DEFAULT_NAME
    make_dirs(out_root)
    work = Path(work_dir).resolve() if work_dir else out_root.parent / (out_root.name + "_work")
    result: dict = {"modality": MODALITY, "name": name, "stage": stage, "out": out_root.name}
    if stage in ("raw", "all"):
        result["rawdata"] = prepare_rawdata(Path(raw_dir), out_root)
    if stage == "raw":
        return result
    if stage in ("deconvolution", "knowntruth", "all"):
        result["deconvolution"] = run_deconvolution(Path(raw_dir), out_root, work,
                                                    seed=seed, reference=reference)
    if stage in ("deconvolution", "knowntruth"):
        return result
    if stage in ("mapping", "pseudobulk", "all"):
        result["mapping"] = run_mapping(Path(raw_dir), out_root, work, reference=reference)
    if stage == "mapping":
        return result
    if stage in ("pseudobulk", "deliver", "all"):
        if stage != "deliver":
            result["pseudobulk"] = run_pseudobulk(Path(raw_dir), out_root, work, reference=reference)
    if stage == "pseudobulk":
        return result
    if stage in ("deliver", "all"):
        result["deliver"] = run_deliver(out_root, name=name)
    return result


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(prog="omicsflow joint",
                                 description="bulk + 单细胞联合分析：去卷积、known-truth、marker 映射、pseudo-bulk 差异与交付包")
    ap.add_argument("--raw-dir", required=True, help="原始数据目录（E-MTAB-5061 三件套 + GSE50244bulkeset.rds）")
    ap.add_argument("--out", required=True, help="交付包输出目录")
    ap.add_argument("--name", default=None, help=f"项目名（默认 {DEFAULT_NAME}）")
    ap.add_argument("--stage", default="all",
                    choices=["raw", "deconvolution", "knowntruth", "mapping", "pseudobulk", "deliver", "all"],
                    help="只运行指定阶段（默认 all，一条命令出完整交付包）")
    ap.add_argument("--seed", type=int, default=123, help="随机种子（默认 123）")
    ap.add_argument("--work-dir", default=None, help="中间工作目录（默认 <out>_work，不进入交付包）")
    ap.add_argument("--reference", default="Normal", choices=["Normal", "T2D"],
                    help="比较方向的参照组（默认 Normal，即 T2D − Normal）")
    return ap


def cmd_joint(args) -> int:
    res = run_joint(args.raw_dir, args.out, stage=args.stage, name=args.name, seed=args.seed,
                    work_dir=getattr(args, "work_dir", None),
                    reference=getattr(args, "reference", "Normal"))
    if args.stage not in ("deliver", "all"):
        write_json(Path(args.out) / "joint_stage.json", res)
    print(f"joint {args.stage} OK -> {args.out}")
    return 0


def main(argv: list[str] | None = None) -> int:
    return cmd_joint(build_parser().parse_args(argv))
