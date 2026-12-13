"""Command line interface.

Only :mod:`argparse` from the standard library is used (no click, no typer). Every
sub-command lives in its own module and is imported lazily, so ``--help`` works even when
an optional dependency of one step is missing.
"""

from __future__ import annotations

import argparse
import importlib

from . import __version__

EPILOG = """\
示例：
  omicsflow demo --out deliverables/demo      # 一条命令跑完整演示
  omicsflow init --samplesheet samplesheet.csv --yes
  omicsflow differential --counts counts.tsv --observations observations.tsv \\
      --contrasts contrasts.yaml --out differential
  omicsflow deliver --differential differential --out deliverables/run1
"""


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="omicsflow",
        description="把 bulk RNA-seq 做成可直接交付的结果包（编号目录 + 每级 readme + 目录树页面 + 中文报告）。",
        epilog=EPILOG,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"omicsflow {__version__}")
    sub = parser.add_subparsers(dest="command", metavar="<子命令>")

    p_init = sub.add_parser("init", help="中文问答生成实验设计 design.yaml（--yes 用默认值）")
    p_init.add_argument("--samplesheet", help="样本表（CSV/TSV），用于校验分组列")
    p_init.add_argument("--out", default="design.yaml", help="输出的 design.yaml 路径")
    p_init.add_argument("--yes", action="store_true", help="不提问，全部用默认值")
    p_init.set_defaults(handler=("inputs", "cmd_init"))

    p_prep = sub.add_parser("prepare", help="design.yaml + 样本表 → observations.tsv + contrasts.yaml")
    p_prep.add_argument("--design", required=True, help="design.yaml 路径")
    p_prep.add_argument("--samplesheet", required=True, help="样本表（CSV/TSV）")
    p_prep.add_argument("--out", required=True, help="输出目录")
    p_prep.set_defaults(handler=("inputs", "cmd_prepare"))

    p_diff = sub.add_parser("differential", help="差异分析（默认引擎 PyDESeq2）")
    p_diff.add_argument("--counts", required=True, help="计数矩阵 TSV（首列基因 ID）")
    p_diff.add_argument("--observations", required=True, help="样本信息表 observations.tsv")
    p_diff.add_argument("--contrasts", required=True, help="对比定义 contrasts.yaml")
    p_diff.add_argument("--out", required=True, help="输出目录")
    p_diff.add_argument("--engine", choices=("pydeseq2", "da"), default="pydeseq2",
                        help="差异分析引擎；da 需要 Docker（门 G2）")
    p_diff.add_argument("--alpha", type=float, default=0.1, help="显著阈值（默认 0.1，与 DESeq2 一致）")
    p_diff.set_defaults(handler=("engine_pydeseq2", "cmd_differential"))

    p_enr = sub.add_parser("enrichment", help="基因集富集（gseapy，本地 GMT，离线）")
    p_enr.add_argument("--differential", required=True, help="差异分析输出目录")
    p_enr.add_argument("--gmt", help="本地 GMT 文件（与 --organism 二选一）")
    p_enr.add_argument("--organism", choices=["mouse", "human"],
                       help="用内置的 MSigDB Hallmark 基因集（与 --gmt 二选一）")
    p_enr.add_argument("--out", required=True, help="输出目录")
    p_enr.add_argument("--min-size", type=int, default=10, help="基因集最小基因数")
    p_enr.add_argument("--max-size", type=int, default=500, help="基因集最大基因数")
    p_enr.add_argument("--permutations", type=int, default=1000, help="置换次数")
    p_enr.add_argument("--seed", type=int, default=123, help="随机种子（保证结果可复现）")
    p_enr.set_defaults(handler=("enrichment", "cmd_enrichment"))

    p_del = sub.add_parser("deliver", help="把引擎输出映射成编号交付目录")
    p_del.add_argument("--differential", help="差异分析输出目录")
    p_del.add_argument("--enrichment", help="富集输出目录")
    p_del.add_argument("--rnaseq", help="nf-core/rnaseq 的输出目录（可选）")
    p_del.add_argument("--inputs", help="输入层目录（含 design.yaml / observations.tsv / contrasts.yaml）")
    p_del.add_argument("--out", required=True, help="交付包目录")
    p_del.add_argument("--project", help="项目名（写进 readme、目录树页面与 delivery.json）")
    p_del.set_defaults(handler=("deliver", "cmd_deliver"))

    p_rep = sub.add_parser("report", help="渲染单文件中文报告 report.html")
    p_rep.add_argument("--package", required=True, help="交付包目录")
    p_rep.add_argument("--out", help="报告路径（默认 <package>/6.Report/report.html）")
    p_rep.set_defaults(handler=("report", "cmd_report"))

    p_demo = sub.add_parser("demo", help="一条命令：数据 → init → 差异 → 富集 → 交付 → 报告")
    p_demo.add_argument("--out", default="deliverables/demo", help="交付包目录")
    p_demo.add_argument("--work", help="中间产物目录（默认 <out>.work）")
    p_demo.add_argument("--engine", choices=("pydeseq2", "da"), default="pydeseq2")
    p_demo.set_defaults(handler=("demo", "cmd_demo"))

    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "command", None):
        parser.print_help()
        return 0

    module_name, func_name = args.handler
    try:
        module = importlib.import_module(f".{module_name}", __package__)
    except ModuleNotFoundError as exc:  # the step is not implemented yet, or a dependency is missing
        print(f"[omicsflow] 子命令 {args.command} 暂不可用：{exc}")
        return 2
    handler = getattr(module, func_name, None)
    if handler is None:
        print(f"[omicsflow] 子命令 {args.command} 尚未实现（{module_name}.{func_name}）")
        return 2
    return int(handler(args) or 0)
