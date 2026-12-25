"""Command line interface.

Only :mod:`argparse` from the standard library is used (no click, no typer). Every
sub-command lives in its own module and is imported lazily, so ``--help`` works even when
an optional dependency of one step is missing.
"""

from __future__ import annotations

import argparse
import importlib
import sys
import traceback

from . import __version__
from .errors import SEVERITY_EXIT_CODES, SEVERITY_LABELS, USAGE_EXIT, OmicsFlowError, Severity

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
    parser.add_argument("--debug", action="store_true", help="出错时打印完整堆栈（默认只打印一行分级错误）")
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
                       help="物种（配合 --gene-set 使用；不给 --gene-set 时用内置 Hallmark）")
    p_enr.add_argument("--gene-set", choices=["hallmark", "go:cc", "go:mf", "go:bp"],
                       help="登记的内置/可下载基因集：hallmark（默认）、go:cc、go:mf、go:bp（需先 genesets fetch）")
    p_enr.add_argument("--out", required=True, help="输出目录")
    p_enr.add_argument("--min-size", type=int, default=10, help="基因集最小基因数")
    p_enr.add_argument("--max-size", type=int, default=500, help="基因集最大基因数")
    p_enr.add_argument("--permutations", type=int, default=1000, help="置换次数")
    p_enr.add_argument("--seed", type=int, default=123, help="随机种子（保证结果可复现）")
    p_enr.set_defaults(handler=("enrichment", "cmd_enrichment"))

    p_del = sub.add_parser("deliver", help="把引擎输出映射成编号交付目录；或给 --matrix+--metadata 一键跑完整下游交付")
    p_del.add_argument("--differential", help="差异分析输出目录")
    p_del.add_argument("--enrichment", help="富集输出目录")
    p_del.add_argument("--rnaseq", help="nf-core/rnaseq 的输出目录（可选）")
    p_del.add_argument("--inputs", help="输入层目录（含 design.yaml / observations.tsv / contrasts.yaml）")
    p_del.add_argument("--out", required=True, help="交付包目录")
    p_del.add_argument("--project", help="项目名（写进 readme、目录树页面与 delivery.json）")
    p_del.add_argument("--matrix", help="一键模式：计数矩阵 TSV/CSV（首列基因 ID，其余列为样本）")
    p_del.add_argument("--metadata", help="一键模式：样本表 CSV/TSV，或 GEO 系列号（如 GSE52778）")
    p_del.add_argument("--geo", help="一键模式：从 NCBI GEO 获取表型并作为样本表（如 GSE52778）")
    p_del.add_argument("--group-column", help="一键模式：分组列名（默认自动推断）")
    p_del.add_argument("--reference", help="一键模式：参考水平（默认自动识别 untreated/control 等）")
    p_del.add_argument("--target", help="一键模式：只做该目标水平 vs 参考水平（默认全部非参考水平）")
    p_del.add_argument("--batch-column", help="一键模式：批次或配对列（如供体），作为协变量进入差异模型")
    p_del.add_argument("--contrasts", help="一键模式：contrasts.yaml 路径（覆盖自动展开）")
    p_del.add_argument("--organism", choices=["mouse", "human"], default="mouse", help="一键模式：物种（默认 mouse）")
    p_del.add_argument("--gmt", help="一键模式：用自带的 GMT 基因集做富集（替代 --organism 的登记基因集）")
    p_del.add_argument("--alpha", type=float, default=0.1, help="一键模式：差异显著阈值（默认 0.1）")
    p_del.add_argument("--name", help="一键模式：项目名（默认取 --out 目录名）")
    p_del.add_argument("--keep-work", action="store_true", help="一键模式：保留临时 project/work 目录以便调试")
    p_del.add_argument("--non-reproducible", action="store_true", help="一键模式：允许输出带真实时间戳/耗时（默认可复现固定字段）")
    p_del.add_argument("--palette", choices=["default", "npg", "lancet", "jama"], default="default",
                       help="一键模式：期刊分类配色（default/npg/lancet/jama）")
    p_del.add_argument("--gene-sets", help="一键模式：逗号分隔的富集基因集集合（hallmark,go:cc,go:mf,go:bp,reactome,wikipathways）")
    p_del.add_argument("--fastq-dir", help="FASTQ 模式：读段目录；样本表需含 sample、fastq_1（双端加 fastq_2）")
    p_del.add_argument("--reference-dir", help="FASTQ 模式：参考目录（*transcripts.fa[.gz]、*.gtf[.gz]，可选 *genome.fa[.gz] 作 decoy）")
    p_del.add_argument("--transcripts", help="FASTQ 模式：转录本 FASTA（覆盖 --reference-dir）")
    p_del.add_argument("--genome", help="FASTQ 模式：作 decoy 的基因组 FASTA（覆盖 --reference-dir）")
    p_del.add_argument("--gtf", help="FASTQ 模式：基因注释 GTF（覆盖 --reference-dir）")
    p_del.add_argument("--align", action="store_true", help="FASTQ 模式：再比对到基因组（STAR），生成 2.Mapping/star、6.AS（rMATS）与 7.SNP（bcftools）")
    p_del.add_argument("--star-index", help="FASTQ 模式：已建好的 STAR 索引目录（省去建索引）")
    p_del.add_argument("--star-sparse", type=int, default=2, help="STAR 稀疏后缀数组间隔（默认 2，16 GB 内存可用；1 最快但需要约 30 GB）")
    p_del.add_argument("--star-ram", type=int, default=12, help="STAR 建索引与排序的内存上限（GiB，默认 12）")
    p_del.add_argument("--no-decoy", action="store_true", help="FASTQ 模式：索引不带基因组 decoy")
    p_del.add_argument("--work-dir", help="FASTQ 模式：中间文件与断点目录（默认 <out>_work）")
    p_del.add_argument("--threads", type=int, default=8, help="FASTQ 模式：线程数（默认 8）")
    p_del.add_argument("--index-ram", type=int, default=8, help="FASTQ 模式：建索引内存上限 GiB（默认 8）")
    p_del.set_defaults(handler=("deliver", "cmd_deliver"))

    p_rep = sub.add_parser("report", help="渲染单文件报告 report.html（--lang zh|en|both）")
    p_rep.add_argument("--package", required=True, help="交付包目录")
    p_rep.add_argument("--out", help="报告路径（默认 <package>/6.Report/report.html；en 为 report_en.html）")
    p_rep.add_argument("--lang", choices=["zh", "en", "both"], default="zh",
                       help="报告语言：zh 中文（默认）、en 英文、both 两份都生成")
    p_rep.set_defaults(handler=("report", "cmd_report"))

    p_geo = sub.add_parser("geo", help="从 NCBI GEO 公开 FTP 获取样本表型与分组建议（series matrix，无需账号）")
    p_geo.set_defaults(handler=("geo", "cmd_geo"))
    geo_sub = p_geo.add_subparsers(dest="geo_command", metavar="<操作>")
    p_gfetch = geo_sub.add_parser("fetch", help="下载 GEO 系列矩阵的表型信息到目录")
    p_gfetch.add_argument("--gse", required=True, help="GEO 系列号，如 GSE52778")
    p_gfetch.add_argument("--out", required=True, help="输出目录（写 samplesheet.csv 与 geo.json）")
    p_gfetch.add_argument("--timeout", type=int, default=30, help="网络超时秒数（默认 30）")
    p_gfetch.set_defaults(handler=("geo", "cmd_geo"))

    p_tpl = sub.add_parser("templates", help="写出商务交付模板（接收清单/范围声明/交付清单/变更记录/销毁记录）")
    p_tpl.add_argument("--out", required=True, help="输出目录")
    p_tpl.add_argument("--kind", choices=["all", "intake", "scope", "manifest", "change", "destruction"],
                       default="all", help="模板类型（默认 all：5 个都写）")
    p_tpl.add_argument("--project", help="项目名")
    p_tpl.add_argument("--client", help="客户名（intake 模板用）")
    p_tpl.add_argument("--package", help="已有交付包目录（manifest 模板填入真实文件与哈希）")
    p_tpl.set_defaults(handler=("commercial", "cmd_templates"))

    p_quote = sub.add_parser("quote", help="工时与报价估算（说明假设、费率可调）")
    p_quote.add_argument("--samples", type=int, required=True, help="样本数")
    p_quote.add_argument("--analyses", default="rnaseq,enrichment",
                         help="逗号分隔：rnaseq,enrichment,amplicon,metabolomics")
    p_quote.add_argument("--complexity", choices=["basic", "standard", "complex"], default="standard")
    p_quote.add_argument("--currency", default="CNY")
    p_quote.add_argument("--hour-rate", type=float, default=500.0, help="额外专家工时单价（默认 500）")
    p_quote.add_argument("--extra-hours", type=float, default=0.0, help="额外专家工时")
    p_quote.add_argument("--rates-json", help="自定义费率 JSON，如 {\"rnaseq\": {\"base\": 1500, \"per_sample\": 60}}")
    p_quote.add_argument("--out", help="输出文件（.md 或 .json）")
    p_quote.set_defaults(handler=("commercial", "cmd_quote"))

    p_off = sub.add_parser("offline-check", help="离线自检：在 socket 被拦截的子进程里跑完整 demo")
    p_off.add_argument("--out", help="输出目录（写 offline_check.json）")
    p_off.add_argument("--timeout", type=int, default=900, help="超时秒数（默认 900）")
    p_off.set_defaults(handler=("security", "cmd_offline_check"))

    p_gate = sub.add_parser("gate", help="公开数据集一键通关验收：读取 datasets/gate_registry.json，逐数据集校验→QC→分析→交付→报告→crosscheck→参考→复现")
    p_gate.add_argument("--registry", default="datasets/gate_registry.json", help="预登记数据集注册表")
    p_gate.add_argument("--out", default=".cache/gate", help="输出目录（保留每个数据集的交付包与 gate_report.md/json）")
    p_gate.add_argument("--report-dir", default=".", help="gate_report.md/json 额外写出目录（默认当前目录）")
    p_gate.add_argument("--dataset", action="append", default=None, help="只运行指定数据集 id（可重复）")
    p_gate.add_argument("--crosscheck-dir", default=None, help="agent-crosscheck 检出路径（也可用环境变量 CROSSCHECK_DIR）")
    p_gate.set_defaults(handler=("gate", "cmd_gate"))

    p_proj = sub.add_parser("project", help="标准项目：project.yaml → work/ → results/ → run_manifest.json")
    p_proj.set_defaults(handler=("project", "cmd_project_help"))
    proj_sub = p_proj.add_subparsers(dest="project_command", metavar="<操作>")
    p_pinit = proj_sub.add_parser("init", help="建立项目目录并写出 project.yaml")
    p_pinit.add_argument("--dir", required=True, help="项目目录（不存在会创建）")
    p_pinit.add_argument("--name", help="项目名（默认：样本表里填的 / 目录名）")
    p_pinit.add_argument("--counts", required=True, help="计数矩阵 TSV（会复制进 <dir>/inputs/）")
    p_pinit.add_argument("--samplesheet", required=True, help="样本表（会复制进 <dir>/inputs/）")
    p_pinit.add_argument("--yes", action="store_true", help="设计问答全部用默认值")
    p_pinit.add_argument("--palette", choices=["default", "npg", "lancet", "jama"], default=None,
                         help="分类配色：default（项目暖纸色板）/npg/lancet/jama")
    p_pinit.add_argument("--gene-sets", default=None,
                         help="深度富集基因集集合（逗号分隔，默认全部可用：hallmark,go:cc,go:mf,go:bp,reactome,wikipathways）")
    p_pinit.set_defaults(handler=("project", "cmd_project_init"))
    p_pval = proj_sub.add_parser("validate", help="输入校验：一次列出全部错误与警告")
    p_pval.add_argument("--dir", required=True, help="项目目录")
    p_pval.set_defaults(handler=("validation", "cmd_project_validate"))
    p_prun = proj_sub.add_parser("run", help="按 project.yaml 跑全部阶段并写运行清单")
    p_prun.add_argument("--dir", default=".", help="项目目录（默认当前目录）")
    p_prun.add_argument("--resume", action="store_true",
                        help="断点续跑：指纹一致且输出未变的阶段跳过")
    p_prun.add_argument("--palette", choices=["default", "npg", "lancet", "jama"], default=None,
                        help="本次运行覆盖分类配色（更改配色会改变 package 指纹并重生成图件）")
    p_prun.add_argument("--gene-sets", default=None,
                        help="本次运行覆盖深度富集基因集集合（逗号分隔）")
    p_prun.set_defaults(handler=("project", "cmd_project_run"))
    p_pstat = proj_sub.add_parser("status", help="查看各阶段的断点记录（未运行/有效/已过期）")
    p_pstat.add_argument("--dir", default=".", help="项目目录（默认当前目录）")
    p_pstat.set_defaults(handler=("project", "cmd_project_status"))

    p_con = sub.add_parser("consistency", help="引擎一致性对照：PyDESeq2 vs R DESeq2 vs R edgeR（阈值预登记，不达标退出码 3）")
    p_con.add_argument("--counts", required=True, help="计数矩阵 TSV")
    p_con.add_argument("--observations", required=True, help="observations.tsv")
    p_con.add_argument("--contrasts", required=True, help="contrasts.yaml")
    p_con.add_argument("--out", required=True, help="输出目录")
    p_con.add_argument("--alpha", type=float, default=0.1, help="显著阈值（默认 0.1）")
    p_con.add_argument("--rscript", help="Rscript 路径（默认 PATH 里的 Rscript 或 OMICSFLOW_RSCRIPT）")
    p_con.set_defaults(handler=("consistency", "cmd_consistency"))

    p_amp = sub.add_parser("amplicon", help="16S 扩增子下游：过滤、CLR、α/β 多样性、PERMANOVA/PERMDISP、多方法差异丰度共识与警示")
    p_amp.add_argument("--table", required=True, help="物种计数表 TSV（首列 feature_id，可选 taxonomy 列）")
    p_amp.add_argument("--observations", required=True, help="样本表 TSV（sample、group 列）")
    p_amp.add_argument("--out", required=True, help="输出目录")
    p_amp.add_argument("--group-column", help="分组列名（默认 group 或第二列）")
    p_amp.add_argument("--reference", help="对照/参考组（默认两组时取第一组）")
    p_amp.add_argument("--target", help="目标组（默认两组时取第二组）")
    p_amp.add_argument("--permutations", type=int, default=999, help="PERMANOVA/PERMDISP 置换次数（默认 999）")
    p_amp.add_argument("--seed", type=int, default=123, help="随机种子（默认 123）")
    p_amp.add_argument("--alpha", type=float, default=0.05, help="PERMANOVA/PERMDISP 显著阈值（默认 0.05）")
    p_amp.add_argument("--alpha-da", type=float, help="差异丰度 q 值阈值（默认 0.10；--deliver 时跟随 --alpha）")
    p_amp.add_argument("--rscript", help="Rscript 路径（默认 PATH 里的 Rscript 或 OMICSFLOW_RSCRIPT）")
    p_amp.add_argument("--skip-da", action="store_true", help="跳过 R 端差异丰度（只做多样性、PERMANOVA 与警示）")
    p_amp.add_argument("--deliver", action="store_true",
                       help="出完整交付包（编号目录、中文报告、数值核对、MD5.txt、repro/），--out 须为新目录")
    p_amp.add_argument("--taxonomy", help="分类注释 TSV（feature_id、Phylum、Family、Genus），配合 --deliver")
    p_amp.set_defaults(handler=("amplicon", "cmd_amplicon"))

    p_met = sub.add_parser("metabolomics", help="代谢组下游：缺失值/QC CV 与漂移/归一化、线性与比值模型家族、PLS-DA 交叉验证、通路与图")
    p_met.add_argument("--table", required=True, help="定量表 TSV/CSV（首列 feature_id）")
    p_met.add_argument("--observations", required=True, help="样本表 TSV（sample、group；可选 injection_order、sample_type、协变量）")
    p_met.add_argument("--out", required=True, help="输出目录")
    p_met.add_argument("--group-column", help="分组列名（默认 group 或第二列）")
    p_met.add_argument("--reference", help="参考组（默认两组时取第一组）")
    p_met.add_argument("--target", help="目标组（默认两组时取第二组）")
    p_met.add_argument("--covariate", action="append", help="协变量列名（可重复）")
    p_met.add_argument("--ratios", help="比值定义 TSV（ratio_id, numerator, denominator）")
    p_met.add_argument("--pathways", help="通路注释 TSV（feature_id, pathway_id, pathway_name）")
    p_met.add_argument("--max-missing", type=float, default=0.5, help="feature 缺失比例超过该值则删除（默认 0.5）")
    p_met.add_argument("--impute", choices=["knn", "median"], default="knn", help="缺失值插补方法（默认 knn）")
    p_met.add_argument("--normalize", choices=["pqn", "none"], default="pqn", help="归一化（默认 pqn）")
    p_met.add_argument("--transform", choices=["log2", "none"], default="log2", help="变换（默认 log2）")
    p_met.add_argument("--drift-correct", action="store_true", help="按 QC 拟合的进样顺序斜率做线性漂移校正")
    p_met.add_argument("--top-k", type=int, help="PLS-DA 训练折内单变量筛选保留 top-k feature（默认不筛选）")
    p_met.add_argument("--cv-folds", type=int, default=5, help="PLS-DA 外层折数（默认 5）")
    p_met.add_argument("--cv-repeats", type=int, default=3, help="PLS-DA 外层重复次数（默认 3）")
    p_met.add_argument("--seed", type=int, default=123, help="随机种子（默认 123）")
    p_met.add_argument("--alpha", type=float, default=0.05, help="BH q 显著阈值（默认 0.05）")
    p_met.set_defaults(handler=("metabolomics", "cmd_metabolomics"))

    p_sp = sub.add_parser("spatial", help="空间转录组（Visium spot 级）：QC、空间域、SVG、邻域、marker、探索性配体受体与交付包")
    p_sp.add_argument("--input", required=True, help="Visium outs 目录或带 obsm['spatial'] 的 h5ad")
    p_sp.add_argument("--out", required=True, help="交付包输出目录")
    p_sp.add_argument("--name", help="项目名（默认取数据集名/输入名）")
    p_sp.add_argument("--annotations", help="人工标注/层标签 TSV/CSV：至少 barcode/spot 与 label/layer 两列")
    p_sp.add_argument("--reference", help="单细胞参考 h5ad（可选；本轮仅预留接口，未实现去卷积）")
    p_sp.add_argument("--cluster-key", help="obs 中已有注释列名（可选；否则用 obs['layer']）")
    p_sp.add_argument("--n-clusters", type=int, default=7, help="空间域数 K（默认 7，对应 DLPFC 6 层+WM）")
    p_sp.add_argument("--seed", type=int, default=123, help="随机种子（默认 123）")
    p_sp.add_argument("--subsample", type=int, help="按固定种子抽取 N 个 spot（超预算时使用，报告写明）")
    p_sp.add_argument("--marker-genes", help="逗号分隔经典解剖 marker 列表（默认 Prox1,Satb2,Mbp,Plp1 等）")
    p_sp.add_argument("--n-top-genes", type=int, default=2000, help="HVG 数量（默认 2000）")
    p_sp.add_argument("--n-pcs", type=int, default=30, help="PCA 主成分数（默认 30）")
    p_sp.add_argument("--dataset-name", help="数据集名（写入报告的数据来源段）")
    p_sp.add_argument("--dataset-source", help="数据来源/出处（写入报告的数据来源段）")
    p_sp.add_argument("--dataset-license", help="数据许可证（写入报告的数据来源段）")
    p_sp.add_argument("--dataset-id", help="数据集 ID（如 sp_mouse_brain）")
    p_sp.set_defaults(handler=("spatial_cmd", "cmd_spatial"))

    p_sc = sub.add_parser("scrna", help="单细胞转录组（scrna）：QC、整合、聚类、注释、伪批量差异、比例、富集与交付包")
    p_sc.add_argument("--input", required=True, help="10x mtx 目录、10x .h5、带 obs 的 .h5ad 或 .loom")
    p_sc.add_argument("--observations", default=None, help="细胞/样本级 TSV/CSV（多条件设计用）")
    p_sc.add_argument("--out", required=True, help="交付目录")
    p_sc.add_argument("--name", default=None)
    p_sc.add_argument("--group-column", default=None)
    p_sc.add_argument("--sample-column", default=None)
    p_sc.add_argument("--batch-column", default=None)
    p_sc.add_argument("--reference", default=None, help="对照/参考组名（如 ctrl）")
    p_sc.add_argument("--target", default=None, help="目标组名（如 stim）")
    p_sc.add_argument("--seed", type=int, default=123)
    p_sc.add_argument("--subsample", type=int, default=None, help="QC 前按固定种子抽 N 个细胞")
    p_sc.add_argument("--organism", choices=("human", "mouse"), default="human")
    p_sc.add_argument("--resolution", type=float, default=None)
    p_sc.add_argument("--no-tsne", action="store_true")
    p_sc.add_argument("--no-enrichment", action="store_true")
    p_sc.add_argument("--gsea-perms", type=int, default=1000)
    p_sc.add_argument("--skip-export-html", action="store_true")
    p_sc.set_defaults(handler=("scrna.run", "cmd_scrna"))

    p_jt = sub.add_parser("joint", help="bulk + 单细胞联合分析：去卷积、known-truth、marker 映射、pseudo-bulk 差异与交付包")
    p_jt.add_argument("--raw-dir", required=True, help="原始数据目录（E-MTAB-5061 三件套 + GSE50244bulkeset.rds）")
    p_jt.add_argument("--out", required=True, help="交付包输出目录")
    p_jt.add_argument("--name", default=None, help="项目名（默认 pancreas_joint）")
    p_jt.add_argument("--stage", default="all",
                      choices=["raw", "deconvolution", "knowntruth", "mapping", "pseudobulk", "deliver", "all"],
                      help="只运行指定阶段（默认 all，一条命令出完整交付包）")
    p_jt.add_argument("--seed", type=int, default=123, help="随机种子（默认 123）")
    p_jt.add_argument("--work-dir", default=None, help="中间工作目录（默认 <out>_work，不进入交付包）")
    p_jt.add_argument("--reference", default="Normal", choices=["Normal", "T2D"],
                      help="比较方向的参照组（默认 Normal，即 T2D − Normal）")
    p_jt.set_defaults(handler=("joint.run", "cmd_joint"))

    p_gs = sub.add_parser("genesets", help="基因集登记表：列出可用基因集/版本/许可，或下载 go:bp")
    gs_sub = p_gs.add_subparsers(dest="genesets_command", metavar="<操作>")
    p_gsl = gs_sub.add_parser("list", help="列出所有基因集的版本、大小、可用状态与许可")
    p_gsl.add_argument("--json", action="store_true", help="JSON 输出")
    p_gsl.set_defaults(handler=("genesets", "cmd_genesets"))
    p_gss = gs_sub.add_parser("show", help="显示某个基因集的完整版本与校验信息（会验证本地文件 sha256）")
    p_gss.add_argument("collection", choices=["hallmark", "go:cc", "go:mf", "go:bp"])
    p_gss.add_argument("--organism", choices=["mouse", "human"], default="mouse")
    p_gss.set_defaults(handler=("genesets", "cmd_genesets"))
    p_gsf = gs_sub.add_parser("fetch", help="下载登记的 go:bp 基因集到 .cache/genesets/ 并校验 sha256")
    p_gsf.add_argument("collection", choices=["hallmark", "go:cc", "go:mf", "go:bp"])
    p_gsf.add_argument("--organism", choices=["mouse", "human"], default="mouse")
    p_gsf.add_argument("--out", help="下载目录（默认 .cache/genesets/，也可用 OMICSFLOW_GENESETS_DIR）")
    p_gsf.set_defaults(handler=("genesets", "cmd_genesets"))
    p_gs.set_defaults(handler=("genesets", "cmd_genesets"))

    p_qc = sub.add_parser("qc", help="样本级质控：文库大小、检出基因、复杂度、样本相关、PCA 离群、互换、性别标志、协变量")
    p_qc.add_argument("--counts", required=True, help="计数矩阵 TSV（首列基因 ID）")
    p_qc.add_argument("--observations", required=True, help="样本信息表 observations.tsv")
    p_qc.add_argument("--out", help="输出 qc.json 路径（可选）")
    p_qc.add_argument("--sample-column", default="sample", help="样本 ID 列名（默认 sample）")
    p_qc.add_argument("--group-column", help="分组列名（默认 observations 的第二列）")
    p_qc.add_argument("--species", choices=["mouse", "human"], help="物种（用于性别标志基因）")
    p_qc.add_argument("--covariate", action="append", help="协变量列名（可重复）")
    p_qc.set_defaults(handler=("qc", "cmd_qc"))

    p_val = sub.add_parser("validate", help="输入校验：一次列出全部错误与警告（退出码 3 表示有错误）")
    p_val.add_argument("--dir", required=True, help="项目目录（含 project.yaml）")
    p_val.set_defaults(handler=("validation", "cmd_validate"))

    p_env = sub.add_parser("env", help="打印运行环境快照（JSON：Python、平台、CPU、R 版本、关键包版本）")
    p_env.set_defaults(handler=("environment", "cmd_env"))

    p_ver = sub.add_parser("version", help="打印版本号（--json 输出机器可读的版本信息）")
    p_ver.add_argument("--json", action="store_true", help="JSON 输出")
    p_ver.set_defaults(handler=("environment", "cmd_version"))

    p_ag = sub.add_parser("agent", help="分析 Agent：plan 设计把关 / run 通过后跑流程 / custom 个性化脚本 / audit 分析后回查")
    ag_sub = p_ag.add_subparsers(dest="agent_command", metavar="<操作>")
    p_ap = ag_sub.add_parser("plan", help="分析前：设计卡 + 混杂/配对/伪重复检查（BLOCK 退出码 3）")
    p_ap.add_argument("--metadata", required=True, help="样本表 CSV/TSV")
    p_ap.add_argument("--group-column", required=True)
    p_ap.add_argument("--sample-column")
    p_ap.add_argument("--reference")
    p_ap.add_argument("--target")
    p_ap.add_argument("--batch-column", help="已决定放进模型的批次/配对列")
    p_ap.add_argument("--subject-column", help="对象列（供者/动物/病人），用于配对与伪重复检查")
    p_ap.add_argument("--matrix", help="计数矩阵（可选，用于发现重复文库）")
    p_ap.add_argument("--question", help="一句话研究问题（写进设计卡）")
    p_ap.add_argument("--organism", choices=["mouse", "human"], default="mouse")
    p_ap.add_argument("--alpha", type=float, default=0.1)
    p_ap.add_argument("--out", required=True, help="设计卡输出目录")
    p_ar = ag_sub.add_parser("run", help="按设计卡跑 deliver；被拦截时拒绝")
    p_ar.add_argument("--card", required=True, help="plan 写出的 design_card.json")
    p_ar.add_argument("--out", required=True, help="交付包目录")
    p_ar.add_argument("--accept-risk", action="append", help="明确接受某个 BLOCK 代码并继续（写进运行记录）")
    p_ar.add_argument("deliver_args", nargs="*", help="其余原样传给 deliver（放在 -- 之后）")
    p_ac = ag_sub.add_parser("custom", help="个性化分析：写任务单给编码 Agent，或在 9.Custom 内执行它写的脚本")
    p_ac.add_argument("custom_action", choices=["init", "run"])
    p_ac.add_argument("--package", required=True)
    p_ac.add_argument("--task", help="init：需求描述")
    p_ac.add_argument("--script", help="run：编码 Agent 写好的脚本")
    p_au = ag_sub.add_parser("audit", help="分析后回查：哈希、方向重算、数字对账、溯源、crosscheck")
    p_au.add_argument("--package", required=True)
    p_au.add_argument("--provenio", help="Provenio 仓库路径（默认 PROVENIO_DIR 或同级 provenio/）")
    p_au.add_argument("--no-crosscheck", action="store_true")
    p_ag.set_defaults(handler=("agent", "cmd_agent"))

    p_srv = sub.add_parser("serve", help="本机 Web 工作台（仅 127.0.0.1，数据留在本机；--legacy 为旧只读 API）")
    p_srv.add_argument("--project", default=".", help="旧只读接口的项目目录（--legacy 时使用）")
    p_srv.add_argument("--host", default="127.0.0.1", help="绑定地址，仅允许本机回环地址")
    p_srv.add_argument("--port", type=int, default=8765, help="端口（默认 8765；0 表示自动选空端口）")
    p_srv.add_argument("--workspace", default=None, help="本机工作区目录（默认 <repo>/.cache/web_workbench）")
    p_srv.add_argument("--legacy", action="store_true", help="启动旧版只读 JSON API（/health /version /validate /status /manifest）")
    p_srv.set_defaults(handler=("web.cli", "cmd_serve"))

    p_demo = sub.add_parser("demo", help="一条命令：数据 → init → 差异 → 富集 → 交付 → 报告")
    p_demo.add_argument("--out", default="deliverables/demo", help="交付包目录")
    p_demo.add_argument("--work", help="中间产物目录（默认 <out>.work）")
    p_demo.add_argument("--engine", choices=("pydeseq2", "da"), default="pydeseq2")
    p_demo.set_defaults(handler=("demo", "cmd_demo"))

    return parser


def _report_error(exc: OmicsFlowError, debug: bool) -> None:
    """One graded line on stderr: ``[omicsflow] 错误（需人工）[E_INPUT] message`` + hint."""
    label = SEVERITY_LABELS[exc.severity]
    print(f"[omicsflow] 错误（{label}）[{exc.code}] {exc}", file=sys.stderr)
    if exc.hint:
        print(f"           建议：{exc.hint}", file=sys.stderr)
    if debug:
        traceback.print_exception(type(exc), exc, exc.__traceback__, file=sys.stderr)


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    if not getattr(args, "command", None):
        parser.print_help()
        return 0
    debug = bool(getattr(args, "debug", False))

    module_name, func_name = args.handler
    try:
        module = importlib.import_module(f".{module_name}", __package__)
    except ModuleNotFoundError as exc:  # the step is not implemented yet, or a dependency is missing
        print(f"[omicsflow] 子命令 {args.command} 暂不可用：{exc}", file=sys.stderr)
        return USAGE_EXIT
    handler = getattr(module, func_name, None)
    if handler is None:
        print(f"[omicsflow] 子命令 {args.command} 尚未实现（{module_name}.{func_name}）", file=sys.stderr)
        return USAGE_EXIT
    try:
        return int(handler(args) or 0)
    except OmicsFlowError as exc:
        _report_error(exc, debug)
        return exc.exit_code
    except KeyboardInterrupt:
        print("[omicsflow] 错误（可恢复）[E_INTERRUPT] 已中断；已完成的阶段保留在 .stages/，"
              "可用 project run --resume 继续", file=sys.stderr)
        return SEVERITY_EXIT_CODES[Severity.RECOVERABLE]
    except Exception as exc:  # fatal: a bug, not an input problem
        if debug:
            raise
        fatal = OmicsFlowError(f"{type(exc).__name__}: {exc}", code="E_INTERNAL",
                               severity=Severity.FATAL,
                               hint="这是程序内部错误；加 --debug 重跑查看完整堆栈")
        _report_error(fatal, debug)
        return fatal.exit_code
