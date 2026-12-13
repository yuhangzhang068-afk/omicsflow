# 第三方组件与数据登记（THIRD_PARTY）

登记规则见 `../DOUBAO_COMMON_RULES.md` §4.6：名称、地址、版本或提交哈希、许可证、下载日期、用途、是否并入本仓库。
"并入"指代码或数据被复制进本仓库；只作为依赖安装的记为"否（依赖）"。

## 1. 分析与渲染依赖（只安装，不复制代码）

| 名称 | 地址 | 版本 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|---|
| PyDESeq2 | <https://github.com/scverse/PyDESeq2>（PyPI `pydeseq2`） | 0.7.0 | MIT | 2026-12-13 | 默认差异分析引擎 | 否（依赖） |
| gseapy | <https://github.com/zqfang/GSEApy>（PyPI `gseapy`） | 1.3.2 | BSD-3-Clause | 2026-12-13 | 本地 GMT 的 GSEA prerank（离线） | 否（依赖） |
| Jinja2 | <https://github.com/pallets/jinja>（PyPI `jinja2`） | 3.1.6 | BSD-3-Clause | 2026-12-13 | 中文报告与目录树页面模板 | 否（依赖） |
| matplotlib | <https://github.com/matplotlib/matplotlib>（PyPI `matplotlib`） | 3.11.2 | matplotlib 许可（PSF 风格） | 2026-12-13 | PCA、样本距离、火山图、MA 图、富集条形图、热图上方的分组色条 | 否（依赖） |
| adjustText | <https://github.com/Phlya/adjustText>（PyPI `adjustText`） | 1.4.0 | MIT（Copyright (c) 2017 Ilya Flyamer） | 2026-12-14 | 火山图基因标签避让（只调用 `adjust_text`，不复制代码） | 否（依赖） |
| seaborn | <https://github.com/mwaskom/seaborn>（PyPI `seaborn`） | 0.13.2 | BSD-3-Clause | 2026-12-14 | Top 差异基因标准化表达热图（只调用 `sns.heatmap`，不复制代码） | 否（依赖） |
| formulaic | <https://github.com/matthewwardrop/formulaic>（PyPI `formulaic`） | 1.2.2 | MIT | 2026-12-14 | 多因素设计：用 `model_matrix` 构造设计矩阵并检查秩（PyDESeq2 用的同一个公式后端） | 否（依赖） |
| PyYAML | <https://github.com/yaml/pyyaml>（PyPI `pyyaml`） | 6.0.4 | MIT | 2026-12-13 | 读写 `design.yaml` / `contrasts.yaml` | 否（依赖） |
| Python 标准库 argparse | — | 随 Python 3.13 | PSF | 2026-12-13 | 命令行 | 否（标准库） |

版本、许可证与轮子体积的实查方式见 `docs/research/BORROW_LIST_M1.md` §1。

## 2. 流程与插件（只调用，不复制代码）

| 名称 | 地址 | 版本 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|---|
| nf-core/rnaseq | <https://github.com/nf-core/rnaseq> | 3.28.0 | MIT | 2026-12-13 | 上游质控/比对/定量；本仓库只提供 `scripts/nf`、`workflows/run_nfcore.sh` 与资源上限配置 | 否（调用） |
| nf-core/differentialabundance | <https://github.com/nf-core/differentialabundance> | 2.0.0 | MIT | 2026-12-13 | 可选差异分析引擎（门 G2 之后） | 否（调用） |
| nf-prov | <https://github.com/nextflow-io/nf-prov> | 1.7.0 | Apache-2.0 | 2026-12-13 | 溯源（BCO + Workflow Run RO-Crate）；只提供 `workflows/config/provenance.config`，**端到端未验证** | 否（配置） |
| Nextflow | <https://github.com/nextflow-io/nextflow> | 26.04.9 | Apache-2.0 | 2026-12-13 | 流程引擎；由 `scripts/nf` 钉版本 | 否（调用） |
| agent-crosscheck | <https://github.com/yuhangzhang068-afk/agent-crosscheck> | 0.1.0（提交 `e1e451b869d63faad517c986ae5aad5c6477eeb7`） | MIT | 2026-12-13 | **可选**：`omicsflow demo` 第 8 步用它的 `verify` 与 `heuristic-baseline` 核对本流程报告里的数字与数据文件是否一致；克隆到 `.cache/vendor/agent-crosscheck`（或用 `CROSSCHECK_DIR` 指定），找不到就跳过；纯标准库，不作为依赖安装，不改它的代码 | 否（只调用，不并入） |

## 3. 数据

数据文件的校验值、下载地址与体积在 `omicsflow/datasets/` 下的 `demo_registry.json`、`hallmark_registry.json`、`scale_registry.json` 与 `registry.json` 里逐文件登记；本节只记许可结论。

| 数据 | 来源 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|
| SRP254919 样本表、top-1000 计数矩阵、对比定义（4 个文件中的 3 个） | `nf-core/test-datasets`（`modules` 与 `differentialabundance` 分支，提交哈希见 `demo_registry.json`）；原始数据 SRA SRP254919 / GEO GSE147920 | 仓库 MIT；**数据本身许可未核实，仅用于演示** | 2026-12-13 | 差异分析与富集的演示数据 | 是（`omicsflow/datasets/demo/`，共 56,803 B） |
| MSigDB 小鼠 Hallmark `mh.all.v2022.1.Mm.symbols.gmt`（47,905 B，50 个基因集） | `nf-core/test-datasets` 的 `modules` 分支；原始来源 MSigDB | **CC BY 4.0**（MSigDB 许可条款，v2022.1 及以上）；版权人 Broad Institute, MIT, Regents of the University of California | 2026-12-13 | 离线 GSEA 的基因集 | 是（`omicsflow/datasets/demo/`） |
| MSigDB 人源 Hallmark `h.all.v2023.2.Hs.symbols.gmt`（48,690 B，50 个基因集） | MSigDB 官方数据站 `data.broadinstitute.org/gsea-msigdb/msigdb/release/2023.2.Hs/`；原始来源 MSigDB | **CC BY 4.0**（MSigDB 许可条款，v2022.1 及以上；H 集合不含 KEGG / BioCarta / STKE 的附加限制）；版权人 Broad Institute, MIT, Regents of the University of California | 2026-12-14 | `omicsflow enrichment --organism human` 的离线 GSEA 基因集 | 是（`omicsflow/datasets/`，登记在 `hallmark_registry.json`） |
| nf-core/rnaseq 3.28.0 官方 `test` profile 的 22 个输入文件（30.6 MB） | `nf-core/test-datasets`（`rnaseq` 分支） | 仓库 MIT；数据本身许可未核实 | 2026-12-13 | 上游流程的测试输入；**不入库**，按 `omicsflow/datasets/registry.json` 运行时下载 | 否 |

## 4. 未并入、只做评估的组件

| 名称 | 许可证 | 说明 |
|---|---|---|
| nf-core/provenancereport 1.0.1 | MIT | 需要自己的 Quarto 镜像，暂缓 |
| clusterProfiler | Artistic-2.0 | 需要 R；本项目用 gseapy |
| MultiQC 1.35 | GPL-3.0-or-later | 只作为 rnaseq 上游自带报告使用，不复制其代码 |
| sequana-rnaseq 0.22.0 | BSD-3（另标 Other/Proprietary） | 整套 Snakemake 流程，未使用 |
| de_toolkit `BU-Neuromics/de_toolkit` | MIT | **只作报告版式参考**：读它的示例页结构，不安装、不当依赖（需要 R，本机没装） |
