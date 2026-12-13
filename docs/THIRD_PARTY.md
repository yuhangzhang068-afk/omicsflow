# 第三方组件与数据登记（THIRD_PARTY）

登记规则见 `../DOUBAO_COMMON_RULES.md` §4.6：名称、地址、版本或提交哈希、许可证、下载日期、用途、是否并入本仓库。
"并入"指代码或数据被复制进本仓库；只作为依赖安装的记为"否（依赖）"。

## 1. 分析与渲染依赖（只安装，不复制代码）

| 名称 | 地址 | 版本 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|---|
| PyDESeq2 | <https://github.com/scverse/PyDESeq2>（PyPI `pydeseq2`） | 0.7.0 | MIT | 2026-12-13 | 默认差异分析引擎 | 否（依赖） |
| gseapy | <https://github.com/zqfang/GSEApy>（PyPI `gseapy`） | 1.3.2 | BSD-3-Clause | 2026-12-13 | 本地 GMT 的 GSEA prerank（离线） | 否（依赖） |
| Jinja2 | <https://github.com/pallets/jinja>（PyPI `jinja2`） | 3.1.6 | BSD-3-Clause | 2026-12-13 | 中文报告与目录树页面模板 | 否（依赖） |
| matplotlib | <https://github.com/matplotlib/matplotlib>（PyPI `matplotlib`） | 3.11.2 | matplotlib 许可（PSF 风格） | 2026-12-13 | PCA、样本距离、火山图、MA 图、富集条形图 | 否（依赖） |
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

## 3. 数据

数据文件的校验值、下载地址与体积在 `omicsflow/datasets/registry.json` 里逐文件登记；本节只记许可结论。

| 数据 | 来源 | 许可证 | 记录日期 | 用途 | 并入 |
|---|---|---|---|---|---|
| （O3 填写） | | | | | |

## 4. 未并入、只做评估的组件

| 名称 | 许可证 | 说明 |
|---|---|---|
| nf-core/provenancereport 1.0.1 | MIT | 需要自己的 Quarto 镜像，暂缓 |
| clusterProfiler | Artistic-2.0 | 需要 R；本项目用 gseapy |
| MultiQC 1.35 | GPL-3.0-or-later | 只作为 rnaseq 上游自带报告使用，不复制其代码 |
| sequana-rnaseq 0.22.0 | BSD-3（另标 Other/Proprietary） | 整套 Snakemake 流程，未使用 |
