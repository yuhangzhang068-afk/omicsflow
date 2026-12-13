# 借用清单（M1 / O1）

日期：2026-12-13。执行者：豆包。本文件回答 HANDOFF_DOUBAO §3 的候选表，逐项**实查**后给"借 / 不借 / 暂缓"。

方法（全部为只读查询，**本步没有安装任何软件、没有拉镜像**）：

- 版本、许可证、轮子：`https://pypi.org/pypi/<包>/json`（curl + 本地解析）。
- "Python 3.13 上能否解出"：`uv pip compile --python-version 3.13`（真实解析，不安装）。**解析成功不等于安装成功**，安装与导入在 O2 实测。
- nf-core / nf-prov 原文：`cdn.jsdelivr.net/gh/<仓库>@<标签>/<文件>`（`raw.githubusercontent.com` 本机仍间歇超时）。
- 发布版本：`api.github.com`（匿名配额 60/h，本次用掉 6 次，剩余 54）。
- 四个补充关键词：网络搜索，条目按实际返回抄录，**没有凑满 10 条**。

## 1. 候选逐项实查

| 用途 | 候选 | 版本（实查） | 许可证（实查） | 体积 / 轮子 | 3.13 可解 | 决定 |
|---|---|---|---|---|---|---|
| 上游 | nf-core/rnaseq | 3.28.0 | MIT | 镜像 28.35 GB（Day 1 实测） | 不适用 | **借**（Day 1 已实测跑通；外置盘到货前不重拉） |
| 下游（默认） | PyDESeq2 | **0.7.0**（PyPI，2026-11-25） | MIT（`info.license` 原文 "MIT License, Copyright (c) 2022 Owkin"） | 纯 Python wheel `pydeseq2-0.7.0-py3-none-any.whl` 54,810 B；`requires_python >=3.12` | 是 | **借** |
| 下游（可选） | nf-core/differentialabundance | 2.0.0 | MIT | 最小集镜像落盘未实测 | 不适用 | **暂缓**（门 G2 之后；本轮 `colima` 未运行，见 PROGRESS） |
| 富集 | gseapy | **1.3.2** | BSD-3-Clause（`license_expression`） | `gseapy-1.3.2-cp313-cp313-macosx_11_0_arm64.whl` 616,743 B | 是 | **借**（本地 GMT `prerank`，离线） |
| 报告模板 | Jinja2 | **3.1.6** | BSD（classifier `License :: OSI Approved :: BSD License`） | `py3-none-any` 134,899 B | 是 | **借** |
| 绘图 | matplotlib | **3.11.2** | matplotlib 许可（PSF 风格，classifier `Python Software Foundation License`） | `cp313 macosx_11_0_arm64` 9,306,050 B | 是 | **借** |
| 绘图（可选） | seaborn | 0.13.2 | BSD | `py3-none-any` 294,914 B | 是 | **不借**（四张图用 matplotlib 足够，少一个依赖） |
| 溯源 | nf-prov | **1.7.0**（GitHub release 2026-01-05；1.8.0 是 2026-10-13） | Apache-2.0（`COPYING` 原文首行 "Apache License Version 2.0"） | Nextflow 插件 | 不适用 | **借**（只加配置；端到端未验证，见 O12） |
| 溯源（备选） | nf-core/provenancereport | 1.0.1 | MIT | 需自己的 Quarto 镜像 | 不适用 | **暂缓** |
| 交互目录树 | 搜"极小 MIT 树组件" | — | — | — | — | **不借，自己写**（见 §2.4） |
| 命令行 | argparse（标准库） | 随 Python | PSF | 0 | 是 | **借** |
| 配置读写 | PyYAML | **6.0.4** | MIT | `cp313 macosx_11_0_arm64` 179,961 B | 是 | **借**（`design.yaml` / `contrasts.yaml`） |
| 数据 | DA `test` profile 小鼠数据 | SRP254919 | 仓库 MIT；数据本身许可见 §4 | 样本表 8,420 B + 矩阵 48,157 B + 长度 57,401 B + contrasts 226 B | 不适用 | **借**（O3） |

### 依赖解析实测

```
printf 'pydeseq2\ngseapy\njinja2\nmatplotlib\npyyaml\n' > .cache/req.in
uv pip compile .cache/req.in --python-version 3.13 --no-header -o .cache/req.txt
```

结果：**53 个包全部解出**（exit 0）。关键版本：`pydeseq2==0.7.0`、`gseapy==1.3.2`、`jinja2==3.1.6`、`matplotlib==3.11.2`、`pyyaml==6.0.4`、`numpy==2.5.5`、`pandas==3.1.2`、`scipy==1.18.1`、`scikit-learn==1.10.0`、`anndata==0.14.0`、`formulaic==1.2.2`。
PyDESeq2 0.7.0 的声明依赖（`requires_dist`）：`anndata>=0.11`、`formulaic-contrasts>=0.2`、`formulaic>=1.0.2`、`matplotlib>=3.10`、`numpy>=2.2`、`pandas>=2.3`、`scikit-learn>=1.6`、`scipy>=1.15`、`scverse-misc>=0.1.8`、`session-info2`。

### nf-prov 版本门槛（实读 README）

`nf-prov@main` 的 Requirements 表：`1.8.x → 26.10`、`1.7.x → 25.10`、`1.6.x → 25.10`。
我们钉的 Nextflow 是 **26.04.9**，所以只能装 **1.7.x**；1.7.x 里 GitHub releases 只有 **1.7.0** 一个。
注意：`nf-prov@1.7.0` 标签里的 README 表格**没有 1.7.x 这一行**（只到 1.6.x），版本门槛以 main 分支为准。

## 2. 补充搜索（四个关键词）

### 2.1 `rna-seq report python template github`

| 结果 | 许可证 | 判断 |
|---|---|---|
| BioJupies（MaayanLab） | 未核实 | 不借：云端笔记本生成器，形态与"静态交付包"不同 |
| `rnaseq-toolkit` 0.1.0（PyPI） | MIT（实查） | 不借：版本 0.1.0、单人仓库；我们只需要 PyDESeq2 这一段 |
| `quartet-rnaseq-report` 0.1.2 | MIT（实查） | 不借：2021 年发布、4 - Beta，绑 Quartet 流程 |
| `sequana-rnaseq` 0.22.0 | BSD-3（实查，classifier 里另有 "Other/Proprietary"） | 不借：整套 Snakemake 流程，体积与依赖远超需求 |

### 2.2 `deseq2 python pydeseq2 differential expression package`

返回的全是 PyDESeq2 官方文档与其 PyPI 页。结论：**Python 侧没有比 PyDESeq2 更合适的现成件**，按计划借。
官方文档原文（`pydeseq2.readthedocs.io`）："Because PyDESeq2 is a reimplementation from scratch, you may see differences in retrieved values or available features. Current features broadly correspond to the default settings of DESeq2 (v1.34.0) for single-factor and multi-factor analysis … using Wald tests, plus an optional apeGLM log fold-change shrinkage step."

### 2.3 `volcano plot python library github MIT`

| 结果 | 许可证 | 判断 |
|---|---|---|
| `bioinfokit` 2.1.4 | MIT（实查） | 不借：只为一张火山图引入整套绘图库 |
| `bioviz-kit`（2026-11-26 发布） | MIT | 不借：太新、无历史 |
| `DEA`（2021） | MIT | 不借：自写差异分析，违反"不自写算法" |
| `sjanpy` | 未核实 | 不借 |

结论：四张图（PCA、样本距离、火山、MA）用 matplotlib 直接画，可控且依赖最少。

### 2.4 `minimal MIT javascript file tree component collapsible folder tree`

返回的全是中文教程站与无许可证的示例代码，**没有找到许可证可核实、体积极小的现成树组件**。
决定：`result_tree.html` 自己写，用原生 `<details>`/`<summary>`，不引任何 JS 库（折叠展开是浏览器原生行为，天然可打印）。

### 2.5 `nextflow report template nf-core html jinja`

| 结果 | 判断 |
|---|---|
| Nextflow 官方 Reports 文档（`-with-report`、`nextflow log -t <模板>`） | 参考，不借 |
| `nf-core/provenancereport` usage | 暂缓（需 Quarto 镜像） |
| `nf-crg-report` 插件 1.1.3 | 不借（许可证未核实；与交付包需求不同） |

## 3. 汇总

- **借**：nf-core/rnaseq 3.28.0、PyDESeq2 0.7.0、gseapy 1.3.2、Jinja2 3.1.6、matplotlib 3.11.2、PyYAML 6.0.4、nf-prov 1.7.0（配置）、argparse、DA `test` 小鼠数据。
- **不借**：seaborn、bioinfokit、rnaseq-toolkit、quartet-rnaseq-report、sequana-rnaseq、BioJupies、DEA、bioviz-kit、nf-crg-report、现成树组件。
- **暂缓**：nf-core/differentialabundance 2.0.0（门 G2）、nf-core/provenancereport 1.0.1。
- **自己写**：输入生成、交付目录映射、每级 readme、`result_tree.html`、中文报告模板、一条命令、四张图。

## 4. 未核实（不要当成已知）

1. **PyDESeq2 0.7.0 在本机 3.13 虚拟环境里能否装上并跑通**：本步只验证了依赖可解，安装与运行在 O2 / O5。
2. **gseapy `prerank` 的离线行为**：文档支持传本地 GMT 路径，实际运行在 O6 验证。
3. **DA `test` 数据（SRP254919）本身的许可证**：M0.5 记为源论文 CC BY-NC-ND，本轮**没有重新核实**；按 TODO O3 的要求，登记时写"仓库 MIT，数据本身许可未核实，仅用于演示"。
4. **小鼠 Hallmark GMT 的许可证**：已核实到 MSigDB 官方许可页写明 "v6.0 to v7.5.1, and v2022.1 and above" 适用 **CC BY 4.0**（<https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp>）；文件取自 `nf-core/test-datasets`（仓库 MIT）。Hallmark（MH）集合不在 KEGG MEDICUS 的附加限制里，但**我没有逐个基因集核对**。
5. **nf-prov 1.7.0 与 Nextflow 26.04.9 的实际兼容性**：只核对了版本门槛表，端到端未验证（O12 只写配置）。
6. 各包在 Python 3.14（系统 `python3`）上的可用性：**不查**，一律用 `uv venv --python 3.13` 建环境。

## 5. 补充：`../BORROW_FINDINGS_20261213.md` B 节（Claude Code 已查，本步不重复）

这份文件要求 O1 在它的基础上补充。我在 **O6 结束时才读到它**（O1 时漏读），所以在这里补记，并把它影响到的决定一并写清。

| 件 | 许可证 | Claude Code 的结论 | 我的处理 |
|---|---|---|---|
| PyDESeq2 `scverse/PyDESeq2` | MIT，774★ | 默认下游引擎 | 与 §1 实查一致，已借 |
| gseapy | BSD-3-Clause，1.3.2 | 本地 GMT prerank | 与 §1 实查一致，已借 |
| **de_toolkit** `BU-Neuromics/de_toolkit` | MIT，有 DOI | 生成自包含 HTML 差异表达报告，但需要 R | **只当报告版式参考**，不装、不当依赖；O8 写报告前先读它的示例页结构；已在 `docs/THIRD_PARTY.md` 登记为"参考" |
| nf-prov | Apache-2.0，`nextflow-io/nf-prov` | 只写配置 | 与 §1 一致 |
| MultiQC 插件生态 | — | 没有可复用的"交付目录 / 中文报告"成品 | 与 §2.1 的搜索结论一致：我们自己写 |
| 诺禾/华大式交付目录 | — | **没有开源实现**（中英文都搜过） | 交付目录层必须自己写，按 `docs/ARCHITECTURE_DRAFT.md` 的编号目录 |

这条补充不改变 §3 的任何"借 / 不借 / 暂缓"结论，只增加一条"参考件"（de_toolkit）。
