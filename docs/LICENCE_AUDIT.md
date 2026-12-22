# 商业许可审计（OP 6.6）

审计日期：2026-12-16。方法：在本机 `.venv` 用 `importlib.metadata` 逐包读取版本、`License`、`License-Expression` 与许可证分类器；R 包用 `Rscript -e 'packageDescription(pkg)$License'` 实查；数据许可逐条核对 `omicsflow/datasets/*_registry.json` 与公开许可页。**未咨询律师**，本文件是工程审计矩阵，不构成法律意见；最终商业条款请作者/法务确认。

本仓库自有代码与文档许可证：**MIT**（见 `LICENSE`）。

## 1. 结论摘要

- 默认分析链路的 Python 运行依赖（55 个第三方发行包）全部是 MIT / BSD / Apache-2.0 / PSF / 弱 copyleft MPL-2.0，无 GPL / AGPL / SSPL 或不明许可证；均可商业使用与再分发（保留版权与许可证文本）。
- MPL-2.0（certifi、legacy-api-wrap、session-info2）：文件级弱 copyleft；本仓库未修改这些包，按许可证随附通知即可商用与再分发；如修改其源码须公开该文件修改。
- 可选 R 侧参考工具（DESeq2 LGPL-3、edgeR/limma GPL-2、vegan GPL-2、ANCOMBC Artistic-2.0、Maaslin2 MIT、MicrobiomeStat GPL-3、ALDEx2 GPL-3、impute GPL-2）只通过本机 `Rscript` 独立调用，**不并入代码、不随仓库分发、不安装为依赖**；把分析结果作为服务交付不触发 GPL 传染，但**不得随交付包再分发这些 R 包本身**。
- 基因集：MSigDB Hallmark / C5 GO（v2022.1+）为 **CC BY 4.0**，允许商业使用，需保留署名与许可链接；KEGG **不内置、不自动下载**（商业使用需另获 Pathway Solutions 许可）。
- 数据：**SRP254919 演示数据**（仓库随附）底层实验数据许可**未核实**，仅作评估/演示，不得作为商业再分发素材；**正式商业交付默认不依赖它**（生产命令使用客户自有或已授权数据）。替代方案：改用客户授权数据或本仓库自有的合成夹具（`scripts/make_golden.py`、`tests/fixtures/golden/`，MIT）。nf-core test profile 的 22 个输入文件与 O19 规模矩阵同样许可未核实、不入库，仅用于本地测试/实测。
- Docker / nf-core 容器镜像：当前受门 G2 暂停且不在默认链路；Day 1 实测拉取了 29 个 quay.io / community.wave.seqera.io 镜像（Biocontainers 等），镜像内工具许可证逐镜像不同（含 GPL 等），启用前须逐镜像审计；替代默认：纯 Python 的 PyDESeq2 + gseapy + 本地 GMT。

## 2. Python 依赖许可矩阵（全部 55 个第三方发行包）

| 组件 | 版本 | 许可证 | 商业使用 | 再分发 | 租用/出售服务 | 备注 |
|---|---|---|---|---|---|---|
| adjustText | 1.4.0 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| anndata | 0.14.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| annotated-types | 0.8.0 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| array-api-compat | 1.16.0 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| certifi | 2026.11.20 | MPL-2.0 | 允许 | 允许（附许可与源码获取说明） | 允许 | 文件级弱 copyleft；未修改 |
| charset-normalizer | 3.5.3 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| cloudpickle | 3.1.3 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| contourpy | 1.4.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| cycler | 0.12.1 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| donfig | 0.8.1.post1 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| fonttools | 4.69.1 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| formulaic | 1.2.2 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| formulaic-contrasts | 1.0.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| google-crc32c | 1.9.1 | Apache-2.0 | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| gseapy | 1.3.2 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| h5py | 3.16.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| idna | 3.22 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| interface_meta | 2.0.1 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| Jinja2 | 3.1.6 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| joblib | 1.6.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| kiwisolver | 1.5.1 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| legacy-api-wrap | 1.5 | MPL-2.0 | 允许 | 允许（附许可与源码获取说明） | 允许 | 文件级弱 copyleft；未修改 |
| MarkupSafe | 3.0.4 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| matplotlib | 3.11.2 | PSF-based (matplotlib license) | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| msgspec | 0.23.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| narwhals | 2.31.0 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| natsort | 8.4.0 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| numcodecs | 0.17.1 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| numpy | 2.5.5 | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0 | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| packaging | 26.4 | Apache-2.0 OR BSD-2-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| pandas | 3.1.2 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| pillow | 13.0.0 | MIT-CMU | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| pydantic | 2.14.4 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| pydantic-settings | 2.16.4 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| pydantic_core | 2.50.5 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| pydeseq2 | 0.7.0 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| pyparsing | 3.3.3 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| python-dateutil | 4.0.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| python-dotenv | 1.2.4 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| PyYAML | 6.0.4 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| requests | 2.34.2 | Apache-2.0 | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| scikit-learn | 1.10.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| scipy | 1.18.1 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| scverse-misc | 0.1.10 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| seaborn | 0.13.2 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| session-info2 | 0.4.2 | MPL-2.0 | 允许 | 允许（附许可与源码获取说明） | 允许 | 文件级弱 copyleft；未修改 |
| session_info | 1.0.1 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| stdlib-list | 0.12.0 | MIT License | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| threadpoolctl | 3.8.0 | BSD-3-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| typing-inspection | 0.4.5 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| typing_extensions | 4.16.0 | PSF-2.0 | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| tzdata | 2026.6 | Apache-2.0 | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| urllib3 | 2.8.0 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| wrapt | 2.5.2 | BSD-2-Clause | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |
| zarr | 3.4.2 | MIT | 允许 | 允许（保留版权/许可） | 允许 | 宽松许可 |

说明：`omicsflow` 自身（MIT）不计入上表；`requirements.txt` / `requirements.lock` 固定了上表版本（`requirements.lock` 带 sha256 哈希）。`pyproject.toml` 当前直接声明 9 个核心依赖（pydeseq2、gseapy、jinja2、matplotlib、adjustText、seaborn、formulaic、pyyaml、pydantic），其余由依赖链或 `requirements.txt` 显式安装（含 numpy、scipy、pandas、scikit-learn 等）。`docs/THIRD_PARTY.md` 已补记 pydantic 以及直接导入的 numpy/scipy/pandas；建议后续把 numpy/scipy/pandas 也写入 pyproject 直接依赖（本轮未改锁文件，避免无意义版本漂移）。

## 3. R 侧可选工具矩阵（仅本机独立调用，不随仓库分发）

| 工具 | 版本 | 许可证 | 商业使用（作为独立工具调用） | 再分发 R 包本身 | 用途与边界 |
|---|---|---|---|---|---|
| DESeq2 | 1.52.0 | LGPL (>= 3) | 允许（独立程序调用，不链接入本仓库代码） | 依 LGPL 条款可分发 | `omicsflow consistency` 参考引擎（可选） |
| edgeR | 4.10.7 | GPL (>= 2) | 允许（独立程序调用，不链接入本仓库代码） | 不允许随专有交付包分发；可依 GPL/LGPL 条款另行分发 | `omicsflow consistency` 参考引擎（可选） |
| limma | 3.68.5 | GPL (>= 2) | 允许（独立程序调用，不链接入本仓库代码） | 不允许随专有交付包分发；可依 GPL/LGPL 条款另行分发 | edgeR 依赖/参考引擎（可选） |
| vegan | 2.7-6 | GPL-2 | 允许（独立程序调用，不链接入本仓库代码） | 不允许随专有交付包分发；可依 GPL/LGPL 条款另行分发 | `scripts/amplicon/vegan_reference.R` 基准对照（仅验证） |
| ANCOMBC | 2.14.0 | Artistic-2.0 | 允许（独立程序调用，不链接入本仓库代码） | 允许（保留许可） | `omicsflow amplicon` 差异丰度方法（可选） |
| Maaslin2 | 1.26.0 | MIT + file LICENSE | 允许（独立程序调用，不链接入本仓库代码） | 允许（保留许可） | `omicsflow amplicon` 差异丰度方法（可选） |
| MicrobiomeStat | 1.4 | GPL-3 | 允许（独立程序调用，不链接入本仓库代码） | 不允许随专有交付包分发；可依 GPL/LGPL 条款另行分发 | `omicsflow amplicon` LinDA（可选） |
| ALDEx2 | 1.44.0 | GPL (>= 3) | 允许（独立程序调用，不链接入本仓库代码） | 不允许随专有交付包分发；可依 GPL/LGPL 条款另行分发 | `omicsflow amplicon` 差异丰度方法（可选） |
| impute | 1.86.0 | GPL-2 | 允许（独立程序调用，不链接入本仓库代码） | 不允许随专有交付包分发；可依 GPL/LGPL 条款另行分发 | `scripts/metabolomics/reference_check.R` 基准对照（仅验证） |

未使用但本机已安装的 `mixOmics 6.36.0`（GPL >= 2）不参与任何流程。

## 4. 工作流工具与容器镜像

| 项目 | 版本/标识 | 许可证 | 商业使用 | 再分发 | 当前状态 |
|---|---|---|---|---|---|
| nf-core/rnaseq | 3.28.0 | MIT | 允许 | 允许（保留许可） | 上游可选，未纳入默认链路；Docker 受 G2 暂停 |
| nf-core/differentialabundance | 2.0.0 | MIT | 允许 | 允许（保留许可） | `--engine da` 门 G2 后可选 |
| Nextflow | 26.04.9 | Apache-2.0 | 允许 | 允许（保留 NOTICE） | 由 `scripts/nf` 固定版本调用 |
| nf-prov | 1.7.0 | Apache-2.0 | 允许 | 允许（保留 NOTICE） | 仅配置，端到端未验证 |
| agent-crosscheck | 0.1.0 @ e1e451b | MIT | 允许 | 允许（保留许可） | 可选，clone 到 `.cache`；纯标准库 |
| Biocontainers / Seqera Wave 镜像 | Day 1 实测 29 个镜像 | 逐镜像不同（含 GPL 系） | 未逐镜像核实 | 受各镜像内许可证约束 | 不在默认流程；启用 Docker 前须逐镜像审计 |

## 5. 数据与基因集矩阵

| 数据/基因集 | 来源与版本 | 许可证 | 商业使用 | 再分发 | 默认流程依赖 | 替代方案 |
|---|---|---|---|---|---|---|
| MSigDB 小鼠 Hallmark mh.all.v2022.1.Mm | Broad Institute，来自 nf-core/test-datasets | CC BY 4.0 | 允许（保留署名/许可链接） | 允许（CC BY 4.0，注明出处） | demo 富集使用 | 人源 Hallmark / GO 或用户自有 GMT |
| MSigDB 人源 Hallmark h.all.v2023.2.Hs | MSigDB 2023.2.Hs 官方 | CC BY 4.0 | 允许 | 允许（CC BY 4.0） | `--organism human` 使用 | 用户自有 GMT |
| MSigDB C5 GO CC/MF/BP (mouse/human) | MSigDB 2023.2 + Gene Ontology | CC BY 4.0 | 允许 | 允许（CC BY 4.0） | `--gene-set go:*` 使用（BP 运行时下载） | 用户自有 GMT |
| KEGG PATHWAY | Kanehisa Laboratories | 受版权保护；商业使用需 Pathway Solutions 许可 | 需另行取得许可 | 受限，不内置 | 否（`kegg` 被拒绝） | 用户自有已授权 GMT 通过 `--gmt` 接入 |
| SRP254919 演示数据（samplesheet / top-1000 counts / contrasts） | SRA SRP254919 / GEO GSE147920，经 nf-core/test-datasets（仓库 MIT） | 底层数据许可未核实 | 仅作演示/评估，不作商业素材 | 不应用于商业再分发 | 仅 `omicsflow demo` 使用；正式生产命令不依赖 | 改用客户授权数据或 `tests/fixtures/golden/` 合成夹具（MIT）；商业演示前须替换 |
| O19 规模矩阵（52,636×24） | nf-core/test-datasets differentialabundance 分支 | 仓库 MIT；底层实验数据许可未核实 | 仅内部实测 | 不得再分发 | 否（`.cache/o19` 手动下载，不入库） | 使用客户授权数据；合成规模数据 |
| nf-core/rnaseq test profile 22 文件 | nf-core/test-datasets rnaseq 分支 | 仓库 MIT；数据许可未核实 | 仅流程验证 | 不得再分发 | 否（`registry.json` 仅按需下载） | 客户数据 |

## 6. 待办与风险

1. `docs/THIRD_PARTY.md` 已补 pydantic 与直接导入的 numpy/scipy/pandas；建议下一轮把它们与 scikit-learn 纳入 pyproject 直接依赖并重新生成 `requirements.lock`（本轮仅审计，不改锁文件）。
2. 商业演示前替换或取得 SRP254919 数据授权；当前 `omicsflow demo` 的演示数据在商业再分发场景视为不可用素材。
3. 启用 Docker 引擎前，对 Day 1 的 29 个容器镜像与 nf-core 流程依赖逐镜像完成许可证审计。
4. 本文件为工程审计，不替代法律意见；对外报价/合同中的许可声明由作者确认。
