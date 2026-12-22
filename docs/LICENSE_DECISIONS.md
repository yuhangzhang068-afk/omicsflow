# P1 工具与数据许可记录

核验日 2026-12-19。版本与许可依据见 [R 来源表](../scripts/r_sources.csv) 和 [工具矩阵](TOOLING_MATRIX.csv)。仓库元数据用于定位版本，许可原文优先。软件、数据库、托管服务与客户输出分开判断。本表没有授予分发权。

- R 4.6.1 配合 Bioconductor 3.23 的软件、注释、实验三个索引及 CRAN 源包索引。版本列表示核对对象。以运行时加载报告核对本机版本。GitHub 取具体提交的 DESCRIPTION 或 LICENSE。MCPcounter 包根位于 Source/。ScType 两个 R 脚本分别验 SHA-256，加载后检查函数。RPCA 由 mia 的 getRPCA 提供，OMA 是教材。
- Banksy 1.8.1 的 [源包](https://bioconductor.org/packages/3.23/bioc/src/contrib/Banksy_1.8.1.tar.gz) 内 LICENSE 区分学术和商业用途，商业订单禁用。MOFA2 1.22.1 本机包的 LICENSE 为 LGPL v3。msigdb 包条款不能代表数据库授权。
- [ggClusterNet](https://github.com/taowenmicro/ggClusterNet/tree/c82a2d722126cd1c1f0df5bccc7b32f8818f5473) 的 DESCRIPTION 未声明有效许可，根目录 LICENSE、LICENSE.md 均返回 404，README 无许可说明。禁止自动安装与商用。[Tax4Fun2 镜像](https://github.com/ZihaoShu/Tax4Fun2/tree/71bbb24633911e2078f0f3393810d5aeab1b5078) 内嵌 1.1.5 源档，DESCRIPTION 写 GPL v3。原上游访问失败，保留镜像提交以便核对，不执行来源未验证的内嵌代码。
- MetaboAnalystR 和 MicrobiomeAnalystR 的固定提交均声明 MIT + file LICENSE。调用前仍须逐库核查附带数据。MultiQC 仅调用和交付生成结果，不随客户包转发上游程序。iDEP 只作交互参考。
- O3-4 选择开放路线。默认关闭 KEGG 与 CIBERSORT，按 Reactome 或 WikiPathways 逐通路制作至少 300 张不同图，免疫评分走许可已核实的方法。数据集和图形各自核对许可，未实跑不得计为达标。

## 工具矩阵的证据等级

所有原始 216 行保留了用途与模态。另补 9 行 R 依赖或参考实现。每行的版本字段来自所查版本，不能据此推断已安装。metadata 记录发行源字段，upstream 记录具体提交，terms 指数据/服务/厂商条款，R 按来源表查回。若包管理器元数据与上游条款不一致，需按实际发行档复核，不能据元数据自动开放订单。

- [rMATS](https://github.com/Xinglab/rmats-turbo/blob/015c0305f87cdeec0edd56a99d5ab1689832fa40/LICENSE) 有商业条件，暂不启用商业订单。SIRIUS 的 [在线功能条款](https://v6.docs.sirius-ms.io/account-and-license/) 单独判断，不注册或调用服务。
- [KEGG](https://www.genome.jp/kegg/legal.html) 与 [HMDB](https://www.hmdb.ca/downloads) 的非学术或商业用途受限。[LIPID MAPS](https://www.lipidmaps.org/terms-of-use) 数据库按 CC BY 4.0 署名。MassBank 要读取每条记录自身的 LICENSE。
- ggClusterNet、BugBase、MicroPITA、ASprofile 缺乏明确许可依据，均在矩阵标为 UNRESOLVED。iDEP 根目录几种常见许可文件未取得，保持仅参考，不引入源码。
- doctor 的 R 组按实际加载和提交号检查，Python 用导入，CLI 用版本或帮助命令。工具导入不证明分析等价、数据可用、商用许可或端到端复现。数据库、流程及服务缺少专用实测时保持失败。

### 间接依赖
[EPIC 的固定许可文件](https://github.com/GfellerLab/EPIC/blob/50a4f404f96c2842b2891b517b4e3bfaa6c64b8f/LICENSE) 明列仅限学术非商业研究。当前未安装、未同意协议，不向交付包引入其源码或数据。immunedeconv 该提交的硬依赖因此未齐，保留加载失败。其余间接仓库的提交、DESCRIPTION 摘要及可取得的附加许可文件摘要见 environments/r-secondary.json。下载、安装、命名空间加载和可商用判断各自核对。

## 联合分析（F2b）工具与数据许可（2026-12-21，J0 实查）

全部以 `Rscript --vanilla` 子进程外部调用，不把 GPL 包源码并入 MIT 仓库或交付物；交付物（表、图、报告）不构成源码分发。逐包读取 `packageDescription()$License` 的实际结果：

| 包 | 版本 | `packageDescription()$License` | 来源 / 提交 | 用途 | 决定 |
|---|---|---|---|---|---|
| MuSiC | 1.0.0 | `GPL (>= 3)` | GitHub xuranw/MuSiC 提交 `f21fe67f5670d5e9fca0ad7550abaae3423eb59c`（DESCRIPTION sha256 `50a00d77af939eb4a4656502a21e33e1fcc658b1096933014b64cfb884138675`） | 主去卷积 | 用（外部调用） |
| BisqueRNA | 1.0.5 | `GPL-3` | CRAN/Bioconductor 3.23 索引 | 副去卷积（交叉核对） | 用（外部调用） |
| muscat | 1.26.0 | `GPL-3` | Bioconductor 3.23 | pseudo-bulk 差异 | 用（外部调用） |
| decoupleR | 2.17.0 | `GPL-3 + file LICENSE` | Bioconductor 3.23（`.cache/Rlib`） | bulk DEG → 细胞类型 marker 映射 | 用（外部调用） |
| BayesPrism | —（未安装） | 可选（DESCRIPTION 写 GPL-2 或 GPL-3） | GitHub Danko-Lab/BayesPrism 子目录 | 可选第三去卷积 | **本轮跳过**：安装摩擦大（仓库子目录、snowfall 等未装），已有 MuSiC + BisqueRNA 两法；报告标注“未包含” |
| CIBERSORT / CIBERSORTx | — | 使用许可受限 | — | — | **不接入**（既定，交付物不包含） |

数据许可与再分发：E-MTAB-5061（ArrayExpress/BioStudies 公开，IDF 未声明单独许可）与 GSE50244（GEO 公开，预处理 ExpressionSet 由 MuSiC 教程托管）均不再分发，只保留下载脚本与 SHA-256 哈希（见 `docs/DATASET_PROVENANCE.md`）。

