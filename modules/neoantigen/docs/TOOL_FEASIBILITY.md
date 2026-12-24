# 前半段工具可行性清单（本机 Apple Silicon、16 GB、osx-arm64）

日期：2026-12-24。方法：对 conda-forge + bioconda 的 osx-arm64 子目录逐个做安装求解（`conda create --dry-run`），只回答"能否在这台机器上装得起来"。**求解通过不等于能跑**：每个工具还要在公开小数据上实测，实测结果在下一版补入"实测"列。

| 工具 | 用途 | osx-arm64 求解 | 许可（官方） | 说明 |
|---|---|---|---|---|
| bwa、bwa-mem2 | 比对到参考基因组 | 通过（bwa-mem2 2.3 有 arm64 构建） | GPL-3.0 / MIT | bwa-mem2 在 arm64 上的实际速度待测；bwa 0.7.19 是保底 |
| samtools、bcftools | BAM/VCF 处理 | 通过 | MIT/BSD | 已在 native-alignment 环境使用 |
| GATK4（含 Mutect2） | 体细胞检出主力 | 通过（4.6.2.0，noarch + openjdk） | BSD-3-Clause | 纯 Java，可在本机运行；外显子全量内存与耗时待测 |
| Strelka2 | 体细胞检出（第二调用器） | **不通过**：构建依赖 python 2.7，无 arm64 包 | GPL-3.0 | 本机不可用；若要用只能在 x86 Linux 服务器上 |
| VarScan、VarDict-Java | 体细胞检出（替补） | 通过（Java） | Non-profit（VarScan 为 Apache-2.0 条款外的学术许可，须逐版核对）/ MIT | 只作替补，不作主力 |
| Ensembl VEP | 突变注释 | 通过（116.3，Perl） | Apache-2.0 | 缓存（人类约 15–20 GB）放外置盘，下载另行登记 |
| SnpEff | 突变注释（备选） | 通过 | MIT 类（核心）；数据库按各自条款 | 备选 |
| OptiType | HLA-I 分型，可吃 DNA 外显子 | 通过（1.5.0 noarch；依赖 razers3、coin-or-cbc、pyomo、hdf5 均有 arm64 包） | BSD-3-Clause | 首选，待在小数据上实测；需要 HLA 参考与 RazerS3 预过滤 |
| arcasHLA | HLA 分型 | 通过（noarch） | GPL-3.0 | 只吃 RNA-seq（需要 STAR 比对的 BAM），对外显子不适用，只在有 RNA 时作交叉核对 |
| T1K | HLA 分型（DNA、RNA 都能吃） | 通过（1.0.10 有 arm64 构建） | MIT | 候选，待实测 |
| HLA*LA | HLA 分型（全基因组图比对） | **bioconda 无此包** | MIT | 需要手工编译，且资源重，暂不纳入 |
| nf-core/sarek | 一整条流程 | 流程本身是 Nextflow 脚本，但默认依赖容器；本机装 Nextflow 可行，容器与虚拟机属 D0 | MIT | 不启动 Docker/Colima；改为用 conda 环境逐步串联同样的工具，等总控批量请示后再决定是否用容器 |
| MHCflurry（已用） | 结合预测 | 已装 | Apache-2.0 | 不变 |
| NetMHCpan | 结合预测 | — | 学术免费、商业须授权 | 不用 |

## 结论（可行性阶段）

1. 本机能装起来的主链：bwa/bwa-mem2 → GATK4（MarkDuplicates、BQSR、Mutect2、FilterMutectCalls）→ VEP → OptiType 或 T1K。全部是 arm64 可解的开源包，没有商业授权依赖。
2. 本机装不了：Strelka2。第二个体细胞调用器只能在 x86 服务器上跑，或取 VarDict/VarScan 作替补。
3. sarek 不能原样运行（默认容器，且需要 Docker/Colima）。需要启动容器时，理由与替代方案已写在这里：替代方案是用 conda 环境逐步串联同样的工具，不需要虚拟机；是否仍需要容器由总控批量请示。
4. 外显子 100 GB 级的内存与耗时、本机的 bwa-mem2/GATK 实际表现，要在精简测试集上实测后才能写进"方案与风险"一页。
