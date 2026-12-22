"""交付包通用契约：顶层六件套、每目录 README.md 六段、XLSX、双语 caption、repro 与版本锁定。

依据 P1 O4 / O9a 与 P1 附录第 1 节：
- 顶层：README.md、METHODS.md、QC_SUMMARY.md、result_tree.html、Report/index.html、
  repro/（run.sh + 版本锁定 + 输入校验和）、SOFTWARE_VERSIONS.tsv；
- 凡含结果文件的目录 100% 有 README.md，六段齐全，且文件清单与实际目录逐项一致（缺一不可，多一不可）；
- 表同时给 TSV 与 XLSX；图同时给矢量 PDF 与 300 dpi PNG；caption 中英文；
- 解读文字由数据/清单模板化生成，不调用语言模型编造数字。

`finalize_package()` 幂等：重复运行结果一致（不写当前时间，沿用 delivery.json 的 created）。
`check_package()` 做机器核对并返回问题列表。
"""

from __future__ import annotations

import csv
import hashlib
import html
import importlib.metadata
import json
import os
import re
import shutil
import textwrap
from pathlib import Path

FIGURE_EXTS = {".png", ".pdf", ".svg", ".jpg", ".jpeg"}
TABLE_EXTS = {".tsv", ".csv", ".xls", ".xlsx"}
SKIP_NAMES = {".DS_Store"}
# finalize 不改写的目录：crosscheck_pack 是核对证据件（claims 的 file_hash/csv_cell 直接引用其中
# 文件，外加文件可能破坏外部核验器对 pack 的完整性核对）；0.SupFile/98.SupFile 的 inputs 是
# 输入原样副本（保持输入字节，不做格式转换）。
FINALIZE_EXCLUDE_PARTS = {"crosscheck_pack"}
FINALIZE_EXCLUDE_DIRS = {"0.SupFile/inputs", "98.SupFile/inputs"}

SIX_SECTIONS = [
    ("1. 目的", "目的"),
    ("2. 方法", "方法"),
    ("3. 文件清单", "文件清单"),
    ("4. 结果解读指南", "结果解读"),
    ("5. 注意事项与局限", "注意事项"),
    ("6. 引用文献", "引用"),
]

# 每个编号层级 / 子目录的说明（模板化，按实际文件数补充数字）
LEVEL_GUIDES: dict[str, dict[str, str]] = {
    "0.SupFile": {
        "purpose": "补充文件：输入校验、参考实现对照、软件版本、运行参数、交叉核对包与未归类材料。",
        "method": "由流水线自动归集运行清单与参考对照结果，不产生新的统计结论。",
        "guide": "优先查看 inputs/ 确认输入、crosscheck_pack/ 查看可回溯断言、software_versions.json 核对版本。",
        "limits": "本层是追溯材料，不能单独用于生物学结论。",
        "refs": "OmicsFlow 运行记录与 crosscheck 核对协议。",
    },
    "98.SupFile": {
        "purpose": "补充文件（单细胞/空间编号）：原始输入、参考实现对照、软件版本、交叉核对包与参数。",
        "method": "由流水线自动归集运行清单与参考对照结果，不产生新的统计结论。",
        "guide": "优先查看 inputs/、r_reference/ 与 software_versions.json。",
        "limits": "本层是追溯材料，不能单独用于生物学结论。",
        "refs": "OmicsFlow 运行记录与 crosscheck 核对协议。",
    },
    "1.QC": {
        "purpose": "样本质控：输入完整性、测序/表达质量、离群与异常样本评估。",
        "method": "按模态调用质控规则与统计检查（详见 METHODS.md 与 qc.json）。",
        "guide": "先看 qc.json 的结论与 issues，再看质控图与样本级指标表；异常样本会在 issues 中列出。",
        "limits": "质控只判断数据是否适合下游分析，不替代实验设计审查。",
        "refs": "OmicsFlow QC 规则文档；各模态方法学引用见 METHODS.md。",
    },
    "2.Mapping": {
        "purpose": "比对/映射统计：定量矩阵来源、注释覆盖与样本间映射一致性。",
        "method": "汇总比对统计与映射指标（有原始数据时含 STAR/HISAT2/samtools 等真实结果）。",
        "guide": "核对每样本比对率、唯一比对率与矩阵一致性；异常样本回到 1.QC 查看。",
        "limits": "矩阵入口时无原始读段，映射统计来自定量与注释层面的复核。",
        "refs": "STAR/Dobin et al. 2013；HISAT2/Kim et al. 2019；samtools/Danecek et al. 2021。",
    },
    "3.Quant": {
        "purpose": "定量与表达矩阵：计数/归一化矩阵、样本相关、表达分布与共表达概览。",
        "method": "DESeq2/edgeR/limma 归一化与样本级统计；有原始数据时由 featureCounts/Salmon 产出计数。",
        "guide": "先看样本相关热图与表达分布确认没有明显离群，再看 PCA 与计数矩阵。",
        "limits": "归一化方法影响下游差异检验，方法选择记录在 METHODS.md。",
        "refs": "Love et al. 2014 DESeq2；Robinson et al. 2010 edgeR；Ritchie et al. 2015 limma。",
    },
    "4.Differential": {
        "purpose": "差异分析：组间差异特征表、火山图/热图、聚类与注释。",
        "method": "DESeq2/edgeR/limma-voom（bulk）、多方法差异丰度共识（16S）、ropls/mixOmics（代谢组）等公认实现。",
        "guide": "先看差异表列与阈值，再看火山图/热图；显著特征表以 TSV/XLSX 双格式提供。",
        "limits": "差异显著性依赖预设阈值与多重检验校正；小样本结论需谨慎外推。",
        "refs": "Love et al. 2014；Robinson et al. 2010；Ritchie et al. 2015；Benjamini & Hochberg 1995。",
    },
    "5.Enrichment": {
        "purpose": "功能富集：GO/Reactome/WikiPathways/Hallmark 等基因集的 ORA/GSEA 与逐通路图。",
        "method": "clusterProfiler/fgsea（R）与 gseapy 等公认实现，超几何+BH 或 GSEA 置换检验。",
        "guide": "看富集表 padj 与 leading-edge 列，再看气泡图/条形图；逐通路图按显著通路输出。",
        "limits": "基因集版本与背景基因集影响富集结果；KEGG 涉许可限制，采用开放替代并登记于 LICENSE_DECISIONS.md。",
        "refs": "Yu et al. 2012 clusterProfiler；Korotkevich et al. 2021 fgsea；Subramanian et al. 2005 GSEA。",
    },
    "6.Report": {
        "purpose": "交付报告：中文/英文单文件报告、方法说明与图表索引。",
        "method": "由交付包实际结果模板化渲染，报告图像内嵌，离线可看；数字来自结果表。",
        "guide": "先看报告摘要与关键发现，再按编号目录查看原始图表与表格。",
        "limits": "报告解读为模板化数据摘要，不构成临床诊断或因果结论。",
        "refs": "OmicsFlow 报告模板；报告中逐图引用见 figure_captions.tsv。",
    },
    "99.Report": {
        "purpose": "交付报告（单细胞/空间编号）：中文/英文报告、方法说明与图表索引。",
        "method": "由交付包实际结果模板化渲染，离线可看。",
        "guide": "先看摘要与关键发现，再按 01–12 编号目录核对原始图表。",
        "limits": "报告解读为模板化数据摘要，不构成临床诊断。",
        "refs": "OmicsFlow 报告模板；逐图引用见 figure_captions.tsv。",
    },
    "8.WGCNA": {
        "purpose": "共表达网络：软阈值、模块划分、模块-性状关联、模块特征基因与调控网络。",
        "method": "R WGCNA（blockwiseModules 等）与网络导出。",
        "guide": "先看软阈值选择图确认无尺度拓扑，再看模块-性状相关与 hub 基因表。",
        "limits": "模块划分对样本量与参数敏感；小样本网络仅作探索。",
        "refs": "Langfelder & Horvath 2008 WGCNA。",
    },
    "9.Advanced": {
        "purpose": "高级分析族：通路/TF 活性、免疫浸润、临床关联、机器学习标志物与多组学整合。",
        "method": "GSVA/decoupleR/ssGSEA/glmnet/randomForest/mixOmics/MOFA2 等公认实现（按模态适用项）。",
        "guide": "按子目录查看对应分析族的图与表，先看摘要指标再回到明细表。",
        "limits": "高级分析为探索性；ML 标志物需独立验证集，不可直接用于临床。",
        "refs": "Hänzelmann et al. 2013 GSVA；Badia-i-Mompel et al. 2022 decoupleR；Rohart et al. 2017 mixOmics；Argelaguet et al. 2020 MOFA2。",
    },
    # 16S / 扩增子
    "01.DataInfo": {
        "purpose": "数据信息：样本表、测序深度、序列长度分布与输入校验。",
        "method": "cutadapt/DADA2/phyloseq 数据整理与 FastQC 汇总。",
        "guide": "核对样本数与分组、测序深度分布与输入校验问题清单。",
        "limits": "此层为数据概况，不包含物种结论。",
        "refs": "Callahan et al. 2016 DADA2；Bolyen et al. 2019 QIIME 2。",
    },
    "02.FeatureAnalysis": {
        "purpose": "特征分析：ASV/OTU 特征表、去噪统计、分类注释、系统发育树与注释评估。",
        "method": "DADA2 去噪、VSEARCH 聚类、SILVA 分类、ape/QIIME2 建树。",
        "guide": "看特征数与去噪保留率、注释层级覆盖率与树文件；特征表是后续所有分析的基础。",
        "limits": "参考库版本与注释阈值影响物种注释分辨率。",
        "refs": "Callahan et al. 2016 DADA2；Rognes et al. 2016 VSEARCH；Quast et al. 2013 SILVA。",
    },
    "03.TaxonVisual": {
        "purpose": "物种可视化：各分类层级组成柱状图、热图、Krona 与 top 物种图。",
        "method": "phyloseq/ggplot2 组成的相对丰度堆叠图与热图。",
        "guide": "从门/属水平组成图看组间差异，热图看样本聚类；Krona 用于交互式查看层级。",
        "limits": "相对丰度受测序深度与组成数据闭和效应影响。",
        "refs": "McMurdie & Holmes 2013 phyloseq。",
    },
    "04.AlphaDiversity": {
        "purpose": "α 多样性：Chao1/Shannon/Simpson/Pielou/Dominance/Goods coverage 等指数与组间检验。",
        "method": "vegan/phyloseq 计算指数，Kruskal-Wallis/Wilcoxon 检验。",
        "guide": "先看指数表与箱线图，再看稀释曲线是否饱和、等级丰度曲线。",
        "limits": "α 多样性对测序深度敏感；稀释曲线未饱和时组间比较需谨慎。",
        "refs": "Oksanen et al. vegan；Chao 1984；Shannon 1948。",
    },
    "05.BetaDiversity": {
        "purpose": "β 多样性：Bray-Curtis/Jaccard/UniFrac 距离、PCoA/NMDS/DCA/UPGMA 与距离热图。",
        "method": "vegan/phyloseq 距离与排序，ape 聚类树。",
        "guide": "看 PCoA/NMDS 分组分离与解释度，UPGMA 树与距离热图核对样本一致性。",
        "limits": "排序图仅展示二维投影，分离显著性以 PERMANOVA 为准。",
        "refs": "Lozupone & Knight 2005 UniFrac；Oksanen et al. vegan。",
    },
    "06.StatTest": {
        "purpose": "统计检验：PERMANOVA/PERMDISP/ANOSIM/MRPP 与多方法差异丰度共识、标志物与 ROC。",
        "method": "vegan 置换检验；ANCOM-BC2/MaAsLin2/LEfSe/DESeq2/Metastat/ALDEx2 等 R 实现与共识。",
        "guide": "先看 PERMANOVA 表（R²、p），再看共识差异物种表与箱线图；ROC 评估标志物判别力。",
        "limits": "组成数据差异丰度结果受稀疏性与归一化影响，采用多方法共识降低假阳性。",
        "refs": "Anderson 2001 PERMANOVA；Lin & Peddada 2020 ANCOM-BC；Mallick et al. 2021 MaAsLin2；Segata et al. 2011 LEfSe；Fernandes et al. 2014 ALDEx2。",
    },
    "07.CorrelationAnalysis": {
        "purpose": "关联分析：物种共现网络、拓扑参数、环境因子 Mantel/RDA/CCA 与 MicroPITA。",
        "method": "SparCC/SPIEC-EASI 思路、igraph 网络、vegan 排序与 Mantel 检验。",
        "guide": "看网络边与 hub 节点、拓扑表，再看 Mantel/RDA 解释度。",
        "limits": "相关不等于因果；网络对样本数与稀疏性敏感。",
        "refs": "Friedman & Alm 2012 SparCC；Kurtz et al. 2015 SPIEC-EASI；Oksanen et al. vegan。",
    },
    "08.FunctionPrediction": {
        "purpose": "功能预测：PICRUSt2 KO/EC/MetaCyc、FAPROTAX 与功能差异。",
        "method": "PICRUSt2/FAPROTAX 预测（有功能表时调用真实实现，缺失时明确标注）。",
        "guide": "看功能丰度柱状图/热图与 PCA，差异检验表用于定位组间功能差异。",
        "limits": "PICRUSt2/FAPROTAX 为基于 16S 的预测，不是宏基因组实测。",
        "refs": "Douglas et al. 2020 PICRUSt2；Louca et al. 2016 FAPROTAX。",
    },
    # scRNA
    "01.RawData": {
        "purpose": "原始数据：10x 矩阵/原始数据来源、细胞与基因维度概览。",
        "method": "Scanpy/Seurat 读入与输入校验。",
        "guide": "核对细胞数、基因数与样本/批次信息。",
        "limits": "此层只描述输入，不含去噪或注释结论。",
        "refs": "Wolf et al. 2018 Scanpy；Hao et al. 2021 Seurat。",
    },
    "02.QC": {
        "purpose": "单细胞质控：细胞/基因过滤、线粒体比例、双细胞检测与环境 RNA 校正。",
        "method": "Scanpy 质控、scrublet 双细胞检测；环境 RNA 校正按工具箱可用性执行并记录参数。",
        "guide": "看每样本 QC 前后细胞数与双细胞率，核对过滤阈值与警告。",
        "limits": "过滤阈值影响下游聚类与细胞比例，阈值已记录在 qc.json。",
        "refs": "Wolf et al. 2018 Scanpy；Wolock et al. 2019 Scrublet；Heaton et al. 2020 SoupX。",
    },
    "03.Normalization_HVG": {
        "purpose": "标准化与高变基因：文库标准化、log 转换、HVG 选择与细胞周期评分。",
        "method": "Scanpy normalize_total/log1p/highly_variable_genes 与细胞周期打分。",
        "guide": "看 HVG 散点与均值-方差关系、细胞周期评分分布。",
        "limits": "HVG 数量与批次效应会影响后续整合与聚类。",
        "refs": "Wolf et al. 2018 Scanpy；Tirosh et al. 2016。",
    },
    "04.Integration": {
        "purpose": "批次整合与评估：Harmony 整合前后嵌入对比与批次混合度评估。",
        "method": "Harmony 整合；批次评估指标由 Scanpy/scIB 风格指标计算。",
        "guide": "比较整合前后按样本/批次着色与按细胞类型着色，确认批次混合且生物信号保留。",
        "limits": "过度整合可能抹去真实群体差异。",
        "refs": "Korsunsky et al. 2019 Harmony；Luecken et al. 2022 scIB。",
    },
    "05.DimReduction_Clustering": {
        "purpose": "降维聚类：PCA/UMAP/tSNE、Leiden 聚类与分辨率扫描。",
        "method": "Scanpy/Seurat 图聚类与降维；clustree/分辨率扫描评估稳定性。",
        "guide": "看 UMAP/tSNE 分群与各分辨率簇数，选择稳定分辨率后的簇标签进入注释。",
        "limits": "降维可视化只展示局部结构，聚类数依赖分辨率与邻域参数。",
        "refs": "Wolf et al. 2018 Scanpy；Traag et al. 2019 Leiden；McInnes et al. 2018 UMAP。",
    },
    "06.MarkerGenes": {
        "purpose": "标志基因：各簇 marker 表、点图、热图与差异基因小提琴/UMAP 展示。",
        "method": "Scanpy rank_genes_groups（Wilcoxon）或 Seurat FindAllMarkers。",
        "guide": "先看点图/热图确定簇身份，再看每簇 top marker 表与小提琴图。",
        "limits": "marker 显著性受簇大小与表达稀疏影响。",
        "refs": "Wolf et al. 2018 Scanpy；Hao et al. 2021 Seurat。",
    },
    "07.CellAnnotation": {
        "purpose": "细胞注释：细胞类型标签、参考映射与注释依据。",
        "method": "SingleR/clustermole/CellTypist 等公认注释或 marker 辅助，来源记录在结果表。",
        "guide": "看注释表与 UMAP 着色，核对每个簇的注释标签与支持证据。",
        "limits": "自动注释依赖参考数据集，需结合 marker 人工复核。",
        "refs": "Aran et al. 2019 SingleR；Xu et al. 2021 CellTypist。",
    },
    "08.DifferentialExpression": {
        "purpose": "差异表达：组间伪批量差异与多组比较 Venn。",
        "method": "伪批量 DESeq2/edgeR 或 Scanpy 差异检验。",
        "guide": "看差异表与火山图/热图；伪批量结果表列明 log2FC 与 FDR。",
        "limits": "单细胞差异需考虑供体/样本重复，避免把细胞当独立样本。",
        "refs": "Love et al. 2014 DESeq2；Squair et al. 2021 pseudobulk。",
    },
    "09.Composition": {
        "purpose": "细胞比例：各样本/组细胞类型比例与统计检验。",
        "method": "比例汇总与 propeller/scCODA 风格检验（按可用实现记录）。",
        "guide": "看堆叠比例图与检验表，关注组间比例变化的置信区间。",
        "limits": "比例是组成数据，一类的变化会影响其他类的相对比例。",
        "refs": "Dann et al. 2022 scCODA；Phipson et al. 2022 propeller。",
    },
    "10.Enrichment": {
        "purpose": "富集与活性：各簇/组基因集富集、TF 活性、CNV、代谢与 AUCell/GSVA 评分。",
        "method": "clusterProfiler/fgsea、pySCENIC、infercnvpy/inferCNV、scMetabolism、AUCell/GSVA 等公认实现。",
        "guide": "按子目录查看富集气泡图/表与活性热图；关注显著通路与簇级差异。",
        "limits": "富集基于基因集版本；CNV/代谢活性为推断性结果。",
        "refs": "Yu et al. 2012 clusterProfiler；Van de Sande et al. 2020 pySCENIC；Patel et al. 2014 inferCNV；Aibar et al. 2017 SCENIC。",
    },
    "11.Trajectory": {
        "purpose": "轨迹分析：拟时排序、分支与基因动态。",
        "method": "Monocle3/PAGA/scVelo 等公认实现（按可用性记录）。",
        "guide": "看轨迹嵌入图与拟时基因表，结合分群理解分化方向。",
        "limits": "轨迹推断对起点选择与数据噪声敏感，仅作假设生成。",
        "refs": "Cao et al. 2019 Monocle3；Wolf et al. 2019 PAGA；Bergen et al. 2020 scVelo。",
    },
    "12.CellCellCommunication": {
        "purpose": "细胞通讯：受配体互作、通讯强度与 CellPhoneDB/LIANA 结果。",
        "method": "CellPhoneDB 或 LIANA 公认实现。",
        "guide": "看互作对表与热图/网络图，结合表达丰度筛选关键互作。",
        "limits": "受配体推断只是表达层面的可能性，需实验验证。",
        "refs": "Efremova et al. 2020 CellPhoneDB；Dimitrov et al. 2022 LIANA。",
    },
    # spatial
    "03.Normalization": {
        "purpose": "空间标准化：文库标准化、log 转换与高变基因。",
        "method": "Scanpy/Seurat 标准化与 HVG 选择。",
        "guide": "看标准化前后分布与 HVG 表。",
        "limits": "空间数据稀疏，标准化方法影响聚类与 SVG。",
        "refs": "Wolf et al. 2018 Scanpy。",
    },
    "04.Clustering_SpatialDomains": {
        "purpose": "聚类与空间域：无监督聚类、空间域识别与多切片整合。",
        "method": "BayesSpace/SpaGCN 等空间域方法与 Harmony 整合。",
        "guide": "看空间域着色图与聚类结果，比较组织学区域。",
        "limits": "空间域数目与平滑参数需结合组织学评估。",
        "refs": "Zhao et al. 2021 BayesSpace；Hu et al. 2021 SpaGCN；Korsunsky et al. 2019 Harmony。",
    },
    "05.SpatiallyVariableGenes": {
        "purpose": "空间可变基因：空间自相关检验与 top SVG。",
        "method": "Squidpy Moran's I / SPARK-X 风格空间统计（按可用实现记录）。",
        "guide": "看 SVG 统计表（Moran's I 与 FDR）与空间表达图。",
        "limits": "空间自相关受 spot 排列与稀疏性影响。",
        "refs": "Palla et al. 2022 Squidpy；Sun et al. 2022 SPARK-X。",
    },
    "06.Neighborhood_CoOccurrence": {
        "purpose": "邻域与共定位：邻域富集、共定位与空间受配体。",
        "method": "Squidpy 邻域富集与配体受体分析。",
        "guide": "看邻域热图与共定位图，结合空间域解释微环境。",
        "limits": "邻域定义（半径/近邻数）影响结果。",
        "refs": "Palla et al. 2022 Squidpy。",
    },
    "07.Markers_Overlay": {
        "purpose": "标志与叠加：差异表达、差异基因空间分布、富集、spot 注释与 top 基因空间图。",
        "method": "Scanpy/Seurat 差异、clusterProfiler 富集、SingleR+clustermole 注释、Squidpy 空间绘图。",
        "guide": "先看差异表与热图，再看差异基因空间位置分布与富集表。",
        "limits": "spot 级差异受混合细胞影响；空间位置图只作定性展示。",
        "refs": "Aran et al. 2019 SingleR；Yu et al. 2012 clusterProfiler；Palla et al. 2022 Squidpy。",
    },
    "08.LigandReceptor": {
        "purpose": "空间受配体与细胞通讯：受配体对、互作强度与空间共定位。",
        "method": "CellPhoneDB/Squidpy ligrec 等公认实现。",
        "guide": "看受配体表、互作图与空间共定位图。",
        "limits": "表达层面的推断，需实验验证。",
        "refs": "Efremova et al. 2020 CellPhoneDB；Palla et al. 2022 Squidpy。",
    },
    "09.Deconvolution": {
        "purpose": "空间去卷积：spot 细胞类型组成估计与注释（SingleR/clustermole 等）。",
        "method": "cell2location/Tangram（有单细胞参考时）或参考标记去卷积，方法记录在结果表。",
        "guide": "看去卷积比例热图与 spot 注释表；对照组织学结构解释。",
        "limits": "去卷积依赖参考细胞类型的匹配度，混合 spot 结果需谨慎解释。",
        "refs": "Kleshchevnikov et al. 2022 cell2location；Biancalani et al. 2021 Tangram。",
    },
    "10.CNV": {
        "purpose": "拷贝数推断：基于表达谱的 CNV 推断与克隆结构。",
        "method": "infercnvpy/inferCNV 公认实现。",
        "guide": "看 CNV 热图与克隆簇表，结合细胞类型注释判断恶性细胞。",
        "limits": "CNV 推断受参考细胞选择与表达稀疏影响，需标志物/临床佐证。",
        "refs": "Patel et al. 2014 inferCNV；Tirosh et al. 2016。",
    },
    "10.TumorSignature": {
        "purpose": "肿瘤特征评分：MSigDB 特征集的 GSVA/ssGSEA 评分与空间分布。",
        "method": "GSVA/ssGSEA 对肿瘤特征基因集打分。",
        "guide": "看评分热图与空间分布，比较肿瘤/正常区域。",
        "limits": "特征集评分受参考基因集与协变量影响。",
        "refs": "Hänzelmann et al. 2013 GSVA；Liberzon et al. 2015 MSigDB。",
    },
    # metabolomics / multi-omics generic
    "figures": {
        "purpose": "图件目录：本交付的图以 PNG（300 dpi）与矢量 PDF 双格式提供。",
        "method": "由图件生成代码按主题色板与 300 dpi 导出；逐图 caption 见 figure_captions.tsv。",
        "guide": "结合图注阅读坐标轴、统计标注与颜色含义；定量以同目录或同层级表格为准。",
        "limits": "图片仅用于阅读展示，数值请以表格为准。",
        "refs": "图注与方法见 METHODS.md 与 figure_captions.tsv。",
    },
    "tables": {
        "purpose": "表格目录：本交付的表格以 TSV 与 XLSX 双格式提供。",
        "method": "由分析脚本输出 TSV，再模板化转换为 XLSX（内容一致）。",
        "guide": "每表首行为列名；请结合 columns 说明与 RESULTS 解读指南阅读。",
        "limits": "XLSX 为同内容转换件，不改变数值。",
        "refs": "各分析方法引用见 METHODS.md。",
    },
    "deep": {
        "purpose": "深度分析子目录：该层级扩展分析族的图、表与清单。",
        "method": "见同层级 README 与 METHODS.md；参数记录在 deep_manifest。",
        "guide": "按图注与表列阅读，重点看显著性与效应量。",
        "limits": "扩展分析为探索性，结论以主分析为准。",
        "refs": "见 METHODS.md 对应方法引用。",
    },
    "analysis": {
        "purpose": "分析中间结果与报告片段。",
        "method": "由流水线模板化生成，数值来自结果表。",
        "guide": "按文件名对照主报告阅读。",
        "limits": "中间结果不替代最终交付表。",
        "refs": "见 METHODS.md。",
    },
    "inputs": {
        "purpose": "输入文件副本或清单：用于核对与复现。",
        "method": "原样复制输入或记录输入路径与校验和。",
        "guide": "用 repro/input_checksums.sha256 核对输入未被修改。",
        "limits": "输入副本不含中间缓存。",
        "refs": "无。",
    },
    "reference": {
        "purpose": "参考实现对照：与独立参考工具/公开结果的一致性核验。",
        "method": "调用独立参考实现并比较关键统计量（预登记阈值见 docs/BENCHMARK_*.md）。",
        "guide": "看对照表的一致性指标与是否达到预登记阈值。",
        "limits": "参考实现本身也有模型假设；一致性不等于真值。",
        "refs": "见 BENCHMARK 文档中列出的参考工具引用。",
    },
    "crosscheck_pack": {
        "purpose": "交叉核对包：可回溯到数据单元格的断言与哈希清单。",
        "method": "由 crosscheck 核对器生成；每个数字断言附带文件与单元格定位。",
        "guide": "查看 report.md 与 manifest.json，核对每个断言的状态。",
        "limits": "核对器只验证数字回溯，不判断生物学解释正确性。",
        "refs": "OmicsFlow crosscheck 协议。",
    },
    "repro": {
        "purpose": "复现材料：一键复现脚本、软件版本锁定与输入校验和。",
        "method": "由交付流水线写出 run.sh、versions.lock 与 input_checksums.sha256。",
        "guide": "先核对输入校验和，再按 run.sh 中的命令复现；版本以 versions.lock 为准。",
        "limits": "跨平台或缺失参考数据库时复现可能需调整路径；版本差异会导致数值微差。",
        "refs": "见 METHODS.md 与 SOFTWARE_VERSIONS.tsv。",
    },
    "Report": {
        "purpose": "离线报告：单页 HTML 报告与图表索引，可在浏览器直接打开。",
        "method": "由实际交付结果模板化渲染，不调用语言模型编造数字。",
        "guide": "双击 Report/index.html 查看；报告中的每个数字可回溯到结果表。",
        "limits": "报告为模板化摘要，不构成临床诊断。",
        "refs": "见 METHODS.md。",
    },
    "r_reference": {
        "purpose": "R 参考实现输出：独立 R 包对照结果。",
        "method": "调用 R 包（如 SingleR/clusterProfiler/vegan）独立运行并保存结果。",
        "guide": "与主分析结果对照，核对一致性。",
        "limits": "参考结果用于核验，不替换主分析。",
        "refs": "见 METHODS.md。",
    },
    "multiomics_deep_reference": {
        "purpose": "多组学参考实现输出：mixOmics/MOFA2 等独立 R 对照。",
        "method": "R mixOmics/MOFA2/WGCNA 独立运行与核验。",
        "guide": "与主分析对照，核对 CCA/DIABLO/MOFA 结果。",
        "limits": "参考结果用于核验。",
        "refs": "Rohart et al. 2017 mixOmics；Argelaguet et al. 2020 MOFA2。",
    },
}

ROLE_GUIDES = {
    "figures": "本子目录为图件（同名 PNG 300 dpi 与矢量 PDF）。",
    "tables": "本子目录为表格（同名 TSV 与 XLSX）。",
    "deep": "本子目录为深度分析扩展结果。",
    "analysis": "本子目录为分析中间结果与报告。",
}

REQUIRED_TOP_LEVEL = [
    "README.md", "METHODS.md", "QC_SUMMARY.md", "result_tree.html",
    "Report/index.html", "SOFTWARE_VERSIONS.tsv",
    "repro/run.sh", "repro/versions.lock", "repro/input_checksums.sha256",
]


def _ext(name: str) -> str:
    return os.path.splitext(name)[1].lower()


def _skip(name: str) -> bool:
    return name in SKIP_NAMES or name.startswith("__pycache__")


def _walk_files(package: Path) -> list[Path]:
    out = []
    for dirpath, dirnames, filenames in os.walk(package):
        dirnames[:] = sorted(d for d in dirnames if not _skip(d))
        for name in sorted(filenames):
            if _skip(name):
                continue
            out.append(Path(dirpath) / name)
    return out


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_json(path: Path):
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return None


def _package_modality(package: Path, modality: str | None = None) -> str:
    if modality:
        return modality
    data = _read_json(package / "delivery.json") or {}
    name = str(data.get("project") or package.name).lower()
    for key, label in (("amplicon", "amplicon"), ("metagen", "amplicon"), ("scrna", "scrna"),
                       ("spatial", "spatial"), ("multi", "multi_omics"), ("omt", "multi_omics"),
                       ("metabol", "metabolomics")):
        if key in name:
            return label
    if (package / "02.FeatureAnalysis").is_dir() or (package / "01.DataInfo").is_dir():
        return "amplicon"
    if (package / "12.CellCellCommunication").is_dir():
        return "scrna"
    if (package / "09.Deconvolution").is_dir():
        return "spatial"
    if (package / "0.SupFile" / "multiomics_deep_manifest.json").is_file():
        return "multi_omics"
    if (package / "0.SupFile" / "metabolomics_deep_manifest.json").is_file():
        return "metabolomics"
    return "rnaseq"


def _dir_stats(directory: Path) -> dict:
    files = [p for p in directory.iterdir() if p.is_file() and not _skip(p.name)]
    figures = {os.path.splitext(p.name)[0] for p in files if _ext(p.name) in FIGURE_EXTS}
    tables = {os.path.splitext(p.name)[0] for p in files if _ext(p.name) in TABLE_EXTS}
    return {"files": len(files), "figures": len(figures), "tables": len(tables)}


def _guide_for(directory: Path, package: Path) -> dict[str, str]:
    rel = directory.relative_to(package).as_posix()
    parts = [] if rel == "." else rel.split("/")
    key = parts[0] if parts else ""
    base = LEVEL_GUIDES.get(key)
    if base is None:
        # Unknown numeric level: generic but honest
        base = {
            "purpose": f"交付层级 {key or '根目录'}：该层级的结果文件与说明。",
            "method": "方法、软件与参数见 METHODS.md 与 SOFTWARE_VERSIONS.tsv。",
            "guide": "按文件名与图注阅读；数值以同目录表格为准。",
            "limits": "模板化说明；具体局限见 METHODS.md 与各图注。",
            "refs": "见 METHODS.md。",
        }
    if len(parts) > 1:
        sub = parts[-1]
        role = ROLE_GUIDES.get(sub)
        if role:
            base = dict(base)
            base["purpose"] = base["purpose"] + " " + role
    return base


def _readme_file_entries(directory: Path) -> list[str]:
    entries = []
    for p in sorted(directory.iterdir(), key=lambda x: (x.is_file(), x.name)):
        if _skip(p.name):
            continue
        if p.is_dir():
            entries.append(p.name + "/")
        elif p.name != "README.md":
            entries.append(p.name)
    return entries


def _render_readme(directory: Path, package: Path) -> str:
    guide = _guide_for(directory, package)
    stats = _dir_stats(directory)
    entries = _readme_file_entries(directory)
    rel = directory.relative_to(package).as_posix()
    title = "交付包总览" if rel == "." else rel
    lines = [f"# {title}", ""]
    lines.append(f"> 本说明由 `omicsflow/package_contract.py` 从目录实际内容模板化生成；"
                 f"文件数、图数、表数均为实时统计（非人工填写）。")
    lines.append("")
    lines.append("## 1. 目的")
    lines.append("")
    lines.append(guide["purpose"])
    lines.append("")
    lines.append(f"本目录直接包含 {stats['files']} 个文件：不同图 {stats['figures']} 个"
                 f"（同名 PNG/PDF 计 1）、不同表 {stats['tables']} 个（同名 TSV/XLSX 计 1）。")
    lines.append("")
    lines.append("## 2. 方法")
    lines.append("")
    lines.append(guide["method"])
    lines.append("")
    lines.append("软件、版本与关键参数见根目录 `SOFTWARE_VERSIONS.tsv` 与 `METHODS.md`。")
    lines.append("")
    lines.append("## 3. 文件清单")
    lines.append("")
    lines.append("以下条目与本目录实际内容逐项一致（`/` 结尾为子目录；不含本 README.md）：")
    lines.append("")
    for entry in entries:
        lines.append(f"- `{entry}`")
    if not entries:
        lines.append("- （本目录暂无其他文件）")
    lines.append("")
    lines.append("表格列义：列名与表头即定义基线，方法与参数见根目录 `METHODS.md`；"
                 "未逐列登记的列不做臆测定义（逐列中文定义随分析项绑定登记补齐）。")
    lines.append("## 4. 结果解读指南")
    lines.append("")
    lines.append(guide["guide"])
    lines.append("")
    lines.append("- 图件：同 stem 的 `.png` 为 300 dpi 位图、`.pdf` 为矢量版；图注与中英文说明见根目录 `figure_captions.tsv`。")
    lines.append("- 表格：同 stem 的 `.tsv` 与 `.xlsx` 内容一致，优先以 TSV 做程序化复算。")
    lines.append("")
    lines.append("## 5. 注意事项与局限")
    lines.append("")
    lines.append(guide["limits"])
    lines.append("")
    lines.append("- 本目录说明文字为模板化数据摘要，不构成临床诊断、因果结论或统计外推依据。")
    lines.append("- 未见文件或空目录不在此清单中虚增；所有计数均可由目录实际内容复核。")
    lines.append("")
    lines.append("## 6. 引用文献")
    lines.append("")
    lines.append(guide["refs"])
    lines.append("")
    return "\n".join(lines)


def _finalized_excluded(path: Path, package: Path) -> bool:
    """True when ``path`` sits in a directory finalize must not rewrite."""
    try:
        rel = path.relative_to(package).as_posix()
    except ValueError:
        return False
    parts = rel.split("/")
    if any(part in FINALIZE_EXCLUDE_PARTS for part in parts):
        return True
    return any(rel == d or rel.startswith(d + "/") for d in FINALIZE_EXCLUDE_DIRS)


def _convert_tables_to_xlsx(package: Path) -> int:
    """Every TSV/CSV table gets a sibling XLSX with identical cell values."""
    try:
        from openpyxl import Workbook
    except Exception:
        return 0
    converted = 0
    for path in _walk_files(package):
        if _ext(path.name) not in {".tsv", ".csv"}:
            continue
        if path.name.lower().endswith((".tsv.gz", ".csv.gz")):
            continue
        if _finalized_excluded(path, package):
            continue
        target = path.with_suffix(".xlsx")
        if target.is_file() and target.stat().st_mtime >= path.stat().st_mtime:
            continue
        try:
            delimiter = "\t" if path.suffix.lower() == ".tsv" else ","
            wb = Workbook(write_only=True)
            ws = wb.create_sheet("data")
            with path.open(encoding="utf-8-sig", newline="") as fh:
                reader = csv.reader(fh, delimiter=delimiter)
                for i, row in enumerate(reader):
                    if i >= 200000:
                        break
                    ws.append([_xlsx_cell(c) for c in row])
            wb.save(target)
            _xlsx_determinize(target)
            converted += 1
        except Exception:
            if target.exists():
                try:
                    target.unlink()
                except OSError:
                    pass
    return converted


def _xlsx_determinize(path: Path) -> None:
    """Rewrite an XLSX byte-deterministically.

    openpyxl stamps the zip entries and ``docProps/core.xml`` with the current time;
    gate 的复现判据对全部文件逐字节比对，故固定 zip 时间戳并中和 docProps 时间字段。
    """
    import zipfile
    fixed = (1980, 1, 1, 0, 0, 0)
    src = path.with_name(path.name + ".determinize.tmp")
    path.replace(src)
    try:
        with zipfile.ZipFile(src) as zin, \
                zipfile.ZipFile(path, "w", zipfile.ZIP_DEFLATED) as zout:
            for info in zin.infolist():
                data = zin.read(info.filename)
                if info.filename == "docProps/core.xml":
                    text = data.decode("utf-8", "replace")
                    text = re.sub(r"(<dcterms:(?:created|modified)[^>]*>)[^<]*(</dcterms:created>)",
                                  r"\g<1>2026-01-01T00:00:00Z\g<2>", text)
                    text = re.sub(r"(<dcterms:modified[^>]*>)[^<]*(</dcterms:modified>)",
                                  r"\g<1>2026-01-01T00:00:00Z\g<2>", text)
                    data = text.encode("utf-8")
                out = zipfile.ZipInfo(info.filename, date_time=fixed)
                out.compress_type = zipfile.ZIP_DEFLATED
                out.external_attr = info.external_attr
                zout.writestr(out, data)
    finally:
        src.unlink(missing_ok=True)


def _write_md5(root: Path) -> None:
    """MD5.txt：全包 sha256 清单（除自身），写于其他全部文件生成之后。"""
    rows = []
    for p in sorted(_walk_files(root)):
        if p.name == "MD5.txt":
            continue
        rows.append(f"{_sha256(p)}  {p.relative_to(root).as_posix()}")
    (root / "MD5.txt").write_text("\n".join(rows) + "\n", encoding="utf-8")


def _xlsx_cell(value: str):
    text = value.strip()
    if text == "":
        return None
    if re.fullmatch(r"-?\d+", text) and abs(int(text)) < 10**15:
        return int(text)
    if re.fullmatch(r"-?\d+\.\d+(?:[eE][-+]?\d+)?|-?\d+[eE][-+]?\d+", text):
        try:
            num = float(text)
            if num == num and abs(num) != float("inf"):
                return num
        except ValueError:
            pass
    return value


def _software_rows(package: Path, modality: str) -> list[list[str]]:
    rows: list[list[str]] = []
    seen: set[tuple[str, str]] = set()

    def add(name: str, version: str, role: str, source: str) -> None:
        name = str(name).strip()
        version = str(version).strip() or "未知"
        if not name:
            return
        key = (name, version)
        if key in seen:
            return
        seen.add(key)
        rows.append([name, version, role, source])

    def walk(obj, prefix: str = "", source: str = "") -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                if isinstance(v, (dict, list)):
                    walk(v, f"{prefix}{k}.", source)
                else:
                    add(f"{prefix}{k}", v, "运行时软件/环境版本", source)

    for rel in ("0.SupFile/software_versions.json", "98.SupFile/software_versions.json"):
        path = package / rel
        data = _read_json(path)
        if data:
            walk(data, source=rel)
    # role labels for common pipeline components (template, honest)
    role_map = {
        "fastp": "原始读段质控与过滤", "fastqc": "原始/过滤后读段质控",
        "multiqc": "质控报告汇总", "star": "RNA-seq 比对", "hisat2": "RNA-seq 比对",
        "samtools": "BAM 统计与索引", "featurecounts": "基因计数定量",
        "salmon": "转录本定量", "rmats": "可变剪切分析", "bcftools": "SNP/变异检测",
        "gatk": "SNP/变异检测", "cutadapt": "扩增子去引物/接头",
        "dada2": "16S 去噪与 ASV", "vsearch": "OTU 聚类", "sina/silva": "物种分类参考",
        "phyloseq": "扩增子群落统计", "vegan": "多样性/排序/PERMANOVA",
        "ancombc": "差异丰度 ANCOM-BC2", "maaslin2": "差异丰度 MaAsLin2",
        "lefser": "差异丰度 LEfSe", "aldex2": "差异丰度 ALDEx2",
        "picrust2": "功能预测", "deseq2": "差异表达", "edger": "差异表达",
        "limma": "差异表达/线性模型", "clusterprofiler": "富集分析",
        "fgsea": "GSEA 富集", "wgcna": "共表达网络", "scanpy": "单细胞分析",
        "seurat": "单细胞分析", "squidpy": "空间统计分析", "harmonypy": "批次整合",
        "scrublet": "双细胞检测", "singler": "细胞类型注释",
        "infercnvpy": "拷贝数推断", "infercnv": "拷贝数推断",
        "cellphonedb": "细胞通讯", "liana": "细胞通讯", "pyscenic": "转录因子调控网络",
        "cell2location": "空间去卷积", "tangram": "空间去卷积",
        "bayesspace": "空间域识别", "mixomics": "多组学整合", "mofa2": "多组学因子分析",
        "openpyxl": "表格 XLSX 导出", "matplotlib": "绘图", "numpy": "数值计算",
        "pandas": "表格处理", "scipy": "统计计算", "scikit-learn": "机器学习",
    }
    # Add registered tools from the modality item registry (version resolved from runtime where possible)
    try:
        import yaml
        items_path = Path(__file__).resolve().parents[1] / "docs" / "parity" / f"items_{modality}.yaml"
        if items_path.is_file():
            spec = yaml.safe_load(items_path.read_text(encoding="utf-8")) or {}
            for item in spec.get("items") or []:
                tool = str(item.get("tool") or "")
                for token in re.split(r"[+/、,，()（）\s]+", tool):
                    t = token.strip()
                    if not t or t.lower() in {"r", "or", "and"}:
                        continue
                    low = t.lower()
                    role = next((v for k, v in role_map.items() if k in low), f"{spec.get('display_name', modality)} 分析项 {item.get('id')}")
                    version = _runtime_version(t)
                    add(t, version, role, "docs/parity/items 注册表")
    except Exception:
        pass
    # Ensure key contract software is listed
    add("omicsflow", _runtime_version("omicsflow"), "交付流水线与包契约", "运行时环境")
    add("python", f"{os.sys.version_info.major}.{os.sys.version_info.minor}.{os.sys.version_info.micro}", "运行时", "当前进程")
    return sorted(rows, key=lambda r: (r[0].lower(), r[1]))


def _runtime_version(name: str) -> str:
    aliases = {
        "fastp": "fastp", "fastqc": "fastqc", "multiqc": "multiqc", "star": "STAR",
        "hisat2": "hisat2", "samtools": "samtools", "featurecounts": "featureCounts",
        "salmon": "salmon", "rmats": "rmats", "bcftools": "bcftools", "gatk": "gatk",
        "cutadapt": "cutadapt", "dada2": "dada2", "phyloseq": "phyloseq", "vegan": "vegan",
        "deseq2": "DESeq2", "edger": "edgeR", "limma": "limma", "wgcna": "WGCNA",
        "scanpy": "scanpy", "seurat": "Seurat", "squidpy": "squidpy", "harmony": "harmony",
        "scrublet": "scrublet", "singleR": "SingleR", "infercnvpy": "infercnvpy",
        "liana": "liana", "pyscenic": "pyscenic", "cell2location": "cell2location",
        "tangram": "tangram", "bayesspace": "BayesSpace", "mixomics": "mixOmics",
        "mofa2": "MOFA2", "openpyxl": "openpyxl", "matplotlib": "matplotlib", "numpy": "numpy",
        "pandas": "pandas", "scipy": "scipy", "scikit-learn": "scikit-learn",
        "clusterprofiler": "clusterProfiler", "fgsea": "fgsea", "gsva": "GSVA",
        "pyopenms": "pyopenms", "metaboanalystr": "MetaboAnalystR", "ropls": "ropls",
        "pls": "ropls", "cibersortx": "CIBERSORTx",
    }
    key = aliases.get(name.lower())
    if key:
        try:
            return importlib.metadata.version(key)
        except Exception:
            pass
    try:
        return importlib.metadata.version(name)
    except Exception:
        return "见 METHODS / 外部工具"


def _write_software_versions(package: Path, modality: str) -> None:
    rows = _software_rows(package, modality)
    lines = ["software\tversion\trole\tsource"] + ["\t".join(_tsv_cell(c) for c in r) for r in rows]
    (package / "SOFTWARE_VERSIONS.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")


def _tsv_cell(value: str) -> str:
    return str(value).replace("\t", " ").replace("\n", " ").strip()


def _collect_figure_metadata(package: Path) -> dict[str, dict]:
    meta: dict[str, dict] = {}

    def add_item(item: dict) -> None:
        rels = []
        for k in ("png", "pdf", "file_png", "file_pdf"):
            v = item.get(k)
            if v:
                rels.append(str(v))
        fid = str(item.get("id") or item.get("figure_id") or "")
        for rel in rels:
            stem = os.path.splitext(rel)[0]
            name = os.path.basename(stem)
            meta.setdefault(name, {
                "id": fid or name,
                "level": str(item.get("level") or ""),
                "title": str(item.get("title") or item.get("name") or ""),
                "title_en": str(item.get("title_en") or ""),
                "caption": str(item.get("caption") or item.get("caption_zh") or ""),
                "caption_en": str(item.get("caption_en") or ""),
                "how_to": str(item.get("how_to") or item.get("how_to_read_zh") or ""),
                "how_to_en": str(item.get("how_to_read_en") or ""),
                "method": str(item.get("method") or item.get("test") or ""),
                "params": json.dumps(item.get("params"), ensure_ascii=False) if isinstance(item.get("params"), dict) else str(item.get("params") or ""),
            })

    for path in _walk_files(package):
        if path.suffix.lower() != ".json":
            continue
        if "manifest" not in path.name.lower() and "figures" not in path.name.lower():
            continue
        data = _read_json(path)
        items = []
        if isinstance(data, list):
            items = data
        elif isinstance(data, dict):
            for key in ("figures", "items"):
                if isinstance(data.get(key), list):
                    items.extend(data[key])
        for item in items:
            if isinstance(item, dict):
                add_item(item)
    return meta


def _en_title_from_id(fid: str) -> str:
    tokens = re.split(r"[._\-\s]+", str(fid))
    skip = {"figures", "fig", "table", "tables"}
    words = [t for t in tokens if t and t.lower() not in skip and not re.fullmatch(r"\d+", t)]
    return " ".join(w[:1].upper() + w[1:] for w in words) or "Figure"


def _write_captions(package: Path, modality: str) -> None:
    meta = _collect_figure_metadata(package)
    rows = []
    fig_files = [p for p in _walk_files(package) if _ext(p.name) == ".png"]
    for path in sorted(fig_files, key=lambda p: p.relative_to(package).as_posix()):
        stem = path.stem
        rel = path.relative_to(package).as_posix()
        info = meta.get(stem) or {}
        title = info.get("title") or stem
        title_en = info.get("title_en") or _en_title_from_id(info.get("id") or stem)
        cap_zh = info.get("caption") or f"{title}（{rel}）。数值与统计见同层级结果表与方法说明。"
        cap_en = info.get("caption_en") or f"{title_en}. Values and statistics are provided in the accompanying tables and METHODS.md."
        how_zh = info.get("how_to") or "结合坐标轴、图例与统计标注阅读；定量以 TSV/XLSX 表为准。"
        how_en = info.get("how_to_en") or "Read with the axes, legend and statistical annotations; use TSV/XLSX tables for exact values."
        rows.append([rel, info.get("level") or rel.split("/")[0], info.get("id") or stem,
                     title, title_en, cap_zh, cap_en, how_zh, how_en,
                     info.get("method") or "", info.get("params") or "", modality])
    header = ["figure_file", "level", "figure_id", "title_zh", "title_en", "caption_zh",
              "caption_en", "how_to_zh", "how_to_en", "method", "params", "modality"]
    lines = ["\t".join(header)]
    for r in rows:
        lines.append("\t".join(_tsv_cell(c) for c in r))
    (package / "figure_captions.tsv").write_text("\n".join(lines) + "\n", encoding="utf-8")

    # table index
    trows = []
    for path in sorted(_walk_files(package), key=lambda p: p.relative_to(package).as_posix()):
        if _ext(path.name) != ".tsv":
            continue
        rel = path.relative_to(package).as_posix()
        if rel in ("figure_captions.tsv", "SOFTWARE_VERSIONS.tsv", "table_index.tsv"):
            continue
        cols = ""
        rows_n = 0
        try:
            with path.open(encoding="utf-8-sig", newline="") as fh:
                reader = csv.reader(fh, delimiter="\t")
                header_row = next(reader, [])
                cols = "; ".join(header_row[:30])
                rows_n = sum(1 for _ in reader)
        except Exception:
            pass
        trows.append([rel, rel.split("/")[0], os.path.basename(rel), rows_n, cols])
    tlines = ["\t".join(["table_file", "level", "table_id", "n_rows", "columns"])]
    for r in trows:
        tlines.append("\t".join(_tsv_cell(c) for c in r))
    (package / "table_index.tsv").write_text("\n".join(tlines) + "\n", encoding="utf-8")


def _render_methods(package: Path, modality: str) -> str:
    data = _read_json(package / "delivery.json") or {}
    lines = [
        "# METHODS — 方法与软件版本",
        "",
        f"> 模态：{modality}；项目：{data.get('project', package.name)}；"
        f"生成时间沿用交付记录：{data.get('created', '见 delivery.json')}。",
        "> 本文件由交付包实际清单与注册表模板化生成，不调用语言模型；软件版本来自包内记录与运行时环境。",
        "",
        "## 1. 流程总览",
        "",
    ]
    levels = sorted({p.relative_to(package).parts[0] for p in _walk_files(package)
                     if len(p.relative_to(package).parts) > 1}, key=lambda s: s)
    for level in levels:
        guide = LEVEL_GUIDES.get(level)
        if guide:
            lines.append(f"- **{level}**：{guide['purpose']} 方法：{guide['method']}")
    lines += ["", "## 2. 逐层参数与结果文件", ""]
    for level in levels:
        ldir = package / level
        if not ldir.is_dir():
            continue
        st = _dir_stats(ldir)
        lines.append(f"### {level}（{st['files']} 文件 / {st['figures']} 图 / {st['tables']} 表）")
        lines.append("")
        guide = LEVEL_GUIDES.get(level)
        if guide:
            lines.append(f"- 方法：{guide['method']}")
            lines.append(f"- 局限：{guide['limits']}")
        lines.append("- 文件清单与逐文件说明见该目录 `README.md`；逐图说明见根目录 `figure_captions.tsv`。")
        lines.append("")
    lines += ["## 3. 软件版本锁定", "", "| software | version | role | source |", "|---|---|---|---|"]
    sv = package / "SOFTWARE_VERSIONS.tsv"
    if sv.is_file():
        try:
            with sv.open(encoding="utf-8", newline="") as fh:
                reader = csv.DictReader(fh, delimiter="\t")
                for row in reader:
                    lines.append(f"| {row.get('software', '')} | {row.get('version', '')} | {row.get('role', '')} | {row.get('source', '')} |")
        except Exception:
            pass
    lines += ["", "## 4. 已知局限披露", "",
              "- 所有结论基于所给输入数据与预设阈值；样本量小、批次混杂、参考库版本差异均会影响数值。",
              "- 富集与通路分析受基因集版本和背景基因集影响；KEGG 相关产出采用开放替代，许可决策见仓库 `docs/LICENSE_DECISIONS.md`。",
              "- 自动化解读文字为模板化数据摘要，不构成临床诊断或因果结论。",
              "- 图表用于阅读展示，精确数值以 TSV/XLSX 表为准。", ""]
    return "\n".join(lines)


def _render_qc_summary(package: Path, modality: str) -> str:
    lines = [
        "# QC_SUMMARY — 质控结论页",
        "",
        "> 由交付包内实际 QC 记录与结果文件模板化生成，数字来自包内 JSON/表格，不调用语言模型。",
        "",
        "## 1. 输入校验与样本表核对",
        "",
    ]
    found = False
    for path in _walk_files(package):
        if path.suffix.lower() != ".json":
            continue
        name = path.name.lower()
        if not any(k in name for k in ("qc", "validation", "input_validation")):
            continue
        rel = path.relative_to(package).as_posix()
        if rel.startswith(("0.SupFile/crosscheck_pack", "repro/", "SOFTWARE")):
            continue
        data = _read_json(path)
        if not isinstance(data, dict):
            continue
        found = True
        lines.append(f"### `{rel}`")
        lines.append("")
        summary_keys = []
        for key in ("status", "verdict", "recommend_delivery", "n_samples", "n_cells_raw",
                    "n_cells_after_qc_filter", "n_genes_raw", "n_genes_filtered",
                    "n_features_raw", "n_features_filtered", "n_spots_raw", "n_spots_filtered",
                    "n_genes", "n_both", "gene_spearman", "set_spearman", "doublet_count",
                    "doublet_rate", "group_min_spearman", "issues", "warnings", "not_assessed"):
            if key in data:
                value = data[key]
                if isinstance(value, (dict, list)):
                    value = json.dumps(value, ensure_ascii=False)
                summary_keys.append(f"- **{key}**：{str(value)[:500]}")
        lines.extend(summary_keys or ["- （该 QC 记录为详细结构，见原 JSON）"])
        lines.append("")
    if not found:
        lines.append("- 包内未发现独立 QC JSON；请参考 1.QC/ 与 0.SupFile/ 中的质控表。")
        lines.append("")
    lines += ["## 2. 质控图与表", ""]
    qc_files = []
    for level in ("1.QC", "02.QC", "2.Mapping"):
        d = package / level
        if d.is_dir():
            for p in sorted(_walk_files(d)):
                if _ext(p.name) in {".png", ".pdf", ".tsv", ".xlsx"}:
                    qc_files.append(p.relative_to(package).as_posix())
    if qc_files:
        for rel in qc_files[:60]:
            lines.append(f"- `{rel}`")
        if len(qc_files) > 60:
            lines.append(f"- …… 其余 {len(qc_files) - 60} 个见对应目录 README.md 与表格索引 `table_index.tsv`")
    else:
        lines.append("- 本包质控材料位于对应编号目录，见该目录 README.md。")
    lines += ["", "## 3. 结论与局限", "",
              "- 质控结论用于判断数据是否适合下游分析，不替代实验设计审查。",
              "- 样本量小、批次效应或低测序深度可能降低统计功效；具体警告见各 QC JSON 的 issues/warnings。",
              "- 本页数字均可由包内对应 JSON/表格复核。", ""]
    return "\n".join(lines)


def _render_tree_html(package: Path) -> str:
    files = [p.relative_to(package).as_posix() for p in _walk_files(package)]
    tree: dict = {}
    for rel in files:
        node = tree
        parts = rel.split("/")
        for part in parts[:-1]:
            node = node.setdefault(part, {})
        node.setdefault("__files__", []).append((parts[-1], rel))

    def render(node: dict, name: str, depth: int) -> str:
        esc = html.escape(name)
        pad = "  " * depth
        out = [f'{pad}<details{" open" if depth <= 1 else ""}><summary>{esc}/</summary><ul>']
        for fname, rel in sorted(node.get("__files__", [])):
            out.append(f'{pad}  <li><a href="{html.escape(rel)}">{html.escape(fname)}</a></li>')
        for key in sorted(k for k in node if k != "__files__"):
            out.append(render(node[key], key, depth + 1))
        out.append(f"{pad}</ul></details>")
        return "\n".join(out)

    body = render(tree, package.name, 0)
    total = len(files)
    return (
        "<!DOCTYPE html><html lang=\"zh-CN\"><head><meta charset=\"utf-8\">"
        "<title>结果目录树 / Result tree</title><style>"
        "body{font-family:-apple-system,'PingFang SC','Noto Sans CJK SC',sans-serif;margin:32px;color:#1f2933;line-height:1.6}"
        "a{color:#1d4ed8;text-decoration:none}summary{cursor:pointer;font-weight:600}"
        "ul{list-style:none;padding-left:1.4em}li{margin:2px 0}h1{font-size:20px}"
        "</style></head><body><h1>结果目录树 / Result tree</h1>"
        f"<p>共 {total} 个文件（实时扫描目录生成，可点击打开；离线可用）。</p>{body}</body></html>\n"
    )


def _find_report_html(package: Path) -> Path | None:
    candidates = [
        package / "6.Report" / "report.html",
        package / "99.Report" / "report.html",
        package / "99.Report" / "index.html",
        package / "6.Report" / "index.html",
        package / "report.html",
    ]
    for p in candidates:
        if p.is_file() and p.stat().st_size > 300:
            return p
    return None


def _ensure_report_index(package: Path) -> None:
    target = package / "Report" / "index.html"
    if target.is_file() and target.stat().st_size > 300:
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    src = _find_report_html(package)
    if src is not None:
        shutil.copyfile(src, target)
        return
    figs = [p.relative_to(package).as_posix() for p in _walk_files(package) if _ext(p.name) == ".png"]
    items = "".join(
        f'<figure><img src="../{html.escape(rel)}" alt="{html.escape(os.path.basename(rel))}" style="max-width:100%">'
        f"<figcaption>{html.escape(os.path.basename(rel))}</figcaption></figure>"
        for rel in figs[:12]
    )
    target.write_text(
        "<!DOCTYPE html><html lang=\"zh-CN\"><head><meta charset=\"utf-8\">"
        "<title>交付报告 / Delivery report</title><style>"
        "body{font-family:-apple-system,'PingFang SC','Noto Sans CJK SC',sans-serif;max-width:980px;margin:40px auto;padding:0 24px;color:#1f2933;line-height:1.7}"
        "figure{margin:24px 0}figcaption{font-size:13px;color:#52606d}"
        "</style></head><body><h1>交付报告 / Delivery report</h1>"
        "<p>本报告为离线单页摘要；完整图表与说明见包根 <code>README.md</code>、<code>METHODS.md</code>、"
        "<code>QC_SUMMARY.md</code>、<code>result_tree.html</code>。</p>"
        f"{items}</body></html>\n",
        encoding="utf-8",
    )


def _collect_input_checksums(package: Path) -> list[tuple[str, str]]:
    data = _read_json(package / "delivery.json") or {}
    rows: list[tuple[str, str]] = []

    def add(path: Path, rel: str) -> None:
        try:
            rows.append((_sha256(path), rel))
        except OSError:
            pass

    seen: set[str] = set()
    for sub in ("0.SupFile/inputs", "98.SupFile/inputs"):
        base = package / sub
        if base.is_dir():
            for p in _walk_files(base):
                rel = p.relative_to(package).as_posix()
                if p.stat().st_size <= 200 * 1024 * 1024 and rel not in seen:
                    seen.add(rel)
                    add(p, rel)
    # Explicit input metadata recorded in delivery.json (counts/samples path/hash)
    recorded = data.get("inputs") or data.get("input_checksums")
    if isinstance(recorded, dict):
        for name, value in recorded.items():
            if isinstance(value, str) and re.fullmatch(r"[0-9a-f]{64}", value):
                rows.append((value, f"delivery.json:{name}"))
    if not rows and (package / "delivery.json").is_file():
        rows.append((_sha256(package / "delivery.json"), "delivery.json"))
    return sorted(set(rows), key=lambda r: r[1])


def _write_repro(package: Path, modality: str) -> None:
    repro = package / "repro"
    repro.mkdir(parents=True, exist_ok=True)
    data = _read_json(package / "delivery.json") or {}
    cmd = data.get("repro_command") or data.get("command") or ""
    if isinstance(cmd, list):
        cmd = " ".join(str(c) for c in cmd)
    cmd = str(cmd).strip()
    if not cmd:
        cmd = ("# 用你的订单文件一键复现：\n"
               "python -m omicsflow order run order.yaml --out <交付目录>\n"
               "# 或按 METHODS.md 所载流程逐层重跑；本交付的输入与校验和见下。")
    script = (
        "#!/usr/bin/env bash\n"
        "# 一条命令复现本交付包（P1 O4）：先核对输入校验和，再按记录的流程命令重跑。\n"
        "set -euo pipefail\n"
        "HERE=\"$(cd \"$(dirname \"${BASH_SOURCE[0]}\")\" && pwd)\"\n"
        "PKG=\"$(cd \"$HERE/..\" && pwd)\"\n"
        "cd \"$HERE\"\n"
        "if [ -f input_checksums.sha256 ] && command -v shasum >/dev/null 2>&1; then\n"
        "  shasum -a 256 -c input_checksums.sha256 >/dev/null\n"
        "fi\n"
        f"# 交付记录中的复现命令（模态：{modality}；项目：{data.get('project', package.name)}）\n"
        f"{cmd}\n"
    )
    path = repro / "run.sh"
    path.write_text(script, encoding="utf-8")
    path.chmod(0o755)
    if (package / "SOFTWARE_VERSIONS.tsv").is_file():
        shutil.copyfile(package / "SOFTWARE_VERSIONS.tsv", repro / "versions.lock")
    else:
        (repro / "versions.lock").write_text("# versions lock unavailable\n", encoding="utf-8")
    sums = _collect_input_checksums(package)
    lines = [f"{digest}  {rel}" for digest, rel in sums]
    (repro / "input_checksums.sha256").write_text("\n".join(lines) + ("\n" if lines else ""), encoding="utf-8")


def finalize_package(package: str | Path, modality: str | None = None) -> dict:
    """Bring a delivery package up to the P1 O4/O9a contract.

    单遍产出对相同输入状态确定（gate 复现判据在全新交付树上各跑一遍，逐字节一致）。
    对已 finalize 过的包重复运行时，上一遍生成的 README/MD5 会进入计数并在第二遍收敛；
    因此幂等指「不写当前时间、沿用 delivery.json 的 created」，计数以交付时的单遍结果为准。
    顺序保证单遍输出确定：先写所有将被转换的表格（SOFTWARE_VERSIONS/figure_captions/
    table_index），再统一 TSV→XLSX，然后引用计数的方法与摘要、README 清单、refresh，
    最后 MD5 覆盖全部终态文件。
    """
    root = Path(package)
    if not root.is_dir():
        raise FileNotFoundError(f"交付包不存在：{root}")
    mod = _package_modality(root, modality)
    _write_software_versions(root, mod)
    _write_captions(root, mod)
    (root / "QC_SUMMARY.md").write_text(_render_qc_summary(root, mod), encoding="utf-8")
    converted = _convert_tables_to_xlsx(root)
    _ensure_report_index(root)
    _write_repro(root, mod)
    # result tree after tables converted
    (root / "result_tree.html").write_text(_render_tree_html(root), encoding="utf-8")
    (root / "METHODS.md").write_text(_render_methods(root, mod), encoding="utf-8")
    # READMEs: bottom-up so that file lists include generated README siblings and nothing stale
    dirs = [Path(dirpath) for dirpath, dirnames, _ in os.walk(root)
            if not any(_skip(d) for d in dirnames) or True]
    dirs = [d for d in dirs if not any(_skip(part) for part in d.relative_to(root).parts)
            and not _finalized_excluded(d, root)]
    for d in sorted(dirs, key=lambda p: len(p.parts), reverse=True):
        (d / "README.md").write_text(_render_readme(d, root), encoding="utf-8")
    # second pass regenerates parent file lists (README of subdirs already present; file entries exclude README.md)
    for d in sorted(dirs, key=lambda p: len(p.parts), reverse=True):
        (d / "README.md").write_text(_render_readme(d, root), encoding="utf-8")
    # refresh manifest counts/browser if deliver.refresh is available
    try:
        from .deliver import refresh
        data = _read_json(root / "delivery.json")
        if data is not None:
            refresh(root, data, timestamp=data.get("refreshed") or data.get("created"))
    except Exception:
        pass
    # MD5 覆盖全部生成文件；根 README 需列出 MD5.txt；最后重写 MD5 使其对最终
    # README.md 也逐字节准确（第二次写入仅 README 一行不同，确定性不变）。
    _write_md5(root)
    (root / "README.md").write_text(_render_readme(root, root), encoding="utf-8")
    _write_md5(root)
    return {"package": str(root), "modality": mod, "xlsx_converted": converted,
            "files": len(_walk_files(root))}


# ---------------------------------------------------------------------------
# Contract checker
# ---------------------------------------------------------------------------
SECTION_RE = {
    "目的": re.compile(r"^##\s*(?:[1-6][.、]\s*)?目的"),
    "方法": re.compile(r"^##\s*(?:[1-6][.、]\s*)?方法"),
    "文件清单": re.compile(r"^##\s*(?:[1-6][.、]\s*)?文件清单"),
    "结果解读": re.compile(r"^##\s*(?:[1-6][.、]\s*)?结果解读"),
    "注意事项": re.compile(r"^##\s*(?:[1-6][.、]\s*)?注意事项"),
    "引用": re.compile(r"^##\s*(?:[1-6][.、]\s*)?引用"),
}
LIST_ENTRY_RE = re.compile(r"^- `(.+?)`\s*$")


def _readme_entries(text: str) -> list[str]:
    entries = []
    in_list = False
    for line in text.splitlines():
        if SECTION_RE["文件清单"].match(line):
            in_list = True
            continue
        if in_list and line.startswith("## "):
            break
        if in_list:
            m = LIST_ENTRY_RE.fullmatch(line.rstrip())
            if m:
                entries.append(m.group(1))
    return entries


def check_readmes(root: Path) -> dict:
    """Inspect six ordered sections, direct children and per-column definitions."""
    root = Path(root)
    problems = []
    count = 0
    if root.is_symlink() or not root.is_dir():
        return {"passed": False, "dirs": 0, "problems": ["missing or linked package"]}
    pending = [root]
    while pending:
        d = pending.pop()
        rel = d.relative_to(root).as_posix()
        entries = list(d.iterdir())
        if any(p.is_symlink() for p in entries):
            problems.append(f"{rel}: symlink in package")
            continue
        pending.extend(p for p in entries if p.is_dir() and not _skip(p.name))
        actual = _readme_file_entries(d)
        if not actual:
            continue
        count += 1
        name = f"{rel}/README.md"
        try:
            text = (d / "README.md").read_text(encoding="utf-8")
        except (OSError, UnicodeError):
            problems.append(f"{name}: missing or unreadable")
            continue
        lines = text.splitlines()
        headers = [(idx, label) for idx,line in enumerate(lines)
                   for label, pattern in SECTION_RE.items() if pattern.match(line)]
        if [label for _,label in headers] != list(SECTION_RE):
            problems.append(f"{name}: six sections required once in order")
            continue
        sections = {}
        for (idx,label), (end,_) in zip(headers, headers[1:] + [(len(lines), "")]):
            sections[label] = "\n".join(lines[idx+1:end]).strip()
            if not sections[label] or re.search(
                r"\{\{|\b(?:TODO|TBD|placeholder)\b|待实现|待填写|按实现补全|默认值待|占位",
                sections[label], re.I
            ):
                problems.append(f"{name}: empty or pending {label}")
        listed = _readme_entries(text)
        if sorted(listed) != sorted(actual):
            problems.append(f"{name}: inventory mismatch, missing {sorted(set(actual)-set(listed))[:3]}, "
                            f"extra {sorted(set(listed)-set(actual))[:3]}, duplicates {len(listed)-len(set(listed))}")
        # Each table's column definitions follow its own list entry. A paired
        # workbook shares the delimited file's definitions.
        blocks = re.split(r"(?m)^- `([^`\n]+)`[ \t]*$", sections["文件清单"])
        inventory = dict(zip(blocks[1::2], blocks[2::2]))
        for item in actual:
            if item.lower().endswith((".xls", ".xlsx")):
                if not any((d/item).with_suffix(ext).is_file() for ext in (".tsv",".csv")):
                    problems.append(f"{name}: {item} lacks delimited sibling")
                continue
            if not item.lower().endswith((".tsv", ".csv")):
                continue
            try:
                with (d/item).open(encoding="utf-8-sig", newline="") as fh:
                    reader = csv.reader(fh, delimiter="\t" if item.lower().endswith(".tsv") else ",")
                    columns = next(reader)
                    first = next(reader)
                    if not columns or not all(columns) or len(columns)!=len(set(columns)) or len(first)!=len(columns):
                        raise ValueError("bad header or first row")
            except (OSError, UnicodeError, StopIteration, ValueError, csv.Error):
                problems.append(f"{name}: {item} unreadable or empty")
                continue
            fields = re.findall(r"(?m)^  - `([^`\n]+)`[ \t]+\S.*$", inventory.get(item,""))
            if fields != columns:
                problems.append(f"{name}: {item} column definitions do not match header")
    if not count:
        problems.append("no results found")
    return {"passed": not problems, "dirs": count, "problems": problems}


def check_package(package: str | Path, *, modality: str | None = None) -> dict:
    """Machine check of the O4/O9a contract. Returns passed + problems + counts."""
    root = Path(package)
    problems: list[str] = []
    if not root.is_dir():
        return {"passed": False, "problems": [f"package missing: {root}"], "dirs": 0, "files": 0}

    for rel in REQUIRED_TOP_LEVEL:
        p = root / rel
        if not p.is_file() or p.stat().st_size == 0:
            problems.append(f"missing top-level file: {rel}")

    files = _walk_files(root)
    report = check_readmes(root)
    problems.extend(report["problems"])
    dirs_with_files = report["dirs"]

    # table TSV+ XLSX, figure PNG+PDF + 300dpi
    png_stems = {p.with_suffix("") for p in files if _ext(p.name) == ".png"}
    pdf_stems = {p.with_suffix("") for p in files if _ext(p.name) == ".pdf"}
    png_no_pdf = sorted(p.relative_to(root).as_posix() for p in png_stems - pdf_stems)
    if png_no_pdf:
        problems.append(f"png without pdf sibling: {len(png_no_pdf)} (e.g. {png_no_pdf[:3]})")
    pdf_no_png = sorted(p.relative_to(root).as_posix() for p in pdf_stems - png_stems)
    if pdf_no_png:
        problems.append(f"pdf without png sibling: {len(pdf_no_png)} (e.g. {pdf_no_png[:3]})")
    low_dpi = []
    try:
        from PIL import Image
        for p in files:
            if _ext(p.name) != ".png":
                continue
            try:
                with Image.open(p) as im:
                    dpi = im.info.get("dpi")
                if dpi is not None:
                    x = float(dpi[0]) if isinstance(dpi, (tuple, list)) else float(dpi)
                    if x < 299.0:
                        low_dpi.append(p.relative_to(root).as_posix())
            except Exception:
                continue
    except Exception:
        pass
    if low_dpi:
        problems.append(f"png below 300 dpi: {len(low_dpi)} (e.g. {low_dpi[:3]})")
    tsv_stems = {p.with_suffix("") for p in files if _ext(p.name) == ".tsv"}
    xlsx_stems = {p.with_suffix("") for p in files if _ext(p.name) == ".xlsx"}
    tsv_no_xlsx = sorted(p.relative_to(root).as_posix() for p in tsv_stems - xlsx_stems)
    if tsv_no_xlsx:
        problems.append(f"tsv without xlsx sibling: {len(tsv_no_xlsx)} (e.g. {tsv_no_xlsx[:3]})")

    # bilingual captions coverage
    captions = root / "figure_captions.tsv"
    if captions.is_file():
        try:
            with captions.open(encoding="utf-8", newline="") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            covered = {r.get("figure_file") for r in rows}
            png_rels = {p.relative_to(root).as_posix() for p in files if _ext(p.name) == ".png"}
            uncovered = png_rels - covered
            if uncovered:
                problems.append(f"figures without caption row: {len(uncovered)} (e.g. {sorted(uncovered)[:3]})")
            for r in rows[:2000]:
                if not (r.get("caption_zh") or "").strip() or not (r.get("caption_en") or "").strip():
                    problems.append(f"caption missing zh/en: {r.get('figure_file')}")
                    break
        except Exception as exc:
            problems.append(f"figure_captions.tsv unreadable: {exc}")
    elif not any("caption" in p for p in problems):
        problems.append("missing figure_captions.tsv")

    return {
        "passed": not problems,
        "problems": problems,
        "dirs": dirs_with_files,
        "files": len(files),
        "modality": modality or _package_modality(root),
    }
