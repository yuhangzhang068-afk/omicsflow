# 范围声明（OmicsFlow）

## 包含的分析（仅限已验证范围）
- **rnaseq**：RNA-seq 差异分析（计数矩阵→差异+交付）（输入为已给定的计数矩阵；不含测序与湿实验。）
- **enrichment**：基因集富集（GSEA prerank，离线 GMT）（使用已校验的 MSigDB Hallmark 或 GO GMT；KEGG 需客户自备有许可的 GMT。）

## 不包含 / 未验证内容
- 上游测序流程（nf-core/rnaseq、nf-core/ampliseq 或 DADA2 容器）默认不运行，除非另行约定并完成验证。
- 不生成生物学结论，不提供临床诊断或医疗建议；生物学解读由客户/项目负责人撰写。
- 未经验证的分析类型不列入交付；已标记 [~] 的论文数字回归需客户或 Claude 另行执行。
- KEGG 等许可受限数据库不内置；客户需自行提供有权的本地 GMT。
- 不包含测序、湿实验、耗材与样本运输费用。

## 假设与限制
- 输入文件由客户按《数据接收清单》提供；数据格式错误会在校验阶段一次性列出并停止。
- 统计阈值为预登记默认值（见 docs/QC_RULES.md、docs/KNOWN_TRUTH_RULES.md、docs/AMPLICON_RULES.md、
  docs/METABOLOMICS_RULES.md），变更需要在《变更与重跑记录》中登记。
- 交付后 1 次范围内的重跑（因客户输入更正引起）可按约定执行；新增分析按新报价。

客户确认：______　日期：______
