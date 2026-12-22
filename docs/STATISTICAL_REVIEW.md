# OmicsFlow 独立统计审查材料（OP 6.3）

版本：0.2.0　编制日期：2026-12-16
用途：交给独立统计/生信专家或另一模型（Codex / GPT 等）书面审查。**全文不含真实数据或未公开数据**；所有输入均为固定随机种子的合成数据，或公开登记信息中的方法设定，不含原始观测。
审查请求：逐节给出“通过 / 需修改 / 不适用”，指出必须修改项并说明理由；不要改写代码。

## 1. 产品边界与声明的服务范围

OmicsFlow 输出中文/英文 HTML 报告、标准化交付包、方法学说明与免责声明。当前纳入范围：
转录组差异表达（PyDESeq2）、基因集预排序富集（GSEA，gseapy）、16S 扩增子下游（α/β 多样性、PERMANOVA/PERMDISP、四方法差异丰度共识）、代谢组（缺失过滤、KNN/中位数插补、PQN、log2、线性模型/比值家族、PLS-DA 交叉验证）、数值核对（claims pack 对报告数字与产物逐项核对）。
**不纳入**：临床诊断、因果推断、多重比较之外的事后调参、真实患者/课题数据云端上传。

## 2. 预登记与规则文件

所有分析阈值在运行前写入规则文件且不按结果调整：
`docs/KNOWN_TRUTH_RULES.md`、`docs/METABOLOMICS_RULES.md`、`docs/AMPLICON_RULES.md`、`docs/QC_RULES.md`、`docs/CONSISTENCY_RULES.md`。
请审查：阈值（如 α、FDR、min_size/max_size、过滤比例）是否预先合理，是否有可被指为“看结果定标准”的表述。

## 3. 合成数据的已知真值基准（只列设计，不含原始数据）

### 3.1 转录组（RNA-seq）
- 设计 A（混合）：8,000 基因 × 12 样本（6 vs 6），800 个真 DE（200 强 |log2FC|=2、300 中 1.0、300 弱 0.5；各半上调/下调），7,200 个 null。计数由负二项生成（基因基线 LogNormal，文库因子 LogNormal，基因离散度 0.02+1/均值 乘 LogNormal 噪声）。
- 设计 B（纯 null）：同尺寸，全部无差异，用于检查 p 值校准。
- 引擎：PyDESeq2 0.7.0，主阈值 padj<0.05。指标：recall_strong/moderate/weak、fpr_null、fdp、direction、纯 null 显著数。
- 实测：strong 召回 1.000，moderate 0.893，null FPR 0.0065，FDP 0.0728，方向 1.000，纯 null 显著 0 个（详见 `docs/BENCHMARK_KNOWN_TRUTH.md`）。
- 另与 R limma/edgeR/DESeq2 独立参考对照（`docs/CONSISTENCY_RULES.md`、`docs/BENCHMARK_CONSISTENCY.md`）。

### 3.2 代谢组
- 设计：120 代谢物 × 24 样本 + 6 QC；模块与个体噪声 sd=0.25 log2；5% 缺失 + 额外 mask 5%；预登记线性模型/比值家族、PLS-DA 5 折×3 重复、QC 中位 CV。
- 实测（seeds 20261220/20261221）：线性调用 20 TP/0 FP（召回 1.000、FPR 0.000、方向 1.000、FDP 0.000）；比值调用 6 个中 5 TP/1 FP（召回 1.000、FPR 0.200，边界情形）；PLS-DA 混合 CV 平衡准确率 1.000，纯 null 0.5056；QC 中位 CV 22.38%。
- 独立参考：R lm p 最大差 4.98e-14；自写 KNN 插补 log2 RMSE 0.3744 vs R impute 0.3105（1.206×，预登记上限 1.25）；PQN 因子最大相对差 4.95e-7。

### 3.3 16S 扩增子
- 设计：合成菌群成对计数，已知 planted 差异；过滤后做 CLR、Bray-Curtis/ Jaccard/ Aitchison、PERMANOVA 与 PERMDISP（999 次置换，固定 seed），四方法差异丰度（ANCOM-BC2、MaAsLin2、LinDA、ALDEx2，q<0.10，≥2 方法显著且方向一致）。仅有阴性对照/低生物量提示逻辑。
- 实测：known truth 召回 1.000、FPR 0.05、方向 1.000；Bray-Curtis PERMANOVA F=11.797、R²=0.4573、p=0.001；与 R vegan 2.7.6 对照 PASS。

## 4. 统计方法细节

### 4.1 差异表达与富集
- 标准化/离散度/检验交给 PyDESeq2；OmicsFlow 只做输入校验、设计公式拼装（支持协变量）、结果标准化列与排序。alpha 默认 0.1（可改）。
- GSEA 使用 gseapy.prerank，排序指标 stat（默认），min_size=10/max_size=500，permutation_num=1000，seed=123，FDR q<0.25。BH 与置换检验由上游包实现，本产品未重写。

### 4.2 代谢组
- 缺失 >50% 过滤；KNN 在 log2 尺度（k=5，距离权重 1/(d+1e-6)，邻居不足回退 median）；PQN 参考谱为 QC（≥3 QC）或全样本中位数；log2。
- 线性模型：每个 feature 拟合 OLS `y ~ group + covariates`，双侧 t 检验，自由度 n − rank(X)，全部通过过滤的 feature 作为家族做 BH FDR；比值家族使用归一化 log2 相减，同样 OLS + 家族内 BH；q<0.05。
- PLS-DA：外层分层 K 折×R 重复（默认 5×3，seed 123），每折训练集内完成 auto-scaling、可选单因素 ANOVA F top-k、内层交叉验证选成分数（1..3），再拟合预测测试折；报告平衡准确率、灵敏度、特异度、CV Q²（1−SS_res/SS_tot）与 in-sample 准确率（仅参考）。请重点审查 CV Q² 的定义、类别不平衡时选择平衡准确率是否充分、以及缺失比例过滤在 CV 之前使用全数据是否会被批为轻度泄漏（当前过滤无监督、仅依缺失率）。

### 4.3 16S
- 过滤：总计数 ≥10 且 ≥10% 样本检出。α 多样性按原始计数；β 距离与 PERMANOVA 用过滤后计数（Bray/Jaccard）或 CLR（Aitchison）。
- PERMANOVA p=(1+#{F_perm≥F_obs})/(permutations+1)，固定 seed；PERMDISP 用 PCoA 正轴到质心欧氏距离做 ANOVA F 置换。二者同时显著时报告警示“可能由组内离散度驱动”。
- 差异丰度不做额外 R 侧过滤；每方法 q<0.10；≥2 方法可用且显著、方向一致才算 consensus；方法失败不凑数。

## 5. 报告与数值核对（claims pack）

- 报告中的每个关键数值可用 claims pack 与交付产物逐项核对（VERIFIED/REFUTED/UNVERIFIABLE/INVALID 四态）；demo 为 24/24 VERIFIED、0 REFUTED、0 UNVERIFIABLE。
- 报告顶部徽章三态如实反映核对状态；免责声明与方法学说明自动生成，不写结论性因果用语。
- 请审查：claims pack 的核对覆盖面是否充分（是否可能只核对报告里的数字而漏掉图/表或方法学文本）；四态定义是否严谨。

## 6. 已知风险与未验证项（请优先批评）

1. 16S 共识规则把四个方法各自的 q 值简单组合，未做跨方法相关性的多重性校正；是否需额外全局性声明？
2. 代谢组 PLS-DA 在组间样本数少时（每组 2–4）成分选择不稳定；当前仅固定最大 3 个成分与内层 CV，是否有更稳妥替代（如不做 PLS-DA 或强制重复多次 seed 汇总）？
3. 差异表达 α 默认 0.1 偏宽松；报告是否必须把 0.05 与 0.1 的敏感性同时呈现？
4. KNN 插补在缺失非随机（MNAR，如低丰度低于检测限）时可能低估方差；当前仅固定 K=5，是否需要敏感性分析或改为 left-censored 方法？
5. 合成基准真值由同一脚本内部生成并判定，存在“自证”循环；请评估已知真值证据的独立性，以及是否应引入第三方公开数据集回归。
6. 统计审查文档和 CI 只能证明流程与数值一致，不能替代领域专家对每个真实项目的设计审查；请列出交付前必须人工确认的检查清单。

## 7. 期望审查产出格式

请按节输出：
- 结论（通过 / 需修改 / 不适用）
- 若需修改：问题、影响、最小必要修改、验证方式
- 是否同意第 6 节的未验证项与风险清单，以及遗漏的风险
