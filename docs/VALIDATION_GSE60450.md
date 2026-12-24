# GSE60450 与原论文核对

原论文：Fu NY, Rios AC, Pal B, et al. EGF-mediated induction of Mcl-1 at the switch to lactation is essential
for alveolar cell survival. *Nat Cell Biol* 2015;17:365–375. doi:10.1038/ncb3117。
数据：GSE60450 / PRJNA258286，FVB/N 小鼠乳腺分选的 basal（MaSC/basal）与 luminal 细胞；处女、妊娠 18.5 天、
泌乳 2 天；每组 2 个独立分选，共 12 个单端文库。

本文件第 1、2 节在全量数据运行之前写定并单独提交。写定之后不增删条目、不改判定标准、不为凑一致调整阈值。

## 1. 分析设定（运行前固定）

- 流程：fastp → salmon（GENCODE M39 转录组，基因组 GRCm39 作 decoy）→ tximport（lengthScaledTPM）→
  pydeseq2（分组因子 `group`，六个水平）→ 富集。
- 样本表与比较：`datasets/gse60450/samplesheet.csv`、`datasets/gse60450/contrasts.yaml`。
  L-vs-P = 泌乳对妊娠；L-vs-V = 泌乳对处女。
- “显著”= 结果表中 padj < 0.05；倍数取结果表的 log2FoldChange；表达高低按 `2.Mapping/salmon/gene_tpm.tsv`
  的组内平均 TPM。流程运行用默认参数，上述阈值只在读结果表时使用。
- 判定取值：一致 / 不一致 / 无法核对，并写明数值与原因。

## 2. 核对条目（运行前写定）

| 编号 | 原文结论 | 出处 | 比较 | 判定标准 |
|---|---|---|---|---|
| C1 | 妊娠到泌乳的表达变化，luminal 明显大于 basal | 图 6a 及正文 | 两个 L-vs-P | luminal 显著且 \|log2FC\|≥1 的基因数 ≥ basal 的 1.5 倍 |
| C2 | 两群细胞的差异基因重叠很少 | 图 6a 及正文 | 两个 L-vs-P | 上述两个基因集的交集 < 较小集合的 50% |
| C3 | luminal 中 Mcl1 转录本在泌乳期略有下降（约两倍以内） | 图 6b、补充图 1f | luminal L-vs-P | Mcl1 log2FC 在 −2 到 0 之间 |
| C4 | luminal 中 Egf 是上调最强的基因之一（原文列第六） | 正文、图 6b、补充图 4a | luminal L-vs-P | Egf 显著上调，且按 log2FC 在显著上调基因中排名前 10（记录实际名次） |
| C5 | luminal 中 Egf mRNA 大幅升高（qRT-PCR >100 倍） | 图 6c | luminal L-vs-P | Egf 显著且 log2FC ≥ 3（记录实际倍数；原文为 qRT-PCR，量级不要求相同） |
| C6 | Egf 是差异表达的细胞因子和生长因子中排名最高者 | 正文、图 6b | luminal L-vs-P | 在 GO MF“cytokine activity”与“growth factor activity”基因中，Egf 的上调 log2FC 第一 |
| C7 | EGF 受体家族表达相对恒定 | 补充图 4b（正文描述） | luminal L-vs-P | Egfr、Erbb2、Erbb3 的 \|log2FC\| < 2 |
| C8 | EGF 家族配体中只有 Egf 在泌乳起始时被诱导 | 补充图 4b（正文描述） | luminal L-vs-P | Tgfa、Areg、Btc、Hbegf、Ereg、Epgn、Nrg1、Nrg2、Nrg3、Nrg4 中无一显著上调且 log2FC ≥ 1 |
| C9 | Nrg1、Nrg2 在妊娠晚期和泌乳期的 basal 中较高 | 正文 | basal 对 luminal，妊娠与泌乳 | 两基因在两个时期的 basal 平均 TPM 均高于 luminal |
| C10 | luminal 中 Btc、Areg 在处女期高表达，泌乳期急剧下调 | 正文 | luminal L-vs-V | 两基因 log2FC ≤ −2 且显著 |
| C11 | 调控 Mcl-1 蛋白周转的 E3 连接酶与去泛素化酶转录水平无明显变化 | 正文 | luminal L-vs-P | Huwe1、Fbxw7、Trim17、Usp9x 的 \|log2FC\| < 1 |
| C12 | 泌乳期 luminal 上调基因富集于脂质合成与转运功能 | 正文、补充表 1 | luminal L-vs-P | GO BP 上调条目（FDR < 0.25）中至少各有一条脂质生物合成类与转运类 |
| C13 | 泌乳期 basal 富集细胞收缩相关基因 | 正文、补充表 1 | basal L-vs-P | GO BP 上调条目（FDR < 0.25）中至少一条肌肉或细胞收缩类 |

不纳入核对的结论：Mcl-1、Bcl-2、Bcl-xL 的蛋白水平变化及全部功能实验（敲除、抑制剂、多聚核糖体），
RNA-seq 数据无法检验。补充图与补充表本身未取得，相应条目依据正文描述。

## 3. 结果

全量运行后按编号逐条填写。
