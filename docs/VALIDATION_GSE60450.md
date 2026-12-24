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

运行：`docs/GATE1_FASTQ_EVIDENCE.md` 中的命令，代码提交见该文件；条目与判定标准未改动。判定由
`scripts/bulkrna/validate_gse60450.py`（标准逐字取自第 2 节）从交付包的结果表计算，下表为其输出。
同一符号对应多个基因编号时，取 baseMean（差异表）或总 TPM（表达量）较大者。

**与第 1 节设定的偏离**：设定写的是"基因组作 decoy"，实际索引不带 decoy（本机建带 decoy 索引失败，见第①关证据）。
这一偏离对 C4、C6 的影响见下。

| 编号 | 判定 | 实测 |
|---|---|---|
| C1 | 一致 | luminal 3853 个，basal 1637 个，比值 2.35 |
| C2 | 一致 | 交集 621，较小集合 1637，占 37.9% |
| C3 | 一致 | Mcl1 log2FC −0.77，padj 6.1e−07 |
| C4 | **不一致** | Egf log2FC 5.17，padj 2.6e−25，在 3647 个显著上调基因中排第 129 |
| C5 | 一致 | Egf log2FC 5.17（36 倍），padj 2.6e−25 |
| C6 | **不一致** | 上调的细胞因子/生长因子中 Egf 第 3：Ccl21a 7.93、Cmtm5 5.60、Egf 5.17、Cxcl3 3.98、Il15 3.87 |
| C7 | 一致 | Egfr −0.33，Erbb2 −0.86，Erbb3 −1.39 |
| C8 | 一致 | 十个配体中无一显著上调；Areg −2.62、Hbegf −1.82、Nrg4 −2.07、Tgfa −1.52 显著下调 |
| C9 | 一致 | Nrg1 在妊娠、泌乳期 basal/luminal 平均 TPM 为 232.5/0.29、363.8/0.11；Nrg2 为 40.7/0.09、63.3/0.05 |
| C10 | 一致 | Btc −3.38（padj 5.4e−10），Areg −8.27（padj 8.8e−92） |
| C11 | 一致 | Huwe1 0.40，Fbxw7 −0.69，Trim17 0.75，Usp9x −0.94 |
| C12 | 一致 | GO BP 上调（FDR<0.25）脂质合成类 18 条（如固醇、脂肪酸生物合成），转运类 7 条（如 GOBP_LIPID_LOCALIZATION） |
| C13 | 一致 | basal 泌乳 vs 妊娠上调条目中肌肉或收缩类 27 条（如 GOBP_ACTOMYOSIN_STRUCTURE_ORGANIZATION） |

合计：一致 11，不一致 2，无法核对 0。

### 不一致的两条

- **C4（Egf 的排名）**：Egf 上调方向、显著性和量级都与原文一致（C5），只是按 log2FC 排名靠后。排名靠前的是
  `Gm4294`（15.2）、`Rpl10-ps1`（13.3）等预测基因和假基因：这些是 GENCODE M39 的注释条目。原文所用参考版本的内容本文件未取得核对，
  所以不能断言原文没有这些条目；没有 decoy 时，源自基因组其他区域的读段也可能被计到假基因上。两种可能本次都没有做实验区分。
  这个排名作为事后参考不计入判定：只数 baseMean ≥ 100 的基因时 Egf 排第 26，仍不在前 10。
- **C6（Egf 是上调最强的细胞因子/生长因子）**：Ccl21a（7.93）、Cmtm5（5.60）高于 Egf。原文判断 Egf 排第一，
  本次数据在 GENCODE M39 与 salmon 定量下得不到这个排名。原文的定量方法、参考版本与过滤阈值本文件未取得，
  差异原因无法进一步确定。

### 说明

- 原文的比较使用 qRT-PCR 与 RNA-seq 混合证据；本核对只用 RNA-seq 的结果表。每组只有两个独立样本，
  dispersion 估计有限，padj 偏小的个别结论（如 Mcl1）应按效应方向和量级读。
- C12 的关键词（合成：LIPID/FATTY_ACID/STEROL/PHOSPHOLIPID + BIOSYNTHETIC；转运：LIPID/FATTY_ACID + TRANSPORT、
  LIPID_LOCALIZATION、LIPID + EXPORT）在看结果前写入脚本；转运类 7 条中含 `REGULATION_OF_LIPID_LOCALIZATION`，
  按关键词计入，读者可对照 `5.Enrichment/tables/gsea/go_bp/luminal_lactate_vs_pregnant_GSEA.tsv` 自行复核。
