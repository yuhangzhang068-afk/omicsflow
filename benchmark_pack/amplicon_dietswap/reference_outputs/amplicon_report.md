# 16S 扩增子分析报告

## ⚠ 警示（先读）

- **W_NO_NEGATIVE_CONTROL**：未提供阴性对照（空白对照）：无法区分真实菌群信号与试剂/环境污染，所有物种检出与组间差异只能作为探索性结果，不应据此下强结论；建议补做采样空白与提取空白对照。

## 1. 输入与过滤

- 样本数：222（进入分析 222）；分组：{'AAM': 123, 'AFR': 99}
- feature：原始 130 → 过滤后 110（保留总计数 ≥ 10 且在 ≥ 10% 样本检出）
- reference = AFR，target = AAM；PERMANOVA 置换 999 次，seed 123

## 2. α 多样性（过滤后计数）

| 分组 | n | Observed 均值 | Shannon 均值 | Simpson 均值 |
|---|---|---|---|---|
| AAM | 123 | 102.15 | 2.7196 | 0.8269 |
| AFR | 99 | 103.55 | 2.3458 | 0.7445 |

## 3. β 多样性、PERMANOVA 与 PERMDISP

| 距离 | PERMANOVA pseudo-F | R² | p | PERMDISP F | p |
|---|---|---|---|---|---|
| bray_curtis | 47.0153 | 0.1761 | 0.001 | 14.9553 | 0.001 |
| jaccard | 33.6984 | 0.1328 | 0.001 | 0.195 | 0.674 |
| aitchison | 45.9745 | 0.1729 | 0.001 | 5.5995 | 0.018 |

PERMANOVA / PERMDISP 显著阈值：p < 0.05（与表中判定一致；置换 999 次，seed 123）。

- **注意（bray_curtis）**：PERMANOVA 与 PERMDISP 均显著，组间差异可能由组内离散度不同驱动，不能直接解释为组成整体位移。
- **注意（aitchison）**：PERMANOVA 与 PERMDISP 均显著，组间差异可能由组内离散度不同驱动，不能直接解释为组成整体位移。

## 4. 差异丰度多方法共识（q < 0.10；至少 2 个方法显著且方向一致）

- AFR → AAM；共识阳性 feature 数：70

| 方法 | 状态 |
|---|---|
| ANCOM-BC2 (ANCOMBC 2.14.0, Artistic-2.0) | ok |
| MaAsLin2 (Maaslin2 1.26.0, MIT) | ok |
| LinDA (MicrobiomeStat 1.4, GPL-3) | ok |
| ALDEx2 1.44.0 (GPL >= 3) | ok |

## 5. 说明

- 规则与阈值预登记：`docs/AMPLICON_RULES.md`；每个方法的完整结果见 `da/<method>.tsv`，合并表见 `differential_consensus.tsv`。
- 差异丰度只表示相对丰度差异，不等于绝对丰度变化；没有阴性对照时不能排除环境污染（见顶部警示）。
- 本次没有阴性对照，任何“未污染”的判断都不成立。
