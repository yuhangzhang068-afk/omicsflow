# 黄金回归测试库（OP 6.1）

目的：每种分析至少有一份**固定输入 + 期望值**，每次 CI 与本地提交门禁都重新跑；数值漂移即测试失败。
所有夹具为合成数据（固定随机种子 20261216），不含真实/患者数据，随仓库入库（`tests/fixtures/golden/`）。

| 分析 | 夹具目录 | 输入 | 期望值（`expected.json`） | 测试 |
|---|---|---|---|---|
| 转录组差异表达 | `tests/fixtures/golden/rnaseq/` | 40 基因 × 6 样本（3 vs 3，前 5 个植入 4× 上调），`counts.tsv` / `observations.tsv` / `contrasts.yaml` | 显著基因集合与 log2FC（padj<0.1） | `test_golden.py::test_rnaseq_golden` |
| 基因集富集 | `tests/fixtures/golden/enrichment/` | 由 rnaseq 夹具的差异结果 + 4 个 10 基因的合成 GMT | 检验基因集数、显著数、Term 顺序、Top NES 与 FDR（prerank 100 置换，seed 123） | `test_golden.py::test_enrichment_golden` |
| 16S 扩增子 | `tests/fixtures/golden/amplicon/` | 20 feature × 8 样本（4 vs 4，4 个 feature ×2），跳过 R 差异丰度（`skip_da=True`） | 过滤后 feature 数、α 多样性（observed/shannon/simpson）、Bray/Jaccard/Aitchison 的 PERMANOVA F/R²/p 与 PERMDISP F/p（99 置换，seed 1） | `test_golden.py::test_amplicon_golden` |
| 代谢组 | `tests/fixtures/golden/metabolomics/` | 15 代谢物 × 11 样本（4 vs 4 + 3 QC），15 实验物、4 比值、1 通路 | 过滤后 feature 数、QC 中位 CV、线性显著 ID 与 log2FC、比值显著 ID、PLS-DA CV 平衡准确率、通路显著性（4 折×1 次，seed 7） | `test_golden.py::test_metabolomics_golden` |

- 生成/重生成：`.venv/bin/python scripts/make_golden.py`（生成输入并用当前实现写出期望值；若有意升级算法，先审 diff 再重新生成，并在 `CHANGELOG.md` 记录）。
- CI：`.github/workflows/ci.yml` 在 `Unit tests` 前显式运行 `python -m unittest tests.test_golden -v`；`unittest discover` 也会覆盖。
- 本机实测（2026-12-16）：4 项 Golden 测试合计约 1.9 秒（本机 Python 3.13.9 / PyDESeq2 0.7.0 / gseapy 1.3.2）。
- 容差：差异表达 log2FC ±5e-4；富集 NES/FDR ±5e-4；扩增子 F/R² ±2e-4、p ±1e-6；代谢组 log2FC ±5e-4、QC CV ±1e-3、PLS 准确率 ±1e-6；ID 集合与 Term 顺序必须完全一致。
