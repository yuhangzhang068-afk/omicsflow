# 16S PERMANOVA / PERMDISP 与 vegan 数值对照（波次 3 收尾）

生成时间：2026-12-16 11:51:16；耗时 1.21 秒；vegan 2.7.6。
数据：benchmark_amplicon.simulate(SEED_MIXED=20261218, with_de=True): 60 taxa x 16 samples, 8 vs 8；置换 999 次；seed 123。

容差（对照前写定）：F 相对误差 ≤ 1e-4；R² 绝对误差 ≤ 1e-4；p 绝对误差 ≤ 0.10（两套独立置换流的随机误差）。

**总结论：PASS**

| 距离 | 指标 | 自写 | vegan | 误差 | 结果 |
|---|---|---|---|---|---|
| bray_curtis | PERMANOVA F | 11.797 | 11.797 | rel 3.02e-06 | PASS |
| bray_curtis | PERMANOVA R² | 0.4573 | 0.4573 | abs 4.88e-07 | PASS |
| bray_curtis | PERMANOVA p | 0.001 | 0.002 | abs 0.001 | PASS |
| bray_curtis | PERMDISP F | 0.9258 | 0.9258 | rel 1.76e-05 | PASS |
| bray_curtis | PERMDISP p | 0.407 | 0.378 | abs 0.029 | PASS |
| jaccard | PERMANOVA F | 0.1628 | 0.1628 | rel 9.30e-06 | PASS |
| jaccard | PERMANOVA R² | 0.0115 | 0.0115 | abs 5.75e-06 | PASS |
| jaccard | PERMANOVA p | 0.967 | 0.98 | abs 0.013 | PASS |
| jaccard | PERMDISP F | 2.0196 | 2.0196 | rel 9.41e-06 | PASS |
| jaccard | PERMDISP p | 0.228 | 0.18 | abs 0.048 | PASS |
| aitchison | PERMANOVA F | 12.3856 | 12.3856 | rel 1.68e-06 | PASS |
| aitchison | PERMANOVA R² | 0.4694 | 0.4694 | abs 7.97e-06 | PASS |
| aitchison | PERMANOVA p | 0.001 | 0.002 | abs 0.001 | PASS |
| aitchison | PERMDISP F | 0.9197 | 0.9197 | rel 3.70e-05 | PASS |
| aitchison | PERMDISP p | 0.354 | 0.367 | abs 0.013 | PASS |

## 实现说明

- PERMANOVA 的 F 与 R² 是确定性统计量，与 `vegan::adonis2(as.dist(d) ~ group)` 完全一致；p 值由置换随机性决定，只做容差对照。
- PERMDISP：vegan `betadisper(type="centroid", bias.adjust=FALSE)` 用 PCoA 正特征轴距离平方减去负特征轴距离平方再开方（Lingoes 校正）；
  初版实现只用正特征轴，Bray-Curtis 下 F=2.4816、vegan F=9.8728（不一致），已改为同一 Lingoes 校正后 F=9.8728、各组质心距离 0.0268/0.0189 与 vegan 0.02675/0.01886 一致。
- 该改动是对实现细节的修正（为与参考实现一致），不改任何预登记阈值；`docs/AMPLICON_RULES.md` 的“实测后补充”已记录。

## 复现

```bash
.venv/bin/python scripts/benchmark_amplicon_vegan.py
```
