# tests/fixtures

合成占位数据，只用来跑单元测试，**不含任何真实测序数据**。

- `day1_samplesheet.csv`：仿照 Day 1 实测用的 nf-core/rnaseq `test` profile 样本表的**结构**
  （7 行、5 个样本，其中 `WT_REP1` 与 `RAP1_UNINDUCED_REP2` 各占两行——这正是输入层必须按
  样本 ID 去重的原因）。fastq 路径是占位文件名，不指向任何真实文件；`group` 列是为了测试
  输入层而后加的，原表没有这一列。
