# tests/fixtures

合成占位数据，只用来跑单元测试，**不含任何真实测序数据**。

- `day1_samplesheet.csv`：仿照 Day 1 实测用的 nf-core/rnaseq `test` profile 样本表的**结构**
  （7 行、5 个样本，其中 `WT_REP1` 与 `RAP1_UNINDUCED_REP2` 各占两行——这正是输入层必须按
  样本 ID 去重的原因）。fastq 路径是占位文件名，不指向任何真实文件；`group` 列是为了测试
  输入层而后加的，原表没有这一列。

- `rnaseq_day1/pipeline_out/`：仿照 Day 1 实测（`rnaseq_arm64_run3/pipeline_out`，nf-core/rnaseq
  3.28.0，`--aligner star_salmon`）的**目录结构与文件名**建的 27 个占位文件，每个文件只有一行
  占位文字，**不含任何真实数据**。用来测试交付层的路径映射（1.QC / 2.Mapping / 3.Quant）。
  其中 `extra_tool/` 是故意放在规则之外的，用来验证"未归类文件进 0.SupFile/unmapped/"。
  映射规则本身已对真实的 1,047 个文件跑过一遍：全部命中，未归类 0 个。
