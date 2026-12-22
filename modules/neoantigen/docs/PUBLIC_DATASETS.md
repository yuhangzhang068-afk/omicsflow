# 公开数据集与来源

所有原始文件下载至 `data_raw/`，由 `scripts/prepare_public_data.py` 标准化到 `data/public/<dataset>/`，每个数据集附 `PROVENANCE.json`（URL、下载日期、SHA256）。

## 1) Neoantimon 公开样例（端到端）

- 仓库：https://github.com/hase62/Neoantimon/tree/master/data
- 文件：
  - `sample_vcf.annovar.txt`（7 个变异；3 个 missense 为 DHX15 NM_001358、GAS1 NM_002048、PDE6H NM_006205）
  - `sample_hla_table_c1.txt`（6 个 HLA，含 C*15:02）
  - `sample_refMrna.grch37.fa.txt`（仅 DHX15；移除首行非 FASTA 的 `sequence` 行）
  - `sample_result_SNV_CLASS1_ALL.txt`（参考输出，1134 行，8–11mer 唯一突变肽/野生型肽各 114 条）
  - `sample_rna_exp.txt`
- 补充转录本：NCBI eutils `NM_002048.3`（GAS1）、`NM_006205.3`（PDE6H），用于评估公开参考表中的另外两个 missense；原始 FASTA 保留在 `data_raw/nm_*.fa`。
- 局限：其余 frameshift/synonymous 变异缺少转录本/序列，被 QC 如实跳过（`skipped` 列出原因）。

## 2) pVACtools 公开测试夹具（变异→肽生成）

- 仓库：https://github.com/griffithlab/pVACtools/tree/master/tests/test_data
- 文件：
  - `fasta_generator/input.tsv`
  - `pvacseq/Test.tsv`（24 个变异：19 missense、2 inframe_ins、2 inframe_del、1 frameshift）
  - `pvacseq/MHC_Class_I/Test.tsv`
  - `pvacseq/MHC_Class_I/Test.MHC_I.all_epitopes.tsv`（842 行 / 421 个唯一 9/10mer）
- 局限：HLA 为 HLA-E*01:01 / HLA-G*01:09 非经典等位基因，MHCflurry 不支持；本数据集仅用于验证肽生成等价性。
- 备注：pVACtools `all_epitopes` 含个别等于野生型的窗口（如 `PLLPLLLLL`），验证时已显式剔除为 novel 集合（420 条），避免把 WT 肽算作新抗原召回。

## 3) 预测模型

- MHCflurry 2.5.43，模型 `models_class1_presentation.20260928.tar.bz2`（约 160 MB），来自 OpenVax GitHub release 2.3.0；本机缓存于 `.cache_models/` 并已安装到 MHCflurry datacache。CPU 版 torch 2.16.0+cpu。
