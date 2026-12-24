# 从 FASTQ 到报告

```bash
python -m omicsflow deliver \
  --fastq-dir <读段目录> --metadata <样本表> --reference-dir <参考目录> \
  --group-column <分组列> --reference <参考水平> --organism mouse --out <输出目录>
```

## 输入

- 样本表（CSV/TSV）：`sample`、`fastq_1`，双端另加 `fastq_2`，再加至少一个分组列。文件名相对
  `--fastq-dir`。同一样本的多个测序 run 写多行，分组列须一致。
- 参考目录：`*transcripts.fa[.gz]`（或 `transcriptome.fa[sta]`）、`*.gtf[.gz]`，可选 `*genome.fa[.gz]`。
  有基因组时建 decoy 索引；`--no-decoy` 不带。也可用 `--transcripts`、`--gtf`、`--genome` 逐个指定。
- 多于两组时用 `--contrasts contrasts.yaml` 指定比较。
- 非小鼠/人或自带基因集时用 `--gmt <文件>`。

## 环境

需要 salmon、fastp、R（含 tximport）。查找顺序：`OMICSFLOW_SALMON` 等环境变量 → PATH →
`CONDA_ENVS_PATH` 下的环境。R 包目录可用 `OMICSFLOW_R_LIB` 指定。

## 步骤与断点

index → 每个样本 fastp + salmon quant → tximport 基因汇总 → 差异、富集与报告。中间文件在
`<输出目录>_work`（`--work-dir` 可改）。每步完成后记一个标记；重跑时输入、参数和工具版本都没变的步骤直接
跳过。过滤后的读段在定量成功后删除。每步耗时与峰值内存写入交付包 `0.SupFile/upstream/steps.tsv`，
工具版本与参数写入同目录 `parameters.json`。

## 报错

开跑前一次列出全部输入问题（缺文件、空文件、样本名不合法、同一文件引用两次、单双端混用）。某步失败时
给出日志路径和末尾内容，不写完成标记。

## 资源

`--threads`（默认 8）与 `--index-ram`（建索引排序内存上限，默认 8 GiB）。内存不够时依次降低 `--index-ram`
与 `--threads`，仍不够再用 `--no-decoy`；不抽样、不缩减数据。

## 公开数据下载

`scripts/bulkrna/fetch_public.py`：参考文件按发布方 MD5SUMS 校验；测序数据从 NCBI 公开镜像取 SRA 对象，
按 NCBI 的 md5 校验，转成 FASTQ 后读段数须与 ENA 记录一致。分段下载，可中断续传。
