# OmicsFlow 对标试用素材包（benchmark_pack）

供作者把同一批任务交给 KEKE、Biomamba 等平台做同题对比使用。
**只使用 `datasets/gate_registry.json` 已登记的公开数据，不含任何客户或课题组真实数据。**

## 结构

- `tasks.json`：4 个任务，每个任务含**可逐字复制的中文提问**（`prompt_zh`）、输入文件、参考输出、参考图和参考指标。
- `rnaseq_o19/`：RNA-seq 公开计数矩阵子集（4,413 基因 × 12 样本，Control 6 / Treated 6）。
- `amplicon_dietswap/`：16S 公开数据 dietswap（130 特征 × 222 样本，AAM 123 / AFR 99）。
- `metabolomics_nutrimouse/`：代谢组公开示例 nutrimouse（21 脂质 × 40 小鼠，wt 20 / ppar 20）。

## 使用方式

1. 从 `tasks.json` 按 `id` 取 `prompt_zh`，把 `inputs` 中的文件原样交给对比平台。
2. 用 `reference_outputs` 与 `reference_images` 对照，重点比较 `reference_metrics` 中的数值。
3. 所有参考输出均由 OmicsFlow `gate` 流程在相同公开数据上自动生成；RNA-seq 子集的参考输出由同一流程在该子集上重跑得到。

## 数据来源与许可

- RNA-seq：nf-core/test-datasets 公开测试数据（仓库 MIT；底层次级数据许可未单独核实，仅供非商业对比试用）。
- 16S：microbiome R 包 dietswap（O'Keefe et al. 2015 Nat Commun；Dryad doi:10.5061/dryad.1mn1n；microbiome 包 BSD-2-Clause）。
- 代谢组：mixOmics 包 nutrimouse（Martin et al. 2007 Hepatology；mixOmics GPL-2.0-or-later）。
- 更完整的来源、许可、体积与预登记通过标准见 `datasets/gate_registry.json`。
