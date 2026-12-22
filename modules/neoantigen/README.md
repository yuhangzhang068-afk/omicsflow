# NeoAgFlow

**I 类新抗原候选发现平台**：公开数据可复现、每一步可审计、交付物信息量充足（候选表 + 7 张 300 dpi 图 + 自包含 HTML 报告 + 验证 gate）。

> 定位：不是临床级新抗原设计软件，而是一套**透明、可验证、可复现的工程基线**。只用公开数据，不读取任何客户/课题组真实数据。

## 60 秒跑通

```bash
# 环境（本机 VM 已建好）
PY=/home/user/vm/neoagflow/.venv/bin/python
PYTHONPATH=. $PY validate-public --public-dir data/public --out results/public_validation

# 或一条命令 demo
bash scripts/run_demo.sh results/demo
```

当前实测：**总 gate PASS**（Neoantimon `PASS`；pVACtools `PASS_WITH_SCOPE_LIMITATION`）。

## 平台契约（adapter / gate / 交付文件）

```bash
# 适配器（平台统一入口）：--input 目录含 variants.tsv、hla.tsv，可选 transcripts.fa / expression.tsv
PYTHONPATH=. python -m neoagflow run --input data/public/neoantimon_dhx15 \
    --out results/demo_run --name neoantimon_dhx15

# 模块 gate：公开数据可复现验证（Neoantimon 端到端 + pVACtools 肽生成等价性），exit 0 仅当 PASS
PYTHONPATH=. python -m neoagflow gate --public-dir data/public --out results/public_validation
```

每次 `run` 的输出目录即完整交付目录：`report.html`、`summary.json`、`qc.json`、`funnel.json`、
`run_manifest.json`、`delivery.json`（文件角色 + 字节数 + sha256）、`module_card.json`（平台卡片元数据）、
`tables/*.tsv`（候选/预测表副本）、`figures/figures_manifest.json` + 300 dpi PNG 与 PDF；
`gate` 另写 `validation_report.json|md`（汇总放 `--out` 根目录，同时写入端到端数据集目录并把其
`module_card.json` 的 `gate_status` 更新为实测状态）。

MHCflurry 模型权重不随仓库分发，需先获取一次：

```bash
mhcflurry-downloads fetch --release 2.3.0 models_class1_presentation models_class1_pan
# 或指向已有目录 / 已下载归档：
# MHCFLURRY_DOWNLOADS_DIR=<dir> mhcflurry-downloads fetch --release 2.3.0 \
#   --already-downloaded-dir <archives> models_class1_presentation models_class1_pan
```

pVACtools 可选后端 smoke：`python scripts/pvactools_smoke.py`（未安装时记 `NOT_EVALUATED`，不阻塞 gate，见 `docs/PVACTOOLS_SMOKE.md`）。
第三方组件与许可见 `THIRD_PARTY.md`；模块进度与本次实测数字见 `PROGRESS.md`。

## 已验证结果（2026-12-17，公开数据）

| 验证集 | 范围 | 结果 |
|---|---|---|
| Neoantimon DHX15 公开样本 | 变异→突变肽→MHCflurry 预测→排序→图/报告，端到端 | 7 个输入变异，3 个可评估（DHX15/GAS1/PDE6H）；114 条唯一突变肽、114 条野生型肽，与公开参考表 **114/114 召回、114/114 精确**；6 个 HLA，684 个肽-HLA 对；21 个结合（IC50≤500 nM 或 percentile≤2），7 个强结合；4 个综合评分≥0.75 |
| pVACtools 公开测试夹具 | 变异→肽生成等价性（24 个变异） | 24/24 成功生成；missense **344/344**、frameshift **40/40**、inframe insertion **33/33**、inframe deletion **3/3**；novel 肽总召回 **420/420 = 100%**；精确率 92.7%（indel 窗口比 pVAC `all_epitopes` 宽，刻意保留） |
| 复现性 | 同一输入两次运行 | 核心表/JSON/PNG 哈希 **12/12 一致**（PDF 元数据含时间戳，不纳入哈希） |
| 交付当量 | 图件与报告 | 7 张图（PNG 300 dpi + PDF），HTML 报告内嵌 **7/7**，包含「数据与分析流程 / 结论摘要 / Top15 / 图版 / 方法 / 质控 / 客户填写区」 |

公开夹具限制：pVACtools 夹具只用 HLA-E*01:01 / HLA-G*01:09（非经典），MHCflurry 不覆盖，因此该数据集**只验证变异→肽生成**，结合预测由 Neoantimon 经典 HLA 数据集端到端验证。Neoantimon 参考表中的 NetMHCpan rank 与 MHCflurry percentile 属不同模型，只做描述性相关（见 `validation_report.json`），不做数值等同判定。

## 输入

- `variants.tsv`：标准 TSV、Annover 表或 pVACtools 输入 TSV（需含 gene、variant_type、amino_acid_change、wildtype_amino_acid_sequence 或 transcripts FASTA；frameshift 需 frameshift 蛋白序列）
- `hla.tsv`：宽表（Name/A1/A2…）或长表（sample/allele）
- 可选：`transcripts.fa`（要求从 ATG 起翻译，自动选择最长 ORF；5' UTR 短 ORF 不会截断蛋白）、`expression.tsv`

## 输出

`results/.../<dataset>/`
- `neoantigen_candidates.tsv`（全部肽-HLA 对 + 打分分量）
- `top_candidates.tsv`（Top30）
- `predictions.tsv`、`funnel.json`、`summary.json`、`qc.json`、`run_manifest.json`
- `figures/F1..F7`（PNG+PDF）与 `figures/figures_manifest.json`
- `report.html`（自包含，图片 base64 内嵌）

## 目录

```
neoagflow/          处理代码（io / peptides / predict / pipeline / figures / report / validation / cli）
scripts/            prepare_public_data.py（公开数据标准化）、run_demo.sh
data/public/        标准化公开数据集 + PROVENANCE.json（原始 URL、SHA256、日期）
docs/               架构与方法、公开数据、开源栈、独立验证记录
tests/              pytest 单元/回归测试
results/            运行产物
```

## 诚实边界（务必先读）

1. **不是临床决策工具**：仅 class-I、短肽（默认 8–11mer），未整合 long-read/phase、RNA editing、HLA 分型置信度、免疫原性（TCR 识别、加工递呈全链路）。
2. MHCflurry 只做 class-I presentation 预测；非经典 HLA（E/G 等）不支持。
3. inframe indel 的候选窗口比 pVACtools `all_epitopes` 更宽（召回 100%，精确率 92.7%），下游排序会进一步筛选，但需在报告中透明说明。
4. 综合评分 `score` 是**启发式排序**（亲和力 40% + 递呈 20% + 选择性 15% + 表达 10% + VAF 5% + 可制造性 10%），不是实验验证概率；`best_candidate` 可能不是 IC50 最低者（例如 PDE6H G55W 由递呈/表达/VAF 拉高），这是设计选择而非排序 bug。
5. 本次仅用公开数据；未接触任何真实患者/课题组数据。

## 详细文档

- `docs/ARCHITECTURE_AND_METHODS.md`
- `docs/PUBLIC_DATASETS.md`
- `docs/OPEN_SOURCE_STACK.md`
- `docs/LIMITATIONS_AND_INTERVIEW_DEMO.md`
- `results/public_validation/validation_report.md`
