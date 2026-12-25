# OmicsFlow 交付页（分析 Agent）

日期 2026-12-25 · 分支 `publish-fix`（本地提交，未推送）

## 怎么打开

```bash
cd omicsflow
.venv/bin/python -m omicsflow agent plan --metadata datasets/gse52778/samplesheet.csv --group-column treatment --reference untreated --out /tmp/card
```

输出一张设计卡：问题、分组、发现。本例会指出样本来自 4 个供者、每个供者在两组各有一个样本（配对），模型里没有它，建议加 `--batch-column donor`。

整条流程（本机几秒到几十秒，用仓库自带的演示数据）：

```bash
D=omicsflow/datasets/demo
.venv/bin/python -m omicsflow agent plan --metadata $D/SRP254919.samplesheet.csv --sample-column sample --group-column treatment --reference mCherry --matrix $D/SRP254919.salmon.merged.gene_counts.top1000cov.tsv --out /tmp/card
.venv/bin/python -m omicsflow agent run --card /tmp/card/design_card.json --out /tmp/pkg -- --gmt $D/mh.all.v2022.1.Mm.symbols.gmt
.venv/bin/python -m omicsflow agent audit --package /tmp/pkg
```

网页工作台：`.venv-sc/bin/python -m omicsflow serve`（默认 `.venv` 缺 web 依赖时，命令会直接给出安装提示）。

## 实际能做什么

| 阶段 | 命令 | 做什么 |
|---|---|---|
| 分析前 | `agent plan` | 设计卡；拦截：每组 <2 个样本、分组与批次/供者/性别等列完全重合（`E_CONFOUNDED`）、同一对象多次出现在同一组且每组独立对象 <2（伪重复）、计数几乎相同的重复文库；提示：近似混杂、配对未建模、技术重复命名、2 个重复。BLOCK 退出码 3 |
| 分析中 | `agent run` | 设计被拦截就拒绝；只有 `--accept-risk 代码` 才继续并记入 `0.SupFile/agent/run_record.json`；ADJUST 时自动带上建议的 `--batch-column`；然后调用现成的 `deliver` 流程 |
| 个性化 | `agent custom init / run` | 写任务单给 Codex / Claude Code（不接付费 API）；执行它写的脚本，只允许写 `9.Custom/`，改动包内其他文件即失败；记录脚本哈希、退出码、产出 |
| 分析后 | `agent audit` | ①Provenio 哈希基线与复验；②由归一化计数独立重算最显著 50 个基因的方向；③显著基因数与上调/下调数由结果表重算，对照 `engine.json` 与报告正文；④前 3 个基因的 log2FC、padj 回查到结果表；⑤agent-crosscheck 核对包。输出 `0.SupFile/agent/AUDIT.md`、`audit.json`、`repro.sh` |

架构、借用与风险见 [docs/AGENT_ARCHITECTURE.md](docs/AGENT_ARCHITECTURE.md)。

## 实测证据

- 单元测试 `tests/test_agent.py` 15 项通过：干净设计放行；完全混杂、单重复、同一动物多文库、重复文库拦截；近似混杂给出协变量建议；**真实 GSE52778 样本表**识别出供者配对并在加入 `donor` 后放行；篡改结果表方向、篡改显著基因数、篡改报告句子、基线之后改结果文件，均被审计判不一致；脚本写 `9.Custom/` 通过、改 `4.Differential/engine.json` 失败。
- 真实公开数据端到端：SRP254919 演示数据 `plan → run → audit`，设计卡放行、7 项回查全部通过，crosscheck 24/24 核实。
- 真实大包：GSE60450（12 个样本，3 个对比，约 2600 个文件）回查 13 项全部通过（方向重算 3 个对比、显著基因数与报告句子 3 个对比、哈希基线与复验、回查 3×2 个数字、crosscheck 32/32）。耗时约 10 分钟，主要花在外置磁盘上逐文件哈希与回查。
- 拦截演示：合成的批次=分组样本表（合成，仅用于测试）→ `plan` 结论 BLOCK，`run` 退出码 3 并给出 `--accept-risk E_CONFOUNDED` 提示。
- 网页两处问题已修（提交 `caf65d4`）：“内置公开示例”现在显示真实设计（分组列 treatment，hND6 对 mCherry，各 3 个样本）；默认 `.venv` 缺依赖时给出安装命令，而不是 `ModuleNotFoundError`。
- 全套单测与 `scripts/accept_t1.py` 的结果见文末“验收记录”。

## 未验证

- 没有在无人值守下让 Codex / Claude Code 按任务单自动写脚本并跑通；`agent custom` 只验证了任务单、沙箱和记录。
- “加核对层是否比裸用编码 Agent 错得少”由 agent-crosscheck 窗口独立出题评测，本仓库没有自评。
- 混杂检测只覆盖样本表里写出的列；伪重复靠列名与取值模式，会有漏判。方向重算只比符号，用的是 CPM 对数均值差，不等于 DESeq2 的系数。
- 报告对账是“报告里是否出现与重算相同的（显著数，上调，下调）”，没有按对比逐段定位。
- 网页修复只改了源码并在本机重新构建了 `web/dist`（该目录不入库），没有重新做浏览器端到端点测。
- 真人试用与观感终审未做。

## 本分支之前已完成的相关内容（未再扩展）

FASTQ 一条命令入口（GSE60450 实测：12 个样本，约 2.2 小时，峰值内存 3.9 GB）、与原论文的预登记比对（13 项中 11 项一致，2 项不一致并写明原因）、`--batch-column`、比对层（STAR/rMATS/bcftools 的代码与测试已有，真实数据端到端未跑，本机内存与磁盘随机读写限制，见 `docs/` 与 `DECISIONS.md`）、新抗原前半段 `modules/neoantigen`（保留，未加深）。

## 需要作者同意的事

- 推送 `publish-fix` 并合入主线（本地历史有提交说明含旧字样，推送前需整理）。
- 无其他需要付费、注册或上传的事项。

## 验收记录（2026-12-25，提交 0df8c8e）

- `PYTHONPATH=. .venv/bin/python -m unittest discover -s tests`：531 项通过，18 项按条件跳过，0 失败（约 9 分钟）。
- `.venv/bin/python scripts/accept_t1.py`：38/38 通过。
- `python3 ../_briefs/tools/publish_guard.py omicsflow publish-fix`：可推送（未推送）。
