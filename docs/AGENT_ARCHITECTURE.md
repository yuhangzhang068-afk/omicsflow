# 分析 Agent 融合架构（一页）

日期 2026-12-25。目标：OmicsFlow 从"固定流程"变成"可靠的分析 Agent"：分析前确认问题与设计并拦截混杂和伪重复；常规步骤调用现成流程；个性化部分由现有编码 Agent 写代码；分析后逐条回查数字与方向并留可复跑记录。

## 借什么、自己写什么

| 层 | 借用（不重写） | 自己写（小） |
|---|---|---|
| 常规步骤 | `omicsflow deliver / oneclick / project run`（FASTQ→差异→富集→报告，已有 38 项验收与 500+ 单测） | 无 |
| 个性化步骤 | Codex / Claude Code 作为编码 Agent；用 `AGENTS.md` 约定与"任务单"文件交接，不接付费 API，不造 Agent 框架 | `agent custom`：把任务单（数据位置、设计、允许写入的目录、验收条件）写成文件；执行编码 Agent 产出的脚本，记录脚本哈希、命令、输出，产物只能落在 `9.Custom/` |
| 分析前把关 | 现有 `validate`（空组、单重复、秩）与 `design.validate` | `agent plan`：设计卡（问题、实验单位、分组、对比、协变量）+ 混杂（分组与批次/供者/性别完全或近乎共线）、伪重复（技术重复/同一供者多样本被当独立样本）、配对未建模、最小重复数；结论 PROCEED / ADJUST / BLOCK，BLOCK 时 `agent run` 拒绝，需要 `--accept-risk 代码` 并写入记录 |
| 分析后回查 | `agent-crosscheck`（`omicsflow.crosscheck` 子进程接口已在）、`claims_pack`（报告句子与数据同源）、Provenio `lineage.py`（`record / verify / trace`，仅标准库） | `agent audit`：①对结果目录 `record`，引用前 `verify`；②对报告里每个关键数字 `trace` 回到结果表行列；③**独立重算方向**：由计数矩阵与样本表按 CPM 对数均值差重算前 N 个基因的方向，与差异表符号比对；④显著基因数、样本数与报告正文逐条比对；⑤产出 `AUDIT.md`（逐条 通过/不一致）与可复跑 `repro.sh`（命令、git 提交、参数、哈希） |

## 层次与连接

```
用户问题/数据 ──> agent plan ──> design_card.json/.md（确认点）
                      │ BLOCK? 拒绝 / ADJUST? 给出修正命令（如 --batch-column donor）
                      v
              agent run  ──> 现成流程 deliver（常规）
                      │       └─ [可选] agent custom ──> 编码 Agent 写脚本 ──> 9.Custom/
                      v
              agent audit ──> lineage.record/verify + crosscheck + 独立方向重算 ──> AUDIT.md + repro.sh
```

全部入口是 `python -m omicsflow agent {plan,run,custom,audit}`；每一步写入 `<包>/0.SupFile/agent/` 下的 JSON，退出码 0 通过、1 有不一致、3 被拦截。

## 已知风险与未验证假设

- 混杂检测只看样本表里的列；样本表没写的批次，程序发现不了。设计卡会列出"未检查项"。
- "伪重复"靠列名与取值模式（technical/rep、同一供者多行）判断，会有漏判；规则写在 `agent_design.py` 顶部，改规则要在 DECISIONS.md 登记。
- 独立方向重算用的是 CPM 对数均值差，不等于 DESeq2 的 log2FC；只比较符号，且只对 |log2FC| 够大的基因判不一致，阈值在代码里固定并写进 `AUDIT.md`。
- 编码 Agent 在本机能否被 `agent custom` 驱动，取决于本机是否装有 Codex / Claude Code；`custom` 只负责任务单和执行记录，**没有在无人值守下做过自动写代码的端到端实测**，DELIVERY.md 里标"未验证"。
- 对比"裸用编码 Agent 与加核对层"的错误率由 agent-crosscheck 窗口独立出题，本仓库不自评。

## 不做

不自造 Agent 框架；不接付费 API；不加新组学；不继续追公司交付件长尾（STAR 索引等记为本机可选项）。
