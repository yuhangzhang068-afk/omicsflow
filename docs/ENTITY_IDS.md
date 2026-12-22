# 统一实体 ID 契约（跨产品：BioDataGuard / OmicsFlow / crosscheck / Provenio）

实现：`omicsflow/entity_ids.py`；测试：`tests/test_entity_ids.py`。ID 由现有清单字段确定性派生，历史包无需迁移。

| 实体 | 格式 | 来源字段 | 示例 |
|---|---|---|---|
| 项目 | `project:<slug>` | `run_manifest.json` 的 `project` / `delivery.json` 的 `name` | `project:rnaseq_o19` |
| 数据集 | `dataset:<registry-id>` | `datasets/gate_registry.json` 的 `datasets[].id`；客户演练 `client_16s` | `dataset:sc_pbmc3k` |
| 运行 | `run:<project>:<started-utc>:<content-hash8>` | `run_manifest.started`；输入文件 sha256 排序拼接取 sha256 前 8 位 | `run:rnaseq-o19:2026-12-18T01:00:00Z:1a2b3c4d` |
| 图 | `fig:<owner>:<manifest-id>` | `figures/figures_manifest.json` 的 `id`；owner 为数据集 id 或交付包名 | `fig:sc_pbmc3k:qc_violin_features_counts` |
| 主张 | `claim:<owner>:<Cxxx>` | `crosscheck_pack/claims.json` 的 `id`（`C001…`） | `claim:rnaseq_o19:C003` |

约定：
- slug 只保留 `[a-z0-9._-]`，其他字符转 `-`；大小写不敏感。
- `run_id` 的 `content-hash8` 不依赖绝对路径/时间；同样输入+同样开始时间得到同一 ID，便于去重。
- 图中主张引用使用 `claims[].locator`（`report.md#Lx`）+ `claim_id(owner, id)`；不改变 `claims.json` 现有字段。
- Provenio 侧若需要跨产品引用，使用上述字符串，不解析本地路径。

验证命令：
```bash
PYTHONPATH=. .venv/bin/python -m unittest tests.test_entity_ids -v
```
