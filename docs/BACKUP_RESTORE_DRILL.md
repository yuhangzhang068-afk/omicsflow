# 备份与恢复演练记录（BACKUP / RESTORE DRILL）

- 日期：2026-12-18
- 样本包（公开数据演练）：`demo_ready/scrna_pbmc3k/delivery`
- 备份：tar.gz 9,292,108 字节（0.88 s），sha256 `eef11095a416e1755dd63652542de325cd81214db8d765d7873b11870241859c`
- 恢复：解包 109 个文件（0.092 s）到全新目录
- 一致性：文件名集合一致=是；内容不一致=0；MD5.txt：108 个文件校验，0 个不一致
- 恢复后 crosscheck verify：{"total": 99, "verified": 99, "refuted": 0, "unverifiable": 0, "invalid": 0, "invalidated": 0, "observed": 0, "partial": 0, "needs_review": 0}

## 验收标准

- 恢复后文件数一致、逐文件 sha256 一致、MD5.txt 通过、crosscheck `refuted=0`。
- 本次结论：**通过**。

重跑：`python3 scripts/backup_restore_drill.py [package_dir]`（工作目录 `.cache/backup_restore/`）。
