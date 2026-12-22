# 错误注入与输入解析模糊测试（OP 6.2）

测试文件：`tests/test_fuzz.py`（6 个测试，本机约 0.1 秒）。目标：损坏输入不崩溃、不抛未包装的内置异常、不静默误读。

## 覆盖对象

`engine_pydeseq2.load_counts/load_observations/load_contrasts`、`amplicon.load_counts/load_observations`、
`metabolomics.load_metabolites/load_observations`、`genesets.describe_gene_set`、`commercial.load_rates`。

## 测试方式

- 固定畸形载荷 15 种 × `.tsv`/`.csv`/`.yaml`/`.json`/`.gmt`：空文件、纯空白、仅表头、重复列名、未闭合引号、NUL 字节、二进制、非法 UTF-8、重复 ID、负数、文本数字、inf、NaN、缺列行、单列。
- 固定随机种子 20261216 的 40 轮变异（截断/改字节/插入/删除）作用于合法计数矩阵。
- 断言：解析器只能成功或抛 `OmicsFlowError` 子类；重复表头必须显式拒绝（pandas 默认会静默把 `s1` 改成 `s1.1`）；负数/非数值/inf 计数与 YAML 结构错误必须拒绝。

## 本轮发现并修复的缺口（2026-12-16）

| 缺口 | 修复 |
|---|---|
| 空文件/空白/引号损坏/二进制/非法 UTF-8 透出 `EmptyDataError`、`ParserError`、`UnicodeDecodeError` 等内置异常 | 各解析入口统一捕获并包装为 domain `OmicsFlowError`（`EngineError`/`AmpliconError`/`MetabolomicsError`/`CommercialError`） |
| 重复表头被 pandas 静默改名为 `S1`/`S1.1` | 新增表头原始读取检查（`_reject_duplicate_columns`），重复列名直接拒绝 |
| 计数表含负数/NaN/inf/文本数字时解析阶段不拒绝或抛原生 `ValueError` | `engine.load_counts` 统一数值转换与有限性/非负检查；amplicon/metabolomics 增加 inf 检查 |
| `contrasts.yaml` 结构畸形（非列表、条目为字符串、blocking_factors 非列表）会漏出 `AttributeError`/`TypeError` | `load_contrasts` 增加逐层类型检查并包装 `yaml.YAMLError` |
| `commercial.load_rates` 非法 JSON / 缺失文件抛原生异常 | 包装为 `CommercialError` |
| `genesets.describe_gene_set` 空 GMT 静默返回 0 个基因集 | 空 GMT 报 `GenesetError` |
| 样本表 sample/group 为空值时静默进入后续流程 | 只检查 sample 与分组列非空（保留可选列空值，避免破坏合法输入） |

## 未覆盖

未对 CLI 全参数组合、HTML/报告渲染输入、JSON schema 全量未知字段做模糊测试；未使用外部模糊器（如 Atheris/hypothesis），变异为固定种子自写轮次。
