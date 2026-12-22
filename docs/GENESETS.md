# 离线基因集与版本记录（OP 2.4）

登记表：`omicsflow/datasets/genesets_registry.json`（schema `omicsflow.genesets/1`）。每条记录有物种、release、文件、sha256、字节数、基因集数、许可与来源 URL；程序按内容（sha256）识别 GMT，不靠文件名。

## 可用的基因集

| 集合 | 名称 | 物种 | 版本 | 基因集数 | 文件 | 体积 | 许可 | 是否入库 |
|---|---|---|---|---|---:|---|---:|---|---|
| `hallmark` | MSigDB Hallmark (H) | mouse | 2022.1.Mm | 50 | `mh.all.v2022.1.Mm.symbols.gmt` | 47,905 B | CC BY 4.0 | 是 |
| `hallmark` | MSigDB Hallmark (H) | human | 2023.2.Hs | 50 | `h.all.v2023.2.Hs.symbols.gmt` | 48,690 B | CC BY 4.0 | 是 |
| `go:cc` | MSigDB C5 GO Cellular Component | mouse | 2023.2.Mm | 1,031 | `m5.go.cc.v2023.2.Mm.symbols.gmt` | 743,564 B | CC BY 4.0 | 是 |
| `go:cc` | MSigDB C5 GO Cellular Component | human | 2023.2.Hs | 1,015 | `c5.go.cc.v2023.2.Hs.symbols.gmt` | 742,378 B | CC BY 4.0 | 是 |
| `go:mf` | MSigDB C5 GO Molecular Function | mouse | 2023.2.Mm | 1,835 | `m5.go.mf.v2023.2.Mm.symbols.gmt` | 928,664 B | CC BY 4.0 | 是 |
| `go:mf` | MSigDB C5 GO Molecular Function | human | 2023.2.Hs | 1,799 | `c5.go.mf.v2023.2.Hs.symbols.gmt` | 927,829 B | CC BY 4.0 | 是 |
| `go:bp` | MSigDB C5 GO Biological Process | mouse | 2023.2.Mm | 7,796 | `m5.go.bp.v2023.2.Mm.symbols.gmt` | 5,144,907 B | CC BY 4.0 | **否**（>2 MB，`genesets fetch` 下载到 `.cache/genesets/`） |
| `go:bp` | MSigDB C5 GO Biological Process | human | 2023.2.Hs | 7,647 | `c5.go.bp.v2023.2.Hs.symbols.gmt` | 4,929,531 B | CC BY 4.0 | **否**（同上） |
| `kegg` | KEGG PATHWAY | — | — | — | — | — | 受版权保护，商业使用需许可 | **否**（不内置、不自动下载） |

来源：MSigDB 官方数据站 `https://data.broadinstitute.org/gsea-msigdb/msigdb/release/...`；许可页 `https://www.gsea-msigdb.org/gsea/msigdb_license_terms.jsp`（2026-12-16 核实：GO 基因集在 CC BY 4.0 集合内；带附加限制的是 C2 的 KEGG/KEGG MEDICUS 等）。

## KEGG 怎么处理

KEGG 数据受 copyright (c) Kanehisa Laboratories 保护；商业用途需向 Pathway Solutions Inc. 取得许可，再分发受限（MSigDB 的 C2 KEGG 集合同样带附加限制）。因此：

- 不内置 KEGG 文件，不自动从 KEGG 下载；
- 如果你/机构有权使用某个 KEGG GMT 文件，用 `omicsflow enrichment --gmt /path/kegg.gmt --out ...`，或在 `project.yaml` 里设 `enrichment.organism: null` 与 `enrichment.gmt: <相对路径>`；
- `project.yaml` 里写 `gene_set: kegg` 会直接被拒绝并说明原因；
- 用 `--gmt` 接入的任意 GMT，报告的 `gene_set` 元数据如实记为 `registered: false`（不冒充 MSigDB 的来源与版本），但仍记录 sha256、字节数与基因集数。

## 怎么用

```bash
# 查看登记表（版本 / 大小 / 可用状态 / 许可）
omicsflow genesets list
omicsflow genesets list --json

# 显示某个集合的完整元数据并校验本地 sha256
omicsflow genesets show go:cc --organism human

# GO BP 不在仓库里：下载到 .cache/genesets/ 并校验 sha256（约 4.9–5.1 MB）
# 也可设 OMICSFLOW_GENESETS_DIR 换缓存位置
omicsflow genesets fetch go:bp --organism mouse

# 富集：默认 hallmark
omicsflow enrichment --differential <目录> --organism mouse --gene-set go:cc --out <目录>
```

`project.yaml` 的 `enrichment.gene_set` 可取 `hallmark`（默认）`go:cc`、`go:mf`、`go:bp`。

## 版本写入哪里

- `work/enrichment/enrichment.json` → `gene_set`：collection、collection_name、organism、release、file、sha256、bytes、n_gene_sets、licence、source_url、bundled、retrieved、registered；
- `run_manifest.json` → `gene_sets`：从 `enrichment.json` 摘出的同一份版本记录（含 sha256 与许可）；
- 交付包 `5.Enrichment/enrichment.json` 与报告第 4 节（基因集版本行）；复现命令按登记集合写成 `--organism … --gene-set …`；
- `enrichment` 阶段的指纹包含 GMT 的 sha256：换版本或换文件会自动使该阶段及下游重跑。

## 验证

`tests/test_genesets.py`（13 个）：登记表 schema 与四个集合；入库的 hallmark/go:cc/go:mf 六份文件逐个校验 sha256 与行数且单文件 <2 MB；按内容识别 GO CC；自定义 GMT 记为未登记；go:bp 缓存为空时提示 fetch、bundled 不受影响；KEGG 被拒并解释许可；`genesets list/show` 输出；`EnrichmentSpec` 拒绝 kegg；校验层对缺失的 go:bp 报 `E_BUNDLED_GMT_MISSING`；演示数据用 `go:cc` 跑通项目并在 `run_manifest.json` 写入 gene_sets 版本记录。

实测：演示数据（1,000 基因）用 `go:cc` mouse（1,031 个基因集），排序基因 1,000，进入检验 127 个基因集（其余与排序基因交集 < min_size 10），FDR < 0.25 共 9 个，gseapy 耗时 0.15 秒（100 次置换）。`go:bp` mouse 已用 `genesets fetch` 下载到 `.cache/genesets/`（5,144,907 字节，sha256 与登记一致）。

未验证：没有在人的全转录组数据上实测（规模数据是小鼠）；GO BP 全量 7,796 个基因集在演示数据上的运行时间未单独记录。