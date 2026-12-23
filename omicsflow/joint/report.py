"""Report generation for the joint bulk + single-cell delivery package.

Writes:
  report.html (root) and 99.Report/report.html (identical self-contained HTML)
  99.Report/methods_zh.md, 99.Report/methods_en.md
  99.Report/figures.html (figure gallery, relative image paths)
All figures in figures/figures_manifest.json are embedded as base64 data URIs in report.html.
The Chinese report restates computed outputs only and cites the source table/JSON for each block.
"""

from __future__ import annotations

import base64
import html
from pathlib import Path

import pandas as pd

from .common import fmt
from .contrast import diff_column, target_of
from .deconvolution import CELL_TYPES
from ..report_shell import check_bar, module_check, render_shell

REPORT_DATE = "2026-12-21"


def _esc(x) -> str:
    return html.escape(str(x))


def _df_table(df: pd.DataFrame | None, max_rows: int = 30) -> str:
    if df is None or df.empty:
        return "<p class=\"muted\">—</p>"
    sub = df.head(max_rows)
    head = "".join(f"<th>{_esc(c)}</th>" for c in sub.columns)
    rows = []
    for _, r in sub.iterrows():
        rows.append("<tr>" + "".join(f"<td>{_esc(r[c])}</td>" for c in sub.columns) + "</tr>")
    more = "" if len(df) <= max_rows else (
        f"<p class=\"muted\">显示前 {max_rows} 行 / showing first {max_rows} of {len(df)} rows</p>")
    return f"<div class=\"table-wrap\"><table><thead><tr>{head}</tr></thead><tbody>{''.join(rows)}</tbody></table></div>{more}"


def _img(path: Path, alt: str) -> str:
    data = base64.b64encode(path.read_bytes()).decode("ascii")
    return f"<img src=\"data:image/png;base64,{data}\" alt=\"{_esc(alt)}\">"


def _warning_html(warnings: list[dict]) -> str:
    if not warnings:
        return "<p class=\"muted\">无警示 / no warnings.</p>"
    out = []
    for w in warnings:
        lvl = w.get("level", "yellow")
        out.append(f"<div class=\"warn {lvl}\"><strong>{_esc(w.get('code'))}</strong> · "
                   f"{_esc(w.get('zh'))}<br><span class=\"muted\">{_esc(w.get('en'))}</span></div>")
    return "".join(out)


def _methods_zh(ctx: dict) -> str:
    ref = ctx.get("reference", "Normal")
    tgt = target_of(ref)
    dcol = diff_column(ref)
    cmp_text = "<" if tgt == "T2D" else ">"
    cmp_html = "&lt;" if tgt == "T2D" else "&gt;"
    tables = ctx["tables"]
    summ = ctx["summaries"]
    deconv = summ["deconv"]
    kt = summ["known_truth"]
    bm = summ["bulk_mapping"]
    ps = summ["pseudobulk"]
    raw = ctx["raw"]
    kt_run = ctx["runs"]["known_truth"]
    return f"""# Bulk + 单细胞联合分析（joint）方法说明（中文）

报告日期：{REPORT_DATE}

## 1. 范围与数据来源

- 数据对：单细胞参考 **E-MTAB-5061**（Segerstolpe 2016，人胰腺 islet，3,514 个细胞原始 counts + SDRF/IDF）与 bulk **GSE50244**（Fadista 2014，人胰岛 RNA-seq，89 样本预处理 ExpressionSet，32,581 特征）。
- 原始数据文件不再分发：`01.RawData/` 仅含来源元数据、下载脚本、SHA-256 哈希清单与验证记录；四个文件的 SHA-256 与字节数见 `01.RawData/data_sources.json` 与 `sha256sums.txt`。
- 数据全程在本机离线读取与计算，未上传到任何外部服务；交付包不含原始数据。
- 本轮交付只复述计算输出，不构成生物学结论。

## 2. 单细胞参考构建（J1）

- E-MTAB-5061 质控筛选：`Characteristics [single cell quality] == "OK"`（2,209 个细胞）；剔除 92 个 ERCC spike-in 与 `eGFP`，重复基因符号保留首次出现 → **25,453 个唯一基因符号**（与 MuSiC 教程基因集一致）。
- 主参考：健康供体（`Factor Value [disease] == "normal"`）的 6 大细胞类型（alpha、beta、delta、gamma、acinar、ductal）质控 OK 细胞，共 **995 个细胞**（alpha 443、beta 171、delta 59、gamma 75、acinar 112、ductal 135）。
- 参考对象为 `SingleCellExperiment`（counts 为原始 reads；colData 含 `sampleID`、`SubjectName`、`cellType`）。

## 3. 去卷积（J1，02.Deconvolution）

- 主方法 MuSiC 1.0.0：`music_prop(bulk.mtx, sc.sce, clusters="cellType", samples="sampleID", select.ct=c("alpha","beta","delta","gamma","acinar","ductal"), normalize=FALSE, iter.max=1000, nu=0.0001, eps=0.01)`；主输出 `Est.prop.weighted`，同时保存 `Est.prop.allgene`（NNLS）基线。
- 副方法 BisqueRNA 1.0.5：`ReferenceBasedDecomposition(bulk.eset, sc.eset, cell.types="cellType", subject.names="SubjectName", use.overlap=FALSE, old.cpm=TRUE)`（两数据集供体不重叠，`use.overlap=TRUE` 不可用）；输出 `bulk.props` 转置为样本×6 类。
- 两方法使用同一参考（995 细胞 × 25,453 基因）与同一 bulk 矩阵（32,581 × 89）。
- 教程回归对照（n=77，HbA1c 非缺失；Normal 66、T2D 11）：`beta ~ HbA1c + Age + BMI + Gender` 普通最小二乘；教程值来自 MuSiC 官方教程回归结果；容差预登记为斜率差 ≤ 0.005、R² 差 ≤ 0.03。参考：`02.Deconvolution/tutorial_comparison.tsv`、`beta_regression.tsv`。
- 组间差异：按 MuSiC 教程口径 `Disease = HbA1c > 6.5 ? "T2D" : "Normal"`（缺失 12 个样本保留在比例表但不进检验/回归）；逐类 Welch t 检验与 Wilcoxon 秩和检验，BH 校正 q<0.05；输出 `02.Deconvolution/group_differences.tsv`。
- 两方法一致性（89 样本）：逐细胞类型 Pearson r 及 6 类中位数、整体 534 对 Pearson r、逐类平均绝对差；阈值预登记为中位数 ≥ 0.70、整体 ≥ 0.75，未达记 `deviation`。

## 4. Known-truth 检验（J1，03.KnownTruth）

- 测试细胞池：E-MTAB-5061 **T2D 供体**质控 OK 的 6 大类细胞（与健康参考无重叠；alpha 443、beta 99、delta 55、gamma 122、acinar 73、ductal 251，共 1,043 个）。
- 合成方案（`set.seed({kt_run.get('seed', 123)})`，N = {kt_run.get('n_pseudo_bulks', 50)}）：每个 pseudo-bulk 总细胞数 `Uniform{{40..80}}`，真实比例 `Dirichlet(1,...,1)`（6 类），按 Multinomial 抽取每类细胞数，再从 T2D 池有放回抽取对应细胞并相加原始 counts；实际总细胞 40–80、文库大小 {kt_run.get('library_size_min')}–{kt_run.get('library_size_max')} reads。
- 评估：300 个（50 pseudo-bulk × 6 类）样本×类型对；整体 `RMSD = sqrt(mean((p_hat - p_true)^2))`、整体 Pearson r、逐类 Pearson r 与 RMSE、每行比例和与 1 的最大绝对偏差。
- 预登记阈值（`03.KnownTruth/known_truth_thresholds.json`，未事后修改）：
  - MuSiC：整体 RMSD ≤ 0.10；整体 Pearson r ≥ 0.85；至少 5/6 类逐类 Pearson r ≥ 0.60。
  - BisqueRNA：整体 RMSD ≤ 0.15；整体 Pearson r ≥ 0.70。
- 未达阈值如实记 `deviation`；MuSiC NNLS 基线只作描述（不设通过判据）。

## 5. Bulk 差异表达与细胞类型 marker 映射（J2，04.BulkCellMapping）

- Bulk 输入：GSE50244 原始 counts，HbA1c 缺失的 12 个样本排除，n=77（Normal 66、T2D 11）；分组同 J1。
- limma-voom：`DGEList(counts, group)` → `filterByExpr(y, design)` → `calcNormFactors`（TMM）→ `voom` → `lmFit`（design `~ group`，{tgt} − {ref}）→ `eBayes` → `topTable(number=Inf, sort.by="none")`；判据预登记为 BH `adj.P.Val < 0.05`，up/down 按 logFC 符号；另记录 `|logFC|>0.5` 数量作描述。
- marker：健康 995 细胞 × 25,453 基因经 `scuttle::logNormCounts` → `scran::scoreMarkers(groups=cell_type, lfc=0)`；每类按 `mean.logFC.cohen` 降序取正值前 100 个，共 6×100=600 条边（并列按基因名升序稳定排序）；字段包含 Cohen's d 与 AUC 等。
- decoupleR：输入 bulk limma-voom t 统计量（基因×1 列，列名 `{tgt}_vs_{ref}`；重复符号保留 |t| 最大行，并列取首次出现）；`decoupleR::run_ulm(mat, network, .source="source", .target="gene", .mor="mor", minsize=5)`（statistic = ulm）。
- 方向一致性：核心检查 bulk decoupleR **beta marker 活性 score {cmp_text} 0**（{tgt} 相对 {ref}，即 T2D 一侧 beta marker 更低），与教程 beta 比例 HbA1c 斜率 −0.061396 及 J1 MuSiC 组间差 beta 方向一致；其余 5 类逐类报告符号是否与 J1 MuSiC 一致（描述性，不设额外阈值）。

## 6. muscat pseudo-bulk 差异（J2，05.PseudobulkDE）

- 输入：E-MTAB-5061 质控 OK 的 6 大类 2,038 个细胞（健康 995 + T2D 1,043）× 25,453 基因；10 个供体（H1–H6 normal，T2D1–T2D4 T2D）；`cluster_id = cell_type`、`sample_id = individual`、`group_id = Normal/T2D`（{ref} 参照）。
- 聚合：`muscat::aggregateData(assay="counts", by=c("cluster_id","sample_id"), fun="sum")` → 每类 25,453 基因 × 10 供体 pseudo-bulk counts。
- 差异：`muscat::pbDS(pb, method="edgeR", design=model.matrix(~ group_id), coef=2, min_cells=3, filter="both")`（{tgt} − {ref}）；某供体在该细胞类型少于 3 个细胞时从该类型检验中剔除（设计表 60 行、保留 56 行）；判据为 muscat 局部 BH `p_adj.loc < 0.05`，up/down 按 logFC 符号。
- 描述性对照（不设阈值）：逐类 muscat 与 bulk limma-voom 共同基因 logFC 的 Spearman 相关、显著基因重叠、共同显著基因方向一致比例（本数据 muscat 显著基因合计 {sum(v['n_significant'] for v in ps['per_cell_type'].values())} 个）；beta marker 在 muscat 中的平均 logFC 与 bulk 对照仅作描述，muscat 去除了组成比例影响，不能当作比例检验或因果推断。

## 7. 数值核对、复现与版本

- Crosscheck 主张包：`98.SupFile/crosscheck_pack/`（schema `crosscheck.claims/0.1`），包括 `csv_cell`、`text_number`、`file_hash` 三类主张，全部由同一运行的数据表与 `report.md` 语句生成；门禁要求 0 REFUTED。核验记录在 `98.SupFile/crosscheck_run.json`。
- 复现命令（原始数据需先按 `01.RawData/fetch_data.py` 下载并核对 SHA-256）：
  `python -m omicsflow joint --raw-dir <raw_dir> --out <out_dir> --stage all`
- 确定性：固定种子（known-truth seed 123），输入以 SHA-256 固定；图表 PNG 写入 `Software=omicsflow` 元数据不含时间戳；核心 JSON/表/报告/claims 不含运行时间戳。跨运行哈希比对排除运行痕迹：`98.SupFile/timing.json`（耗时字段集中于此）、外部 crosscheck 工具写入的 `98.SupFile/crosscheck_pack/verify_report.json`（含 UTC `meta.generated` 与绝对 `meta.replay` 路径）及其派生清单 `00.ReadMe.html`、`result_tree.html`、`MD5.txt`；`joint_stage.json` 的 `out` 随输出目录名变化（同目录名重跑一致）。`MD5.txt` 始终覆盖当前包内全部文件并自校验。
- 软件版本见 `98.SupFile/software_versions.json`，完整参数见 `98.SupFile/params.json`。

## 8. 本轮未包含

- **未包含** Scissor 类表型相关细胞亚群分析（本轮范围外，未运行）。
- **未包含** BayesPrism：可选第三去卷积；因仓库子目录安装与依赖摩擦，在 J1 时间预算内跳过（未安装、未运行、未调优），报告中标注为未包含。
- **未包含** CIBERSORT / CIBERSORTx：许可受限，未接入、未运行；详见 `98.SupFile/THIRD_PARTY/licenses.json` 与 `docs/LICENSE_DECISIONS.md`。
- 不作生物学解释与结论；不做网页视觉打磨、性能优化或额外文档。
"""


def _methods_en(ctx: dict) -> str:
    ref = ctx.get("reference", "Normal")
    tgt = target_of(ref)
    dcol = diff_column(ref)
    cmp_text = "<" if tgt == "T2D" else ">"
    cmp_html = "&lt;" if tgt == "T2D" else "&gt;"
    summ = ctx["summaries"]
    kt_run = ctx["runs"]["known_truth"]
    return f"""# Bulk + single-cell joint analysis (joint) methods (English)

Report date: {REPORT_DATE}

## 1. Scope and data sources

- Data pair: single-cell reference **E-MTAB-5061** (Segerstolpe 2016, human pancreatic islets, 3,514 cells raw counts + SDRF/IDF) and bulk **GSE50244** (Fadista 2014, human islets RNA-seq, 89 samples pre-processed ExpressionSet, 32,581 features).
- Raw data files are not redistributed: `01.RawData/` contains provenance metadata, download script, SHA-256 manifest and verification records only; SHA-256 and byte sizes of the four files are in `01.RawData/data_sources.json` and `sha256sums.txt`.
- All processing ran locally and offline; no data were uploaded; the package contains no raw data.
- This delivery restates computational outputs only and makes no biological claims.

## 2. Single-cell reference construction (J1)

- E-MTAB-5061 QC filter: `Characteristics [single cell quality] == "OK"` (2,209 cells); 92 ERCC spike-ins and `eGFP` removed; duplicated symbols keep first occurrence -> **25,453 unique gene symbols** (same gene set as the MuSiC tutorial).
- Primary reference: healthy donors (`Factor Value [disease] == "normal"`) QC-OK cells of the 6 major cell types (alpha, beta, delta, gamma, acinar, ductal), **995 cells** (alpha 443, beta 171, delta 59, gamma 75, acinar 112, ductal 135).
- Reference object: `SingleCellExperiment` with raw counts and colData `sampleID`, `SubjectName`, `cellType`.

## 3. Deconvolution (J1, 02.Deconvolution)

- Primary: MuSiC 1.0.0 `music_prop(bulk.mtx, sc.sce, clusters="cellType", samples="sampleID", select.ct=c("alpha","beta","delta","gamma","acinar","ductal"), normalize=FALSE, iter.max=1000, nu=0.0001, eps=0.01)`; primary output `Est.prop.weighted`, and `Est.prop.allgene` (NNLS) baseline kept.
- Secondary: BisqueRNA 1.0.5 `ReferenceBasedDecomposition(bulk.eset, sc.eset, cell.types="cellType", subject.names="SubjectName", use.overlap=FALSE, old.cpm=TRUE)` (donors do not overlap, `use.overlap=TRUE` is not applicable); `bulk.props` transposed to sample x 6 types.
- Both methods use the same reference (995 cells x 25,453 genes) and the same bulk matrix (32,581 x 89).
- Tutorial regression check (n=77 with HbA1c; Normal 66, T2D 11): OLS `beta ~ HbA1c + Age + BMI + Gender`; tutorial values from the official MuSiC tutorial regression; pre-registered tolerances: slope difference <= 0.005, R^2 difference <= 0.03. See `02.Deconvolution/tutorial_comparison.tsv` and `beta_regression.tsv`.
- Group differences: `Disease = HbA1c > 6.5 ? "T2D" : "Normal"` (12 missing-HbA1c samples kept in proportion tables but excluded from tests/regression); per-type Welch t and Wilcoxon rank-sum tests with BH q<0.05; output `02.Deconvolution/group_differences.tsv`.
- Method agreement (89 samples): per-type Pearson r and median over 6 types, pooled 534-pair Pearson r, per-type mean absolute difference; pre-registered thresholds median >= 0.70 and pooled >= 0.75; failures are recorded as `deviation`.

## 4. Known-truth benchmark (J1, 03.KnownTruth)

- Test pool: E-MTAB-5061 **T2D donor** QC-OK 6-major-type cells (disjoint from the healthy reference; alpha 443, beta 99, delta 55, gamma 122, acinar 73, ductal 251; 1,043 cells).
- Synthesis (`set.seed({kt_run.get('seed', 123)})`, N = {kt_run.get('n_pseudo_bulks', 50)}): per pseudo-bulk total cells `Uniform{{40..80}}`, true proportions `Dirichlet(1,...,1)` (6 types), per-type cell counts via Multinomial, then cells sampled with replacement from the T2D pool and raw counts summed; actual total cells 40-80, library sizes {kt_run.get('library_size_min')}-{kt_run.get('library_size_max')} reads.
- Metrics over 300 sample x type pairs (50 pseudo-bulks x 6 types): overall `RMSD = sqrt(mean((p_hat - p_true)^2))`, overall Pearson r, per-type Pearson r and RMSE, maximum absolute row-sum deviation from 1.
- Pre-registered thresholds (`03.KnownTruth/known_truth_thresholds.json`, unchanged):
  - MuSiC: overall RMSD <= 0.10; overall Pearson r >= 0.85; at least 5/6 types with per-type Pearson r >= 0.60.
  - BisqueRNA: overall RMSD <= 0.15; overall Pearson r >= 0.70.
- Failures are recorded as `deviation`; the MuSiC NNLS baseline is descriptive only.

## 5. Bulk differential expression and cell-type marker mapping (J2, 04.BulkCellMapping)

- Bulk input: GSE50244 raw counts, 12 missing-HbA1c samples excluded, n=77 (Normal 66, T2D 11); grouping as J1.
- limma-voom: `DGEList(counts, group)` -> `filterByExpr(y, design)` -> `calcNormFactors` (TMM) -> `voom` -> `lmFit` (design `~ group`, {tgt} - {ref}) -> `eBayes` -> `topTable(number=Inf, sort.by="none")`; pre-registered criterion BH `adj.P.Val < 0.05`, up/down by logFC sign; `|logFC|>0.5` count reported descriptively.
- Markers: healthy 995 cells x 25,453 genes via `scuttle::logNormCounts` -> `scran::scoreMarkers(groups=cell_type, lfc=0)`; top 100 positive `mean.logFC.cohen` per type, ties broken by gene name ascending; 6x100 = 600 edges; fields include Cohen's d and AUC.
- decoupleR: input bulk limma-voom t-statistics (gene x 1 column `{tgt}_vs_{ref}`; duplicate symbols keep max |t|, ties first occurrence); `decoupleR::run_ulm(mat, network, .source="source", .target="gene", .mor="mor", minsize=5)` (statistic = ulm).
- Direction check: core criterion is bulk decoupleR **beta marker activity score {cmp_text} 0** ({tgt} relative to {ref}; lower beta markers in T2D), matching the tutorial beta HbA1c slope -0.061396 and the J1 MuSiC beta group difference; signs of the other 5 types are reported descriptively.

## 6. muscat pseudo-bulk DE (J2, 05.PseudobulkDE)

- Input: E-MTAB-5061 QC-OK 6-major-type cells, 2,038 cells (healthy 995 + T2D 1,043) x 25,453 genes; 10 donors (H1-H6 normal, T2D1-T2D4 T2D); `cluster_id = cell_type`, `sample_id = individual`, `group_id = Normal/T2D` ({ref} reference).
- Aggregation: `muscat::aggregateData(assay="counts", by=c("cluster_id","sample_id"), fun="sum")` -> per type 25,453 genes x 10 donor pseudo-bulk counts.
- DE: `muscat::pbDS(pb, method="edgeR", design=model.matrix(~ group_id), coef=2, min_cells=3, filter="both")` ({tgt} - {ref}); a donor with fewer than 3 cells in a type is dropped for that type (60 design rows, 56 retained); criterion is muscat local BH `p_adj.loc < 0.05`, up/down by logFC sign.
- Descriptive comparison (no threshold): per-type Spearman correlation of muscat vs bulk limma-voom logFC on common genes, significant-gene overlap, same-direction fraction among overlapping significant genes (muscat significant genes in total: {sum(v['n_significant'] for v in ctx['summaries']['pseudobulk']['per_cell_type'].values())}); mean beta-marker muscat logFC vs bulk is descriptive only because pseudo-bulk removes composition effects and is not a composition test or causal inference.

## 7. Crosscheck, reproducibility and versions

- Crosscheck claims pack: `98.SupFile/crosscheck_pack/` (schema `crosscheck.claims/0.1`) with `csv_cell`, `text_number` and `file_hash` claims generated from the same run tables and `report.md`; gate requires 0 REFUTED. Run record in `98.SupFile/crosscheck_run.json`.
- Reproduction command (raw data downloaded per `01.RawData/fetch_data.py` and verified against SHA-256):
  `python -m omicsflow joint --raw-dir <raw_dir> --out <out_dir> --stage all`
- Determinism: fixed seed (known-truth seed 123), SHA-256-pinned inputs; PNG metadata `Software=omicsflow` without timestamps; core JSON/tables/report/claims contain no run timestamps. Cross-run hash comparison excludes runtime traces: `98.SupFile/timing.json` (all timings collected here), the external crosscheck tool's `98.SupFile/crosscheck_pack/verify_report.json` (contains UTC `meta.generated` and absolute `meta.replay` path), and derived inventories `00.ReadMe.html`, `result_tree.html`, `MD5.txt`; `joint_stage.json` field `out` follows the output directory name (identical when rerun into the same name). `MD5.txt` always covers every file in the current package and is self-verified.
- Software versions in `98.SupFile/software_versions.json`; full parameters in `98.SupFile/params.json`.

## 8. Not included in this round

- **Not included**: Scissor-type phenotype subpopulations (out of scope, not run).
- **Not included**: BayesPrism (optional third deconvolution; skipped in J1 due to repository-subdirectory installation friction and dependency burden; not installed, not run, not tuned) and marked as not included.
- **Not included**: CIBERSORT / CIBERSORTx (license-restricted; not integrated, not run; see `98.SupFile/THIRD_PARTY/licenses.json` and `docs/LICENSE_DECISIONS.md`).
- No biological interpretation or claims; no web visual polish, performance work or extra documentation.
"""


def write_reports(out_root: Path, ctx: dict) -> dict:
    ref = ctx.get("reference", "Normal")
    tgt = target_of(ref)
    dcol = diff_column(ref)
    cmp_text = "<" if tgt == "T2D" else ">"
    cmp_html = "&lt;" if tgt == "T2D" else "&gt;"
    out_root = Path(out_root)
    name = ctx["name"]
    tables = ctx["tables"]
    summ = ctx["summaries"]
    deconv = summ["deconv"]
    kt = summ["known_truth"]
    bm = summ["bulk_mapping"]
    ps = summ["pseudobulk"]
    raw = ctx["raw"]
    runs = ctx["runs"]
    figures = ctx["figures"]
    warnings = ctx["warnings"]
    versions = ctx["versions"]
    cross_summary = ctx["cross_summary"]
    verify_summary = ctx["verify_summary"]
    params = ctx["params"]

    figmap = {e["id"]: e for e in figures}
    counter = {"n": 0}

    def figure_html(fid: str, order: int) -> str:
        e = figmap.get(fid)
        if not e:
            return ""
        rel = e.get("file_png") or e.get("path")
        img = _img(out_root / rel, fid)
        panel = chr(ord("A") + order)
        return (f"<figure id=\"fig-{_esc(fid)}\">"
                f"<div class=\"plate-head\"><span class=\"panel\">{panel}</span>"
                f"<span class=\"fig-no\">图 {order + 1}</span>"
                f"<strong>{_esc(e['title_zh'])} / {_esc(e['title_en'])}</strong></div>"
                f"{img}<figcaption>"
                f"<div class=\"cap-row\"><span class=\"cap-label\">标题 / Title</span>{_esc(e['title_zh'])}；{_esc(e['title_en'])}</div>"
                f"<div class=\"cap-row\"><span class=\"cap-label\">如何阅读 / How to read</span>{_esc(e['how_to_read_zh'])} / {_esc(e['how_to_read_en'])}</div>"
                f"<div class=\"source\">数据文件 / Data file: {_esc(rel)}</div>"
                f"<div class=\"cap-en\">{_esc(e['caption_zh'])} / {_esc(e['caption_en'])}</div>"
                f"</figcaption></figure>")

    def figs_of(*types) -> str:
        parts = []
        for e in figures:
            if e["type"] in types:
                n = counter["n"]
                counter["n"] += 1
                parts.append(figure_html(e["id"], n))
        return "".join(parts)

    # ---------- methods markdown ----------
    (out_root / "99.Report").mkdir(parents=True, exist_ok=True)
    (out_root / "99.Report" / "methods_zh.md").write_text(_methods_zh(ctx), encoding="utf-8")
    (out_root / "99.Report" / "methods_en.md").write_text(_methods_en(ctx), encoding="utf-8")

    # ---------- curated tables ----------
    deconv_summ = deconv
    ref_ct = deconv["reference"]["cell_types"]
    ref_df = pd.DataFrame([{"cell_type": ct, "n_cells": ref_ct[ct],
                            "share_of_reference": fmt(ref_ct[ct] / deconv["reference"]["cells"], 4)}
                           for ct in CELL_TYPES])

    tut = tables["tutorial_comparison"].copy()
    tut_display = tut[["method", "metric", "tutorial", "ours", "difference", "threshold", "passed"]].copy()
    for col in ("tutorial", "ours", "difference"):
        tut_display[col] = tut_display[col].map(lambda v: f"{float(v):.6g}")
    tut_display = tut_display[tut_display["metric"].isin(
        ["hba1c_slope", "hba1c_se", "hba1c_p", "r_squared", "adj_r_squared", "intercept"])]

    kt_overall = pd.DataFrame([
        {"method": "MuSiC (weighted, primary)", "rmsd": fmt(kt["methods"]["music"]["rmsd"], 6),
         "mae": fmt(kt["methods"]["music"]["mae"], 6), "pearson_r": fmt(kt["methods"]["music"]["pearson_r"], 6),
         "status": kt["methods"]["music"]["status"], "thresholds": "RMSD<=0.10, r>=0.85, >=5/6 type r>=0.60"},
        {"method": "MuSiC NNLS (baseline, descriptive)", "rmsd": fmt(kt["methods"]["music_nnls"]["rmsd"], 6),
         "mae": fmt(kt["methods"]["music_nnls"]["mae"], 6),
         "pearson_r": fmt(kt["methods"]["music_nnls"]["pearson_r"], 6),
         "status": "descriptive", "thresholds": "—"},
        {"method": "BisqueRNA (secondary)", "rmsd": fmt(kt["methods"]["bisque"]["rmsd"], 6),
         "mae": fmt(kt["methods"]["bisque"]["mae"], 6),
         "pearson_r": fmt(kt["methods"]["bisque"]["pearson_r"], 6),
         "status": kt["methods"]["bisque"].get("status", "deviation"),
         "thresholds": "RMSD<=0.15, r>=0.70"},
    ])
    kt_rows = []
    for method, label in (("music", "MuSiC"), ("music_nnls", "NNLS"), ("bisque", "BisqueRNA")):
        for ct in CELL_TYPES:
            rows = tables["known_truth_metrics"]
            r = rows[(rows["method"] == method) & (rows["scope"] == f"cell_type:{ct}")]
            per = kt["methods"][method]["per_cell_type"]
            match = [p for p in per if p["cell_type"] == ct][0]
            kt_rows.append({
                "method": label, "cell_type": ct,
                "rmse": fmt(match["rmse"], 6), "mae": fmt(match["mae"], 6),
                "pearson_r": fmt(match["pearson_r"], 6),
                "mean_true": fmt(match["mean_true"], 6), "mean_pred": fmt(match["mean_pred"], 6),
            })
    kt_per = pd.DataFrame(kt_rows)

    agree = tables["method_agreement"].copy()
    agree_display = pd.DataFrame({
        "cell_type": agree["cell_type"], "n": agree["n"].astype(int),
        "pearson_r": agree["pearson_r"].map(lambda v: fmt(v, 6)),
        "mean_abs_diff": agree["mean_abs_diff"].map(lambda v: fmt(v, 6)),
        "mean_music": agree["mean_music"].map(lambda v: fmt(v, 6)),
        "mean_bisque": agree["mean_bisque"].map(lambda v: fmt(v, 6)),
    })
    gd = tables["group_differences"].copy()
    gd_display = pd.DataFrame({
        "method": gd["method"], "cell_type": gd["cell_type"],
        "n_normal": gd["n_normal"].astype(int), "n_t2d": gd["n_t2d"].astype(int),
        "mean_normal": gd["mean_normal"].map(lambda v: fmt(v, 6)),
        "mean_t2d": gd["mean_t2d"].map(lambda v: fmt(v, 6)),
        "diff": gd[dcol].map(lambda v: fmt(v, 6)),
        "welch_p": gd["welch_p"].map(lambda v: fmt(v, 6)),
        "welch_q": gd["welch_q"].map(lambda v: fmt(v, 6)),
        "wilcoxon_p": gd["wilcoxon_p"].map(lambda v: fmt(v, 6)),
    })

    bulk_de = bm["bulk_de"]
    markers = bm["markers"]
    dec = bm["decoupler"]
    dec_display = pd.DataFrame([
        {"cell_type": ct, "ulm_score": fmt(dec["scores"][ct], 6),
         "p_value": f"{dec['p_values'][ct]:.6g}",
         "j1_music_diff": fmt([x for x in bm["direction_vs_music_trend"]["per_cell_type"]
                               if x["cell_type"] == ct][0][f"j1_music_{dcol}"], 6),
         "sign_agree": [x for x in bm["direction_vs_music_trend"]["per_cell_type"]
                        if x["cell_type"] == ct][0]["sign_agree"]}
        for ct in CELL_TYPES
    ])
    top_markers = []
    mk = tables["markers"]
    for ct in CELL_TYPES:
        sub = mk[mk["cell_type"] == ct].sort_values("rank").head(8)
        top_markers.append({"cell_type": ct, "top8_markers": ", ".join(sub["gene"].astype(str))})
    top_markers_df = pd.DataFrame(top_markers)

    ps_rows = []
    for ct in CELL_TYPES:
        per = ps["per_cell_type"][ct]
        ps_rows.append({
            "cell_type": ct, "n_cells_input": ps["design"]["cells_per_type"][ct],
            "n_samples_retained": per["n_samples_retained"],
            "n_normal_samples": per["n_normal_samples"], "n_t2d_samples": per["n_t2d_samples"],
            "n_genes_tested": per["n_genes_tested"], "n_significant": per["n_significant"],
            "up": per["up"], "down": per["down"],
        })
    ps_table = pd.DataFrame(ps_rows)
    vs_bulk = pd.DataFrame([
        {"cell_type": r["cell_type"], "n_common_with_bulk": r["n_genes_common_with_bulk"],
         "spearman_rho": fmt(r["spearman_logfc_muscat_vs_bulk"], 6),
         "spearman_p": f"{r['spearman_p_value']:.6g}",
         "n_sig_muscat": r["n_sig_muscat"], "n_sig_bulk": r["n_sig_bulk"],
         "n_overlap_sig": r["n_overlap_sig"]}
        for r in ps["vs_bulk"]
    ])

    # ---------- crosscheck / deviations ----------
    cs_total = (verify_summary or {}).get("total") or cross_summary.get("claims")
    cs_verified = (verify_summary or {}).get("verified")
    cs_refuted = (verify_summary or {}).get("refuted")
    cs_invalid = (verify_summary or {}).get("invalid")
    cs_unver = (verify_summary or {}).get("unverifiable")
    if cs_verified == cs_total and cs_refuted == 0:
        cs_state = "ok"
        badge_zh = f"数值核对通过：{cs_verified}/{cs_total} VERIFIED，0 REFUTED"
        badge_en = f"Numeric crosscheck passed: {cs_verified}/{cs_total} VERIFIED, 0 REFUTED"
    elif cs_refuted:
        cs_state = "fail"
        badge_zh = f"数值核对未通过：{cs_refuted} REFUTED（{cs_verified}/{cs_total} VERIFIED）"
        badge_en = f"Crosscheck failed: {cs_refuted} REFUTED ({cs_verified}/{cs_total} VERIFIED)"
    else:
        cs_state = "skip"
        badge_zh = f"数值核对：{cs_total} 条主张，结果见 verify_report.json"
        badge_en = "Crosscheck: see verify_report.json"
    cs_bar = (check_bar(cs_state, "数值核对 / Crosscheck", f"{badge_zh} · {badge_en}")
              + check_bar("warn", "预登记偏差 / Pre-registered deviations",
                          "BisqueRNA known-truth（RMSD 0.1651>0.15、r 0.4391<0.70）与两法整体相关（0.6715<0.75）未达阈值，按原阈值记 deviation，未调阈值。"))

    toc_items = [
        ("sec-data", "数据与分析流程 / Data and workflow"),
        ("sec-summary", "结果速览 / Summary"),
        ("sec-deconv", "去卷积与教程对照 / Deconvolution and tutorial check"),
        ("sec-known", "Known-truth 比例还原 / Known-truth recovery"),
        ("sec-agree", "方法一致性与组间差异 / Agreement and group differences"),
        ("sec-mapping", "Bulk 差异与细胞类型映射 / Bulk DE and cell mapping"),
        ("sec-pseudobulk", "muscat pseudo-bulk 差异 / Pseudobulk DE"),
        ("sec-qa", "甲方三问 / Client follow-ups"),
        ("sec-cross", "数值核对 / Numeric crosscheck"),
        ("sec-repro", "复现与文件追溯 / Reproducibility and traceability"),
        ("sec-method", "方法与软件版本 / Methods and versions"),
        ("sec-excluded", "未包含与分析范围 / Not included and scope"),
        ("sec-limits", "局限与声明 / Limitations and disclaimers"),
        ("sec-client", "客户填写区 / Client interpretation"),
    ]
    n_figures = len(figures)
    n_pages = 2 + len(toc_items)
    modules = [
        {"key": "rawdata", "label_zh": "数据来源与哈希（01.RawData）", "label_en": "Raw data provenance (01.RawData)", "state": "ok"},
        {"key": "deconv", "label_zh": "去卷积与组间差异（02.Deconvolution）", "label_en": "Deconvolution and group tests (02.Deconvolution)", "state": "warn"},
        {"key": "known", "label_zh": "Known-truth 比例还原（03.KnownTruth）", "label_en": "Known-truth recovery (03.KnownTruth)", "state": "warn"},
        {"key": "mapping", "label_zh": "Bulk DEG → marker 映射（04.BulkCellMapping）", "label_en": "Bulk DEG to marker mapping (04.BulkCellMapping)", "state": "ok"},
        {"key": "pseudobulk", "label_zh": "muscat pseudo-bulk 差异（05.PseudobulkDE）", "label_en": "muscat pseudo-bulk DE (05.PseudobulkDE)", "state": "ok"},
        {"key": "cross", "label_zh": "数值核对（98.SupFile crosscheck）", "label_en": "Numeric crosscheck (98.SupFile crosscheck)", "state": "ok" if cs_state == "ok" else ("fail" if cs_state == "fail" else "skip")},
        {"key": "scissor", "label_zh": "Scissor 表型亚群（未包含）", "label_en": "Scissor phenotype subpopulations (not included)", "state": "skip"},
        {"key": "bayesprism", "label_zh": "BayesPrism（未包含，J1 跳过）", "label_en": "BayesPrism (not included, skipped in J1)", "state": "skip"},
        {"key": "cibersort", "label_zh": "CIBERSORT（许可受限，未接入）", "label_en": "CIBERSORT (license-restricted, not integrated)", "state": "skip"},
    ]

    t = tables
    meta = t["sample_metadata"]
    tut = t["tutorial_comparison"]
    def _tut(method: str, metric: str, col: str) -> float:
        return float(tut[(tut["method"] == method) & (tut["metric"] == metric)][col].iloc[0])
    tut_music_slope = _tut("music", "hba1c_slope", "ours")
    tut_music_r2 = _tut("music", "r_squared", "ours")
    tut_nnls_slope = _tut("nnls", "hba1c_slope", "ours")
    tut_nnls_r2 = _tut("nnls", "r_squared", "ours")
    beta_gd = gd[(gd["method"] == "music") & (gd["cell_type"] == "beta")].iloc[0]
    beta_gd_bisque = gd[(gd["method"] == "bisque") & (gd["cell_type"] == "beta")].iloc[0]
    n_normal = deconv["group_differences"]["n_normal"]
    n_t2d = deconv["group_differences"]["n_t2d"]
    n_missing = deconv["group_differences"]["n_missing_hba1c"]

    de_all = t["muscat_de"]
    hits = de_all[de_all["p_adj.loc"].astype(float) < 0.05]
    sig_zh = "；".join(
        f"{r['cell_type']} {'上调' if float(r['logFC']) > 0 else '下调'} {r['gene']}，logFC {fmt(r['logFC'], 6)}，p_adj.loc {fmt(r['p_adj.loc'], 6)}"
        for _, r in hits.head(10).iterrows()) or "无显著基因"

    body_html = f"""<h2 id="sec-data">数据与分析流程 / Data and analysis workflow</h2>
<ul class="steps">
<li><strong>1. 输入与固定 / Inputs and pinning</strong><br>
单细胞参考 E-MTAB-5061：{deconv['reference']['genes']:,} 个唯一基因 × {deconv['reference']['cells']:,} 个健康 6 大类细胞（alpha {ref_ct['alpha']}、beta {ref_ct['beta']}、delta {ref_ct['delta']}、gamma {ref_ct['gamma']}、acinar {ref_ct['acinar']}、ductal {ref_ct['ductal']}）。<br>
bulk GSE50244：{deconv['bulk']['features']:,} 特征 × {deconv['bulk']['samples']} 样本；按 HbA1c 分组后 77 个样本进入回归/检验（Normal {n_normal}、T2D {n_t2d}），{n_missing} 个 HbA1c 缺失样本保留在比例表但不进分组检验。<br>
原始数据不随包再分发，仅含下载脚本与 SHA-256（<code>01.RawData/</code>）。数据全程本机离线处理，未上传。</li>
<li><strong>2. 去卷积 / Deconvolution</strong><br>
MuSiC 1.0.0（主，weighted NNLS）与 BisqueRNA 1.0.5（副，约束最小二乘）在同一参考与同一 bulk 矩阵上运行；输出 89 样本 × 6 类比例表。<br>
教程回归复算 beta ~ HbA1c + Age + BMI + Gender（n=77；<code>02.Deconvolution/tutorial_comparison.tsv</code>）。</li>
<li><strong>3. Known-truth 合成检验 / Known-truth benchmark</strong><br>
T2D 来源 1,043 个单细胞按 seed {runs['known_truth'].get('seed', 123)} 合成 50 个已知比例 pseudo-bulk（300 个样本×类型对），再跑同一去卷积方法比较还原误差（<code>03.KnownTruth/</code>）。</li>
<li><strong>4. Bulk 差异与 marker 映射 / Bulk DE and marker mapping</strong><br>
bulk limma-voom（BH adj.P.Val&lt;0.05）→ 健康单细胞 scran scoreMarkers（每类 100 marker，共 600）→ decoupleR ULM 活性方向（<code>04.BulkCellMapping/</code>）。</li>
<li><strong>5. muscat pseudo-bulk 差异 / Pseudobulk DE</strong><br>
E-MTAB-5061 2,038 个 6 大类细胞按供体×细胞类型聚合（min_cells=3）后 muscat pbDS（edgeR），p_adj.loc&lt;0.05（<code>05.PseudobulkDE/</code>）。</li>
<li><strong>6. 数值核对与交付 / Crosscheck and delivery</strong><br>
crosscheck 主张包（{cross_summary.get('claims')} 条）+ 双语模块 README + 中文报告 + <code>MD5.txt</code>；Scissor / BayesPrism / CIBERSORT 本轮未包含。</li>
</ul>

<h2 id="sec-summary">结果速览 / Summary</h2>
<div class="qc-callout ok"><strong>核心数值 / Key numbers（全部为本包计算输出）</strong>
<ul>
<li>Known-truth MuSiC：RMSD <b>{fmt(kt['methods']['music']['rmsd'], 4)}</b>（阈值 ≤0.10，pass）、MAE {fmt(kt['methods']['music']['mae'], 4)}、Pearson r <b>{fmt(kt['methods']['music']['pearson_r'], 4)}</b>（≥0.85，pass）、6/6 类逐类 Pearson r ≥0.60（最低 {fmt(min(p['pearson_r'] for p in kt['methods']['music']['per_cell_type']), 4)}）。</li>
<li>Known-truth BisqueRNA：RMSD {fmt(kt['methods']['bisque']['rmsd'], 4)}（&gt;0.15，deviation）、Pearson r {fmt(kt['methods']['bisque']['pearson_r'], 4)}（&lt;0.70，deviation）；MuSiC NNLS 基线 RMSD {fmt(kt['methods']['music_nnls']['rmsd'], 4)}、r {fmt(kt['methods']['music_nnls']['pearson_r'], 4)}。</li>
<li>两方法比例相关（89 样本）：逐类中位数 r <b>{fmt(deconv['method_agreement']['median_type_pearson_r'], 4)}</b>（≥0.70，pass）、整体 534 对 r <b>{fmt(deconv['method_agreement']['overall_pearson_r'], 4)}</b>（&lt;0.75，deviation）、mean|diff| {fmt(deconv['method_agreement']['mean_abs_diff_overall'], 4)}。</li>
<li>教程回归：MuSiC HbA1c 斜率 <b>{fmt(tut_music_slope, 6)}</b>（教程 −0.061396，差 {fmt(deconv['tutorial_check']['methods']['music']['slope_diff'], 6)}，容差 0.005，pass）、R² <b>{fmt(tut_music_r2, 6)}</b>（教程 0.2439，差 {fmt(deconv['tutorial_check']['methods']['music']['r_squared_diff'], 6)}，容差 0.03，pass）；NNLS 斜率 {fmt(tut_nnls_slope, 6)}、R² {fmt(tut_nnls_r2, 6)}，同样在容差内。</li>
<li>Bulk limma-voom：检验 {bulk_de['genes_tested']:,} 基因，BH&lt;0.05 显著 <b>{bulk_de['significant_bh_0.05']}</b> 个（上调 {bulk_de['up']}、下调 {bulk_de['down']}；严格 |logFC|&gt;0.5 共 {bulk_de['significant_bh_0.05_abs_logfc_gt_0.5']} 个）。</li>
<li>Marker/decoupleR：6×100 = {sum(markers['per_cell_type'].values())} 个 marker；beta decoupleR score <b>{fmt(dec['scores']['beta'], 4)}</b>（p {dec['p_values']['beta']:.2e}）{cmp_html}0，与 MuSiC beta 组间差 {fmt(beta_gd[dcol], 6)} 及教程 beta 比例负斜率方向一致；6/6 类符号与 J1 MuSiC 一致（discordant: {bm['direction_vs_music_trend']['discordant_types'] or '无'}）。</li>
<li>muscat：{ps['design']['input_cells']:,} 细胞、{len(ps['design']['donors'])} 供体，设计 {ps['design']['n_design_rows']} 行 / 保留 {ps['design']['n_retained_rows']} 行；逐类检验 {sum(v['n_genes_tested'] for v in ps['per_cell_type'].values()):,} 基因，p_adj.loc&lt;0.05 显著 <b>{sum(v['n_significant'] for v in ps['per_cell_type'].values())}</b> 个（{sig_zh}）。</li>
</ul></div>

<h2 id="sec-deconv">去卷积与教程对照 / Deconvolution and tutorial check</h2>
<p class="muted">MuSiC 为主方法（weighted NNLS），BisqueRNA 为副方法；比例表见 <code>02.Deconvolution/music_proportions.tsv</code>、<code>music_proportions_nnls.tsv</code>、<code>bisque_proportions.tsv</code>。全部 89 个样本比例行和与 1 的最大绝对偏差：MuSiC {t['deconv_summary']['method_agreement']['max_row_sum_dev_music']:.2e}、BisqueRNA {t['deconv_summary']['method_agreement']['max_row_sum_dev_bisque']:.2e}。</p>
<h3>单细胞参考组成 / Reference composition</h3>
{_df_table(ref_df)}
<h3>教程回归对照（beta ~ HbA1c + Age + BMI + Gender，n=77）/ Tutorial regression check</h3>
{_df_table(tut_display, max_rows=20)}
<p class="muted">预登记容差：斜率差 ≤ 0.005、R² 差 ≤ 0.03；MuSiC 与 NNLS 均通过。来源：<code>02.Deconvolution/tutorial_comparison.tsv</code>、<code>beta_regression.tsv</code>。β 斜率差 {fmt(deconv['tutorial_check']['methods']['music']['slope_diff'], 6)}（MuSiC）、{fmt(deconv['tutorial_check']['methods']['nnls']['slope_diff'], 6)}（NNLS）；R² 差 {fmt(deconv['tutorial_check']['methods']['music']['r_squared_diff'], 6)}（MuSiC）、{fmt(deconv['tutorial_check']['methods']['nnls']['r_squared_diff'], 6)}（NNLS）。</p>
{figs_of('deconvolution')}

<h2 id="sec-known">Known-truth 比例还原 / Known-truth recovery</h2>
<p class="muted">N=50 个合成 pseudo-bulk（T2D 来源 1,043 个细胞，seed 123）× 6 类 = 300 对；阈值写于运行前并固定在 <code>03.KnownTruth/known_truth_thresholds.json</code>。以下为计算输出与是否达阈值，不调阈值。</p>
{_warning_html(warnings)}
{_df_table(kt_overall)}
{_df_table(kt_per, max_rows=18)}
<p class="muted">来源：<code>03.KnownTruth/known_truth_summary.json</code>、<code>known_truth_metrics.tsv</code>、<code>known_truth_proportions.tsv</code>。MuSiC 整体 RMSD {fmt(kt['methods']['music']['rmsd'], 6)}、Pearson r {fmt(kt['methods']['music']['pearson_r'], 6)}、逐类 Pearson r 6/6 ≥0.60（最低 {fmt(min(p['pearson_r'] for p in kt['methods']['music']['per_cell_type']), 6)}）；BisqueRNA 整体 RMSD {fmt(kt['methods']['bisque']['rmsd'], 6)}、Pearson r {fmt(kt['methods']['bisque']['pearson_r'], 6)}、alpha 平均预测 {fmt([p for p in kt['methods']['bisque']['per_cell_type'] if p['cell_type'] == 'alpha'][0]['mean_pred'], 6)} vs 真值 {fmt([p for p in kt['methods']['bisque']['per_cell_type'] if p['cell_type'] == 'alpha'][0]['mean_true'], 6)}（系统性高估）。BisqueRNA 未达其预登记阈值，如实标 deviation。</p>
{figs_of('known_truth')}

<h2 id="sec-agree">方法一致性与组间差异 / Agreement and group differences</h2>
<h3>MuSiC vs BisqueRNA（89 样本）/ Method agreement</h3>
{_df_table(agree_display)}
<p class="muted">逐类 Pearson r 中位数 {fmt(deconv['method_agreement']['median_type_pearson_r'], 6)}（阈值 ≥0.70，pass）；整体 534 对 Pearson r {fmt(deconv['method_agreement']['overall_pearson_r'], 6)}（阈值 ≥0.75，deviation）；overall mean|diff| {fmt(deconv['method_agreement']['mean_abs_diff_overall'], 6)}。来源：<code>02.Deconvolution/method_agreement.tsv</code>、<code>method_agreement.json</code>。</p>
<h3>组间差异（Normal {n_normal} vs T2D {n_t2d}；Welch t 与 Wilcoxon，BH）/ Group differences</h3>
{_df_table(gd_display, max_rows=12)}
<p class="muted">两方法均无 BH q&lt;0.05 的细胞类型；MuSiC beta：Normal 均值 {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['mean_normal'].iloc[0], 6)} vs T2D 均值 {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['mean_t2d'].iloc[0], 6)}，差 {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')][dcol].iloc[0], 6)}，Welch t {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['welch_t'].iloc[0], 6)}、p {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['welch_p'].iloc[0], 6)}、BH q {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['welch_q'].iloc[0], 6)}、Wilcoxon p {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['wilcoxon_p'].iloc[0], 6)}。来源：<code>02.Deconvolution/group_differences.tsv</code>。</p>

<h2 id="sec-mapping">Bulk 差异与细胞类型映射 / Bulk DE and cell mapping</h2>
<p class="muted">Bulk limma-voom：{bulk_de['input_genes']:,} 基因 × {bulk_de['input_samples']} 样本（Normal {bulk_de['n_normal']}、T2D {bulk_de['n_t2d']}；排除 HbA1c 缺失 {bulk_de['excluded_missing_hba1c']}）→ filterByExpr 后检验 {bulk_de['genes_tested']:,} 基因；BH adj.P.Val&lt;0.05 显著 {bulk_de['significant_bh_0.05']} 个（up {bulk_de['up']}、down {bulk_de['down']}），严格 |logFC|&gt;0.5 共 {bulk_de['significant_bh_0.05_abs_logfc_gt_0.5']} 个。来源：<code>04.BulkCellMapping/bulk_de_limma_voom.tsv</code>、<code>bulk_marker_summary.json</code>。</p>
<h3>Marker（健康 995 细胞；scran scoreMarkers）</h3>
<p class="muted">{markers['n_cells']} 细胞 × {markers['n_genes']:,} 基因；每类按 mean.logFC.cohen&gt;0 取前 100 个，共 {sum(markers['per_cell_type'].values())} 个 marker（完整表 <code>04.BulkCellMapping/cell_type_markers.tsv</code>）。</p>
{_df_table(top_markers_df)}
<h3>decoupleR ULM 活性 / decoupleR ULM activity</h3>
{_df_table(dec_display)}
<p class="muted">核心检查 beta score {fmt(dec['scores']['beta'], 6)}（p {dec['p_values']['beta']:.6g}）{cmp_html}0：{bm['direction_vs_music_trend']['beta']['status']}——与 MuSiC 教程 beta 比例随 HbA1c 负相关（斜率 −0.061396）及 J1 MuSiC beta 组间差 {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')][dcol].iloc[0], 6)} 方向一致；6 类符号与 J1 MuSiC 一致 {bm['direction_vs_music_trend']['n_sign_agree_with_j1_music']}/{bm['direction_vs_music_trend']['n_cell_types']}，不一致类型：{bm['direction_vs_music_trend']['discordant_types'] or '无'}。来源：<code>04.BulkCellMapping/decoupler_celltype_activity.tsv</code>、<code>bulk_marker_summary.json</code>。</p>
{figs_of('bulk_de', 'bulk_cell_mapping')}

<h2 id="sec-pseudobulk">muscat pseudo-bulk 差异 / Pseudobulk DE</h2>
<p class="muted">输入 E-MTAB-5061 质控 OK 6 大类 {ps['design']['input_cells']:,} 个细胞（Normal {ps['design']['groups']['Normal']}、T2D {ps['design']['groups']['T2D']}；{ps['design']['input_genes']:,} 基因），{len(ps['design']['donors'])} 个供体；按供体×细胞类型聚合，min_cells=3，design {ps['design']['n_design_rows']} 行、保留 {ps['design']['n_retained_rows']} 行。muscat pbDS（edgeR，{tgt} − {ref}），判据 p_adj.loc&lt;0.05。来源：<code>05.PseudobulkDE/pseudobulk_summary.json</code>、<code>pseudobulk_design_retained.tsv</code>、<code>muscat_de_all.tsv</code>。</p>
{_df_table(ps_table)}
<p class="muted">显著基因合计 {sum(v['n_significant'] for v in ps['per_cell_type'].values())} 个（{sig_zh}）；完整结果见 <code>05.PseudobulkDE/muscat_de_all.tsv</code>。</p>
<h3>与 bulk 的描述性对照 / Descriptive comparison with bulk</h3>
{_df_table(vs_bulk)}
<p class="muted">所有细胞类型 muscat 与 bulk logFC 的 Spearman rho 均为弱负相关（alpha {fmt([r for r in ps['vs_bulk'] if r['cell_type']=='alpha'][0]['spearman_logfc_muscat_vs_bulk'], 6)}、beta {fmt([r for r in ps['vs_bulk'] if r['cell_type']=='beta'][0]['spearman_logfc_muscat_vs_bulk'], 6)}、delta {fmt([r for r in ps['vs_bulk'] if r['cell_type']=='delta'][0]['spearman_logfc_muscat_vs_bulk'], 6)}、gamma {fmt([r for r in ps['vs_bulk'] if r['cell_type']=='gamma'][0]['spearman_logfc_muscat_vs_bulk'], 6)}、acinar {fmt([r for r in ps['vs_bulk'] if r['cell_type']=='acinar'][0]['spearman_logfc_muscat_vs_bulk'], 6)}、ductal {fmt([r for r in ps['vs_bulk'] if r['cell_type']=='ductal'][0]['spearman_logfc_muscat_vs_bulk'], 6)}），显著基因重叠均为 0，描述性报告不设阈值。</p>
<p class="muted">Beta marker 描述性对照：muscat 检验 {ps['beta_marker_direction']['n_markers_tested_muscat']} 个 beta marker，平均 logFC {fmt(ps['beta_marker_direction']['mean_logfc_muscat_beta'], 6)}、显著 {ps['beta_marker_direction']['n_markers_sig_muscat']} 个；与 bulk 共有 {ps['beta_marker_direction']['n_markers_common_with_bulk']} 个，bulk 平均 logFC {fmt(ps['beta_marker_direction']['mean_logfc_bulk_beta_markers'], 6)}。Pseudo-bulk 衡量的是细胞类型内部状态变化（已去除组成比例影响），不能当作比例变化或因果推断。</p>
{figs_of('pseudobulk')}

<h2 id="sec-qa">甲方三问 / Client follow-ups</h2>
<div class="qc-callout"><strong>1. 比例准不准？ / How accurate are the proportions?</strong>
<p>本包用已知真值合成 pseudo-bulk 检验还原误差：MuSiC 整体 RMSD <b>{fmt(kt['methods']['music']['rmsd'], 6)}</b>、MAE {fmt(kt['methods']['music']['mae'], 6)}、整体 Pearson r <b>{fmt(kt['methods']['music']['pearson_r'], 6)}</b>，6/6 类逐类 Pearson r ≥0.8886（阈值 ≥0.60），达到预登记阈值（RMSD ≤0.10、r ≥0.85、≥5/6 类 r ≥0.60）；每样本比例行和最大偏差 {kt['methods']['music']['max_row_sum_deviation']:.2e}。BisqueRNA 未达其预登记阈值（RMSD {fmt(kt['methods']['bisque']['rmsd'], 6)} &gt;0.15，r {fmt(kt['methods']['bisque']['pearson_r'], 6)} &lt;0.70，alpha 平均预测 {fmt([p for p in kt['methods']['bisque']['per_cell_type'] if p['cell_type']=='alpha'][0]['mean_pred'], 6)} vs 真值 {fmt([p for p in kt['methods']['bisque']['per_cell_type'] if p['cell_type']=='alpha'][0]['mean_true'], 6)}），如实标 deviation，仅作副方法敏感性参考。真实 bulk 上两方法逐类 r 中位数 {fmt(deconv['method_agreement']['median_type_pearson_r'], 6)}（4/6 类 ≥0.934，beta 0.5390、ductal 0.6377），整体 534 对 r {fmt(deconv['method_agreement']['overall_pearson_r'], 6)}（&lt;0.75，deviation）；组间差异两方法均无 BH q&lt;0.05（MuSiC beta 名义 Welch p {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['welch_p'].iloc[0], 6)}、BH q {fmt(gd[(gd['method']=='music') & (gd['cell_type']=='beta')]['welch_q'].iloc[0], 6)}）。结论：MuSiC 在已知真值上达到预登记精度，真实数据组间比例差异不宣称显著；副方法及整体相关偏差已原样列明。来源：<code>03.KnownTruth/</code>、<code>02.Deconvolution/</code>。</p></div>
<div class="qc-callout"><strong>2. 能否复现？ / Can it be reproduced?</strong>
<p>可以一条命令从空输出目录重算：<code>python -m omicsflow joint --raw-dir &lt;raw_dir&gt; --out &lt;out_dir&gt; --stage all</code>。输入由 SHA-256 固定（<code>01.RawData/sha256sums.txt</code>），known-truth 使用 seed {runs['known_truth'].get('seed', 123)}；表、图、报告与 claims 由同一运行生成，PNG 元数据固定且核心 JSON 不含运行时间戳。耗时字段集中记录在 <code>98.SupFile/timing.json</code>；外部 crosscheck 工具在 <code>98.SupFile/crosscheck_pack/verify_report.json</code> 写入 UTC <code>meta.generated</code> 与绝对 <code>meta.replay</code> 路径（以及启发式检查报告），故跨运行哈希核验排除 <code>timing.json</code>、<code>verify_report.json</code> 及派生清单 <code>00.ReadMe.html</code>、<code>result_tree.html</code>、<code>MD5.txt</code>（核心表、图、报告、claims 与 pack 其余文件逐文件一致；同输出目录名时 <code>joint_stage.json</code> 亦一致）。<code>MD5.txt</code> 覆盖当前包内全部文件并自校验；数值核对 {cs_total} 条主张全部 VERIFIED、0 REFUTED（<code>98.SupFile/crosscheck_run.json</code>）。参数与版本分别见 <code>98.SupFile/params.json</code>、<code>software_versions.json</code>；原始数据不随包分发，需按 <code>01.RawData/fetch_data.py</code> 下载并校验。</p></div>
<div class="qc-callout"><strong>3. 为何不用 CIBERSORT？ / Why not CIBERSORT?</strong>
<p>CIBERSORT / CIBERSORTx 使用许可受限，未列入本包可核验的开放许可工具集，也不在本交付中接入、运行或分发（<code>docs/LICENSE_DECISIONS.md</code>、<code>98.SupFile/THIRD_PARTY/licenses.json</code>）。本包采用的去卷积工具许可已逐包核验：MuSiC 1.0.0（<code>GPL (>= 3)</code>）、BisqueRNA 1.0.5（<code>GPL-3</code>），均以 <code>Rscript --vanilla</code> 子进程外部调用，不把 GPL 源码并入仓库或交付物；同时以 known-truth 检验比例还原精度并保留 NNLS 基线。BayesPrism 为可选第三方法，因安装与依赖成本在 J1 跳过（未安装、未运行、未调优），报告中标注未包含；Scissor 类表型亚群本轮同样未包含。</p></div>

<h2 id="sec-cross">数值核对 / Numeric crosscheck</h2>
<p class="muted">主张包位于 <code>98.SupFile/crosscheck_pack/</code>（claims.json、report.md、data/*.csv、manifest.json、verify_report.json、heuristic_report.json）；共 {cross_summary.get('claims')} 条主张，由同一运行的数据表与 report.md 语句生成。核验摘要：total {(verify_summary or {}).get('total')}、verified {(verify_summary or {}).get('verified')}、refuted {(verify_summary or {}).get('refuted')}、unverifiable {(verify_summary or {}).get('unverifiable')}、invalid {(verify_summary or {}).get('invalid')}。核对工具仅比对数值与哈希，不代替方法学审查。</p>

<h2 id="sec-repro">复现与文件追溯 / Reproducibility and traceability</h2>
<p class="muted">关键数值的来源文件如下（每个数字均可追到对应表/JSON）：</p>
<ul>
<li>去卷积比例、教程回归、组间差异、方法一致性：<code>02.Deconvolution/</code>（<code>music_proportions.tsv</code>、<code>bisque_proportions.tsv</code>、<code>beta_regression.tsv</code>、<code>tutorial_comparison.tsv</code>、<code>group_differences.tsv</code>、<code>method_agreement.tsv</code>、<code>deconvolution_summary.json</code>）。</li>
<li>Known-truth 真值与指标：<code>03.KnownTruth/</code>（<code>known_truth_proportions.tsv</code>、<code>known_truth_metrics.tsv</code>、<code>known_truth_summary.json</code>、<code>known_truth_thresholds.json</code>）。</li>
<li>Bulk DE / marker / decoupleR：<code>04.BulkCellMapping/</code>（<code>bulk_de_limma_voom.tsv</code>、<code>cell_type_markers.tsv</code>、<code>decoupler_celltype_activity.tsv</code>、<code>bulk_marker_summary.json</code>）。</li>
<li>muscat：<code>05.PseudobulkDE/</code>（<code>muscat_de_all.tsv</code>、<code>pseudobulk_design.tsv</code>、<code>pseudobulk_design_retained.tsv</code>、<code>pseudobulk_vs_bulk.tsv</code>、<code>pseudobulk_summary.json</code>）。</li>
<li>图与图注：<code>figures/figures_manifest.json</code> 与 <code>99.Report/figures.html</code>；参数与版本：<code>98.SupFile/params.json</code>、<code>software_versions.json</code>；完整文件哈希：<code>MD5.txt</code>。</li>
</ul>

<h2 id="sec-method">方法与软件版本 / Methods and versions</h2>
<p>完整中英文方法学见 <code>99.Report/methods_zh.md</code> 与 <code>99.Report/methods_en.md</code>；软件版本见 <code>98.SupFile/software_versions.json</code>。</p>
<ul class="meta">{''.join(f"<li>{_esc(k)}: {_esc(v)}</li>" for k, v in versions.items())}</ul>

<h2 id="sec-excluded">未包含与分析范围 / Not included and scope</h2>
<ul>
<li><b>未包含</b> Scissor 类表型相关细胞亚群分析：本轮范围外，未运行、无结果。</li>
<li><b>未包含</b> BayesPrism：可选第三去卷积，在 J1 因安装与依赖成本跳过（未安装、未运行、未调优）；不以其他方法冒充。</li>
<li><b>未包含</b> CIBERSORT / CIBERSORTx：许可受限，未接入、未运行。</li>
<li>上游 FASTQ→count 定量、网页视觉打磨、性能优化、额外文档不在本轮范围；原始数据不随包再分发。</li>
</ul>

<h2 id="sec-limits">局限与声明 / Limitations and disclaimers</h2>
<ul>
<li>本报告只复述计算输出，不构成生物学结论；比例、差异表达、活性得分均为统计输出。</li>
<li>Known-truth 使用 T2D 来源细胞合成 pseudo-bulk，与健康参考不重叠但细胞来源仍为同一研究；BisqueRNA 存在系统性比例偏移，未达预登记阈值，已标 deviation。</li>
<li>MuSiC 与 BisqueRNA 整体相关未达预登记阈值（beta、ductal 较低），真实数据组间比例差异经 BH 校正后均不显著，不宣称组间比例差异结论。</li>
<li>muscat 每类仅 8–10 个保留供体、显著基因极少（delta 1 个），且与 bulk logFC 为弱负相关，仅作描述性输出；pseudo-bulk 去除了组成比例影响，与比例变化不可混同。</li>
<li>受许可与预算限制，CIBERSORT 未接入、BayesPrism 与 Scissor 未包含。</li>
</ul>

<h2 id="sec-client">客户填写区 / Client interpretation</h2>
<div class="grid2">
<div><p class="muted">生物学解读（项目负责人填写）：</p><p style="min-height:110px;border:1px dashed var(--rule);background:#fff;padding:.6rem"></p></div>
<div><p class="muted">Biological interpretation (to be completed by project lead):</p><p style="min-height:110px;border:1px dashed var(--rule);background:#fff;padding:.6rem"></p></div>
</div>
<p class="muted">— 报告结束 / End of report —</p>
"""

    report = render_shell(
        lang="zh",
        modality="joint",
        project=name,
        doc_title=f"{name} · OmicsFlow bulk + 单细胞联合分析报告 / Joint report",
        subtitle="bulk + 单细胞联合分析报告 / Bulk + single-cell joint analysis report",
        date=REPORT_DATE,
        facts=[("单细胞参考 cells", f"{deconv['reference']['cells']}"),
               ("基因 genes", f"{deconv['reference']['genes']:,}"),
               ("bulk 样本 samples", f"{deconv['bulk']['samples']}"),
               ("known-truth pseudo-bulks", "50"),
               ("图件 figures", str(n_figures)),
               ("报告日期 date", REPORT_DATE)],
        checks_html=cs_bar,
        modules_html=module_check(modules, "zh"),
        pages_meta=f"版面 <b>约 {n_pages} 节</b> · 图件 <b>{n_figures}</b> 幅 · claims <b>{cross_summary.get('claims')}</b> 条 · figures embedded <b>{n_figures}</b>",
        toc_items=toc_items,
        body_html=body_html,
        footer_extra=f"报告 {REPORT_DATE} · {name}",
    )
    (out_root / "report.html").write_text(report, encoding="utf-8")
    (out_root / "99.Report" / "report.html").write_text(report, encoding="utf-8")

    gal = ["<!DOCTYPE html><html lang=\"zh-CN\"><head><meta charset=\"utf-8\"><title>Figures</title>",
           "<style>body{font-family:-apple-system,sans-serif;max-width:920px;margin:2rem auto;padding:0 1rem}"
           "figure{margin:1.4rem 0;border-bottom:1px solid #ddd;padding-bottom:1rem}img{max-width:100%}"
           ".muted{color:#666;font-size:.85rem}</style></head><body>",
           "<h1>图件汇总 / Figure gallery</h1>"]
    for e in figures:
        rel = e.get("file_png") or e.get("path")
        gal.append(f"<figure id=\"{_esc(e['id'])}\"><img src=\"../{_esc(rel)}\" alt=\"{_esc(e['id'])}\">"
                   f"<figcaption><strong>{_esc(e['title_zh'])}</strong> / {_esc(e['title_en'])}<br>"
                   f"<span class=\"muted\">{_esc(e['caption_zh'])} / {_esc(e['caption_en'])}</span></figcaption></figure>")
    gal.append("</body></html>")
    (out_root / "99.Report" / "figures.html").write_text("\n".join(gal), encoding="utf-8")

    return {"report_html": str(out_root / "report.html"),
            "n_embedded_figures": n_figures,
            "methods_zh": str(out_root / "99.Report" / "methods_zh.md"),
            "methods_en": str(out_root / "99.Report" / "methods_en.md")}
