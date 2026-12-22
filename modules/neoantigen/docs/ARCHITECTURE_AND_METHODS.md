# 架构与方法

## 数据流

```
variants.tsv / Annovar / pVACtools TSV
  -> io.load_variants + load_hla + load_transcripts (+ expression)
  -> peptides.generate_peptides  (missense / frameshift / inframe indel; 8-11mer 滑窗)
  -> predict.MHCflurry           (Class1PresentationPredictor, 每个 peptide × 每个 HLA)
  -> pipeline 打分与排序          (score = 0.40*亲和力 + 0.20*递呈 + 0.15*选择性 + 0.10*表达 + 0.05*VAF + 0.10*可制造性)
  -> figures.make_figures        (7 张 PNG 300dpi + PDF + manifest)
  -> report.write_report         (Jinja2 自包含 HTML，base64 内嵌全部图)
  -> validation.validate_public  (公开数据 gate：肽等价性、HLA 覆盖、复现性、图数、报告内嵌数)
```

## 关键实现决定

1. **转录本翻译**：扫描所有 ATG，选最长 ORF（避免 5' UTR uORF 把 GAS1 截成 13 aa）。
2. **Annover / pVAC 变异类型**：`nonsynonymous` 先于 `synonymous` 判断，避免子串误判。
3. **inframe indel**：
   - `-/L` 视为在残基 start 后插入；
   - `L/LLP` 视为替换该残基为 LLP；
   - `E/-` 的 `-` 视为空串删除；
   - `protein_position` 保留 `495-502` 范围（不能截断为起点）。
4. **novel 肽判定**：滑窗跨编辑位点；inframe deletion 单独允许 poly-A 等重复区窗口，避免被 `peptide in wildtype` 全局子串规则全部过滤。
5. **HLA 覆盖**：MHCflurry 的 `.predict` 每次只返回每肽最佳 allele，因此按 allele 循环预测后合并，输出统一列名。
6. **确定性**：排序 tie-break 固定为 (sample, score, affinity, presentation percentile, peptide, hla)；报告中时间戳字段不影响核心哈希。

## 阈值与分类

- 结合（binder）：`affinity_nM <= 500` **或** `affinity_percentile <= 2`
- 强结合（strong binder）：`affinity_nM <= 50` **或** `affinity_percentile <= 0.5`
- 递呈阳性：`presentation_percentile <= 2` 或等价阈值（见 `pipeline.py`）
- 综合评分：见 `pipeline._score_candidate`，各分量均在 0–1 截断并写入候选表便于审计。
