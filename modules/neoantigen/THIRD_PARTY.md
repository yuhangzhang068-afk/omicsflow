# THIRD_PARTY — 第三方组件、版本与许可

本模块**不打包**任何第三方源码或模型权重；运行时通过依赖声明安装。下表为本机验证环境
（Python 3.13.9，`.venv`）的实际版本；版本以 `pip list` 与 `run_manifest.json`
`software` 字段为准（每次运行都会记录实际值）。

## 直接依赖（pyproject.toml 声明）

| 组件 | 验证版本 | 许可 | 用途 | 是否随本仓库分发 |
|---|---|---|---|---|
| MHCflurry | 2.5.43 | Apache-2.0（经核对官方 LICENSE 为标准 Apache-2.0；模型权重单独下载，训练数据源自 IEDB 等公开库） | class-I 结合亲和力（IC50/percentile）与递呈预测（`Class1AffinityPredictor` / `Class1PresentationPredictor`） | 否（pip 安装；模型权重通过 `mhcflurry-downloads fetch` 单独下载，不提交） |
| pandas | 3.1.2 | BSD-3-Clause | 表格处理 | 否 |
| numpy | 2.5.5 | BSD-3-Clause | 数值计算 | 否 |
| scipy | 1.18.1 | BSD-3-Clause | 统计（Spearman 相关等） | 否 |
| matplotlib | 3.11.2 | PSF-based / BSD-compatible | 7 张 300 dpi 图（PNG + PDF） | 否 |
| Jinja2 | 3.1.6 | BSD-3-Clause | 自包含 HTML 报告模板渲染 | 否 |
| Biopython | 1.89 | Biopython License（BSD-3 兼容） | 序列解析/TL 工具（如被调用） | 否 |
| torch | 2.15.0 | BSD-3-Clause | MHCflurry 神经网络推理后端 | 否 |
| mhcgnomes | 3.106.0 | Apache-2.0 | MHCflurry 的 HLA 等位基因名解析（传递依赖） | 否 |
| scikit-learn | 1.10.0 | BSD-3-Clause | MHCflurry 传递依赖 | 否 |
| pytest（dev） | 9.2.0 | MIT | 单元/回归测试（`pip install -e .[dev]`） | 否 |

## 可选/外部组件（不安装、不打包、不作为硬依赖）

| 组件 | 用途 | 许可（以官方为准） | 本模块状态 |
|---|---|---|---|
| pVACtools | 对照参考（`all_epitopes` 类肽窗口）与可选外部后端 | BSD-3-Clause-Clear（新版；早期版本曾用 NPOSL-3.0；若启用 Docker/独立 IEDB 后端，底层 IEDB/NetMHCpan 仍受各自非商业/独立许可约束） | 仅作为公开测试夹具来源与可选 smoke；未安装时 `scripts/pvactools_smoke.py` 记 `NOT_EVALUATED`，不阻塞 gate |
| Neoantimon | 公开参考表来源（NetMHCpan 结果） | 学术/参考数据 | 表已标准化进 `data/public/neoantimon_dhx15/`（来源见其 `PROVENANCE.json`），不打包其代码 |
| NetMHCpan / BigMHC / MHCnuggets | 其他预测器 | 各自学术/商业许可 | 不调用；本项目唯一预测器为 MHCflurry |
| OmicsFlow 核心 `omicsflow.theme` | 图件主题 `omicsflow_plate`（配色/字号/线宽） | 本仓库自有（MIT） | 通过仓库内 `from omicsflow import theme` 读取同一份 `docs/design/theme/omicsflow_plate.json` |

## 公开数据来源与许可

- `data/public/neoantimon_dhx15/`、`data/public/pvactools_test/`：均来自公开数据/公开测试夹具，
  原始 URL、SHA256、下载日期见各自 `PROVENANCE.json`；只用于本地验收，不随产品再分发。
- 未使用任何患者/课题组真实数据；原始大文件（如 pVACtools 夹具）放在 `data_raw/`（gitignored）。

## 复现环境的模型权重

MHCflurry 模型权重不在仓库内（约 340 MB）。获取方式：

```bash
mhcflurry-downloads fetch --release 2.3.0 models_class1_presentation models_class1_pan
# 或复用已下载归档：
# MHCFLURRY_DOWNLOADS_DIR=<dir> mhcflurry-downloads fetch --release 2.3.0 \
#   --already-downloaded-dir <archives_dir> models_class1_presentation models_class1_pan
```

验证环境把模型目录指向 `<repo>/.cache/mhcflurry`（gitignored）；
`run_manifest.json` 记录 `mhcflurry` 版本与所用模型标识。
