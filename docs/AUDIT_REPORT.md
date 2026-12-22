# 依赖与安全审计记录（E5，2026-12-18）

范围：Python 基础锁定依赖、scRNA/空间/Web 额外环境依赖、前端 npm 依赖、许可证（另见 `THIRD_PARTY_LICENSES.md`）。仅本地离线扫描，不上传代码/数据。

> 复扫（T8 收尾轮 2026-12-18）：`uvx --from pip-audit pip-audit -r requirements.lock --no-deps --disable-pip --format json` → 55 个依赖 0 漏洞；`requirements-sc.lock` → 165 个依赖，仅 `pillow==11.3.0` 76 条 advisory（与下方缓解一致）；`npm audit` → 2 条（`vite` critical、`esbuild` moderate），仍为 devDependencies 构建工具链，升级路径见 §2。

## 1. Python（pip-audit）

命令：
```bash
uvx --from pip-audit pip-audit -r requirements.lock --no-deps --disable-pip --format json
uvx --from pip-audit pip-audit -r requirements-sc.lock --no-deps --disable-pip --format json
```

| 锁定文件 | 依赖数 | 漏洞 | 处置 |
|---|---:|---|---|
| `requirements.lock`（基础 `.venv`） | 54 | 0 条（0 包受影响） | 无需处置 |
| `requirements-sc.lock`（`.venv-sc`） | 165 | **1 个包**：`pillow==11.3.0`，76 条 advisory（PYSEC-2026-* 等） | 见下 |

**pillow 11.3.0 处置说明（不掩盖）**：
- 原因：`centrosome==1.3.4`（squidpy/空间流程依赖）声明 `pillow>=7.1.0,<12`，因此无法升级到无漏洞的 `pillow==13.0.0`（与基础 `.venv` 一致的版本）；升级到 13.0.0 时 `uv pip check` 报 `centrosome requires pillow<12`。已回退 11.3.0，未强行破坏依赖。
- 暴露面：OmicsFlow 只使用 matplotlib/PIL 生成并读取本流程产出的 PNG 缩略图/报告内嵌图；不接收客户上传的图片，不将 PIL 用于不可信图片解析；Web 仅回环地址、无对外服务。
- 缓解：不接受不可信图片输入；升级路径：等待 centrosome 支持 pillow 12+ 后同步升级 `requirements-sc.lock` 与 `pyproject.toml` extras。定期用同命令复扫。
- 复扫：`pillow==11.3.0` 时 `uv pip check --python .venv-sc/bin/python` 报告 `All installed packages are compatible`。

## 2. 前端（npm audit）

命令：`cd web && npm audit --json --registry=https://registry.npmjs.org`
（默认镜像 `registry.npmmirror.com` 的 audit 端点返回 404，已显式改用官方 registry；未改全局配置。）

结果（2 条，均为 **devDependencies 构建工具链**，不在运行时静态产物中）：

| 包 | 严重级别 | 范围 | 说明 | 修复建议 |
|---|---|---|---|---|
| `vite` | critical | <=6.4.5 | 开发服务器路径穿越/Windows UNC 等问题（GHSA 等） | `vite@8.4.4`（semver-major） |
| `esbuild` | moderate | <=0.24.2 | 开发服务器可被任意网站请求读取响应（CVE-2024-24490/GHSA-67mh-4wv8-2f99） | 随 vite 8 升级 |

**当前暴露面与缓解**：
- 生产/交付模式仅由 FastAPI 静态托管 `web/dist/`（`omicsflow serve` 绑定 127.0.0.1），**不运行 vite dev server**；npm 依赖只用于本地构建。
- 不在不可信网络运行 `npm run dev`；构建在本地信任仓库进行；`web/dist/` 不含 vite dev server 代码。
- 升级 major 风险：前端 T8 正在重做（图标/字体/原生控件），vite 8 需要同步验证 Vite 配置与 TS 构建；记录为遗留项，T8 视觉改动完成后统一升级并复跑 `npm audit` + `npm run build` + Playwright E2E（见 `REVIEW_LOG.md`）。
- 其他：`plotly.js-dist-min@^2.35.2`、`typescript@^5.5.4`、`playwright-core@^1.47.2` 无 advisory。

## 3. 系统/R 包

- R 4.6.1 包列表与版本见 `renv.lock` 与 `THIRD_PARTY_LICENSES.md`；R 生态无 pip-audit/npm audit 等价的本地漏洞库扫描命令，本轮未做 CVE 扫描（诚实记录，不宣称已扫）。
- 系统未安装 Docker；未使用系统级包管理器安装依赖；所有 Python 包在项目内 `.venv*`，R 包在项目内 `.Rlibrary`。

## 4. 复现与证据

- pip-audit 原始 JSON（本地缓存，未入库）：`.cache/pip_audit_base.json`、`.cache/pip_audit_sc.json`
- npm audit 原始 JSON：重新执行上述命令获取；关键计数已记录在本文。
- 重跑审计：
```bash
uvx --from pip-audit pip-audit -r requirements.lock --no-deps --disable-pip --format json
uvx --from pip-audit pip-audit -r requirements-sc.lock --no-deps --disable-pip --format json
(cd web && npm audit --registry=https://registry.npmjs.org)
```
