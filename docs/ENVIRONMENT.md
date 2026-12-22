# 运行环境记录（2026-12-16，开发/验收机）

由 `omicsflow env` 生成的快照（同一份也写进每个项目的 `run_manifest.json -> environment`）。
本文件只记录**开始做阶段 OP 时**的验收机环境；换机器请以自己机器上 `omicsflow env` 的输出为准。

## 还原方式（干净克隆一条命令）

```bash
./scripts/bootstrap.sh
```

- Python 依赖：`requirements.lock`（`uv pip compile requirements.txt --generate-hashes --python-version 3.13`，
  55 个包，逐包 sha256；`uv pip install --require-hashes` 安装）。
- R 依赖：`renv.lock`（renv 1.3.1 生成；R 4.6.1 + renv 1.3.1；波次 1 的流程不需要 R 包，波次 2 加 DESeq2/edgeR 时再补），
  `scripts/bootstrap_r.R` 用 `renv::restore()` 还原到项目内 `.Rlibrary`（不写系统库/用户库）。
- 系统信息：`omicsflow env`（JSON）；项目运行清单 `run_manifest.json` 的 `environment` 字段。

## 快照

| 项 | 值 |
|---|---|
| OmicsFlow | 0.1.0 |
| Python | 3.13.9（CPython） |
| 平台 | macOS-27.2.1-arm64-arm-64bit-Mach-O（Darwin / arm64） |
| CPU 核数 | 10 |
| R | 4.6.1 |

| 包 | 版本 |
|---|---|
| pydantic | 2.14.4 |
| pydeseq2 | 0.7.0 |
| gseapy | 1.3.2 |
| jinja2 | 3.1.6 |
| matplotlib | 3.11.2 |
| adjustText | 1.4.0 |
| seaborn | 0.13.2 |
| formulaic | 1.2.2 |
| pyyaml | 6.0.4 |
| pandas | 3.1.2 |
| numpy | 2.5.5 |
| scipy | 1.18.1 |
| scikit-learn | 1.10.0 |
