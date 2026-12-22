# 2026-12-20 外置控制环境核对

- `bash scripts/install_control.sh` 运行 99.2 秒，退出码 0。
- `python3 -B scripts/omics_volume.py .venv/bin/python -B -m scripts.verify_control` 读出 147 条 conda 元数据，与 147 条指定构建完全一致。保存来源与包管理器记录的 SHA-256，未重新下载逐包验算。
- `make workflow-smoke` 运行 31.7 秒，退出码 0。Nextflow 26.10.8 build 15536 与 Snakemake 9.27.2 均执行了一项独立任务，输出 OmicsFlow。mamba 版本为 2.10.0。Nextflow 在指定镜像的 nextflow/work 目录写出 message.txt，Snakemake 在同卷 repo-dot-cache 下执行。
- Nextflow 启动时提示忽略不支持的 SOCKS 代理。本轮离线冒烟通过，未验证工作流远程拉取。
