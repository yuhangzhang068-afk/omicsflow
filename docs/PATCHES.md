# 上游补丁记录（PATCHES）

> 依据 `02_BORROW_FIRST_HARD_RULES.md` §5.4。本仓库 **未修改任何上游开源件源码**，无补丁。
> - GPL/AGPL 件（harmonypy/leidenalg/igraph/vegan/ALDEx2/phyloseq/scran/SingleR/BayesSpace 等）仅作为独立依赖/子进程调用，未嵌入源码。
> - 唯一 S4 变更 `omicsflow/metabolomics.py` 的 BH FDR 是本项目自写代码替换为 `scipy.stats.false_discovery_control` 调用，不属于上游补丁。
> - 主题配置 `docs/design/theme/omicsflow_plate.json` 与 `scripts/theme/omicsflow_plate.R` 为本项目自创，不修改 matplotlib/seaborn 源码。
