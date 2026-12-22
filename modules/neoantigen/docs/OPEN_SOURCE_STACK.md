# 开源工具与代码栈

| 组件 | 用途 | 许可/来源 | 在本项目中的角色 |
|---|---|---|---|
| MHCflurry 2.5.43 (OpenVax) | class-I 亲和力 + 加工 + 递呈预测 | BSD-2-Clause，https://github.com/openvax/mhcflurry | 核心预测引擎，`Class1PresentationPredictor.predict` |
| pVACtools 公开测试数据 | 变异→肽生成基准（24 变异，missense/FS/inframe indel） | BSD-3-Clause，https://github.com/griffithlab/pVACtools | 仅作为**独立真值/对照数据**，未复制其代码 |
| Neoantimon 公开样例数据 | 端到端参考输出（NetMHCpan） | https://github.com/hase62/Neoantimon | 仅作为公开输入与参考表 |
| pandas / numpy / scipy | 表格处理、统计与 Spearman 描述性相关 | BSD | 数据处理 |
| matplotlib | 7 张 300 dpi PNG+PDF | PSF/BSD | 图件 |
| Jinja2 | 自包含 HTML 报告模板 | BSD | 报告 |
| Biopython | FASTA 读写辅助 | Biopython License | I/O |
| pytest | 单元/回归测试 | MIT | 测试 |

设计上借鉴了本项目前置 OmicsFlow 的「manifest→报告内嵌→gate 复核」交付约定，但代码为独立实现，未复用未授权代码。所有依赖均可通过 pip 安装；MHCflurry 完整安装会拉取 CUDA 大包，本机采用 `pip install --no-deps mhcflurry` + CPU 版 torch 规避。
