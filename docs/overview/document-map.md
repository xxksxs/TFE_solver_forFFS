# 文档地图

[文档首页](../README.md)按任务导航。这里列出维护边界，新增说明时先查已有主题。

| 层次 | 权威位置与职责 |
|---|---|
| 运行 | [首页](../../README.md)保留最小可运行例。[手册](../engineering-reference.md)管理输入、输出和单位。[CLI](../cli-reference.md)对照帮助与参数解析 |
| 原理 | [基础原语](../primitives/README.md)管理方程和不变量。[算法](../algorithms/README.md)按策略指向现行专题，部分专题沿用 [optimization](../optimization/README.md) 中的路径 |
| 实现 | [架构](../architecture/README.md)管理模块、接口、生命周期、公式映射和决策。`overview/` 记录跨模块流程、边界和扩展入口 |
| 验收 | [测试](../testing/README.md)管理执行方法和环境。[验证](../validation/README.md)管理方法口径、算例、证据和适用域。[整合实测](../engineering/README.md)记录带版本的横向结果 |
| 维护 | [开发流程](../development-workflow/README.md)、[任务分工](../task-splitting/README.md)、[变更记录](../changes/README.md)分别管理修改规则、写入边界和已完成事项 |
| 资料 | [文献入口](../references/README.md)、[历史档案](../history/README.md)保存出处。`superpowers/plans/` 是执行时的工作计划，完成状态回看对应变更记录 |

早期入口 [overview.md](../overview.md)、[architecture.md](../architecture.md)、[testing.md](../testing.md)、[validation.md](../validation.md)、[primitives.md](../primitives.md) 和 [development-workflow.md](../development-workflow.md) 继续保留。避免复制同一参数表或用旧计划定义现行接口。

从仓库根目录运行 `python -B scripts/check_doc_links.py` 检查站内文件、大小写、标题和行号。加 `--with-archives` 会检查本机历史归档。脚本不验证外部网址或数学结论。
