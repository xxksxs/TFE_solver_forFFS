# 文档地图

[文档首页](../README.md)按任务导航。这里列出维护边界，新增说明时先查已有主题。

## 如何查证

1. **确定版本和问题**。从[接手指南](../development-workflow/agent-handoff.md)辨认工作树与运行程序，再按下表查该主题的主说明。修改与兼容规则由[修改规范](../development-workflow/change-policy.md)维护。
2. **核对当前实现**。查[公式与源码映射](../architecture/algorithm-map.md)、[不变量](../primitives/invariants.md)以及对应构建的[测试入口](../testing/README.md)。区分测试已注册、实际执行和数值目标达标。
3. **追溯实测**。按[变更日期](../changes/README.md)找版本和原始条件，再按[历史证据索引](../validation/historical-evidence.md)查原路径及摘要。本机算例库、实验目录、管理索引和归档包不会随 Git 检出。缺少这些资料时，可查仓库内记录，并注明哪些原件未核。

## 主要维护位置

| 层次 | 权威位置与职责 |
|---|---|
| 运行 | [首页](../../README.md)保留最小可运行例。[手册](../engineering-reference.md)说明如何运行、比较与归档。[CLI](../cli-reference.md)维护参数表。[输出约定](../primitives/output.md)定义结果文件、单位与身份 |
| 原理 | [基础原语](../primitives/README.md)管理方程和不变量。[算法](../algorithms/README.md)按策略指向现行专题，部分专题沿用 [optimization](../optimization/README.md) 中的路径 |
| 实现 | [架构](../architecture/README.md)管理模块、接口、生命周期、公式映射和决策。`overview/` 记录跨模块流程、边界和扩展入口 |
| 验收 | [测试](../testing/README.md)管理执行方法和环境。[验证](../validation/README.md)管理方法口径、算例、证据和适用域。[整合实测](../engineering/README.md)记录带版本的横向结果 |
| 维护 | [开发流程](../development-workflow/README.md)、[任务分工](../task-splitting/README.md)、[变更记录](../changes/README.md)分别管理修改规则、写入边界和已完成事项 |
| 换机 | [工作区初始化与迁移](../development-workflow/workspace-migration.md)说明仓库、私有资料和本机依赖的边界，维护管理、备份和还原命令 |
| 资料 | [文献入口](../references/README.md)、[历史档案](../history/README.md)保存出处。`superpowers/plans/` 是执行时的工作计划，完成状态回看对应变更记录 |

## 兼容入口

旧书签保留原址。新增说明写入右列对应专题。

| 旧路径 | 现行专题 |
|---|---|
| [overview.md](../overview.md) | [工程总览](README.md) |
| [architecture.md](../architecture.md) | [架构](../architecture/README.md) |
| [primitives.md](../primitives.md) | [基础原语](../primitives/README.md) |
| [optimization-roadmap.md](../optimization-roadmap.md) | [优化专题](../optimization/README.md) |
| [testing.md](../testing.md) | [测试](../testing/README.md) |
| [validation.md](../validation.md) | [数值验证](../validation/README.md) |
| [development-workflow.md](../development-workflow.md) | [开发与维护](../development-workflow/README.md) |
| [task-splitting.md](../task-splitting.md) | [任务分工](../task-splitting/README.md) |

## 旧计划与变更记录

- 追溯 2026 年 11 月的回归与扫频对照，见[展开点会话和迭代残差](../changes/2026-11-20-expansion-solver-isolation.md)、[当时的构建与三个 CTest](../changes/2026-11-20-local-build-regression.md)和[两档 IOStructure 的 WCAWE 对照](../changes/2026-11-25-wcawe-project-summary.md)。
- [Krylov MOR 开发草案](../optimization/krylov-mor-sweep/plan.md)保留早期目标、接口设想和放行条件。当前可用策略与限制见[扫频算法](../algorithms/README.md)。
- [工程整合实施计划](../superpowers/plans/2026-12-20-engineering-integration.md)记录当时分工与步骤。区分整合前基线、中间候选和交付构建时，查[整合总报告的版本说明](../changes/2026-12-20-engineering-integration.md#版本边界与复核顺序)。

站内链接、外部原路径和归档成员的检查范围见[编辑后验证](../development-workflow/after-editing.md#文字链接和参数)。链接可达性不涉及外部网址或数学结论。
