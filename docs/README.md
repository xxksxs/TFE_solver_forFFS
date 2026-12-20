# BP-FEM 文档

[首次构建与五点波导](../README.md#第一次运行)从纯 C++ 配置开始。已具备 oneMKL 时可用[单模配对算例](algorithms/README.md#最小配对算例)核对全矩阵扫频。两条路径对端口模式数的要求不同。

在本地打开本页即可沿相对链接查阅仓库文档，外部工程和历史归档另行保存。

- **查现行规则**。参数、默认值和适用组合见[命令行参考](cli-reference.md)，结果身份与字段见[输出约定](primitives/output.md)，修改和兼容要求见[修改规范](development-workflow/change-policy.md)。
- **复核旧证据**。先按日期查[变更记录](changes/README.md)，再从[历史证据索引](validation/historical-evidence.md)核对原路径、版本和摘要。仅有仓库副本时，注明未能核验的本机资料。
- **按流程操作**。要运行或复算，按[使用手册](engineering-reference.md)和[验证流程](validation/validation-workflow.md)选取输入与判据。维护代码从[接手指南](development-workflow/agent-handoff.md)进入。

## 按任务查阅

| 任务 | 维护入口 |
|---|---|
| 换机、建立本地工作区、迁移私有资料 | [工作区初始化与迁移](development-workflow/workspace-migration.md) · [项目流程](../AGENTS.md) |
| 安装、构建、启用 PARDISO 或 MUMPS | [本地构建](testing/build-checks.md) · [后端选择](architecture/solver-selection.md) |
| 读入已有工程、选择参数、取回结果 | [使用手册](engineering-reference.md) · [命令行选项](cli-reference.md) · [最小运行](validation/minimum-run.md) |
| 核实物理条件、离散和相位 | [物理与离散](primitives/README.md) · [端口](validation/port-validation.md) · [散射参数](validation/s-parameters.md) |
| 核对端口实现 | [解析端口](optimization/analytic-port/README.md) · [显式 TFE](optimization/transfinite-element/README.md) |
| 查公式、复杂度、命令和实现 | [算法选择](algorithms/README.md) · [数学过程与源码](architecture/algorithm-map.md) · [参考资料](references/README.md) |
| 跟踪数据流或扩展模块 | [架构与决策](architecture/README.md) · [工程目录](project-tree.md) · [运行流程](overview/runtime-flow.md) · [扩展点](overview/extension-points.md) |
| 复现、诊断和定位误差 | [测试入口](testing/README.md) · [验证路径](validation/README.md) · [稳定性](validation/numerical-stability.md) · [排错](validation/failure-signatures.md) |
| 研究精度、时间和内存 | [资产清单](validation/asset-inventory.md) · [测量方法](testing/performance.md) · [2026-12-20 整合实测](engineering/README.md) |
| 接手项目和安排修改 | [接手指南](development-workflow/agent-handoff.md) · [开发流程](development-workflow/README.md) · [技术债](engineering/technical-debt.md) · [变更记录](changes/README.md) |
| 查找历史结果及方案沿革 | [优化专题](optimization/README.md) · [历史入口](history/README.md) · [迁移记录](development-workflow/document-migration-plan.md) |

## 使用证据

同一算法名下可能有多条实现。复现时记录可执行文件摘要、实际后端、`model`、端口公式、入射列、展开点与阶次。先核对 AEDT、网格及其配对清单，再核对参考解类型和频率轴。历史变更页保留当时的数值、命令和限制。当前能力按上表的维护页与对应构建的测试确认。

文档分层和旧链接见[文档地图](overview/document-map.md)。新增正式说明时更新所属专题入口及变更记录。
