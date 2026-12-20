# 按模块分工与验证

先读[修改规范](../development-workflow/change-policy.md)，明确任务目标、允许写入的目录、输入版本、数学或接口不变量和可验收的输出。各模块可独立调查。配置、公共头、构建清单和结果格式若被多项任务同时涉及，每个共享文件指定一位负责人合并。交接时按[模板](../development-workflow/handoff-template.md)列明已执行命令、结果、失败与缺口。角色分工可参考[协作建议](model-routing.md)。

| 任务 | 首先核对 |
|---|---|
| [AEDT 与 NGMesh](parser-tasks.md) | 文件配对、单位、材料、面映射与激励 |
| [有限元装配](fem-assembly-tasks.md) | 基阶、方向、约束、稀疏结构与仿射项 |
| [端口和 TFE](port-mode-tasks.md) | 截止、极性、迹空间、功率归一化及接收投影 |
| [稀疏求解和预条件](solver-tasks.md) | 实际后端、原系统残差、分解和会话复用 |
| [扫频算法](../overview/extension-points.md#新增扫频策略) | [数学映射](../architecture/algorithm-map.md)、输出网格、实际全阶工作、保留秩与判停 |
| [后处理与发布](post-processing-tasks.md) | 复 S 列序、场重建、校准及结果身份 |
| [文档与引用](documentation-tasks.md) | 实现、设计、实测和历史命令的界限 |

以下任务页的 CTest 命令均从仓库根目录执行。先按[构建检查](../testing/build-checks.md)完成对应构建，将 `$build` 设为实际目录。用 `ctest --test-dir $build -C Release -N` 对照[注册表](../../cmake/Tests.cmake)，核对执行结果中有没有漏项、跳过或仅检验缺依赖的分支。改动数值路径后，再用[配对夹具](../validation/minimum-run.md)和[完整矩阵对照](../algorithms/README.md#最小配对算例)验证有关的配置。根目录的 `current.ngmesh` 配套 `IOStructure.aedt`，不可直接套用默认工程名。

## 早期接口迁移记录

[原计划](../optimization/strategy-interfaces/plan.md)中的五份任务书解释了为何拆出四类策略。原文件名、命令和交付预期仅用来追溯该次设计。当前接口以[公共头及调用关系](../architecture/README.md)、[扩展点](../overview/extension-points.md)和[实际测试](../testing/README.md)为准。

[第一步，稀疏求解](strategy-interfaces-step1-sparse-solver.md) · [第二步，边界](strategy-interfaces-step2-boundary-condition.md) · [第三步，预条件](strategy-interfaces-step3-preconditioner.md) · [第四步，扫频](strategy-interfaces-step4-sweep-strategy.md) · [第五步，文档示例](strategy-interfaces-step5-docs.md)
