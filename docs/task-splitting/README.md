# 按模块分工与验证

先按[修改规范](../development-workflow/change-policy.md)确定目标、允许改动的文件、输入版本、关键不变量与验收条件。各模块可独立调查。配置、公共头、构建清单和结果格式涉及多人时，每个共享文件指定一位负责人合并。复核者从调用方或输出端独立验证，按[交接模板](../development-workflow/handoff-template.md)留下命令、实测、失败与缺口。

## 按风险分配职责

分工看任务所需能力和可验证的证据。旧分类可从[原分工页](model-routing.md)定位。

| 任务 | 负责范围和交付证据 | 复核重点 |
|---|---|---|
| 文档和路径核查 | 核对指定说明页、命令摘要、路径与解析器中的简单正则表达式。保留出处、链接检查和未核项 | 由专题维护者核对来源。涉及 FEM 推导、模态归一化或数值稳定性时，请数值模块负责人复核 |
| 局部代码与接口 | 列明 C++ 文件和接口消费者，同步 CLI 或输出字段。提供正常例、反例和验证命令 | 由调用方核对参数传递、兼容行为与实际输出 |
| 数值与物理 | 按[关键不变量](../primitives/invariants.md)和[验证索引](../validation/README.md)核对装配、端口模态、残差、稳定性及 S 参数。交付对应公式、配置和误差证据 | 由复核者使用独立判据检查方向、归一化、适用域和最坏点 |
| 跨模块审查 | 从一条具体不变量追到输入、实现、测试与输出，列出冲突、风险及受影响文件 | 由负责合并的人核对链接、[相关回归](../testing/regression-checklist.md#按风险选择对应回归)、未覆盖项及处置依据 |

## 按模块定位文件与验证

| 任务 | 首先核对 |
|---|---|
| [AEDT 与 NGMesh](parser-tasks.md) | 文件配对、单位、材料、面映射与激励 |
| [有限元装配](fem-assembly-tasks.md) | 基阶、方向、约束、稀疏结构与仿射项 |
| [端口和 TFE](port-mode-tasks.md) | 截止、极性、迹空间、功率归一化及接收投影 |
| [稀疏求解和预条件](solver-tasks.md) | 实际后端、原系统残差、分解和会话复用 |
| [扫频算法](../overview/extension-points.md#新增扫频策略) | [数学映射](../architecture/algorithm-map.md)、输出网格、实际全阶工作、保留秩与判停 |
| [后处理与发布](post-processing-tasks.md) | 复 S 列序、场重建、校准及结果身份 |
| [文档与引用](../development-workflow/after-editing.md#文字链接和参数) | 实现、设计、实测和历史命令的界限。[旧任务页](documentation-tasks.md)保留原址 |

上表各任务页的 CTest 命令均从仓库根目录执行。先按[构建检查](../testing/build-checks.md)完成对应构建，将 `$build` 设为实际目录。用 `ctest --test-dir $build -C Release -N` 对照[注册表](../../cmake/Tests.cmake)，核对执行结果中有没有漏项、跳过或仅检验缺依赖的分支。改动数值路径后，再用[配对夹具](../validation/minimum-run.md)和[完整矩阵对照](../algorithms/README.md#最小配对算例)验证有关的配置。根目录的 `current.ngmesh` 配套 `IOStructure.aedt`，不可直接套用默认工程名。

## 早期接口迁移记录

[原计划](../optimization/strategy-interfaces/plan.md)中的五份任务书解释了为何拆出四类策略。原文件名、命令和交付预期仅用来追溯该次设计。当前接口以[公共头及调用关系](../architecture/README.md)、[扩展点](../overview/extension-points.md)和[实际测试](../testing/README.md)为准。

[第一步，稀疏求解](strategy-interfaces-step1-sparse-solver.md) · [第二步，边界](strategy-interfaces-step2-boundary-condition.md) · [第三步，预条件](strategy-interfaces-step3-preconditioner.md) · [第四步，扫频](strategy-interfaces-step4-sweep-strategy.md) · [第五步，文档示例](strategy-interfaces-step5-docs.md)
