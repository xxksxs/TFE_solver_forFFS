# Agent 快速接手指南

## 确认正在维护的版本

先确认任务是查证、复算还是修改，并核对涉及的目录。跨目录接手时，本机有三类位置容易混淆。

| 位置 | 如何辨认与使用 |
|---|---|
| 正式仓库 | 本机为 `TFE-Direct/bp_filter/`，根目录含 `CMakeLists.txt`、`cmake/`、`include/bpfem/` 和 `src/`。在实际检出目录用 `git rev-parse --show-toplevel` 和 `git rev-parse HEAD` 确认根目录与版本，再按[编辑前准备](before-editing.md)核对暂存、未暂存和新增文件 |
| 旧原型与实验副本 | `example/` 与 `TFE-Direct/` 同级，其中的 `example/bp_filter/` 是独立仓库。实验目录也可能有同名源码或程序。按原批次的提交、工作树和可执行文件摘要辨认，避免混用 |
| 本机管理与证据 | `TFE-Direct/项目管理/` 存放本机索引和查询说明，正式算例库 `benchmark/` 与 `TFE-Direct/` 同级。按[历史证据索引](../validation/historical-evidence.md)查旧结果。只有仓库副本时注明缺少的外部证据 |

进入正式仓库后可按[维护入口](../../AGENTS.md)选读随仓的四项流程。更换电脑或恢复私有资料见[工作区初始化与迁移](workspace-migration.md)。对照[工程整合记录](../engineering/README.md)和[最近变更](../changes/README.md)确定哪些分支还需复验。

## 按问题定位

| 问题 | 从哪里追踪 | 对照依据 |
|---|---|---|
| 参数写了却没生效 | [命令行校验](../../src/app/CommandLineValidation.cpp) → [模型构建](../../src/app/ModelBuilder.cpp) → [运行调度](../../src/app/SimulationRunner.cpp) | [CLI 参考](../cli-reference.md)与实际运行快照 |
| 输入、端口或场不一致 | [端口准备](../../src/app/PortSetup.cpp) → [普通装配](../../src/fem/FEMAssembler.cpp)或[显式模态系统](../../src/tfe/ModalSystem.cpp) → [提取](../../src/post/ResultExtractor.cpp) | [端口与边界](../algorithms/ports.md) · [TFE](../optimization/transfinite-element/README.md) |
| 扫频结果有偏差 | [策略工厂](../../src/factory/SweepStrategyFactory.cpp) → [公式与实现](../architecture/algorithm-map.md) → [诊断](../../src/post/SweepDiagnosticsJson.cpp) | [算法专题](../algorithms/README.md) · [数值稳定性](../validation/numerical-stability.md) |
| 后端、线程或内存异常 | [稀疏工厂](../../src/factory/SparseSolverFactory.cpp) → [固定矩阵会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp) | [后端能力](../architecture/solver-selection.md) · [生命周期](../architecture/dependency-direction.md) |
| 输出不全或比较失败 | [发布器](../../src/app/RunPublisher.cpp) → [输出约定](../primitives/output.md) → [比较工具](../engineering-reference.md#同网格复核) | 本轮 `Output directory`、输入与输出摘要、通道映射 |

## 先辨认实际路径

- `--port-method tfe` 默认采用数值模态外积。再加 `--tfe-formulation modal` 才显式替换端口迹。`--s-output legacy` 选择首列双通道输出。两种端口方程和输出形式的可用组合见[参数表](../cli-reference.md#如何选择矩阵与端口方程)。
- AWE 和 GAWE 只支持双通道。MGAWE 的默认 Taylor 模式和 `--mgawe-model paper` 的插值残差矩路径分开检查。WCAWE 另有上三角校正。曲线相近时先核对展开变量、矩、投影与保留维数。VF 要求 oneMKL 和数值端口矩阵，另查全阶采样与拟合判据。
- `--sweep alps` 默认固定 12 个块步、完整矩阵，块谱计算需要 oneMKL。块步数和实际保留维数分开核对。显式单模 TFE 的[端口拟合与带内选模](../algorithms/alps-adaptive.md)分别由 `--alps-port-adaptive`、`--alps-eigen-adaptive` 控制，默认关闭。选模回退时端口拟合仍可能生效。旧 `--alps-adaptive` 属双通道路径。
- `--sweep direct` 选全阶逐频解，`--linear-solver direct` 选 PARDISO。MUMPS 单独启用。原生构建可运行 GMRES 和 BiCGSTAB。核对本次程序实际编入和实际使用的后端。

## 验证与交还

按[修改规范](change-policy.md)和[分层验证](after-editing.md)选择检查。数值变更先用[最小波导](../validation/minimum-run.md)，矩阵路径改用[单模配对夹具](../algorithms/README.md#最小配对算例)。对照同网格 Direct 的复数 S，并核实原系统残差、未达标和回退记录。只改文档时检查对应源码、链接与示例。

按[交接模板](handoff-template.md)留下可复跑的命令、实际结果目录、未覆盖边界和下一项具体检查。
