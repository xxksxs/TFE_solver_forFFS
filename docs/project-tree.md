# 项目树说明

本页从仓库根目录 `bp_filter/` 说明维护入口。完整文件归属由 [CMake 配置](../CMakeLists.txt)及 [模块清单](architecture/module-layout.md)给出。

## 项目总目录和正式仓库

本机目录以 `TFE-FEM-solver/` 为起点。只检出求解器时，下表中只有正式仓库的受控文件随源码提供。新工作区可另选项目总根，目录约定、通用工具与私有包见[工作区初始化与迁移](development-workflow/workspace-migration.md)。

| 相对项目总目录的位置 | 用途和边界 |
|---|---|
| `TFE-Direct/bp_filter/` | 正式开发仓库。按[编辑前准备](development-workflow/before-editing.md)核对 Git 顶层、提交、工作树与实际构建，再进入下方项目树 |
| `example/bp_filter/` | 另一个 Git 仓库，保留旧原型、构建和算例。文件同名也要核对来源，不能代替正式工作树 |
| `benchmark/` | 正式算例库。按[算例配对](validation/asset-inventory.md#算例库与工程配对)选择同一档工程、网格与参考解 |
| `TFE-Direct/exp*/`、`TFE-Direct/bench17/`、`TFE-Direct/integrate20/` | 本机试验与整合副本。按原批次核对程序、输入和输出，见[实验记录](validation/asset-inventory.md#外层实验论文及脚本) |
| `TFE-Direct/项目管理/` | 本机总览、查档工具和压缩包。按[原路径与摘要](validation/historical-evidence.md#如何核对原件)查证，缺包时保留未核状态 |

## 仓库内的源码与构建

```text
bp_filter/
├── CMakeLists.txt                 顶层目标、编译选项与 CTest
├── cmake/                         各模块源文件清单与构建来源记录
├── include/bpfem/                 公共头文件、配置和兼容入口
├── src/
│   ├── main.cpp                   CLI 入口
│   ├── app/  factory/             配置解析、模型创建、运行、发布和路由
│   ├── core/  io/                 基础数学、日志、报告、工程与网格读取
│   ├── fem/  bc/  apm/  tfe/      体装配、边界、解析和数值多模端口
│   ├── linalg/                    稀疏求解器和预条件
│   ├── fastsweep/                 共享递推、端口 Taylor 系数及投影工具
│   ├── sweep/
│   │   ├── FullOrderPortSampler.cpp
│   │   └── direct/ awe/ gawe/ mgawe/ wcawe/ alps/ vf/
│   └── post/                      端口提取、校准、诊断和文件输出
├── tests/                         CTest 源码与小型夹具
├── scripts/                       回归、比较、归档和工作区命令
├── tools/workspace/               本地工作区管理工具
├── .agents/skills/                变更、公式、证据和扫频四项流程
├── docs/                          使用、实现、验证与变更记录
├── AGENTS.md                      维护入口和约束
└── README.md                      项目入口
```

## 输入资产

可复核的小波导使用 [waveguide.aedt](../tests/fixtures/rectangular-waveguide/waveguide.aedt) 和 [waveguide.ngmesh](../tests/fixtures/rectangular-waveguide/waveguide.ngmesh)。外部算例库的工程与网格应来自同一算例目录。使用配对清单时按[工程参考](engineering-reference.md)核对文件哈希、端口和频带。

## 入口与兼容性

[模型与策略的调用关系](architecture/dependency-direction.md)说明 `SimulationModel`、`SweepContext` 和工厂如何配合。算法专用实现位于各自的 `src/sweep/<算法>/`。具体头文件、数学式和验证入口见[算法映射](architecture/algorithm-map.md)。

当前 ALPS 类型位于 [bpfem/sweep/alps/AlpsSweep.hpp](../include/bpfem/sweep/alps/AlpsSweep.hpp)。[原 sweep 路径](../include/bpfem/sweep/AlpsSweep.hpp)转发到该文件，[mor 旧接口](../include/bpfem/mor/AlpsSweep.hpp)保留带弃用标记的 `fem::mor` 类型别名。新增调用使用 `fem::sweep`。

[SweepOutputSink](../include/bpfem/core/SweepOutputSink.hpp) 统一定义 `sweep::SlopeObservation` 和 `sweep::VfSamples`。[VfOutput](../include/bpfem/post/VfOutput.hpp) 保留 `post::SlopeObservation`、`post::VfOutput::Samples` 别名。[SweepOutput](../include/bpfem/post/SweepOutput.hpp) 实现目录写入并保留 `writeBasisConditionCsv`。`include/bpfem/fastsweep/` 下的 `FastSweepDiagnostics.hpp`、`MomentDiagnostics.hpp`、`VectorFitDiagnostics.hpp` 仍转发相应的诊断类型。

## 文档目录

[文档地图](overview/document-map.md)按使用目的给出各主题的权威入口。[整合报告](engineering/README.md)将历史基准、当前复跑和未验证范围分开记录。

`docs/` 采用“兼容入口 + 专题目录”的组织方式。[兼容入口表](overview/document-map.md#兼容入口)维护旧路径与现行专题的对应关系。

- `docs/overview.md` 与 `docs/overview/`：工程阅读入口、运行流、扩展点和安全规则。
- `docs/architecture.md` 与 `docs/architecture/`：模块布局、依赖方向、求解器选择和风险点。
- `docs/primitives.md` 与 `docs/primitives/`：物理、网格、FEM、线性代数、输出和不变量说明。
- `docs/testing.md` 与 `docs/testing/`：构建检查、CLI smoke test、输出文件检查和回归清单。
- `docs/validation.md` 与 `docs/validation/`：残差、端口、S 参数、场可视化和单位验证。
- `docs/task-splitting.md` 与 `docs/task-splitting/`：按任务类型拆分开发上下文。
- `docs/development-workflow.md` 与 `docs/development-workflow/`：编辑前、中、后检查和交接模板。
- `docs/optimization-roadmap.md` 与 `docs/optimization/`：从原型到商业级求解器的优化路线与分期计划。
- `docs/project-tree.md`：当前文件，用于快速识别项目树和目录职责。

## 生成目录与维护

- `build*/`、`tmp/` 和求解输出属于本地生成内容。引用历史结果时保留原始输入、版本、求解配置与哈希。
- `--out` 指定输出根。完整矩阵写到 `result_<SWEEP>_MATRIX`，兼容模式写到 `result_<SWEEP>`。实际输出路径以日志为准，详见[输出检查](testing/output-file-checks.md)。
- 新实现按所属模块登记到 `cmake/*Sources.cmake`。变更端口或基函数时联合检查装配、投影、场输出和逐列端口映射。
