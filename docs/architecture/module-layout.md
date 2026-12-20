# 模块布局

从构建产物判断模块边界，从[运行时数据流](../overview/runtime-flow.md)判断调用次序。以输入文件为起点排错时，先看下面的职责表。涉及对象能否复用时，再看[依赖与生命周期](dependency-direction.md)。

## 构建与交付

[CMakeLists.txt](../../CMakeLists.txt) 用 C++17 编译六组对象。`bpfem_config` 是传播头文件搜索路径、编译宏和后端配置的接口目标。`bp_fem_core` 通过 `TARGET_OBJECTS` 收集这六组目标的对象文件。求解器和编译型单元测试链接同一静态库。

```text
cmake/*Sources.cmake             CMake OBJECT targets
CoreSources         ───────────→ bpfem_base          ┐
LinearAlgebraSources ──────────→ bpfem_linalg        │
ModelSources        ───────────→ bpfem_fem           ├─→ bp_fem_core (STATIC)
PostSources         ───────────→ bpfem_post          │      ├─→ bp_fem_solver + src/main.cpp
SweepSources        ───────────→ bpfem_algorithms    │      ├─→ C++ tests (BUILD_TESTING)
ApplicationSources  ───────────→ bpfem_application   ┘      └─→ exp46_spot_check (EXCLUDE_FROM_ALL)
```

这里的箭头表示编译与归集过程。各对象目标之间的依赖见[依赖方向](dependency-direction.md)。本仓库没有单独构建 TFE、MGAWE、ALPS 或后处理 DLL，也没有定义它们之间的动态加载接口。第三方库的运行时依赖另见[后端发现](../../cmake/Backends.cmake)、[运行库配置](../../cmake/Runtime.cmake)与[构建检查](../testing/build-checks.md)。

## 模块职责与交接

目录名均相对 `src/`。公共头在 `include/bpfem/` 下，内部实现头随实现文件存放。每组的首行链接到应维护的源文件清单。

| 编译清单与目录 | 主要输入 | 本模块交付给下一步的内容 |
|---|---|---|
| [CoreSources](../../cmake/CoreSources.cmake) · `core` | 运行环境、选项、通用类型、计时与统计 | [配置](../../include/bpfem/core/SimulationConfig.hpp)、[工程与网格数据](../../include/bpfem/core/Types.hpp)、[运行报告](../../include/bpfem/core/RunReport.hpp)及同步输出接口。构建身份由 [BuildProvenance](../../cmake/BuildProvenance.cmake) 生成 |
| [ModelSources](../../cmake/ModelSources.cmake) · `io` | AEDT、NGMesh 及可选的设计、Setup 和扫频名 | `ProjectDefinition`、`Mesh`、端口到网格面映射。仓库没有独立的 `src/mesh`，拓扑归 `fem` |
| 同上 · `fem` | 有效体、材料、基阶、表面与端口 | [EdgeTopology](../../src/fem/EdgeTopology.cpp) 编号，[ElementData](../../include/bpfem/fem/ElementData.hpp) 缓存积分，[PortModeSolver](../../src/fem/PortModeSolver.cpp) 管理模态。[FEMAssembler](../../src/fem/FEMAssembler.cpp) 交付逐频系统、[仿射分量](../../src/fem/AffineAssembly.cpp)或单元视图 |
| 同上 · `bc` | `AssemblyContext` 中的约束、端口、频率和可选入射列 | [WavePortBC](../../src/bc/WavePortBC.cpp) 声明稀疏位置、叠加端口项与激励、提供适用的仿射贡献。PEC 投影和 Perfect H 自然边界由 [PecConstraints](../../src/fem/PecConstraints.cpp) 处理 |
| 同上 · `apm`、`tfe` | 端口几何、拓扑、数值模态与单元积分 | [APM](../../src/apm/AnalyticPortBuilder.cpp) 构造矩形 TE10 离散模式。[TFE 模态构建](../../src/tfe/TransfiniteElementBuilder.cpp) 提供数值模态，显式替换另由 [ModalSystem](../../src/tfe/ModalSystem.cpp) 和[单元变换](../../src/tfe/ModalElementAssembly.cpp)产生紧凑系统 |
| [LinearAlgebraSources](../../cmake/LinearAlgebraSources.cmake) · `linalg` | 复对称上三角 CSR、一个或多列右端、求解配置 | [求解结果与状态](../../include/bpfem/linalg/SolveResidual.hpp)、可复用的分解或迭代准备状态、后端统计。仅对给定算子负责 |
| [SweepSources](../../cmake/SweepSources.cmake) · `fastsweep` | 模型分量、矩、端口向量、投影约定 | 多策略共用的[矩递推](../../src/fastsweep/PolynomialMomentRecurrence.cpp)、[端口系数](../../src/fastsweep/PolynomialPortMomentBuilder.cpp)、[Galerkin 投影](../../src/fastsweep/GalerkinReducedModel.cpp)和向量运算 |
| 同上 · `sweep` | 输出频率和 [SweepContext](../../include/bpfem/sweep/ISweepStrategy.hpp) | Direct、AWE、GAWE、MGAWE、WCAWE、ALPS、VF 各自组织采样、建模和求值。返回 `SweepResult`，同步交付诊断与请求的场。Direct 与 VF 共用[全阶端口采样](../../src/sweep/FullOrderPortSampler.cpp) |
| [PostSources](../../cmake/PostSources.cmake) · `post` | 场、端口投影、矩阵及诊断对象 | [物理提取](../../src/post/ResultExtractor.cpp)、[矩阵校准](../../src/post/SMatrixCalibration.cpp)、[网络参数写出](../../src/post/OutputWriter.cpp)、[场重构](../../src/post/FieldReconstruction.cpp)、VTU 和诊断文件 |
| [ApplicationSources](../../cmake/ApplicationSources.cmake) · `factory` | 已解析并通过相应检查的 `Options` | [稀疏求解器工厂](../../src/factory/SparseSolverFactory.cpp) 选择后端及预条件，[扫频工厂](../../src/factory/SweepStrategyFactory.cpp) 创建策略。两者分别交回独占指针 |
| 同上 · `app` | 命令行、模型、策略返回值、写出状态 | 编排[模型构建](../../src/app/ModelBuilder.cpp)、[端口准备](../../src/app/PortSetup.cpp)、[运行](../../src/app/SimulationRunner.cpp)与[结果发布](../../src/app/RunPublisher.cpp)。最终输出目录和退出状态在这里确定 |

## 查找真实实现

- 从[应用入口](../../src/app/Application.cpp)进入，按[参数组合](../../src/app/CommandLineValidation.cpp)、模型检查、工厂路由、策略内部检查逐层核实能力。默认配置、调用后的有效配置和实际执行路径可能不同。
- `--port-method tfe` 选择模态来源。保留原自由度的外积加载经过 `WavePortBC`，`--tfe-formulation modal` 才进入显式迹替换。普通端口外积、显式模态坐标和 WCAWE 电场迹坐标的区别见[数学映射](algorithm-map.md)。
- [AbsorbingBC](../../src/bc/AbsorbingBC.cpp)、[ImpedanceBC](../../src/bc/ImpedanceBC.cpp) 和 [FiniteConductorBC](../../src/bc/FiniteConductorBC.cpp) 参与编译，但各自的 `apply` 仍会抛出未实现异常。区分有限电导率体材料与有限导体表面条件。
- 旧 `include/bpfem/mor/` 和部分 `fastsweep/` 头只转发到实际归属模块。新增算法优先使用 `sweep/<算法>/`，按[扩展入口](../overview/extension-points.md)同步清单、测试和文档。
