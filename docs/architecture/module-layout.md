# 模块布局

## 构建与交付

[CMakeLists.txt](../../CMakeLists.txt) 将六个对象库编入静态库 `bp_fem_core`。命令行程序 `bp_fem_solver` 与测试程序链接该库。`bpfem_config` 是传播头文件路径、编译宏和后端配置的接口目标。当前构建没有独立的 TFE、MGAWE、ALPS 或后处理 DLL。第三方求解器所需的运行时动态库另计。

| 对象目标 | 源文件清单 | 主要职责 |
|---|---|---|
| `bpfem_base` | [CoreSources](../../cmake/CoreSources.cmake) | 数学、基础类型、日志、运行环境与报告 |
| `bpfem_linalg` | [LinearAlgebraSources](../../cmake/LinearAlgebraSources.cmake) | 对称稀疏矩阵、直接与迭代后端、预条件 |
| `bpfem_fem` | [ModelSources](../../cmake/ModelSources.cmake) | AEDT、NGMesh、材料、拓扑、体积分、端口和边界 |
| `bpfem_algorithms` | [SweepSources](../../cmake/SweepSources.cmake) | 公共矩运算、全阶采样、七种扫频策略 |
| `bpfem_post` | [PostSources](../../cmake/PostSources.cmake) | 模态投影、校准、诊断、场重构、CSV 与 VTU |
| `bpfem_application` | [ApplicationSources](../../cmake/ApplicationSources.cmake) | CLI、模型构建、两个工厂、运行和发布 |

新增源文件应进入所属清单。对象库按编译职责划分，最终链接时仍由同一静态库提供实现。

## 从输入到输出

1. [main.cpp](../../src/main.cpp) 调用 [runApplication](../../src/app/Application.cpp)。[CommandLine.cpp](../../src/app/CommandLine.cpp) 解析参数，默认值在 [SimulationConfig.hpp](../../include/bpfem/core/SimulationConfig.hpp)。 扫频参数、组合校验和帮助文本分别见 [CommandLineSweep](../../src/app/CommandLineSweep.cpp)、[CommandLineValidation](../../src/app/CommandLineValidation.cpp) 和 [CommandLineHelp](../../src/app/CommandLineHelp.cpp)。 [cli::Parser](../../src/app/CommandLine.hpp) 支持直接测试，`cli::parse` 写出帮助时返回空选项，原 `parseOptions` 保留命令行退出行为。
2. [SimulationRunner.cpp](../../src/app/SimulationRunner.cpp) 编排计算。[ModelBuilder.cpp](../../src/app/ModelBuilder.cpp) 调用输入前端，解析端口与材料，构造拓扑和模态并注册边界。
3. [SparseSolverFactory](../../src/factory/SparseSolverFactory.cpp) 选择线性求解后端。[SweepStrategyFactory](../../src/factory/SweepStrategyFactory.cpp) 选择扫频策略。`SweepContext` 传入模型引用、求解器、日志和回调。
4. [ResultExtractor.cpp](../../src/post/ResultExtractor.cpp) 将场或端口投影转换成散射参数。[SMatrixCalibration.cpp](../../src/post/SMatrixCalibration.cpp) 处理矩阵校准。[RunPublisher.cpp](../../src/app/RunPublisher.cpp) 管理待发布目录、运行记录和成功或失败收尾。

## 有限元与端口内部边界

| 路径（相对 `src/fem/`） | 关键处理 |
|---|---|
| `EdgeTopology.cpp`、`ElementIntegration.cpp` | 构建有向自由度与只读 [ElementData](../../include/bpfem/fem/ElementData.hpp)。每个四面体有 6 或 20 个局部基，K、M 的上三角分别连续存放，每元跨距为 21 或 210 个实数。 |
| `PecConstraints.cpp`、`MaterialAssignment.cpp` | 核对电壁、磁壁、端口占面及材料指派。 |
| `FEMAssembler.cpp`、`AffineAssembly.cpp` | 前者按频点装配含边界的系统，后者提取无损仿射分量和端口向量，并提供质量矩阵作用。 |
| `PortModeSolver.cpp`、`PortEigenproblem.cpp` | 分别管理模态缓存及求解截面广义特征问题。 |
| `PortIntegrationLine.cpp`、`PortNormalization.cpp` | 分别计算积分线权重和极性、截止频率与功率归一化。 |

`src/apm/` 负责矩形解析端口。[TransfiniteElementBuilder](../../src/tfe/TransfiniteElementBuilder.cpp) 组织数值 TE 模态。默认路径交给 [WavePortBC](../../src/bc/WavePortBC.cpp) 做外积加载。显式替换经 [ModalElementAssembly](../../src/tfe/ModalElementAssembly.cpp) 构造紧凑 K/M，[ModalSystem](../../src/tfe/ModalSystem.cpp) 提供频变矩阵、矩阵作用、右端与场提升。两条路径的方程和适用条件见 [TFE 专题](../optimization/transfinite-element/README.md)。

`AbsorbingBC`、`ImpedanceBC`、`FiniteConductorBC` 虽进入编译清单，仍须以输入解析和实际装配支持的边界为准。
