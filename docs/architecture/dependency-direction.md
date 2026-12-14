# 依赖方向

## 对象目标和运行时调用

[CMake 配置](../../CMakeLists.txt)分别建立基础、线性代数、模型、后处理、算法与应用对象目标。编译依赖让各目标获得必要的头文件和编译选项。源文件中的调用关系还包括下列交互。

- 输入前端把数据交给模型构建器。有限元装配与边界对象通过 `IBoundaryCondition` 和 `AssemblyContext` 交换网格、端口、约束及稀疏结构。
- 扫频策略通过 `ISparseSolver` 求解线性系统。能分解复用的后端实现 `IFactorizedSparseSolver`。预条件器由稀疏求解工厂配置。
- 扫频与后处理共享 `ResultExtractor` 及诊断、输出接口。全阶或重构场通过调用方指定的回调写出。网络参数、场和运行元数据有不同的产生时机。
- 两个工厂读取 [SimulationConfig.hpp](../../include/bpfem/core/SimulationConfig.hpp) 中的 `Options`。提供配置类型无需引入命令行入口。

## 模型寿命

[SimulationModel](../../src/app/ModelBuilder.hpp) 持有工程、网格、拓扑、端口求解器、装配器与结果提取器。成员之间存在引用，已准备好的实例不能复制或移动。创建不同网格或改变材料、拓扑、端口时应重新构造模型。

[SweepModel 与 SweepContext](../../include/bpfem/sweep/ISweepStrategy.hpp) 借用这些对象。上下文另带本轮的线性求解器、输出目录、场回调和迭代参数。策略不能让捕获的引用活得比被借用的对象更久。

[SweepStrategyFactory.cpp](../../src/factory/SweepStrategyFactory.cpp) 中的 `PerModelSweep` 保存配置，每次 `run` 从本次上下文构造对应的降阶算法对象。直接调用算法的 `buildOffline` 和 `evaluate` 时，调用方需保证模型在整个使用期间存活。Direct 与 VF 通过运行上下文取得全阶采样所需的模型。

## 变更入口

| 变更 | 需要同步核对的文件或接口 |
|---|---|
| CLI、默认值或报告 | `SimulationConfig.hpp`、`CommandLine.cpp`、`ModelBuilder.cpp`、`RunReportJson.cpp`、CLI 测试 |
| 后端或预条件 | `ISparseSolver`、`IPreconditioner`、`SparseSolverFactory.cpp`、对应构建开关与能力拒绝测试 |
| 扫频策略 | `ISweepStrategy`、`SweepStrategyFactory.cpp`、`SweepSources.cmake`、输出能力与模式校验 |
| 边界条件 | `AEDTParser.cpp`、`ModelBuilder.cpp`、`PecConstraints.cpp`、边界的 `apply`、`declareSparsity` 和 `affineContributions` |
| 输出与归档 | `src/post/`、`RunPublisher.cpp`、运行记录、哈希绑定、比较脚本和归档脚本 |

修改后按[测试索引](../testing/README.md)回归。改动算法时还需依据[数学映射](algorithm-map.md)核对展开变量、端口符号、投影及复数结果。
