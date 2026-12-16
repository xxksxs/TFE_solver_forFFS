# 依赖方向

## 对象目标和运行时调用

[CMake 配置](../../CMakeLists.txt)分别建立基础、线性代数、模型、后处理、算法与应用对象目标。编译依赖让各目标获得必要的头文件和编译选项。源文件中的调用关系还包括下列交互。

- 输入前端把数据交给模型构建器。有限元装配与边界对象通过 `IBoundaryCondition` 和 `AssemblyContext` 交换网格、端口、约束及稀疏结构。
- [ModalSystem](../../src/tfe/ModalSystem.cpp) 通过 `FEMAssembler::takeModalElements()` 取得经过校验的只读视图。[单元变换](../../src/tfe/ModalElementAssembly.cpp)属 TFE。FEM 仅提供拓扑、PEC 集合与积分结果，不依赖 TFE 头文件。
- 扫频策略通过 `ISparseSolver` 求解线性系统。能分解复用的后端实现 `IFactorizedSparseSolver`。预条件器由稀疏求解工厂配置。
- 算法可以调用 `ResultExtractor` 做物理投影。诊断、基数据和 VF 采样经 [SweepOutputSink](../../include/bpfem/core/SweepOutputSink.hpp) 同步交付，调用者注入的 `outputSink` 优先。未注入时沿用 [目录适配器](../../src/post/SweepOutput.cpp)，空目录关闭文件输出。回调参数只在调用期间有效。场仍走逐频场回调，发布与文件哈希由应用层管理。
- 两个工厂读取 [SimulationConfig.hpp](../../include/bpfem/core/SimulationConfig.hpp) 中的 `Options`。提供配置类型无需引入命令行入口。

## 模型寿命

[SimulationModel](../../src/app/ModelBuilder.hpp) 持有工程、网格、拓扑、端口求解器、装配器与结果提取器。成员之间存在引用，已准备好的实例不能复制或移动。创建不同网格或改变材料、拓扑、端口时应重新构造模型。

[SweepModel 与 SweepContext](../../include/bpfem/sweep/ISweepStrategy.hpp) 借用这些对象。上下文另带本轮的线性求解器、输出目录、场回调和迭代参数。策略不能让捕获的引用活得比被借用的对象更久。

普通装配按需取得 [ElementData](../../include/bpfem/fem/ElementData.hpp) 的共享只读快照。显式 TFE 取走当前一代缓存，最后一个读者退出后释放，后续装配可按需重建。单元切片依赖快照，拓扑和 PEC 引用依赖模型。缓存指针的原子操作只保护快照的取得与交接。模型初始化、边界注册、PEC 和稀疏图的首次创建仍须串行。

[SweepStrategyFactory.cpp](../../src/factory/SweepStrategyFactory.cpp) 中的 `PerModelSweep` 保存配置，每次 `run` 从本次上下文构造对应的降阶算法对象。直接调用算法的 `buildOffline` 和 `evaluate` 时，调用方需保证模型在整个使用期间存活。Direct 与 VF 通过运行上下文取得全阶采样所需的模型。

## 依赖检查

从仓库根运行 [静态检查](../../scripts/check_module_dependencies.py) 和[正反例](../../tests/module_dependencies_tests.py)。

```powershell
python -B scripts/check_module_dependencies.py
python -B tests/module_dependencies_tests.py
```

脚本检查指定目录的直接包含和扫频代码中的文件操作。核心层只包含本层，线性代数可依赖核心，FEM 可依赖核心、线性代数与边界接口，后处理可依赖核心和 FEM。算法访问后处理仅保留物理提取器和指定的诊断类型转发头。脚本不展开宏或间接包含，仍需按配置编译并运行测试。

## 变更入口

| 变更 | 需要同步核对的文件或接口 |
|---|---|
| CLI、默认值或报告 | `SimulationConfig.hpp`、`CommandLine.cpp`、`ModelBuilder.cpp`、`RunReportJson.cpp`、CLI 测试 |
| 后端或预条件 | `ISparseSolver`、`IPreconditioner`、`SparseSolverFactory.cpp`、对应构建开关与能力拒绝测试 |
| 扫频策略 | `ISweepStrategy`、`SweepStrategyFactory.cpp`、`SweepSources.cmake`、输出能力与模式校验 |
| 边界条件 | `AEDTParser.cpp`、`ModelBuilder.cpp`、`PecConstraints.cpp`、边界的 `apply`、`declareSparsity` 和 `affineContributions` |
| 输出与归档 | `src/post/`、`RunPublisher.cpp`、运行记录、哈希绑定、比较脚本和归档脚本 |

修改后按[测试索引](../testing/README.md)回归。改动算法时还需依据[数学映射](algorithm-map.md)核对展开变量、端口符号、投影及复数结果。
