# 依赖方向与对象生命周期

本页给出构建依赖、源码可以访问的接口和运行时所有权。编译单元归属见[模块布局](module-layout.md)，具体算法的大对象释放点见[架构决策 001](ADR-001-solver-lifetime.md)。

## 对象目标和运行时调用

图中 `A → B` 表示 A 的 CMake 对象目标直接依赖 B。省略各目标共同使用的 `bpfem_config`、生成的构建身份和外部依赖。准确清单见 [CMakeLists.txt](../../CMakeLists.txt)。

```mermaid
flowchart TB
    A[bpfem_application] --> G[bpfem_algorithms]
    A --> P[bpfem_post]
    A --> F[bpfem_fem]
    A --> L[bpfem_linalg]
    A --> B[bpfem_base]
    G --> P
    G --> F
    G --> L
    G --> B
    P --> F
    P --> B
    F --> L
    F --> B
    L --> B
```

`bpfem_application` 包含应用编排和两个工厂。运行时 `app` 调用工厂，工厂实现可以选择具体算法和后端。`sweep` 通过 `SweepContext` 取得模型、求解器和输出接口，无需解析命令行或反查工厂。`core` 定义 [SweepOutputSink](../../include/bpfem/core/SweepOutputSink.hpp)，目录适配器由 [post](../../src/post/SweepOutput.cpp) 实现。每次回调只借用本次数据，任何延迟消费都要先复制所需内容。

## 源码的跨目录约束

| 调用方 | 允许的主要接口 | 需要保留的边界 |
|---|---|---|
| `main.cpp`、`app`、`factory` | [应用接口](../../include/bpfem/app/Application.hpp)、[配置](../../include/bpfem/core/SimulationConfig.hpp)、模型与工厂接口 | 主入口做参数编码转换和启动。只有两个工厂的实现负责具体策略与后端路由。公共工厂头使用接口类型 |
| `core`、`io`、`linalg` | `core` 只包含本层项目头。`io` 与 `linalg` 均能使用 `core` | 输入解析与代数运算互不依赖。共享类型放在能定义其含义的最小范围 |
| `fem`、`bc` | [IBoundaryCondition](../../include/bpfem/bc/IBoundaryCondition.hpp) 借用拓扑和模态。`WavePortBC` 需要端口类型 | `FEMAssembler.hpp` 只包含边界接口。[实现](../../src/fem/FEMAssembler.cpp) 还包含 `WavePortBC.hpp`，用于单位激励系数和排除不支持的边界组合 |
| `apm`、`tfe` | 拓扑、端口、单元视图及稀疏接口 | `tfe` 可借用 `apm` 的矩形几何识别。显式迹替换由 TFE 实现，FEM 不包含 TFE 头。仅 [APM 实现](../../src/apm/AnalyticPortBuilder.cpp) 可从 APM 跨到 [FEM 三角形细节](../../include/bpfem/fem/detail/PortTriangle.hpp)，共享局部几何、边基函数及七点求积。两者分别决定模态、迹自由度方向和归一化 |
| `sweep`、`fastsweep` | FEM、指定稀疏接口、波端口与 [ResultExtractor](../../include/bpfem/post/ResultExtractor.hpp) | 通用算子不选择具体策略。`sweep` 还使用 TFE 和公共降阶算子。[GAWE](../../include/bpfem/sweep/gawe/GaweSweep.hpp) 通过 [MGAWE 的公开接口](../../include/bpfem/sweep/mgawe/MgaweSweep.hpp)委托单点构基 |
| `post` | `core`、`fem`、本层接口 | 保留物理提取、诊断序列化和文件写出。`app` 决定写哪些结果、能否发布和最终目录 |

按目录统计直接包含会看到两组双向关系。`fem ↔ bc` 来自上述接口和有限的具体类型访问。`fastsweep → sweep` 来自旧算法头向其新归属的转发，反向则有真实的公共算子复用。检查依赖时要区分目录、单个文件和构建目标。保留转发头是为了兼容既有包含路径，新增代码直接包含算法所属目录的头。

## 模型寿命

下图是一次正常 CLI 调用中的嵌套作用域。缩进表示寿命包含关系。并列对象按声明顺序构造，退出作用域时逆序析构。

```text
runApplication
  RunPublisher (Logger, RunReport) + Options
  runSimulation
    ProfileScope + PardisoScratch + RunEnvironment
    SimulationModel
    executeSweep
      unique_ptr<ISparseSolver> + unique_ptr<ISweepStrategy>
      SweepContext + synchronous callbacks
      strategy.run
        per-run algorithm / samples
        matrix A and RHS → FactorizedSolveSession → checked solutions
      copy statistics, return SweepResult
    RunPublisher.writeResults(model, result)
  RunPublisher.complete  or  fail
```

1. [SimulationModel](../../src/app/ModelBuilder.hpp) 按工程、网格、拓扑、端口求解器、装配器、提取器的顺序持有成员。后面的成员会引用前面的成员。模型禁止复制和移动，`sweepModel()` 只能从左值取得。模型必须活到校准、兼容 CSV 和末场写出结束。
2. [SweepModel](../../include/bpfem/sweep/ISweepStrategy.hpp) 借用工程、装配器、端口求解器和提取器。`SweepContext` 再借用后端和日志，按值保存路径、控制项、闭包及可选输出接口的共享指针。复制上下文不会延长模型、日志或闭包捕获对象的寿命。
3. [PerModelSweep](../../src/factory/SweepStrategyFactory.cpp) 保存配置，每次 `run` 就地创建对应的 AWE、GAWE、MGAWE、WCAWE 或 ALPS 对象。Direct、VF 从本次上下文取模型。独立使用 `buildOffline` 和 `evaluate` 时，工程、装配器和端口求解器须先于算法对象准备好，且在其使用期间保持有效。
4. [FactorizedSolveSession](../../include/bpfem/linalg/FactorizedSolveSession.hpp) 借用一个后端和一个不可变的具名矩阵。先构造矩阵再构造会话，接口拒绝临时矩阵。会话结束才可改写或销毁矩阵、另开会话或清理后端。策略返回后，[executeSweep](../../src/app/SimulationRunner.cpp) 在后端存活时读累计统计，再离开作用域，随后才分配校准和导出缓冲。
5. `SweepResult` 自己持有网络参数向量、计时标量和可选末场。逐频场与诊断可在策略运行中同步写入暂存目录。策略抛错时 `executeSweep` 尝试保留已完成的分解和回代统计，随后重新抛出原异常。失败处理见[发布路径](../overview/runtime-flow.md#成功与失败的边界)。

### 离线模型复制和重建

[GalerkinReducedModel](../../src/fastsweep/GalerkinReducedModel.cpp) 保存工程、仿射系统和端口求解器的指针。单独构造它时，调用方须保证三者的地址和内容在使用期间稳定。

[MgaweSweep](../../src/sweep/mgawe/MgaweOffline.cpp) 和 [AlpsSweep](../../src/sweep/alps/AlpsSweep.cpp) 的独立离线接口为每次构建创建一份由 `shared_ptr` 管理的仿射系统。复制已构建对象时，该代仿射数据可以随副本继续存活。重建会替换本对象的持有者，原有副本仍指向上一代。GAWE 沿用 MGAWE 委托对象。共享仿射数据不会延长外部工程、装配器或端口求解器的寿命，也不意味着复制整个算法对象没有基向量复制成本。

移动后检查目标的 `ready()`，原对象须重建后再求值。重建失败时不得把缺省的零输出当成有效结果。对应回归见 [MGAWE](../../tests/fastsweep/MgawePaper.cpp) 和 [ALPS](../../tests/fastsweep/Lanczos.cpp)。

[IterativeOperator](../../include/bpfem/linalg/IterativeOperator.hpp) 在构造和乘法之间借用具名矩阵。临时矩阵不再能用作构造实参，调用者应先构造具名矩阵并让它活得比算子长。矩阵维数改变后乘法会拒绝，同尺寸的数值或图更新不能由维数检查识别，也必须重建算子。移动后的 [SparseMatrix](../../src/linalg/SparseMatrix.cpp) 为空，可重新赋值。动态约束在改写 RHS 前为缺失对角准备空间，失败时动态映射中可能多出不可见的零槽，数学矩阵和已有 CSR 值不变。

## 缓存有效条件与失效

| 对象 | 可复用范围 | 重新计算的触发条件 |
|---|---|---|
| [PortModeSolver](../../src/fem/PortModeSolver.cpp) | 同一网格、拓扑和截面的 `faceId`。`solve` 首次调用会写缓存 | `setPrecomputed`、`setMultiMode`、`setLumpedPort` 替换耦合并递增 `couplingRevision`。`setUniformMaterial` 和[积分线定向](../../src/fem/PortIntegrationLine.cpp)会更新数值，不能把结构版本当成全部物理输入的版本 |
| [PEC 与逐频稀疏图](../../src/fem/PecConstraints.cpp) | 同一拓扑、壁面、边界注册和端口耦合。每次装配独立写数值 | `setBoundaryConditions` 同时作废 PEC 缓存和图。耦合版本改变时重查端口自由耦合并清图，PEC 几何可沿用。单独修改已注册边界对象内部状态没有等价的自动通知 |
| [ElementData](../../src/fem/ElementIntegration.cpp) | 同一网格、基阶、编号和体材料的只读积分与材料系数 | 换网格、材料、基阶、端口面或边界几何时重建模型。`takeModalElements` 与 `assembleAndReleaseElements` 可摘下当前快照，下次按需重新积分 |
| [SparsePattern](../../include/bpfem/linalg/SparseMatrix.hpp) | 固定图可共享行偏移和列号。每个矩阵独立持有复数值 | `slot` 只在取得它的固定图上可用。仿射体图可能缺少逐频端口项。动态装配后重新压缩并重取视图 |
| [分解与预条件](solver-selection.md) | 直接法同一数值矩阵可多次回代。迭代法在固定会话内复用算子和准备好的预条件 | 改变任一数值都要重新准备。PARDISO 检查维数、行偏移和列号后可复用符号分析。MUMPS 每次 `factorize` 建立新状态 |
| 仿射系统、紧凑系统、ROM 与 VF 样本 | 只在原物理问题、坐标、激励和模型定义下复用 | 改变材料、端口极性、终端、约束、频带或展开规则后，按受影响范围重新构建。已经交给调用方的对象不会被装配器追溯更新 |

`ElementData::View` 中的指针和引用依赖持有它的快照。[ElementAssemblyView](../../include/bpfem/fem/ElementData.hpp) 只有积分数据使用共享所有权，拓扑和 PEC 集合仍借自模型。保持模型存活且不重新配置，直到单元变换结束。

## 并发边界

- [单元积分](../../src/fem/ElementIntegration.cpp) 读取显式标量 `OMP_NUM_THREADS`。缺省、无效或少于 4096 个单元时串行。满足并行条件时，工作数取请求数、硬件并发数、4 和 $\lfloor n_\mathrm{tet}/2048\rfloor$ 的最小值，至少为 1。主线程参与首块，其余块用 `std::async` 写各自切片，全部汇合后再写全局稀疏矩阵。这个上限只管本处积分。
- 原子操作保护单元快照指针的获取和摘除。端口缓存填充、边界注册、PEC 和稀疏图的首次构建仍需串行。`const` 方法可能更新内部缓存。禁止多个线程同时配置或首次装配同一模型。
- 每个后端只允许一个固定矩阵会话。会话占用标志拦截重叠构造，不能防止调用方绕过会话直接操作后端。迭代算子、预条件和工作缓冲按求解隔离。
- [ProfileScope](../../include/bpfem/core/RunProfile.hpp) 在调用线程记录包含子步骤的墙钟时间。第三方数值库的线程设置另计。[PardisoScratch](../../src/app/SimulationRunner.cpp) 可能设置进程级外存前缀并在退出时移除自身设置。进程内并发运行不能依靠线程局部计时来隔离环境变量。独立性能对照用分开的进程串行执行。

## 依赖检查

在仓库根目录运行[静态检查](../../scripts/check_module_dependencies.py)和[正反例](../../tests/module_dependencies_tests.py)。

```powershell
python -B scripts/check_module_dependencies.py
python -B tests/module_dependencies_tests.py
```

脚本检查字面量直接包含、兼容转发头归属及算法层指定的文件操作。它不展开宏、不求传递闭包，也不验证对象寿命。修改包含边界后还要按[测试入口](../testing/README.md)检查实际构建、模型重建、异常恢复和数值对照。新增接口的修改清单见[扩展点](../overview/extension-points.md)。
