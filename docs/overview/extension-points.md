# 主要扩展点

先按变更类型确定最小修改面。保留既有默认值、单位和兼容入口，新增能力要能通过正常 CLI 触发，也要能在不支持的配置下明确拒绝。通用流程以[修改规范](../development-workflow/change-policy.md)为准。

## 现行策略接口

按[模块布局](../architecture/module-layout.md)找编译目标。下表列出相对[第一阶段接口原稿](../optimization/strategy-interfaces/api.md#以下为第一阶段原稿)的关键变化，修改步骤按后文的变更类别查找。

| 接口 | 当前代码中容易混淆的变化 |
|---|---|
| [IBoundaryCondition](../../include/bpfem/bc/IBoundaryCondition.hpp) | [端口准备](../../src/app/PortSetup.cpp)注册附加项，[PEC 约束](../../src/fem/PecConstraints.cpp)单独收集。写入固定图之外的位置时，[SparsePattern::slot](../../src/linalg/SparseMatrix.cpp)会报错。默认空仿射贡献不能证明相应近似方程已经包含新边界。 |
| [ISparseSolver](../../include/bpfem/linalg/ISparseSolver.hpp) | 直接法也受线性残差容差约束。[原系统验收](../../include/bpfem/linalg/SolveResidual.hpp)用非零右端的实际范数作分母，零右端取绝对残差。逐列检查 `SolveStatus`，[分解复用和批量能力](../../include/bpfem/linalg/IFactorizedSparseSolver.hpp)另有接口。 |
| [IPreconditioner](../../include/bpfem/linalg/IPreconditioner.hpp) | 可按[固定矩阵会话](../architecture/ADR-001-solver-lifetime.md)复用准备状态。[Jacobi](../../src/linalg/PreconJacobi.cpp)将缺失或模不超过 `1e-30` 的对角元对应逆系数保留为零，输入长度不符会抛错。 |
| [ISweepStrategy](../../include/bpfem/sweep/ISweepStrategy.hpp) | [工厂](../../src/factory/SweepStrategyFactory.cpp)从配置构造策略。按传入频率顺序返回 `points` 或 `matrixPoints`，内部抽样不改变输出网格。矩阵场回调与双通道回调分开，实际可用组合见[端口与输出](../cli-reference.md#端口与输出)。 |

## 配置、输入与模型

| 变更 | 修改入口与传递路径 | 最小复核 |
|---|---|---|
| CLI 字段 | 在 [SimulationConfig](../../include/bpfem/core/SimulationConfig.hpp) 的输入、输出、扫频、VF 或求解设置中选定归属。普通选项进 [CommandLine](../../src/app/CommandLine.cpp)，扫频专用选项进 [CommandLineSweep](../../src/app/CommandLineSweep.cpp)。同步[校验](../../src/app/CommandLineValidation.cpp)、[帮助](../../src/app/CommandLineHelp.cpp)、[运行快照](../../src/core/RunReport.cpp)和 [CLI 参考](../cli-reference.md) | [解析测试](../../tests/application_tests.cpp)覆盖省略、显式、非法值和互斥组合。[参数核对脚本](../../scripts/check_cli_reference.py)只比对名字，还要检查实际生效值 |
| 工程字段与单位 | 工程数据在 [Types](../../include/bpfem/core/Types.hpp) 声明。按归属更新 [AEDTParser](../../src/io/AEDTParser.cpp)、[AedtMaterials](../../src/io/AedtMaterials.cpp) 或 [NGMeshParser](../../src/io/NGMeshParser.cpp)。跨文件关系在 [PortFaceResolver](../../src/io/PortFaceResolver.cpp) 和 [ModelBuilder](../../src/app/ModelBuilder.cpp)核对 | 在[解析测试](../../tests/io_parser_tests.cpp)同时放有效与冲突例。保留 AEDT 二进制段。明确未提供、格式错误和不支持三种情况 |
| 基函数或拓扑 | [EdgeTopology](../../src/fem/EdgeTopology.cpp) 的全局方向、局部编号与 [TetraBasis](../../include/bpfem/fem/TetraBasis.hpp) 一起改。检查[体积分](../../src/fem/ElementIntegration.cpp)、截面、PEC、[显式变换](../../src/tfe/ModalElementAssembly.cpp)和[场恢复](../../src/post/FieldReconstruction.cpp) | 用[参考四面体](../../tests/fastsweep/ReferenceTetrahedron.hpp)检查梯度、方向和矩阵，改变单元定向并复查两种基阶的场和端口 |
| 新端口模型 | [PortSetup](../../src/app/PortSetup.cpp) 选择模式来源，[PortModeSolver](../../include/bpfem/fem/PortModeSolver.hpp) 管理形状、耦合与完整迹。同步[归一化](../../src/fem/PortNormalization.cpp)、[边界加载](../../src/bc/WavePortBC.cpp)、[提取](../../src/post/ResultExtractor.cpp)和适用的模态替换 | [端口验证](../validation/port-validation.md)覆盖方向、截止、主模、额外端接和 PEC。逐列复核单位激励与工程功率、相位的换算 |
| 新附加边界 | 解析与面映射后在 `preparePorts` 或所属模型配置步骤注册 [IBoundaryCondition](../../include/bpfem/bc/IBoundaryCondition.hpp)。`declareSparsity` 在频率为 0 的结构阶段声明所有可能写入位置，`apply` 只写非约束上三角和对应 RHS | 逐频矩阵与小规模独立矩阵比对。检查[仿射装配](../../src/fem/AffineAssembly.cpp)、频率导数和显式 TFE。无法表示时应拒绝对应路径，避免默认空 `affineContributions` 让新增物理项消失 |

`FEMAssembler` 使用固定稀疏图。`apply` 若写入未声明又未被体积分覆盖的位置，[SparsePattern::slot](../../src/linalg/SparseMatrix.cpp) 会抛错。天然边界和强制约束先查 [PecConstraints](../../src/fem/PecConstraints.cpp)，不要重复叠加边界项。

## 新增扫频策略

1. 写清模型的频率变量、近似对象、输入坐标、激励、转置约定、输出通道、场能力和判停依据。在 [SweepStrategy](../../include/bpfem/core/SimulationConfig.hpp) 与 [SweepNames](../../include/bpfem/core/SweepNames.hpp) 注册选项名和输出目录名。按上表同步 CLI 和运行快照。
2. 在 `include/bpfem/sweep/<名称>/`、`src/sweep/<名称>/` 实现 [ISweepStrategy](../../include/bpfem/sweep/ISweepStrategy.hpp)，加入 [SweepSources](../../cmake/SweepSources.cmake)。在[扫频工厂](../../src/factory/SweepStrategyFactory.cpp)翻译配置。持有模型引用的实现可参考 `PerModelSweep`，使工厂策略能在不同模型之间安全重用。
3. 自适应训练点、展开点和最终输出网格分开维护。最终 `SweepResult` 按传入的频率和顺序填满 `points` 或 `matrixPoints`。通过 `ctx.solver` 求解，按[会话边界](../architecture/dependency-direction.md#模型寿命)管理矩阵。复用[全阶采样](../../src/sweep/FullOrderPortSampler.cpp)或公共投影前，先确认端口坐标、内积和适用域相同。
4. 诊断通过 [SweepOutputSink](../../include/bpfem/core/SweepOutputSink.hpp) 交付。场回调只接受原全局自由度顺序。记录实际阶数、保留维数、已做的工作、拒绝与回退原因。参考 [Diagnostics](../../tests/fastsweep/Diagnostics.cpp) 检查内存接收器、写出失败和指定列场。
5. 配置[模块依赖检查](../../scripts/check_module_dependencies.py)中的具体策略入口，保持跨策略限制。同步[算法映射](../architecture/algorithm-map.md)、[算法专题](../algorithms/README.md)和[测试注册](../../cmake/Tests.cmake)。至少包含独立数学参照、同网格 Direct 复数对照、非法组合和能力缺失用例。

## 新增线性后端或预条件器

- 在 [ISparseSolver](../../include/bpfem/linalg/ISparseSolver.hpp) 层实现单次求解。固定矩阵准备可实现 `beginMatrix/endMatrix`。可复用分解的直接后端另实现 [IFactorizedSparseSolver](../../include/bpfem/linalg/IFactorizedSparseSolver.hpp)。未验残差的结果保留 `Unchecked`，明确哪一步针对原算子完成验收，不把库调用完成直接等同线性收敛。
- 分别说明普通批量、逐列验算的批量和残差修正能力。只有实际支持时才开启相应能力标记。更新[稀疏工厂](../../src/factory/SparseSolverFactory.cpp)、[编译清单](../../cmake/LinearAlgebraSources.cmake)、[依赖发现](../../cmake/Backends.cmake)与[运行库配置](../../cmake/Runtime.cmake)。覆盖后端不可用、分解失败、相同结构不同数值和失败后重开会话。
- 新右预条件器实现 [IPreconditioner](../../include/bpfem/linalg/IPreconditioner.hpp) 中的 `setup/apply` 和必要的 `clear`。核对原地调用、向量长度、预处理失败与下一次准备。Schwarz 的局部解供外层迭代使用，总体仍按原系统残差验收。回归见[稀疏测试](../../tests/sparse_solver_tests.cpp)与[恢复测试](../../tests/SparseRecovery.hpp)。

## 修改结果、诊断与归档

先决定新字段属于算法诊断、操作计数、配置快照还是输出文件，避免维护多个口径相同的副本。

- [SweepDiagnosticsJson](../../src/post/SweepDiagnosticsJson.cpp) 负责诊断字段，[RunReportJson](../../src/core/RunReportJson.cpp) 负责运行和时间报告。注明量纲、测量范围、缺失值及兼容方式。新增落盘文件检查[发布器](../../src/app/RunPublisher.cpp)和[文件摘要](../../src/core/RunReport.cpp)，同步[比较](../../scripts/compare_runs.py)、[归档](../../scripts/archive_run.py)、[输出说明](../primitives/output.md)及相应负例。
- 改 VTU 时保持 [sampleCoordinates、buildGrid](../../src/post/VtuWriter.cpp) 与 [vtu::reconstruct](../../src/post/FieldReconstruction.cpp) 的局部点序一致。核对 VTK 边序、面序、单元类型和适用的 `HigherOrderDegrees`。电场由棱元场恢复，磁场按频率和单元复磁导率先逐元计算再平均。保留 `E_real`、`E_imag`、`H_real`、`H_imag`，按[场可视化](../validation/field-visualization.md)读回。

若修改改变了对象寿命、依赖方向或跨模块契约，补充[架构决策](../architecture/README.md#架构决策记录)，并按[变更记录](../changes/README.md)记录当次命令、实际结果和未覆盖范围。
