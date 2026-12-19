# 线性求解器、预条件与扫频策略

`--sweep` 决定在哪些频率建立全阶系统以及如何求响应。`--linear-solver` 决定如何解每个线性系统。因此 `--sweep direct` 也可以配合迭代后端，`--linear-solver direct` 则明确要求 PARDISO。

## MUMPS 输入内存的生命周期

[复对称 MUMPS 后端](../../src/linalg/MumpsBackend.cpp) 在已核实的 MSVC x64、64 位整数 ZMUMPS 5.9.2 集中装配、内存内非 BLR、关闭库内精化与误差分析等条件同时满足时，分析和分解借用输入矩阵的复数值区。分解前后复核控制条件与数值指纹，成功后解绑输入并释放坐标索引。其他配置保留独立值副本及坐标。WCAWE 的原矩阵残差校验和必要的外部回代精化仍然执行。此优化不承诺所有网格的进程峰值均下降。

## 后端路由

[makeSparseSolver](../../src/factory/SparseSolverFactory.cpp) 读取 [Options](../../include/bpfem/core/SimulationConfig.hpp)。使用实际构建特性和 `run.json` 中的后端信息核对一次运行。

| 参数 | 运行行为 |
|---|---|
| `auto` | 默认值。启用 oneMKL 时选择 PARDISO，否则选择 BiCGSTAB。 |
| `direct` | 要求 oneMKL PARDISO，支持 `--pardiso-mode incore` 或 `ooc`。缺少编译支持时报错。 |
| `mumps` | 可选多波前直接法，要求显式配置 MUMPS。可选 `incore`、`ooc`、`blr`。 |
| `bicgstab` | 复数 BiCGSTAB。 |
| `gmres` | 重启式 GMRES，`--gmres-restart` 默认为 30。 |

`BPFEM_USE_MKL=ON` 表示尝试查找 oneMKL。要求构建必须包含它时再设置 `BPFEM_REQUIRE_MKL=ON`。仅设置前者且未找到依赖时，CMake 发出警告并继续构建。MUMPS 由 `BPFEM_USE_MUMPS` 单独启用。Native 下应核对不支持能力的报错，不能据此推断对应后端的数值正确性。

## 预条件

`--precon` 适用于 BiCGSTAB 和 GMRES，可选 `none`（默认）、`jacobi`、`ilu0`、`schwarz`。直接后端忽略预条件并告警。Schwarz 使用重叠子域，`--schwarz-local-solver pardiso|mumps` 指定局部求解器，要求相应构建支持。局部 MUMPS 只支持 `incore` 或 `blr`。迭代矩阵乘选择 `--iterative-spmv mkl` 时须有 oneMKL。

## 扫频与状态

[SweepStrategyFactory.cpp](../../src/factory/SweepStrategyFactory.cpp) 按配置选择 Direct、AWE、GAWE、MGAWE、WCAWE、ALPS 或 VF。默认策略为 Direct。完整矩阵可用于满足条件的 Direct、MGAWE、WCAWE、固定 Block ALPS 和 VF。VF 需要完整矩阵。其余策略的端口与输出范围见[算法映射](algorithm-map.md)。

`SolveResult` 保存场、迭代数、绝对残差、归一化残差与状态。普通线性求解的收敛、降阶基的数值退化、Taylor 近似和 VF 留出误差各有判据，详见[残差说明](../validation/residual-expectations.md)。比较效率时分开统计符号分析、数值分解和 RHS 数量。把多列 RHS 合在一次后端调用中仍需保留列数。

## Direct 的多右端项

[普通端口](../../src/sweep/FullOrderPortSampler.cpp)及[显式 TFE](../../src/sweep/direct/ModalDirect.cpp)的矩阵输出在每个频率建立一个 [FactorizedSolveSession](../../include/bpfem/linalg/FactorizedSolveSession.hpp)。复用数值因子与合并多列回代是两项能力。后者要求当前会话明确支持 `supportsEquivalentBatch()`，默认关闭。

- [MUMPS](../../src/linalg/MumpsBackend.cpp) 在分解后检查实际控制量，仅当 ICNTL(10) 和 ICNTL(11) 都为零时允许合并。
- [PARDISO](../../src/linalg/MklPardisoSolver.cpp) 的既有多列入口暂时把 `iparm_[7]` 从 2 设为 0。Direct 继续逐列回代，保留原迭代改进。ALPS 已有的多 RHS 调用不受本策略影响。
- 迭代法及 VF 采样仍逐列求解。[分批逻辑](../../src/sweep/direct/PortBatch.hpp) 每批最多 4 列，按每列 4 个场长的双精度复向量估算，批内向量预算 128 MiB。单列过大仍单独求解。预算不包括数值因子等后端内存。各列仍按原顺序检查残差、提取 S 参数并触发选中场的回调。

`run.json` 中 `numeric_factorization_count` 统计数值分解次数，`factorized_rhs_solve_count` 统计回代的向量数，`factorized_solve_call_count` 统计后端回代调用次数，`batch_rhs_max` 是最大批大小。

## Block ALPS 的两类多右端项

命令行选 `--sweep alps` 时，默认固定 `block`、12 个块步、完整矩阵。`block` 与 `ritz` 的小型特征问题依赖 oneMKL，即使稀疏后端选用 MUMPS 或迭代法也须启用。无 oneMKL 的构建需显式选用兼容路径，如 `--alps-model pade --s-output legacy`。详见[模型与端口要求](../optimization/alps-sweep/README.md)。

- 离线在一个展开点创建[固定矩阵会话](../../src/sweep/alps/AlpsProjection.cpp)。首块是所有端口的单位入射右端。每次仅将上一步保留的独立方向传给下一步。`solveBatch` 对可复用的直接后端共享同一分解，迭代后端逐列求解。块宽由端口数及消去的相关方向决定，与 Direct 的分批上限和 WCAWE 的环境变量无关。
- 在线在[每个输出频点](../../src/sweep/alps/AlpsMatrix.cpp)组合同一约化矩阵，用 [denseSolveBatch](../../src/fastsweep/LinearAlgebra.cpp) 一次分解求完全部入射列。成功输出 $F$ 个频点时，对应 $F$ 次稠密分解和 $FN$ 个稠密右端。这些工作只在汇总中计一次，不能与全阶稀疏分解或回代相加后当作全阶次数。

## WCAWE 的多右端项

WCAWE 完整矩阵可通过 `BPFEM_WCAWE_BATCH_WIDTH` 请求同阶合并。默认 1，只有字符串 `2` 和 `4` 请求多列。会话需要支持 `supportsCheckedBatch()`，每个解均按原展开点矩阵检查残差。PARDISO 对这条路径保留迭代改进设置，MUMPS 复用前述等价批量条件。小型 PARDISO 系统（维数不超过 8）在调用线程内暂用单线程，结束后恢复。独立矩验证时逐列运行。实际批宽以 `batch_rhs_max` 为准，逐列诊断中的参与次数不能相加代替后端调用次数。适用的构建、线程和额外内存预算见[配对验证](../changes/2026-12-16-wcawe-performance.md)。

[WCAWE 离线递推](../../src/sweep/wcawe/WcaweOffline.cpp)及可选的独立矩检查，会对声明支持残差修正的后端（当前为 MUMPS）逐个检查右端项。若线性残差超差，[固定矩阵会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)复用原分解求解 $A_0\delta=b-A_0x$，更新 $x\leftarrow x+\delta$，再按原方程验收，最多修正两次。通过初检的右端项直接复用已算出的 $A_0x$。合并求解时也只对超差列做单列修正。此机制保持 MUMPS 库内的精化设置、其他算法的回代策略和 WCAWE 阶数不变。实际回代量及失败条件见[稳定性记录](../changes/2026-12-17-mumps-wcawe-stability.md)。
