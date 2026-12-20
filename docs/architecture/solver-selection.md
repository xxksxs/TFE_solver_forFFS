# 线性求解器、预条件与扫频策略

`--sweep` 决定在哪些频率建立全阶系统以及如何求响应。`--linear-solver` 决定每个全阶线性系统由谁求解。例如 `--sweep direct --linear-solver gmres` 表示逐频装配、每频用 GMRES。`--linear-solver direct` 明确请求 PARDISO。复对称方程和原始残差见[线性代数原语](../primitives/linear-algebra.md)。

## 后端路由

[SimulationRunner](../../src/app/SimulationRunner.cpp) 为一次命令创建一个全局后端，交给扫频策略借用，求解结束后在校准和最终导出前销毁。[makeSparseSolver](../../src/factory/SparseSolverFactory.cpp) 依据[配置](../../include/bpfem/core/SimulationConfig.hpp)与实际编译特性选择后端。先看 `run.json` 的 `build`、`runtime`、`linear_solver_backend` 和 `effective_preconditioner`，再对照 `options` 里的请求值。

| `--linear-solver` | 全局后端 | 必要条件和限制 |
|---|---|---|
| `auto`（默认） | 有 oneMKL 选 PARDISO，否则选 BiCGSTAB | 仅启用 MUMPS 的构建仍自动选 BiCGSTAB。不会因某次求解失败自动换库 |
| `direct` | PARDISO | 要求 oneMKL。`--pardiso-mode incore` 为默认，`ooc` 请求外存 |
| `mumps` | ZMUMPS | 要求 MUMPS。`--mumps-mode incore` 为默认，另可选 `ooc` 或 `blr` |
| `gmres` | 重启 GMRES | 原生可用，`--gmres-restart` 默认 30 |
| `bicgstab` | BiCGSTAB | 原生可用，短递推 |

[构建入口](../../cmake/Backends.cmake)默认尝试查找 oneMKL。`BPFEM_USE_MKL=ON` 且未找到库时可发出警告继续。要求必须找到时同时设置 `BPFEM_REQUIRE_MKL=ON`。`BPFEM_USE_MUMPS` 默认关闭，开启需提供顺序 ZMUMPS 头文件、库和相关依赖。强制选择缺失后端时运行报错。MUMPS 的 BLAS 依赖即使来自 Intel，也不能由此断定已编入 PARDISO。`build` 中 MUMPS 版本标识来自头文件，另留链接记录、实际运行库版本和哈希以便复验。

**整数宽度。** `MKL_INT` 由 oneMKL 接口决定，公共头与链接库必须一致。`MUMPS_INT` 宽度由 MUMPS 构建决定，`nnz` 使用 `MUMPS_INT8`。两库的整数选项和依赖需分别核对。x64 进程、ILP64 库和项目 CSR 下标是三件事。共享 CSR 仍按 `int` 检查维数和上三角槽数，ILU(0) 另查完整图容量。变更 ABI 时用独立构建目录重建全部依赖者。不要仅给单个翻译单元定义宏。

## 预条件

`--precon none|jacobi|ilu0|schwarz` 默认 `none`，仅 GMRES 和 BiCGSTAB 装配右预条件器。直接后端忽略非空预条件并向标准错误流告警。Schwarz 由重叠代数子域和各域的局部直解组成，默认用局部 PARDISO。局部 MUMPS 支持 `incore` 和 `blr`。`--iterative-spmv mkl` 需要 oneMKL，工厂在路由前检查这一点。迭代判停、投入的子域工作、工作区与可运行示例见[迭代算法与限制加性 Schwarz](../algorithms/iterative.md)。

## 扫频与状态

[扫频工厂](../../src/factory/SweepStrategyFactory.cpp) 默认选择 Direct。完整矩阵的支持条件由[参数校验](../../src/app/CommandLineValidation.cpp)和模型检查共同决定。VF 及 ALPS 的 `block`、`ritz` 还要使用 oneMKL 的稠密算法，即使全局稀疏后端另选 MUMPS 或迭代法。原生构建可按模型使用 `--sweep alps --alps-model pade --s-output legacy`。各算法的端口支持见[算法映射](algorithm-map.md)。

[ISparseSolver](../../include/bpfem/linalg/ISparseSolver.hpp) 面向一次 `solve(A,b,cfg)`。[IFactorizedSparseSolver](../../include/bpfem/linalg/IFactorizedSparseSolver.hpp) 另外提供可复用数值因子、批量回代、显式清理和累计统计。[FactorizedSolveSession](../../include/bpfem/linalg/FactorizedSolveSession.hpp) 在固定矩阵上统一调度。

1. 会话借用后端和不可变矩阵，复制配置。构造时独占同一后端的会话标记。直接法立即 `factorize`，迭代法 `beginMatrix`。构造失败释放标记。调用者应保证两个被借用对象存活，禁止在会话内旁路调用后端、更换矩阵内容或并发回代。
2. `solve`、`solveBatch` 复用已有准备。直接后端的低层回代可返回 `unchecked`，默认会话按原方程逐列补验。迭代法每列独立求解并自行验收。已有判定的解不再自动重算，`solveWithProduct` 可能返回空乘积。带乘积接口还要求传入同一矩阵对象。
3. 析构时迭代后端调用 `endMatrix`，直接后端保留因子供下一步管理，随后释放会话标记。`clearFactorization` 丢弃因子和分析状态，累计计数保留。下次矩阵数值不同，即使图相同也须重新分解。`rememberPatternForReuse` 在当前 PARDISO 封装中是兼容空操作。

普通线性验收的 `--tolerance` 默认 $10^{-7}$，直接法也检查。`--max-iterations` 默认 400，只限制迭代法。WCAWE 的展开点使用更严的限制，见下文。线性系统收敛、矩递推退化、ROM 逐频真实残差及 VF 留出误差分别检查，参见[残差与报告状态](../validation/residual-expectations.md)。

两个直接后端均在调用数值内核前拒绝零维、无存储条目的矩阵、非有限矩阵值与非有限 RHS。替换矩阵失败后不能继续使用旧数值因子。拒绝单个非法 RHS 批次不会消费回代计数。固定矩阵会话借用具名矩阵，编译器拒绝直接传入临时矩阵。作用域中须保持矩阵和求解器存活，不能在两次回代之间更改矩阵数据。

## PARDISO 的分析与精化

[PardisoBackend](../../src/linalg/PardisoBackend.cpp)持有 [MklPardisoSolver](../../src/linalg/MklPardisoSolver.cpp)。矩阵类型 `mtype=6`，零基上三角 CSR，复数不共轭。下表采用 [oneMKL C 接口](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2025-2/pardiso.html)及[零基 iparm 下标](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2025-2/pardiso-iparm-parameter.html)。

| 阶段 | 当前实现及边界 |
|---|---|
| 11，分析 | `iparm[1]=2` 请求 METIS 嵌套剖分，`[10]=[12]=1` 启用缩放和加权匹配，`[26]=[34]=1` 启用整数结构检查和零基索引。首次分析传入实际数值。后续维数、行偏移及列号逐项相同才跳过 11。新频率不会重新选择基于数值的初始匹配，极端尺度变化时应独立比较新建后端的结果 |
| 22，数值分解 | 每次 `factorize` 更新自有数值快照并重新分解，`iparm[9]=13` 控制小主元扰动尺度。没有把同图视为同一数值矩阵 |
| 33，回代 | RHS 按列连续打包。单列解直接写入返回向量，多列用连续缓冲再拆列。单列与受检批量保留 `iparm[7]=2`。普通多列批临时设为 0，调用后恢复。当前 `iparm[20]=0`，有扰动主元时库仍可能执行精化，不能从 `[7]` 推算实际步数 |
| −1，释放 | 换图、显式清理、对象析构和库错误路径释放状态。分析失败时即使尚未标为成功，只要 `pt` 已部分分配也先请求释放，再清空自有数组 |

系统维数不超过 8 时，分析、分解、回代和释放在调用线程内临时限为 1 线程，退出恢复。`--pardiso-mode ooc` 仅允许使用带 oneMKL 的 `direct` 或 `auto`。封装设置 `iparm[23]=1`、`[59]=2`。`PardisoScratch` 尊重调用者提供的 `MKL_PARDISO_OOC_FILE_NAME`，否则临时在本次暂存目录设置 `pardiso-ooc/factors` 前缀并在作用域结束后清理自身设置。环境变量为进程级，同进程并行运行要隔离。实际磁盘访问、峰值和耗时应另行测量。

## MUMPS 输入内存的生命周期

[复对称 MUMPS 后端](../../src/linalg/MumpsBackend.cpp)使用集中装配 `sym=2`、`par=1`，将零基上三角 CSR 的 $(i,j,a)$ 转成一基下三角 COO 的 $(j+1,i+1,a)$。每次分解先销毁旧状态，再创建临时 `State`，依次执行 job −1、1、2。完整成功后才交付状态。与 PARDISO 跨频复用分析的策略有区别。job 3 就地覆盖已打包的 RHS，解复制到返回值后该缓冲可复用。库返回负 `INFOG(1)` 时报告 job、`INFOG(1)` 与 `INFOG(2)`。回代报错先解绑 RHS 再丢弃状态。析构调用 job −2。

下面采用 [MUMPS 5.9.2 用户指南](https://mumps-solver.org/doc/userguide_5.9.2.pdf) 的一基编号，C 的 `icntl[k-1]` 对应 `ICNTL(k)`。封装将 `ICNTL(48)` 置零，未显式选择排序、缩放或主元阈值。要判定库实际选择，需读取同一运行的原生统计。顺序 MPI 版本也可能调用有线程的数值内核。

| 模式 | 控制与存储 |
|---|---|
| `incore` | `ICNTL(22)=0`、`ICNTL(35)=0`。下述条件满足才借用数值区 |
| `ooc` | `ICNTL(22)=1`。检查工作目录存在且路径可放入库的临时目录字段，按本次运行生成前缀。保留独立 COO 副本。外存模式仍需内存工作区 |
| `blr` | `ICNTL(35)=2`。`--mumps-blr-tolerance` 默认 $10^{-10}$，要求 $0<t<1$，传给 `CNTL(7)` 用于块低秩压缩。它与线性残差容差相互独立。压缩可能改变精度，仍须逐列复核 |

`canBorrowInput` 仅在 MSVC x64、非 Clang、`MUMPS_INTSIZE64`、复数布局匹配、头文件与运行实例版本均为 5.9.2、集中装配、内存内非 BLR 且 `ICNTL(10)` 与 `ICNTL(11)` 都为零等条件成立时借用原矩阵数值。job 2 成功后再次核对条件和原始数值字节指纹，解绑值指针并释放行列坐标。若复核失败则拒绝该分解。其他路径自始持有独立数值和坐标直至 job −2。指南 5.4.2.1 给出集中装配格式，5.21.3 在恢复实例的说明中指出，启用精化或误差分析时求解仍依赖原始矩阵。本后端不执行实例保存或恢复。外层仍持有原 CSR 以验收原始方程。

若上三角有 $z$ 个槽、库整数 8 字节、每个双精度复数 16 字节，单独 COO 两个坐标数组合计 $16z$ 字节，独立值数组另计 $16z$ 字节。借用可避免这份值副本，分解期间仍保留坐标。若峰值发生在分解中，分解后释放坐标不能消除已发生的峰值。分解填充、波前工作区、持有的基向量和输出缓冲仍需实测。

**复杂度边界。** 两家后端检查或转换输入需 $O(n+z)$。设全秩因子共存储 $L$ 项，$p$ 为同批 RHS 数。在常规稀疏三角回代模型下，计算量约为 $O(pL)$，打包和结果向量需 $O(np)$ 空间。分解时间随消元树、填充和主元变化，不能只按 $z$ 估计。例如多波前法中，稠密前沿阶数为 $f_i$、消去 $r_i$ 个主元时，主要消去与更新工作可按 $O(\sum_i r_i f_i^2)$ 估算。块低秩、外存读写、库内精化和额外修正需要另计。

## Direct 的多右端项

[普通端口](../../src/sweep/FullOrderPortSampler.cpp)及[显式 TFE](../../src/sweep/direct/ModalDirect.cpp)矩阵输出每频率建立一个会话。逐列共用同一分解和合并多列回代是两项能力。`supportsEquivalentBatch()` 默认关闭，只有后端明确保证批量与单列的精化策略相容时才合并。

- MUMPS 读分解后的实际 `ICNTL(10)` 和 `ICNTL(11)`，两者均为 0 时允许合并。PARDISO 普通批量会调整精化设置，Direct 保留逐列回代。
- 迭代法及 VF 采样逐列求解。[分批逻辑](../../src/sweep/PortBatch.hpp)最多 4 列，预算 128 MiB，按每列 4 个场长的双精度复向量估算。超过单列预算仍要求解该列。该预算不包含库内数值因子，也不是进程峰值上限。
- 设 $F$ 个逐频全阶系统、$p$ 路入射，无额外求解时全局直接法做 $F$ 次数值分解、$Fp$ 个回代向量。若各点的批宽上限均为 $w$，调用次数为 $F\lceil p/w\rceil$。各列仍独立验收并按入射顺序提取 S 参数。普通兼容单列直接调用 `solve`。装配、回调和逐频计时边界见 [Direct](../algorithms/direct.md)。

## AWE、GAWE 与 MGAWE 的展开矩阵

[AWE 的矩生成入口](../../src/fastsweep/PolynomialPortMomentBuilder.cpp)对同一展开矩阵复用会话。[GAWE](../../src/sweep/gawe/GaweSweep.cpp)将唯一展开点委托给 [MGAWE 的离线构建](../../src/sweep/mgawe/MgaweOffline.cpp)，由后者持有该点会话。[普通 MGAWE 矩阵路径](../../src/sweep/mgawe/MgaweMatrix.cpp)对本次同展开点的入射组复用一个会话。切比雪夫模型在分解前对常数项和首个 RHS 作修正，不能直接拿精确频率矩阵的旧数值因子替代。[显式 MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp)在各展开点内逐列求解，完成最后一个展开点后可按调用者意图释放直接因子。报告时区分展开点、实际执行的矩求解、保留方向与输出频点。

## WCAWE 的多右端项

[完整矩阵](../../src/sweep/wcawe/WcaweMatrix.cpp)可通过 `BPFEM_WCAWE_BATCH_WIDTH` 请求同阶合并。默认 1，只有字符串 `2` 和 `4` 请求多列。独立矩验证时逐列运行。[批宽限制](../../src/sweep/wcawe/WcaweExpansion.hpp)按额外每列 $n(q+7)+2q^2$ 个复数预算，$q$ 为请求阶数，额外总预算为 640 MiB。宽 4 可缩为 2 或 1，剩 3 列时按 2 加 1 处理。

- 会话要求 `supportsCheckedBatch()`。MUMPS 复用前述等价批量条件。PARDISO 的受检批量限于 Win64、`MKL_ILP64`、oneMKL 运行时版本三元组 `2025/0/3`、已完成内存内分解、$n>8$、PARDISO 域线程数为 1、2 或 4 且不超过 $n$、`iparm[7]=2`。批量保持该设置。实测范围见[配对记录](../changes/2026-12-16-wcawe-performance.md)。
- [离线递推和独立矩检查](../../src/sweep/wcawe/WcaweOffline.cpp)逐 RHS 检查原始展开方程 $A_0x=b$，门槛为 $\min(\texttt{--tolerance},10^{-10})$。仅对声明支持外部修正的后端（当前为 MUMPS），状态为 `residual_too_large` 时，复用因子求 $A_0\delta=b-A_0x$，令 $x\leftarrow x+\delta$，再以原 $A_0,b$ 验收，至多两次。已达标列直接复用 $A_0x$，批内仅超差列做单列修正。非有限、分解失败或修正后仍超差均不放行。
- 有逐项记录时，[诊断](../../src/post/SweepDiagnosticsJson.cpp)中的 `wcawe_linear_solves` 给出入射列、逻辑 RHS 序号、是否独立矩检查、初末相对残差和修正次数。全局直接法同一统计范围内，`wcawe_logical_rhs_count` 加 `wcawe_refinement_rhs_count` 等于实际回代向量数。外部修正不会增加模型阶数或展开点。在线频点的原方程误差另查 `residual_samples`。参见[精化与失败记录](../changes/2026-12-17-mumps-wcawe-stability.md)。

## Block ALPS 的两类多右端项

`--sweep alps` 默认 `block`、12 个块步、矩阵输出。独立的端口拟合和选模开关见[ALPS 自适应](../algorithms/alps-adaptive.md)。旧 `--alps-adaptive` 与这两项的支持路径不同，组合限制见[模型与端口要求](../optimization/alps-sweep/README.md)。

- [离线建基](../../src/sweep/alps/AlpsProjection.cpp)使用固定矩阵会话。矩阵模式首块来自全部端口的单位入射，后续块宽受方向相关性和停机条件影响。使用普通 `solveBatch`，直接后端共享分解，迭代后端逐列求解。块宽独立于 Direct 分批和 WCAWE 环境变量。[BacksolveWindow](../../src/sweep/BacksolveWindow.hpp)对会话期间的累计工作量取差值。
- [矩阵路径](../../src/sweep/alps/AlpsMatrix.cpp)建基后释放直接因子。在线每个频点组合同一约化方程，用 [denseSolveBatch](../../src/fastsweep/LinearAlgebra.cpp) 一次消元处理全部入射。正式输出 $F$ 个频点时，常规在线解对应 $F$ 次稠密分解、$Fp$ 个稠密 RHS。自适应筛选和压缩预检还会调用额外的稠密求解，归入离线工作，不能并入全阶稀疏计数。

## 统计、计时和内存

以同一运行的 [run.json 和 timing.json 写入点](../../src/core/RunReportJson.cpp)为准。计数作用域为全局后端实例，跨 `clearFactorization` 保留。迭代法的全局直接项为 0，即使 Schwarz 实际做了局部分解。每列的共享批参与次数不能相加代替后端调用次数。

| 字段 | 如何解读 |
|---|---|
| `problem.system_count`、`system_rows_min/max`、`stored_upper_entries_min/max` | 全阶求解入口观测次数、维数和上三角槽范围，含结构零。一次固定矩阵会话记一次，普通 Direct 单列单独观测。既不能据此求迭代次数，也不能推出填充 |
| `symbolic_analysis_count`、`numeric_factorization_count` | 成功完成的分析和数值分解次数。PARDISO 可复用同图分析，MUMPS 每次新建分解都重做分析 |
| `factorized_rhs_solve_count`、`factorized_solve_call_count`、`batch_rhs_max` | 成功的回代向量数、后端回代调用数、最大实际列数。库内精化不产生外层调用计数，WCAWE 外部精化会增加调用和向量数 |
| `symbolic_analysis_s`、`numeric_factorization_s`、`factorized_rhs_solve_s` | 对应库调用的墙钟秒数，未完整覆盖格式转换、打包、场复制及原始残差。PARDISO 在检查错误码前累计时长，MUMPS 在调用正常返回后累计。失败时仅有部分记录 |
| `profile.linear_residual`、`profile.sparse_multiply` | [RunProfile](../../include/bpfem/core/RunProfile.hpp) 对调用线程的嵌套计时。验收内的原生乘法计入两处，`null` 表示未观测。不可与离线、在线或阶段总时间直接求和 |
| `estimated_solver_peak_kib` | 仅 PARDISO 从分析输出取历史最大估计。内存内取 `max(iparm[14], iparm[15] + iparm[16])`，外存改用 `[62]` 估算最低 RAM 需求。其他后端的 0 不能解释为没有内存开销 |
| `peak_memory_mb`、`phases[].end_peak_mb` | [进程采样](../../src/core/Logger.cpp)按 [RunPublisher](../../src/app/RunPublisher.cpp) 除以 $2^{20}$，为 MiB。Windows 使用本进程峰值工作集，Linux 使用 `VmHWM`，macOS 以当前驻留量代填。各阶段末是截至当时的累计高水位或平台替代值，不代表阶段内独立峰值。十进制 GB 需乘 $2^{20}/10^9$ |

`total_elapsed_s` 从创建发布器、解析参数前开始，到成功写出结果并打印摘要后的资源采样。最终日志关闭、JSON 侧文件写出及目录发布在其后。`total_assemble_s` 和 `total_solve_s` 只求和逐频上报值。没有逐频统计的降阶策略应分列 `offline_build_s`、`online_sweep_s` 和总耗时。对照时保留线程上限、输出范围、检查开关与端口条件。

**填充与峰值分析。** 常规 JSON 未给出逐阶段实际因子非零数、波前或分解独立峰值。若另做原生探针，PARDISO 的 `iparm[17]` 要标明产生值的阶段，输入哨兵 −1 无法作为测量值。MUMPS 按[指南第 7 节](https://mumps-solver.org/doc/userguide_5.9.2.pdf#page=107)区分 `INFOG(29)` 的全秩因子条目、`INFOG(35)` 的含 BLR 压缩有效条目、`INFO(9)` 的本处理器因子存储量以及 `INFO(11)` 的本处理器最大波前阶。全局最大波前阶见 `INFOG(11)`。前三项若为负值按绝对值乘一百万还原。库内估计和进程实测分开报告。

## 故障定位与回归

1. 先看 `status`、`run.log` 和失败目录中的 `run.crash.log`。区分输入或能力检查失败、分析失败、数值分解失败、回代失败及原系统验收超差。扫频抛异常时应用会尝试在后端销毁前记录已完成的工作，再抛出原异常。失败时即使存在 `timing.json`，也要结合两份报告的 `fatal` 状态解读，仅作故障证据。早期版本的 0 可能来自尚未采集计数。
2. 对奇异或非有限结果，先查几何与约束、未连接自由度、波端口迹、单位和尺度，再分辨库错误码与物理模型。对同图不同值，比较重建分析与保留分析。对批量差异，固定 RHS 并核查列顺序、精化策略和逐列原始残差。
3. 在已配置、构建完成的仓库根目录执行下列命令。先看实际注册名单，`cli_*` 需要 Python 测试，直接法项按构建特性注册。核心测试见[稀疏求解](../../tests/sparse_solver_tests.cpp)、[MUMPS 生命周期](../../tests/MumpsWorkspace.hpp)、[批量与复用](../../tests/fastsweep/SolverLifecycle.cpp)和[命令行](../../tests/cli_smoke.py)。

```powershell
ctest --test-dir build -C Release -N -R '^(sparse_solver_tests|fastsweep_tests|cli_(direct|gmres|mumps))$'
ctest --test-dir build -C Release -R '^(sparse_solver_tests|fastsweep_tests|cli_(direct|gmres|mumps))$' --output-on-failure --no-tests=error
```

历史单模波导对照见本地 `../integrate20/lin/both/cli-matrix-phase2/manifest.csv`。9.5 GHz、最低阶、双入射、$10^{-10}$ 线性容差时，两家均分析和分解各 1 次、回代 2 个向量。PARDISO 调用 2 次、峰值批宽 1，MUMPS 调用 1 次、峰值批宽 2。两列最大相对残差分别为 $2.1443\times10^{-15}$、$1.4081\times10^{-14}$，四通道最大复数 S 差 $2.4651\times10^{-15}$。该记录检验的是这一版的单频解与分批行为。其他配置、BLR 大网格压缩和峰值变化需要各自的配对数据。
