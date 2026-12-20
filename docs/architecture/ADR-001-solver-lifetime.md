# ADR 001 · 固定矩阵会话与全阶数据的释放时机

**状态**　对现行实现的追溯记录。适用于进程内的有限元装配、线性求解和降阶投影。这里记录资源管理的选择和代价，未改变算法、默认参数或精度约定。

## 要解决的问题

同一展开点的多个入射列和矩递推可以共用数值因子。跨频后即便非零位置相同，矩阵值也可能变化。另一方面，单元积分、原维 CSR、后端副本、因子、降阶基和输出场会在某些阶段同时驻留。仅看求解结束时的工作集，无法解释峰值。

## 当前选择

一次运行拥有一个准备好的模型。每个固定算子有一个[求解会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)。直接后端分解一次后可连续回代，迭代后端在 `beginMatrix` 与 `endMatrix` 之间复用算子和预条件。会话退出时释放对后端的独占使用权。直接后端中的因子还可以存留，直至主动清理、重新分解或后端析构。

```text
Mesh + EdgeTopology + modes
  └─ ElementData ──┬─→ 普通逐频 CSR                          ┐
                   ├─→ 体 K/M + 稀疏端口 → 展开矩阵         ├─→ 会话 → RHS 解
                   └─→ 显式替换 → 紧凑 K/M → 紧凑矩阵        ┘       │
                            ┌───────────────────────────────────────┘
                            ├─→ 全阶端口观测 → S / VF 样本
                            └─→ 矩或块基 → 投影 → 约化求解 → S
                                           └─→ 保留必要基与映射时可恢复场
```

三种装配路径按策略选用。单独构建的 `buildMassAndPorts()` 缺少刚度矩阵，只适用于另行装配常数项的路径。需要检验完整物理残差时必须保留或重建相应算子。

### 哪些数据会同时占用内存

令 $T$ 为四面体数，$d$ 为单元自由度数，$n$ 为当前求解空间维数，$z$ 为上三角 CSR 槽位数，$r$ 为保留秩，$P$ 为信号通道数，$F$ 为输出点数。以下仅估算有效数组，不含容量余量、分配器开销、库内工作区和进程其他内存。

| 数据 | 数量级和释放条件 |
|---|---|
| [单元积分](../../src/fem/ElementIntegration.cpp) | 两份几何上三角共 $T d(d+1)$ 个 `double`，另有材料系数。$d=6$ 或 $20$。普通多频装配可留用，显式单元变换摘下快照。所有读者释放后才能回收 |
| [固定图 CSR](../../src/linalg/SparseMatrix.cpp) | 图保存 $n+1$ 个行偏移和 $z$ 个列号。每个数值矩阵有 $z$ 个复数槽，含显式零。K、M 共享图时仍各有独立数值。建图还会暂存按行去重的列集合 |
| [PARDISO](../../src/linalg/MklPardisoSolver.cpp) | 保存后端索引和矩阵值副本供分析、分解及精化。`hasSamePattern` 比对结构后可跳过 phase 11，每次新分解仍执行 phase 22。回代另用打包 RHS，多列还有连续解缓冲。`release` 结束内部句柄并释放数组 |
| [MUMPS](../../src/linalg/MumpsBackend.cpp) | 每次分解重建一基下三角 COO。通用路径把行、列、数值持有到 job −2。只有 `canBorrowInput` 的 ABI、版本、模式和控制项均满足时，才在 job 1/2 借用原复数值，校验后解除借用并释放行列数组。job 3 使用独立可写 RHS。不可把该特例推广到外存、BLR 或其他运行库 |
| [迭代算子](../../src/linalg/IterativeOperator.cpp) | 原生乘法借用矩阵。MKL 乘法另有索引、数值及输入输出缓冲。GMRES 还需重启基和 Hessenberg 矩阵。[Schwarz](../../src/linalg/PreconSchwarz.cpp) 为各重叠子域持有局部求解器，不能仅用全局 $z$ 预测占用 |
| 投影、观测和写出 | 一组基约有 $nr$ 个复数。多组同时驻留时按各组实际维数相加。完整矩阵结果有 $FP^2$ 个复数。选定场按输出点同步交付，VTU 网格与采样数组会增加瞬时占用 |

### 策略的最后一个使用者

| 路径 | 共享内容与释放点 |
|---|---|
| [Direct 与全阶采样](../../src/sweep/FullOrderPortSampler.cpp) | 每个频率一份矩阵，按入射列生成右端。普通 Direct 只在后端声明等价时按[内存预算](../../src/sweep/PortBatch.hpp)合批。VF 导数采样可能同时保存该频率所有列的场 |
| [MGAWE 矩阵](../../src/sweep/mgawe/MgaweMatrix.cpp) | 同轮请求同一展开点的入射列共用一次会话，各列独立积累基。自适应扩基通过 `releaseBasis` 取回存储，同时使旧投影失效。[显式 MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp) 在全部点和列完成后，按 `releaseAfterLastFullOrderSolve` 决定是否清理因子 |
| [WCAWE 矩阵](../../src/sweep/wcawe/WcaweMatrix.cpp) | 同一中心矩阵分解供各列使用，递推和基按列独立。组宽受后端能力、矩检查和[额外向量预算](../../src/sweep/wcawe/WcaweExpansion.hpp)限制。显式电场迹路径在最后一组构基后结束会话并清理因子。每列写完诊断后释放该列的基 |
| [Block ALPS 矩阵](../../src/sweep/alps/AlpsMatrix.cpp) | 所有入射共享同一组基。构基会话结束后清理因子。选模候选接受时暂存原始前缀，实际重投影预检通过或恢复前缀后释放备份。仅求网络参数且未请求真实残差时，投影后释放不再需要的全阶数据 |
| [CLI 导出](../../src/app/SimulationRunner.cpp) | `executeSweep` 返回后，策略和后端已析构。`writeResults` 仍可使用模型做端口校准和末场写出。逐频场及部分诊断此前已在求解期间写出 |

库调用者不要假设所有策略结束后都能继续回代。`SweepContext::releaseAfterLastFullOrderSolve` 默认关闭，CLI 设为真。显式 MGAWE 读取这个开关。Block ALPS 矩阵和显式 WCAWE 矩阵各有主动清理点。需要确定因子寿命时，直接管理固定矩阵会话。

## 备选方案与代价

- 每列重装配、重分解可以减少同时持有的列状态，但会重复相同的全阶工作。先按列分组处理与输出，再考虑缩小批宽。
- 为所有算法长期保留全部因子与场，便于事后增加右端或提取场，但会把分解工作区、基、模型和写出成本叠加。需要额外输出时在运行前声明。
- 跨运行缓存全阶模型需要把网格、材料、截面、极性、边界、编号、算法和版本全部纳入有效性判据。当前按运行隔离。新增持久缓存前，应先量化重复工作的收益，并设计逐项失效测试。

## 怎样复核修改

1. 用 [TfeEquivalence](../../tests/fastsweep/TfeEquivalence.cpp) 核实旧读者持有快照时的变换和重新装配。用 [SolverLifecycle](../../tests/fastsweep/SolverLifecycle.cpp) 和[稀疏后端测试](../../tests/sparse_solver_tests.cpp)核实会话互斥、批次尾列、失败恢复与因子有效期。
2. 在同一工程、网格、频点、端口、精度及场设置下，对照复数 S、原系统残差、实际维数与分解和回代计数。带场和真实残差的路径单独覆盖。不要通过关闭验证来证明内存下降。
3. 对照[运行报告](../../src/core/RunReportJson.cpp)和[内存采集](../../src/core/Logger.cpp)。进程峰值、阶段结束时的驻留量与库内估算分别报告。各项计时可能嵌套，详见[运行时测量](../overview/runtime-flow.md#时间和内存如何解释)。历史证据见[分解与内存优化](../changes/2026-12-17-sparse-performance.md)，新配置需重新测量。
