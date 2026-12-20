# 线性代数原语

本页定义全阶方程的坐标、稀疏存储、乘积与验收条件。后端和批量回代见[求解器选择](../architecture/solver-selection.md)，Krylov 递推与预条件见[迭代求解](../algorithms/iterative.md)。

## 先确定坐标与对称性

固定频率和端口模型，记 $A\in\mathbb C^{n\times n}$，$X,B\in\mathbb C^{n\times p}$，$AX=B$。第 $j$ 列表示一个右端项。只有单位端口入射矩阵中，第 $j$ 列才直接对应第 $j$ 个入射通道。矩递推、独立矩检查和精化还会生成其他右端项。

| 方程 | 维数与解的含义 | 源码 |
|---|---|---|
| 普通全空间 | $n=$ `EdgeTopology::edgeCount()`。最低阶每四面体 6 个局部自由度，一阶 20 个。后者含面自由度，几何边数另查 `geometricEdgeCount()`。PEC 行仍在方程内 | [拓扑](../../src/fem/EdgeTopology.cpp)与[装配](../../src/fem/FEMAssembler.cpp) |
| 显式模态 TFE | $n=n_{\rm int}+n_{\rm mode}$。前段为内部自由度，尾段按该路径的模态坐标定义。用对应变换恢复全场。WCAWE 的 `ElectricTrace` 使用未施加功率缩放的电场迹坐标，不能直接套用模态 Direct 的尾段系数提取式 | [ModalSystem](../../src/tfe/ModalSystem.cpp)、[模态 Direct](../../src/sweep/direct/ModalDirect.cpp)、[WCAWE 展开矩阵](../../src/sweep/wcawe/WcaweMatrix.cpp) |
| 降阶方程 | 保留 $q$ 个方向后求 $q$ 维复系数，重构场和全阶残差需回到相同全阶坐标。小矩阵通常采用一般稠密存储 | [GalerkinReducedModel](../../src/fastsweep/GalerkinReducedModel.cpp)与[投影测试](../../tests/fastsweep/GalerkinProjection.cpp) |

全阶稀疏接口只表达 **复对称** $A^T=A$。对复损耗和辐射项，通常 $A^H\ne A$。上三角一个非对角元 $a_{ij}$ 应同时产生 $y_i\mathrel{+}=a_{ij}x_j$ 和 $y_j\mathrel{+}=a_{ij}x_i$。不可共轭第二项，也不可把一个一般非对称算子折叠到本接口。复对称性本身不保证可逆、正定或迭代收敛。

### 三类乘积

| 用途 | 运算与理由 | 定位 |
|---|---|---|
| 互易双线性型、实端口迹与场的收缩 | `bilinear(a,b)` 求 $a^Tb$。例如 $v=(1,\mathrm i)^T$ 时 $v^Tv=0$，不能用来定义欧氏长度 | [LinearAlgebra.cpp](../../src/fastsweep/LinearAlgebra.cpp)、[波端口](../../src/bc/WavePortBC.cpp) |
| 欧氏正交、误差范数 | `hdot(a,b)` 求 $a^Hb$。同例 $v^Hv=2$。GMRES 的 Arnoldi 正交与 BiCGSTAB 的点积均共轭第一向量 | [GMRES](../../src/linalg/GmresSolver.cpp)、[BiCGSTAB](../../src/linalg/BiCGStabSolver.cpp) |
| 降阶试验空间 | $V^TAV$ 仍然复对称。$V^HAV$ 一般既不对称也不厄米。不能从基向量满足 $V^HV\simeq I$ 推断试验空间的取法 | [WCAWE](../../src/sweep/wcawe/WcaweProjection.cpp) 使用转置投影，[普通 MGAWE](../../src/sweep/mgawe/MgaweOffline.cpp)按模型选择，[模态 MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp) 使用共轭转置，[Block ALPS](../../src/sweep/alps/AlpsProjection.cpp)另有双线性型 |

例如实对称 $K,M$ 经 $V^H K V,V^H M V$ 投影仍厄米，可以共轭补齐另一半。对 $\mathrm i\,y\,ww^T$ 的投影应先处理向量收缩，再乘复系数。对整个和式共轭补齐会翻转辐射项的虚部。核对时用含虚部的交叉项和相位，只用实矩阵和实向量无法区分两种转置。

## SparseMatrix

[声明](../../include/bpfem/linalg/SparseMatrix.hpp)与[实现](../../src/linalg/SparseMatrix.cpp)使用零基上三角 CSR。设上三角有 $z$ 个存储槽，其中 $d$ 个对角槽。按结构展开共有 $2z-d$ 个槽，含显式零。`values().size()` 表示 $z$，与数学非零数、分解填充数分别统计。

- `rowOffsets` 长度 $n+1$，从 0 非递减至 $z$。第 $i$ 行占半开区间 $[r_i,r_{i+1})$，列号严格递增且 $i\le j<n$。行可空，对角存在时一定是首槽。`columnIndices` 和 `values` 等长。
- [索引检查](../../include/bpfem/linalg/detail/CsrIndex.hpp)要求 $n,z\le\texttt{INT\_MAX}$。ILU(0) 还需 $2z-d$ 能用 `int` 表示。切换库的 ILP64 接口不会扩大共享 CSR 的范围。
- `add(i,j,v)` 将坐标折叠为 $(\min(i,j),\max(i,j))$ 后累加。仅遍历局部矩阵的一半，局部顺序与全局编号顺序可以不同。若把对称的两半都传给 `add`，非对角贡献将加倍。

| 装配方式 | 数据生命周期 | 代价和失效条件 |
|---|---|---|
| 固定图 | `createPattern` 按行排序去重并检查上三角范围。`SparseMatrix(pattern)` 再校验共享图并创建独立零值区、前行耦合标记。拷贝矩阵共享只读索引，数值区各自持有 | 校验 $O(n+z)$。独立 `slot` 查询会检查所访问行的边界，但调用者须保证行内已排序。`slot` 在长度 $d_i$ 的行内二分，`addAt` 对原图槽直接累加。`addAt` 能检查下标，无法识别另一个图上同号槽。外部不得保留可写别名修改已交付的图 |
| 动态图 | `SparseMatrix(n)` 按行用哈希表累加，`compress` 排序并丢弃精确零。读 CSR 或乘向量时会按需压缩，后续装配重新使缓存失效。哈希表仍保留 | 在每行有 $u_i$ 个候选键时，压缩约需 $O(n+\sum_i u_i\log(1+u_i))$。抵消成零会改变图。禁止复用固定槽号或跨改写持有数组引用 |

`multiply(x,out)` 检查长度，原地调用使用临时向量，其余调用复用输出存储。先接收前行散射，再处理本行对角和严格上三角。空行也可能已收到贡献。成对加载保持逐项累加顺序。一次原生乘法耗时 $O(n+z)$，输出需要 $O(n)$ 空间。动态矩阵的 `const` 读取可能写入压缩缓存，应先完成装配和压缩，再交给只读使用者。历史测量见[矩阵乘与批宽对照](../changes/2026-12-16-wcawe-performance.md)。

## RHS 向量和装配边界

普通频域路径把材料系数与几何积分组合。取 $k_0=2\pi f/c_0$、$\omega=2\pi f$，对有效正频率，体单元的主要项为

$$
 A_e(f)=\mu_{r,e}^{-1} K_e^{\rm geo}
 -k_0^2\left(\varepsilon_{r,e}-\frac{\mathrm i\sigma_e}{\omega\varepsilon_0}\right) M_e^{\rm geo}.
$$

[assembleFrequency](../../src/fem/FEMAssembler.cpp) 使用缓存的相对材料量并保护极小分母。单元方向已包含在基函数和积分的对应关系中。求解器不再给边乘符号。单元局部宽度为 $l$ 时，每个四面体至多访问 $l(l+1)/2$ 对槽。普通边界加载中，[applyOneMode](../../src/bc/WavePortBC.cpp) 对实迹 $w$ 添加 $cww^T$、$2caw$，$c$ 已含导纳与分支所需因子，$a$ 已含入射幅相和归一化。含 $s$ 个有效迹项的一个模态最多增加 $s(s+1)/2$ 次累加。普通 Direct 完整矩阵路径随矩阵装配首个单位右端，后续列由 `buildUnitPortRhs` 构造。物理分支及校准见[端口说明](../algorithms/ports.md)。

[显式变换](../../src/tfe/ModalElementAssembly.cpp)直接累加 $T_e^T K_e T_e$ 和 $T_e^T M_e T_e$。从两个不同局部自由度折叠到同一紧凑对角槽时，局部非对角元两半都贡献，权重乘 2。不同紧凑列之间由上三角镜像补全，只加一次。不能把该倍数移入通用 `SparseMatrix::add`。见[显式变换对照](../../tests/fastsweep/TfeEquivalence.cpp)。

[PEC 消元](../../src/fem/PecConstraints.cpp)在体积分及波端口写入前过滤受约束项，普通矩阵最终调用 `imposeZeroDirichlet`。注意下面三个边界。

1. 零约束 $x_i=0$ 要消去整行和整列、置 $A_{ii}=1,b_i=0$。固定图先检查 RHS、所有约束下标及对角槽。如前行仍有耦合，扫描列号清除相关数值，再处理各约束行，保留结构零。普通预过滤的 PEC 图只需处理约束行。动态矩阵删除相应键。
2. 非零约束 $x_i=g$ 仅动态路径支持。`imposeDirichlet` 先复制 $g$，对 $j\ne i$ 更新 $b_j\leftarrow b_j-A_{ji}g$，再令 $A_{ii}=1,b_i=g$。即使 $g$ 引用 RHS 中的元素，更新仍应使用原值。
3. [仿射体矩阵](../../src/fem/AffineAssembly.cpp)只提取体积分的实材料系数和独立端口数据，另有 `lossless` 适用标志。$K,M$ 共用不含端口外积的图，受约束行留零槽。它们各自不是已施加单位约束的完整可解方程，不能将两者的槽号直接用于普通频域矩阵。

### 修改后应重建什么

| 改动 | 安全复用边界 |
|---|---|
| 只改入射列，方程矩阵及端口加载完全相同 | 保留原矩阵和同一固定矩阵会话，另建 RHS。切换激励不能改写波端口耦合图 |
| 同一模型改频率 | 几何积分可复用。普通装配在约束集合与边界耦合支持不变时复用图。重算频变数值与 RHS。重新分解或重建预条件器 |
| 替换边界、端口迹、材料 | `setBoundaryConditions` 使约束和图缓存失效。[端口注入](../../src/fem/PortModeSolver.cpp) 的 `setPrecomputed`、`setMultiMode`、`setLumpedPort` 更新耦合修订号，下一次检查会重验 PEC 后的激励并丢弃旧图。`setUniformMaterial` 只改模态材料量。改变材料后，已装配数值、端口色散、分解和 ROM 均需复核或重建 |
| 改网格、几何、基阶、体材料分区或全局编号 | 从模型构建入口重建拓扑、模态、单元数据、约束、稀疏图及所有下游对象。装配器借用上游对象，无法识别任意外部原地改写 |

`assembleAndReleaseElements` 和 `takeModalElements` 可以解除相应一代的单元缓存，已有读者持有的共享快照会保留到最后一个引用释放。原子切换缓存不意味着约束、端口、求解器或整个装配器可通用并发改写。

## SolveResult

[线性残差](../../include/bpfem/linalg/SolveResidual.hpp) 对原方程逐列计算

$$
 e=\lVert Ax-b\rVert_2,\qquad
 \rho=\begin{cases} e/\lVert b\rVert_2,&\lVert b\rVert_2>0,\\ e,&\lVert b\rVert_2=0.\end{cases}
$$

`field` 为求解坐标中的 $x$，`absoluteResidual` 为 $e$，`residual` 为 $\rho$，`iterations` 对迭代法为实际步数，对原生直接回代初值为 1，外部修正另加步数。`VectorNorm` 以实部和虚部分量逐个缩放累积平方和，减少直接平方的溢出和下溢。`checkResidualWithProduct` 还返回本次 $Ax$。即使结构空列能隐藏非有限分量，仍单独检查场的实部和虚部。

- `unchecked` 表示尚未验收。低层 `solveFactorized` 可返回该状态。普通 `solve` 或默认[固定矩阵会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)负责在需要时补验。已有终态的结果不会由会话自动重算，对应乘积可能为空。
- `converged` 要求场、残差及相关范数有限并且 $\rho\le\tau$。若未满足，按退出原因记录 `iteration_limit`、`breakdown`、`non_finite` 或 `residual_too_large`。维数不匹配会抛异常。策略用 `requireConverged` 拒绝未经验证或验收失败的解。
- 小残差仅说明当前坐标下代回这组方程的偏差小。对非奇异矩阵和非零 RHS，精确算术下相对解误差上界为 $\kappa_2(A)\rho$，病态时可以很大。此值也无法代替 [ROM 的逐频真实残差](../validation/residual-expectations.md)或[同网格 S 参数误差](../validation/s-parameters.md)。

## 降阶稠密求解

[denseSolve 和 denseSolveBatch](../../src/fastsweep/LinearAlgebra.cpp)共享行主序系数矩阵，按当前列模最大值部分选主元，同步交换全部 RHS 的相应行。原位覆盖矩阵和各列，成功后 RHS 变为解。需要复算残差时先保留原值。$q$ 阶、$p$ 个右端的计算量约为 $O(q^3+pq^2)$，输入及解占 $O(q^2+pq)$。

维数不合法、空批、选中主元的模非有限或小于 $10^{-30}$、解非有限都会返回 `false`。失败后不得使用已部分覆盖的矩阵或解。这个绝对主元门槛受尺度影响，`pivotRatio` 是消元中最大与最小主元模之比，不能充当矩阵条件数。`fastsweep::norm2` 的常规路径按原顺序相加，仅在平方和非有限或极小时改用 `hypot`，与上文全阶残差范数的实现不同。

## 求解器修改清单

1. 以手构造的稠密复对称、非厄米矩阵生成 $B=AX_\star$。分别核对上三角散射、原地乘法、多个幅度量级、Dirichlet 提升与空列中的非有限值。见[稀疏契约](../../tests/SparseContracts.hpp)和[制造解及故障恢复](../../tests/SparseRecovery.hpp)。
2. 同图换值、同维换图、替换约束与注入模态分别验算。检查原始方程残差、实际复数场、列顺序、失败后能否再次求解。不能仅比较两条调用同一乘法函数产生的残差。
3. 在已配置并编译测试目标的仓库根目录执行下列命令。检查实际注册的测试及后端，参见[测试入口](../testing/README.md)。

```powershell
ctest --test-dir build -C Release -R '^(sparse_solver_tests|fastsweep_tests|application_tests|io_parser_tests)$' --output-on-failure --no-tests=error
```
