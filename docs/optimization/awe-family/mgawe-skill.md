# MGAWE 多展开点 Galerkin 投影

目标是在每个入射列上构造覆盖全带的统一空间 $V\in\mathbb C^{n\times r}$。频点可以切换所用的**系数多项式**，该列的基保持不变。先读 [AWE 系列的展开与残差约定](paper-reproduction.md)。[策略工厂](../../../src/factory/SweepStrategyFactory.cpp) 负责将 `--mgawe-model`、`--mgawe-2001` 和自适应选项映射到不同数学路径。

## 路径和默认参数

| 选择 | 构基的系数与方向 | 逐频投影 | 输出范围 |
|---|---|---|---|
| `taylor`，默认 | 各点 $t=f/f_e-1$ 的原始矩 | 同截止分支最近点多项式，$V^T$ | 外积双通道或矩阵 |
| `--mgawe-2001` | 同上 | 最后一个展开点的多项式，$V^H$，仍检查分支 | 固定 Taylor |
| `--mgawe-adaptive` | 每个选点求完指定矩数 | 最近点 Taylor，$V^T$，按多项式残差选点 | 外积，按列 |
| `--mgawe-adaptive-true-residual` | 每个选点用 Taylor 造基 | 实际频率律，$V^T$，按真实残差选点 | 外积，按列 |
| `chebyshev` | 全带插值平移后的原始矩 | 全带插值，$V^T$ | 固定双通道 |
| `residual` | 全带插值，局部残差矩 | 全带插值，$V^T$ | 固定双通道 |
| `paper` | 全带插值，局部残差矩 | 全带插值，$V^H$ | 固定双通道、数值外积矩阵或显式 TFE |

- 默认 `--mgawe-points 3 --mgawe-order 12 --mgawe-drop-tolerance 1e-10`。固定点含首末点等距分布，点数为 1 取中点。普通单频 Taylor 只取该点。固定模式也可重复传 `--mgawe-expansion <Hz> <order>`，要求正、互异，逐点阶数覆盖统一规则。自适应不接受显式点或 `--mgawe-2001`。见 [MgaweSweep::run](../../../src/sweep/mgawe/MgaweSweep.cpp)。
- 非 Taylor 模式要有正带宽、带内展开点、全带传播的信号波端口，不能与两种自适应或 `--mgawe-2001` 组合。传统双通道插值要求两个单模端口、仅端口 1 激励并明确 `--s-output legacy`。数值外积 `paper` 矩阵明确指定 `--port-method numerical --s-output matrix`。显式 TFE 只支持固定 `paper`，按[紧凑系统](../transfinite-element/README.md)约束处理信号模和附加倏逝模。
- 固定的集总端口场景另外受 [ModelBuilder](../../../src/app/ModelBuilder.cpp) 和各路径的端口检查约束。本文传播模推导只用于波端口，Chebyshev 插值入口拒绝集总模。

## 频率插值与零阶矩阵

[MgawePaper.cpp](../../../src/sweep/mgawe/MgawePaper.cpp) 的 `interpolateBand` 用 $\xi=(f-f_c)/h$，其中 $h=(f_{\max}-f_{\min})/2$，$f_c=f_{\min}+h$。`--mgawe-matrix-degree` 为 $d_A=2,\ldots,24$，`--mgawe-rhs-degree` 为 $d_b=1,\ldots,24$，均默认 8。取 $d=\max(d_A,d_b)$，节点 $\xi_j=\cos(j\pi/d)$，$j=0,\ldots,d$。对端口频率函数 $g$ 计算

$$
c_k=\frac{2-\mathbf1_{k=0}-\mathbf1_{k=d}}{d}
\sum_{j=0}^{d}{}''g(\xi_j)\cos(jk\pi/d).
$$

双撇表示首尾半权。保留各自所需次数后，将 $\sum_k c_kT_k(\xi)$ 转成幂基。次数不同会截掉高阶项，即使在采样点也不保证较低次数函数逐点重现。若以 $s=\mathrm i\xi$ 表示，幂系数同时乘 $\mathrm i^{-k}$，两种表示才等价。给定展开点 $\xi_e$，`localPolynomial` 用 Horner 平移为 $z=\xi-\xi_e=(f-f_e)/h$ 的多项式。在线对全带幂式求值，不能直接改用 $f/f_e-1$ 而保留原系数。

- **外积**。$K-k_0^2M$ 精确至二次，端口导纳与入射幅值分别插值。[correctConstant](../../../src/sweep/mgawe/MgawePaper.cpp) 用插值零阶端口项修正展开点的原矩阵并替换 RHS。非节点处插值和真实零阶一般不相同。
- **显式 TFE**。[ModalMgawe.cpp](../../../src/sweep/mgawe/ModalMgawe.cpp) 的 `correction`、`interpolateSystem` 和 `constantMatrix` 对接触模态行的每个刚度、质量组合项整体插值。令 $d_i=1$（内部）或该模态场尺度，修正为 $(d_i d_j-1)(K_{ij}-k_0^2M_{ij})$。先截断 $d_i$ 再相乘不等价。传播模载荷 $\mathrm i\omega\mu_0$、倏逝模载荷 $\omega\mu_0$ 和输入 $2\mathrm i\omega\mu_0 e_j$ 保留解析一次项。$d_b$ 可以改变公共节点数，不把解析激励改成高阶拟合。紧凑解的信号行在除去入射幅度后扣除 $\delta_{ij}$。

《TFE快速扫频专利说明书》具体实施方式步骤 3–8 给出插值、平移、残差递推与全局投影，实施例插值次数为 2。文中式号 (10)–(12) 重用，须按步骤定位。步骤 6 式 (16) 从负初始残差得 $-M_0^{-1}y_0$，代码取 $+A_0^{-1}b_0$。更换单列符号且同步重求投影坐标时张成空间不变，原始场与入射波的物理符号不随基向量翻转。文中实施例的离散、边界和归一化主张不能整体移植到当前程序。

## 原始矩与残差矩

[普通递推](../../../src/sweep/mgawe/MgaweMoments.cpp) 先生成 $x_k$ 再全局正交。残差模式则由 [ResidualProjection::coefficients、residualBasis](../../../src/sweep/mgawe/MgawePaper.cpp) 或 [Projection::solve、residual](../../../src/sweep/mgawe/ModalMgawe.cpp) 在当前点的局部基 $U$ 上递推。已知第 0 阶方向，求第 $k\ge1$ 个方向前，在现有局部空间重算 $g_0,\ldots,g_k$：

$$
(U^H A_0 U)g_j=U^H\left(b_j-\sum_{\ell=1}^j A_\ell U g_{j-\ell}\right),\quad
r_k=\sum_{\ell=0}^k A_\ell U g_{k-\ell}-b_k,\quad w_k=A_0^{-1}r_k.
$$

`residual` 和 `paper` 在此处都使用 $U^H$，两者的**最终全局检验**不同。两遍 MGS 后，局部残差方向须满足余量二范数大于删列容差乘 $\max(\|w_k\|_2,\|g_k\|_2)$。普通全局合并先按输入列二范数归一，再按相对余量删列。局部相关方向可被舍弃，仍完成设定求解次数。没有初始方向或小系统奇异会报错。

若低阶已经匹配，即 $Ug_j=x_j$ 对 $j<k$ 成立，代入普通矩方程得到 $w_k=Ug_k-x_k$。将 $U$ 的列空间投掉后，新方向仅差符号。因此同一多项式、准确求解、非奇异投影且没有方向丢失时，原始矩与残差矩可得到相同空间。截断、病态和不同左检验会破坏等价。单看两条幅值曲线不能判断代码是否串用。

[Slone 等 2001](https://doi.org/10.1109/8.954940) 第 III、V 节用已有全局空间上的残差造基，第 1511 页的求值式使用最后一个展开中心。`--mgawe-2001` 保留对应检验与中心选择，构基仍是普通矩。`paper` 实现的是本地说明书的插值和局部残差路线。二者不能互换。[Slone 等 2002](https://bpb-us-w2.wpmucdn.com/u.osu.edu/dist/3/47088/files/2017/06/slon02a-1m1cnmt.pdf#page=2) 式 (6)、(14)–(16) 对应最近点、多项式原始矩和转置检验。

## 选点、工作量和验收

```text
对固定展开点或本轮待扩展的每一频率
    分解 A0，在当前频率请求扩展的入射列间复用
    按列生成并合并局部方向，按列持有统一全带空间
    自适应时重投影并评估所有输出点，必要时取回基继续扩展
每一列按指定左检验构造全带 ROM，逐频求值和提取 S
```

[MgaweAdaptive.cpp](../../../src/sweep/mgawe/MgaweAdaptive.cpp) 的 `nextExpansion` 用 2002 年式 (18)、(19)、(25)–(27)。首点是从零开始的 `F/2` 整数索引。先围绕已选点检查连续满足 $\rho_\text{poly}<10^{-2}$ 的频率，再找含最大未覆盖残差的子带。子带碰左端时左权 0.75，碰右端时 0.25，其余为 0.5，按边界索引加权向上取整并限制在可用区间。每次扩基重检原先通过的频点。代码未用式 (23)–(24) 的投影阈值提前结束局部阶数。真实残差策略使用另一套[候选和判停](paper-reproduction.md#工程模式的真实算子残差)。

[矩阵入口](../../../src/sweep/mgawe/MgaweMatrix.cpp) 按轮次合并请求同一频率的列，列间不混用基。固定模式 $L$ 个点、阶数 $q_e$、$p$ 列，直接后端通常需要 $L$ 次数值分解，逻辑右端 $p\sum_e q_e$ 个。自适应的同一频率若在不同轮次请求，可能再次分解。根级 `local_orders` 是每组实际求解矩数之和，逐列有效维数见 `incident_*/diagnostics.json`。不能由 $pLq$ 推出最终空间维数。

单列全局 MGS 约 $O(nr\sum_e q_e)$，基存储 $O(nr)$，另计局部空间和系数。残差模式重算局部投影坐标，单个 $k$ 阶迭代可含 $k+1$ 个小系统求解。每频每列的在线稠密解为 $O(r^3)$，另有频率项求值和可选全场重构。基准需把自适应探测和最终在线分开。

沿用[公共变量](../../algorithms/README.md#最小配对算例)。三条依次对应基线 LT、F、M，实测相对各自 Direct 的复数最大差为 2.17e-12、2.46e-10、6.09e-9。后两项包含两路入射。不能将不同端口方程之间的误差直接归因于降阶方法。

```powershell
& $exe @io @pd @outer --sweep mgawe --s-output legacy --sweep-points 5
& $exe @io @pd @outer --sweep mgawe --mgawe-model paper --s-output matrix --sweep-points 5
& $exe @io @pd @modal --sweep mgawe --mgawe-model paper --s-output matrix --sweep-points 5
```

[MGAWE 回归](../../../tests/fastsweep/MgawePaper.cpp) 对照系数平移、插值节点、逐列独立入射、阶数统计和重建失败。[Galerkin 回归](../../../tests/fastsweep/GalerkinProjection.cpp) 区分 $V^T$ 与 $V^H$，检查删列的尺度不变性。
