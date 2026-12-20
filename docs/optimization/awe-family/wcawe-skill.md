# WCAWE 良条件矩递推

Slone、Lee 与 Lee 的 [Well-Conditioned Asymptotic Waveform Evaluation for Finite Elements](https://doi.org/10.1109/TAP.2003.816321)（2003，pp. 2443–2444）式 (7)–(9)、Algorithm 1 给出带校正的矩递推。W 代表 well-conditioned。普通矩生成后再做 QR 可以作为独立对照，但不能替代递推中使用的校正。论文式 (6) 正是一个丢失此校正的反例。

## 由公式定位到源码

以 $t=f/f_*-1$ 写 $A(t)x=b(t)$。$A_r\in\mathbb C^{N\times N}$，$b_r\in\mathbb C^N$ 的无损频率律见[公共展开](paper-reproduction.md)。使用论文的一基列号，$n$ 为即将构造的列。已知 $V_{n-1}$ 与上三角 $U_{n-1}$，对 $1\le w\le m<n$ 定义长度 $\ell=n-m$ 的连续主子块与校正向量

$$
B_j=U[j:j+\ell-1,\ j:j+\ell-1],\qquad
p_w(n,m)=B_w^{-1}\cdots B_m^{-1}e_\ell .
$$

[UpperTriangularBlockAction::applyToLastUnitVector](../../../src/sweep/wcawe/UpperTriangularBlockAction.cpp) 从末单位向量开始，按 $j=m,m-1,\ldots,w$ 逆序回代，C++ 首下标为 $j-1$，不显式求逆。子块一般不交换。

首列 $A_0\tilde v_1=b_0$。对 $n\ge2$，[assembleCorrectedRhs](../../../src/sweep/wcawe/PolynomialWcaweRecurrence.cpp) 实现

$$
A_0\tilde v_n=
\sum_{m=1}^{\min(d_b,n-1)} b_m e_1^T p_1(n,m)
-A_1v_{n-1}
-\sum_{m=2}^{\min(d_A,n-1)} A_m V_{n-m}p_2(n,m).
$$

RHS 校正取 $p_1$ 的首元素，矩阵校正取整个 $p_2$。系数 $A_1$ 单独作用于上一列。若手工把 $U$ 换为单位矩阵，并传入未归一化的普通矩历史，则公式还原普通 AWE 卷积。不应把已归一化历史当作原始矩。高阶质量项为零时，[稀疏校正](../../../src/sweep/wcawe/WcawePortCorrection.hpp)只组合端口迹，其余阶使用完整算子。

[WellConditionedBasisBuilder::appendCandidate](../../../src/sweep/wcawe/WellConditionedBasisBuilder.cpp) 做两遍 Hermitian MGS，累加两次内积并以剩余二范数填对角，得到 $\widetilde V_n=V_n U_n$。这使 $V_n^H V_n\approx I$。在线按原文式 (5) 和 Algorithm 1 使用普通转置，[projectPolynomial 与 solveReduced](../../../src/sweep/wcawe/WcaweProjection.cpp) 解

$$
\left[\sum_{m=0}^{d_A}t^m V^TA_mV\right]z
=\sum_{m=0}^{d_b}t^m V^Tb_m .
$$

逐阶预投影，在线 Horner 求值。使用 `max(3,q)` 个系数以保留二次体项。检查每个保留模是否与展开点在同一截止分支，缺少该分支时拒绝求值。目标频率的观察投影按真实功率因子归一化。

```text
在首末输出频率中点装配 A0，建立一个可复用的求解会话
对每个活动入射列，准备该列的 b0 和高阶 RHS 系数
对 n = 1 … q
    从已接受的 U、V 组装校正 RHS，求解并核对原始展开点方程
    检查式 (7) 残差，做两遍 MGS，检查式 (8) 及 Gram 偏差
    出现相关方向时停止该列，其他活动列可继续
按列预投影同一多项式，逐频解小系统并恢复 S
```

## 端口坐标与求解统计

[WcaweSweep::run](../../../src/sweep/wcawe/WcaweSweep.cpp) 默认 `--wcawe-order 12`、`--wcawe-drop-tolerance 1e-12`。首末输出频率算术平均为唯一展开点，即使该中心不在输出网格上。旧 `--wcawe-expansion` 只作兼容记录。无损外积可用双通道或全矩阵。显式 TFE 要求 `--s-output matrix --tfe-modes-per-port 1`、传播信号模和原生参考面。

[WcaweMatrix.cpp](../../../src/sweep/wcawe/WcaweMatrix.cpp) 的 `electricExpansion` 使用未按功率缩放的电场迹。令 $x=\sqrt2 D(f)y$，$y$ 为显式[紧凑系统](../transfinite-element/README.md)解，$D$ 内部为 1，端口行尺度 $s_p=\sqrt{\omega\mu_0/Y_p}$。将紧凑方程左乘 $\sqrt2 D^{-1}$ 后，端口对角为 $\mathrm iY_p$，单位入射驱动为 $2\mathrm iY_p\sqrt2 s_p$。由此可直接复用外积 Taylor 系数，耦合取端口坐标单位向量。恢复时信号行除以 $\sqrt2 s_p$ 再扣单位入射。真实残差按该电场迹方程计算。它与功率坐标残差相差行缩放，不能逐值当成同一范数。

- 默认按列求解。`BPFEM_WCAWE_BATCH_WIDTH` 只识别 2、4 的批宽请求。后端须支持带校验的批量求解，开启独立矩检查时宽度固定 1。[batchWidth](../../../src/sweep/wcawe/WcaweExpansion.hpp) 对每个额外入射列估计 $N(q+7)+2q^2$ 个复数，额外列预算共 640 MiB。该数不含共享矩阵、因子和后端工作区。剩余 3 列拆为 2+1。批量回代仍按列构造各自的 $V,U$。
- [离线校验](../../../src/sweep/wcawe/WcaweOffline.cpp) 将原始方程求解容差取用户值与 $10^{-10}$ 中较严者。支持残差修正的后端在 `ResidualTooLarge` 时通过 [refineResidual](../../../include/bpfem/linalg/FactorizedSolveSession.hpp) 最多追加两次标量回代 $A_0\Delta x=b-A_0x$，每次重新核验原方程。该修正和库内部精化分开。超限不得发布为成功。
- 逐步递推检查 $\|A_0\tilde v_n-r_n\|_2/\max(\|r_n\|_2,10^{-300})\le10^{-10}$，$r_n$ 为校正右端。Gram 元素最大偏差上限 $10^{-10}$。MGS 余量不超过 $\tau\max(\|\tilde v_n\|_2,1)$ 时停止，子块回代也有带绝对下限的对角保护。检查 `wcawe_termination_reason`、`wcawe_breakdown_order` 和实际维数。非有限、超差或空基是错误，相关性导致的合法非空前缀可以发布。
- `--wcawe-check-moments` 额外求当前保留维数个普通矩并逐个检查 $\|(I-VV^H)x_k\|_2/\max(\|x_k\|_2,10^{-300})$，超过 $10^{-8}$ 报错。`full_moment_projection_error` 记录该值。`wcawe_moment_matching_error` 反映内部递推与基关系，两者都不能代替逐频误差。`--wcawe-residual-diagnostics` 和 `--report-true-residual` 见[残差报告](paper-reproduction.md#论文模式的真实残差报告)。
- 根级回代调用按批次去重，矩阵 `local_orders` 为各列实际保留维数。`wcawe_linear_solves` 有跟踪记录时，分别统计原始 RHS、独立矩 RHS 和额外精化量。后端调用数、全阶 RHS 数、小块三角回代数和在线求解数是不同量。显式 TFE 矩阵路径在最后一组构基后释放分解，投影和场恢复仍保留所需算子。

## 代价与复核

一个入射列、目标 $q$、实际 $r$、多项式次数 $d$。主存储含基 $O(Nq)$、上三角缓冲 $O(q^2)$ 和降阶矩阵 $O(dr^2)$。MGS 为 $O(Nq^2)$。第 $n$ 列对每个 $m$ 的 $p_w$ 要做 $m-w+1$ 次、大小 $n-m$ 的三角求解，另计稀疏矩阵作用与校正组合。在线每点每列约 $O(dr^2+r^3)$。扩大阶数同时提高局部多项式次数，无法保证全带误差单调下降。

沿用[公共变量](../../algorithms/README.md#最小配对算例)。第一条增加了矩核验，计时不可与普通基线直接比较。第二条对应 W_5_0，基线 20 个复数相对同网格显式 Direct 的最大差 1.45e-12。第三条另需 MUMPS 支持。

```powershell
& $exe @io @pd @outer --sweep wcawe --s-output legacy --sweep-points 5 --wcawe-order 16 --wcawe-check-moments
& $exe @io @pd @modal --sweep wcawe --s-output matrix --sweep-points 5 --wcawe-order 16
& $exe @io @modal --sweep wcawe --s-output matrix --sweep-points 5 --wcawe-order 16 --linear-solver mumps --mumps-mode incore
```

[WcaweRecurrence.cpp](../../../tests/fastsweep/WcaweRecurrence.cpp) 检查非对角子块次序、普通矩子空间、朴素递推反例、稀疏校正和击穿。[详细实现设计](wcawe-implementation-skill.md)、[数学推导](wcawe-theory-cn.tex)及 [PDF](wcawe-theory-cn.pdf) 保留原设计依据。早期 P1 的历史实测见[校验记录](validation.md)，与高阶 Taylor、显式 TFE 和按需精化路径应分别报告。
