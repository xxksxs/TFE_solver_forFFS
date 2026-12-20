# 双边 Lanczos–Padé 和右基完整投影

这是 `--sweep alps --alps-model pade|projected --s-output legacy` 的双通道路径。[默认 Block ALPS](../optimization/alps-sweep/README.md) 使用不同的近似特征问题、共享基与计数。两者都接受 `--alps-order`，这里默认 $q=12$ 是单个标量模型阶数。`--alps-expansion` 指定正频率 Hz，默认取输出带宽中心。使用无损外积端口方程。本文的 S11、S21 复核限定两物理端口各一传播模、仅第一端口激励。`projected` 强制检查此端口配置。旧 `pade` 构模时至少需要两个端口，从前两个端口解析主模。`AlpsSweep::evaluate` 在任一归一化因子非正时直接返回该频点的默认值。此类点不能作为传播态 S 参数使用。`--alps-adaptive` 与两项[矩阵自适应](alps-adaptive.md)均不适用。

## P1 增广与算子

令 $\ell=(2\pi f/c_0)^2,\ \sigma=\max(\ell_*,1),\ t=(\ell-\ell_*)/\sigma$。$A_0,b_0$ 为展开点处的完整外积系统。以空气截面、固定实模场 $m_p$ 为例，$\beta_{p,*}=\sqrt{\ell_*-\ell_{c,p}}$，$Y_p=a_p\beta_p$ 为矩阵中乘 $\mathrm{i}m_pm_p^T$ 的系数。入射系数 $d_p\propto(\ell(\ell-\ell_{c,p}))^{1/4}$。按 $t$ 求一阶导数得

$$
A_1=-\sigma M+\mathrm{i}\sum_p \frac{a_p\sigma}{2\beta_{p,*}}m_pm_p^T,\qquad
b_1=\sum_p \frac{d_{p,*}\sigma}{4}
\left(\frac1{\ell_*}+\frac1{\ell_*-\ell_{c,p}}\right)m_p.
$$

[PolynomialPortMomentBuilder](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 的 `buildLosslessLinearization`、`applyLosslessFirstOrderMatrix` 处理实际系数。靠近截止时导数可能很大，单点 P1 即使矩匹配精确也可能偏离全阶曲线。该近似不处理有损体和跨分支的色散。

[AlpsSweep::buildLocalModel](../../src/sweep/alps/AlpsPade.cpp) 中，设 $A_0$ 可逆，$n$ 为全阶维数，$r_0=[A_0^{-1}b_0\,;1]$，$c=[m_i\,;0]$。只通过作用计算 $(n+1)$ 维算子

$$
G\binom{x}{s}=\binom{A_0^{-1}(-A_1x+b_1s)}0,\qquad
G^T\binom{w}{\eta}=\binom{-A_1^T A_0^{-T}w}{b_1^T A_0^{-T}w}.
$$

$A_i^T=A_i$ 使左移动能复用同一因子，不能把右端积换成共轭转置。令 $\left(I-tG\right)z=r_0$，最后一行给 $z_{n+1}=1$，前 $n$ 行恰为 $(A_0+tA_1)x=b_0+t b_1$。因此 $c^Tz$ 是未做功率波换算的端口投影。历史推导把 $-b_0$ 放在增广矩阵 $L_0$ 最后一列，也可令 $L_0=\operatorname{diag}(A_0,1)$ 并直接指定 $r_0$。由于 $L_1$ 末行全零，两种写法的 $-L_0^{-1}L_1$ 相同。

## 双边递推及边界

对应 Gallivan 等 [Lanczos 算法](https://doi.org/10.1016/0893-9659%2894%2990077-9) 第 77 页式 (7)–(8) 的左右递推。文献给出实数关系，这里使用复数双线性积。实现见 [LanczosPadeModel::buildImpl](../../src/sweep/alps/LanczosPadeModel.cpp)。$v_1=r_0/\|r_0\|_2$，$w_1=c/(c^Tv_1)$。初始投影绝对值不超过 $\tau\|c\|_2$ 时拒绝，$\tau=10^{-12}$。初始交叉耦合很小的输出通道特别敏感。

```text
对 j=1,…,q
    g ← G v_j，α_j ← w_j^T g
    若 j=q，完成最后一列
    r ← g − α_j v_j − γ_(j−1) v_(j−1)
    s ← G^T w_j − α_j w_j − β_(j−1) w_(j−1)
    若正交性越界，对左、右前缀做两遍再双正交化
    检查方向耗尽及 s^T r 的相对大小，必要时尝试向前探查
    β_j ← sqrt(s^T r)，γ_j ← (s^T r)/β_j
    v_(j+1) ← r/β_j，w_(j+1) ← s/γ_j
```

第一步的前项取零。目标 $W^TV=I,\ T_q=W^TGV$，$T_q$ 主对角为 $\alpha$，下、上对角分别为 $\beta,\gamma$。当 $\lvert s^Tr\rvert\le\tau\|s\|_2\|r\|_2$ 但方向未耗尽时，比较三种向前探查组合的相对耦合。无可用组合则保留已构成的前缀并记录击穿。接受后复算整个 $W^TGV$，包括带外项，以相对容差 $10^{-8}$ 检查三对角表示。失败即拒绝模型。重建失败后不得读取上次成功状态。

精确算术下、无击穿且相关矩阵非奇异时，$h_q(t)=c^TV(I-tT_q)^{-1}W^Tr_0$ 匹配 $c^TG^j r_0,\ j=0,\ldots,2q-1$，相当于 $[q-1/q]$ Padé 近似。生产记录的 `momentMatchingError_` 只比较零阶项。前 $2q$ 项需另调用 `validateMomentMatching`，见[独立小矩阵测试](../../tests/fastsweep/Lanczos.cpp)。

独立小矩阵对照使用 7 维复对称 P1 系统增广成 8 维，迭代 4 步。$\|W^TV-I\|_F=1.28\times10^{-15}$，前 8 个矩最大绝对差 $1.12\times10^{-16}$。保持左右基和约化右端不变，故意仅将 $T_q$ 改成 $W^H G V$ 时，矩差增至 $2.83\times10^{-2}$。这组负对照只说明不能在既定双线性递推中单独换投影。

## 在线求值和成本

- `pade` 依次构造 S11、S21 两个标量模型。[AlpsSweep](../../src/sweep/alps/AlpsSweep.cpp) 按目标频率将两路投影换算为 S，反射端扣除入射分量。场重构使用输入通道右基，逐通道拟合的另一投影未必等于该场的对应投影。
- `projected` 只构造输入模型。[AlpsProjection](../../src/sweep/alps/AlpsProjection.cpp) 取其右基前 $n$ 行做欧氏正交化，在每个实频以 $V_f^T A(f)V_f$、$V_f^T b(f)$ 求解同一场的两个端口响应。P1 此时影响选基，在线恢复完整端口色散。可显式请求 `--report-true-residual <tol>`。
- `pade` 若小矩阵可对角化，可写成 $\sum_j a_j/(1-t\theta_j)$。oneMKL 路径在 $t=-0.75,-0.25,0,0.25,0.75$ 对照三对角解，最大相对差须不超过 $10^{-10}$。常规谱重构否决或无 MKL 时用三对角解，主元过小可转为稠密求解。探针或输出点恰为真极点会失败。带内近实极点且权重不超过最大权重 $10^{-8}$ 的项只标记，保留其贡献。

若两个模型均走满 $q$ 阶、无额外探查或投影复核，复用一个中心分解，`pade` 需 $1+2(2q-1)=4q-1$ 个全阶 RHS。每次成对移动合并回代时共 $2q+1$ 次调用。`projected` 相应为 $2q$ 个 RHS 和 $q+1$ 次。查看 [BacksolveWindow](../../src/sweep/BacksolveWindow.hpp) 的实际增量，批宽取决于后端。存基 $O(nq)$，再正交上界 $O(nq^2)$，谱分解 $O(q^3)$，正常标量求值每频点 $O(q)$，稠密备用求解或一般完整投影求解需 $O(q^3)$。另计稀疏因子、场重构及写出。

### 小主元和已计算解的核验

[solveReduced](../../src/sweep/alps/LanczosPadeResponse.cpp) 解 $Bz=b$，其中 $B=I-tT_q$。先按三对角 Thomas 算法消元。除 $10^{-14}$ 绝对主元保护外，返回前还检查原始行方程

$$
\max_i |(Bz-b)_i|\le 128\,\epsilon_{\rm mach}
\max_{i,j}\bigl(|B_{ij}z_j|,|b_i|\bigr).
$$

右侧用全局的单项最大值，避免把四个极大值相加导致尺度溢出。128 个机器精度是小系统的数值保护系数，不能当作物理原方程容差或逐分量前向误差上界。检查需 $O(q)$。主元太小、解非有限或未通过时，按原三对角数据重建稠密矩阵，以已有主元法重求，代价 $O(q^3)$。若仍失败则报错。只在三对角解的路径检查，不会令极点求和每个频点额外解一次矩阵。

[测试](../../tests/fastsweep/Lanczos.cpp) 取 $t=1/8$、$B=\begin{bmatrix} d&-1\\-1&1\end{bmatrix}$、$b=(1,0)^T$。当 $d\approx1.1\times10^{-14}$ 时，$\kappa_2(B)\approx2.618$ 且 $z_1=z_2=1/(d-1)$。无主元消元可在回代时丢失有效位。原生与双库下 12 档主元的最大未缩放残差从 0.0101010101 降至 $2.00\times10^{-14}$ 以内。原始数据在本机 `integrate20/modelguard/check`。这项验证限定为两侧 Lanczos–Padé 分支。

当 $q=1$ 时没有更低阶的对照。`relativeTruncationError` 先检查当前参数的响应是否可求，成功时沿用约定返回零差。它不提供真实误差为零的证据。未构建模型、非有限参数、极点以及溢出的重构场均拒绝。`buildPoleResidues` 先形成 $c_q^T X$ 再原地解 $Xz=b_q$，避免为特征向量多保留一个 $q\times q$ 副本。原有的固定探针、失败和回退规则保持不变。

## 复核

套用[公共变量](README.md#最小配对算例)，每次运行使用独立结果目录或不同运行标识。

```powershell
& $exe @io @pd @outer --sweep alps --alps-model pade --s-output legacy --sweep-points 5 --alps-order 12
& $exe @io @pd @outer --sweep alps --alps-model projected --s-output legacy --sweep-points 5 --alps-order 12 --report-true-residual 1e-8
& $exe @io @pd @outer --sweep direct --s-output matrix --sweep-points 5
```

上面的 `projected` 命令要求报告 $10^{-8}$ 的真实残差目标。`unmet` 表示该目标未满足，仍可保留逐频数据作诊断。调用成功或截断差很小都不能替代这个检查。

[同网格基线](README.md) 中双边 P1 的 S11/S21 对 Direct 第一列最大复差约 $7.38\times10^{-3}$。这是该波导、频带与阶数的观察值。还应以 $G=2,\ c=r_0=1$ 检查 $h=1/(1-2t)$ 在 $t=1/2$ 的失败，以 $G=4$ 检查 $t=1/4$ 固定探针在 MKL 构建的失败，测试见上。历史大网格记录单列于[早期计划](../optimization/alps-sweep/plan.md)。
