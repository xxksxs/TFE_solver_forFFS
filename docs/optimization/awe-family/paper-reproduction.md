# AWE 系列的公式、单位和残差

本文给出共享约定。算法专有推导与命令各放一处。输入为无损仿射问题。`legacy` 报告前两路，`matrix` 报告接收行 $i$、入射列 $j$ 的完整复数 $S_{ij}$。显式 TFE 的坐标单独说明。原生端口解与参考面、参考阻抗后处理结果应匹配同一层次比较。

## 文献与实现对照

| 原始依据 | 核对内容 | 当前实现 |
|---|---|---|
| Reddy、Deshpande，[NASA/CR-97-206261](https://ntrs.nasa.gov/api/citations/19980006278/downloads/19980006278.pdf?attachment=true)，式 (21)–(26) | 局部场级数及有理逼近 | [AWE](awe-skill.md) 区分场分量和端口投影，目标阶 $[q-1/q]$ |
| Slone 等，[2001](https://doi.org/10.1109/8.954940)，第 III、V 节，pp. 1506、1509、1511 | 残差矩、$V^H$、全局统一空间和最后一个展开点 | [GAWE](../../algorithms/gawe.md) 与 [MGAWE](mgawe-skill.md) 分别说明保留和改变的约定 |
| Slone 等，[2002](https://bpb-us-w2.wpmucdn.com/u.osu.edu/dist/3/47088/files/2017/06/slon02a-1m1cnmt.pdf)，式 (6)、(14)–(19)、(23)–(27) | 原始矩、$V^T$、最近展开多项式、残差选点和局部停阶 | [MGAWE 选点](../../../src/sweep/mgawe/MgaweAdaptive.cpp) 启用多项式残差选点时仍计算规定局部阶数 |
| Slone、Lee、Lee，[2003](https://doi.org/10.1109/TAP.2003.816321)，式 (2)–(9) 与 Algorithm 1 | 归一化历史需伴随上三角校正，MGS 与投影的内积不同 | [WCAWE](wcawe-skill.md) 的一般多项式递推和在线转置投影 |
| 《TFE快速扫频专利说明书》具体实施方式步骤 3–8 | 频带归一化、Chebyshev 插值、残差矩和读出 | [MGAWE 的固定 paper 路径](mgawe-skill.md) 同时给出外积与显式 TFE 的区别 |

## 既有 Taylor 路径

频率 $f$ 与中心 $f_e$ 使用 Hz，$\omega=2\pi f$，$k_0=\omega/c_0$，$\lambda=k_0^2$。论文 $s=\mathrm i\omega$ 时，$\sigma=s-s_e=s_e t$，$t=f/f_e-1$。若原始多项式为 $\sum_r\widehat A_r\sigma^r$，代码的 $t$ 幂系数为 $A_r=s_e^r\widehat A_r$。以导数输入时还须除 $r!$。RHS、矩和输出展开必须同步变换。

| 坐标 | $\lambda$ 的低阶系数 | 入口 |
|---|---|---|
| $t=f/f_e-1$ | $\lambda_e,2\lambda_e,\lambda_e$ | AWE、CLI 的 Taylor MGAWE 与 WCAWE |
| $u=(\lambda-\lambda_e)/a,\ a=\max(\lambda_e,1)$ | $\lambda_e,a,0$ | GAWE 和 [P1 Lanczos](../../algorithms/lanczos.md) |
| $\xi=(f-f_c)/h$，$h$ 为半带宽 | $k_c^2,2k_c\Delta k,(\Delta k)^2$，这里 $k_c=2\pi f_c/c_0$ 是中心波数，$\Delta k=2\pi h/c_0$ | 全带插值 MGAWE，平移后用 $(f-f_e)/h$ |

[PolynomialPortMomentBuilder::buildTaylorSeries](../../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 对无损外积波端口按模态逐一生成系数。令 $\lambda_{c,p}$ 为**有效截止波数平方**，$a_p$ 为边界系数缩放，$m_p$ 为与场自由度耦合的实向量。传播支上

$$
Y_p=a_p\sqrt{\lambda-\lambda_{c,p}},\qquad
A=K-\lambda M+\mathrm i\sum_pY_pm_pm_p^T,\qquad
b=\sum_p d_p m_p,\quad d_p=2\mathrm iY_p N_p a_p^\text{in}.
$$

$N_p$ 是[单位功率幅度](../../../src/fem/PortNormalization.cpp)，$a_p^\text{in}$ 为入射复幅。矩阵模式该列仅一个单位入射。保留频率无关的横向模态、截面材料和源幅相时，

$$
d_p(f)=d_p(f_e)
\left[\frac{\lambda(\lambda-\lambda_{c,p})}
{\lambda_e(\lambda_e-\lambda_{c,p})}\right]^{1/4}.
$$

程序把两个四分之一次幂级数卷积，不能只对 $Y_p$ 求导而冻结入射归一化。正阶矩阵作用为 $-\lambda_r Mx+\mathrm i\sum_p Y_{p,r} m_p(m_p^Tx)$。零阶保留装配约束。若 $|\lambda_e-\lambda_{c,p}|\le8\epsilon_{\rm mach}\lambda_e$ 则拒绝 Taylor 展开。旧真空外积信号模式低于截止时 [wavePortAdmittance](../../../src/bc/WavePortBC.cpp) 采用 $k_0$，不产生入射 RHS。这个规则不适用于显式 TFE 或额外 TE 模的倏逝端接。均匀介质截面的普通外积波端口要求高于截止。接近平方根分支点时，即便没有跨支，截断误差也可能很大。

令 $x(t)=\sum_{k\ge0}x_kt^k$，将同幂次系数配平可得

$$
A_0x_k=b_k-\sum_{r=1}^{\min(k,d_A)}A_r x_{k-r},\quad b_{k>d_b}=0 .
$$

[PolynomialMomentRecurrence](../../../src/fastsweep/PolynomialMomentRecurrence.cpp) 复用同一个零阶求解会话，生成从 $x_0$ 起的 $q$ 个矩，只需 $q-1$ 阶系数。在线多项式另保留精确二次体项。WCAWE 在此基础上插入上三角校正。对 p 个入射列，应区分每列计划矩数、保留列数、含校验和精化的全阶 RHS 数、实际后端调用数及输出频点数。

## 工程模式的真实算子残差

`--sweep mgawe --mgawe-adaptive-true-residual` 用 Taylor 矩构基，在线投影实际无损端口频率律。首点取距离输出序列中间索引频率最近的合格点，随后选择尚未展开、真实相对残差最大的合格超差频率。`--mgawe-points` 是选点上限，`--mgawe-order` 是每点矩数。`--mgawe-true-residual-tolerance` 默认 $10^{-3}$，接受有限正数。超差时若预算耗尽或无合格新点，仍发布当前近似。检查 `stopping_reason` 和 `unmet_frequencies_hz`。

任一模满足 $|\lambda-\lambda_c|\le10^{-8}\max(\lambda,\lambda_c)$ 时该点为 `near_cutoff`，排除出候选，仍可评估真实方程。没有同支多项式或处于该保护区时，Taylor 残差缺省。真 RHS 为零的样本标为 `zero_rhs`，相对残差为空。双通道工程模式使用零场和占位 S，不能作为有效传播结果。全带没有非零驱动或没有可展开点时拒绝建模。见 [MgaweOffline](../../../src/sweep/mgawe/MgaweOffline.cpp)、[assessTrueResiduals](../../../src/sweep/mgawe/MgaweAdaptive.cpp) 与[多入射调度](../../../src/sweep/mgawe/MgaweMatrix.cpp)。

## 论文模式的真实残差报告

`--report-true-residual <正有限容差>` 为 MGAWE 论文模式、WCAWE 及 [ALPS 的投影分支](../alps-sweep/README.md)增设报告。`--require-true-residual` 为兼容别名。工程 MGAWE 的自适应容差单独控制。`--wcawe-residual-diagnostics` 单用时只记录数值。AWE、GAWE、VF 和 `alps --alps-model pade` 不能据此要求逐点真实残差。

对同一个重构近似 $\widehat x$，以 $A,b$ 表示原方程，$P,g$ 表示当前截断多项式，有

$$
b-A\widehat x=(g-P\widehat x)+(b-g)+(P-A)\widehat x,\qquad
\rho_\text{true}=\frac{\|b-A\widehat x\|_\infty}{\|b\|_\infty},\qquad
\rho_\text{poly}=\frac{\|g-P\widehat x\|_\infty}{\|g\|_\infty}.
$$

即使第一项接近零，频率律截断的后两项仍可能主导。反过来，真实残差也不直接给出 S 误差上界，还需逆算子与观察向量的放大因子。一个可复算反例是 $A=1/(1-t)$、$P=1+t$、$g=b=1$。$t=1/2$ 时 $\widehat x=2/3$ 满足多项式方程，真实相对残差为 $1/3$。

[losslessResiduals](../../../src/fastsweep/GalerkinReducedModel.cpp) 对外积和电场迹分别按对应坐标计算。非 Taylor 插值路径不应凭空补写 Taylor 残差。显式 MGAWE、Block ALPS 在原紧凑方程检查。不同坐标的无穷范数不一定相同。[assessTrueResidual 与 mergeColumn](../../../src/post/FastSweepDiagnostics.cpp) 汇总判定。矩阵各指标独立取最不利值，因此两个最大值未必来自同一激励，应查看 `incident_*/diagnostics.json`。

`true_residual_acceptance=unmet` 表示当前阈值未满足或有效证据不全。可能照常发布数值并返回成功退出码。检查 `residual_samples`、未达标频率、数据完整性和同网格 Direct 复数 S。展开点线性求解失败、非有限矩或所需分支不存在则是另一类错误。详见[真实残差复验脚本](../../../scripts/true_residual_acceptance_smoke.mjs)。

## 命令

从[最小配对算例](../../algorithms/README.md#最小配对算例)初始化公共变量，再用下列同网格对照区分判停方式。若要复现历史 IOStructure 则按[校验说明](validation.md)匹配版本和原输入。

```powershell
& $exe @io @pd @outer --sweep mgawe --s-output legacy --sweep-points 5 --mgawe-adaptive --mgawe-points 3 --mgawe-order 8 --report-true-residual 1e-3
& $exe @io @pd @outer --sweep mgawe --s-output legacy --sweep-points 5 --mgawe-adaptive-true-residual --mgawe-points 3 --mgawe-order 8
& $exe @io @pd @outer --sweep wcawe --s-output legacy --sweep-points 5 --wcawe-order 12 --report-true-residual 1e-3
```

历史版本另见 [MGAWE 与 WCAWE 审查记录](../../changes/2026-11-20-mgawe-wcawe-audit.md) 和[第 4.6 节固定多点对照](../../changes/2026-12-16-sweep46.md)。
