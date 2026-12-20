# 解析端口模（Analytic Port Mode，APM）

## 1. 方法和范围

[AnalyticPortBuilder](../../../src/apm/AnalyticPortBuilder.cpp)以矩形 PEC 波导的连续 TE$_{10}$ 形状替换数值端口模（NPM）的本征求解。下游仍采用[普通场方程与单模外积](../../algorithms/ports.md#普通场方程)。当前 APM 只实现矩形 TE$_{10}$，需有可用的平面截面剖分和均匀无损填充。NPM 可处理非矩形的适用 TE 截面，也受网格、材料和模式类型限制。

## 2. 矩形 TE10

在平面正交坐标 $(u,v)$ 中，$0\le u\le a$，$0\le v\le b$，$a\ge b$。取

$$
\mathbf e_t(u,v)=\sqrt{\frac{2}{ab}}\sin(\pi u/a)\,\hat{\mathbf v},\qquad
k_c^2=(\pi/a)^2.
$$

宽边方向的正弦因子使金属侧壁满足切向零电场，短边方向为电场极化。$\int_0^a\sin^2(\pi u/a)\,du=a/2$，故连续截面形状的平方积分为 1。几何 $k_c$ 与材料无关，实际 $f_c=c_0/(2a\sqrt{\varepsilon_r\mu_r})$。传播时 $\beta=\sqrt{\varepsilon_r\mu_r k_0^2-k_c^2}$。接近正方形时 TE$_{10}$ 与 TE$_{01}$ 可能接近简并，几何选轴不足以证明与外部软件选择了同一极化。

## 3. 端口几何探测

`detectRectangular(faceId)` 的现行判别按以下顺序执行。

1. 收集同面号的三角片和无向边使用次数。拒绝缺点、退化片、非有限面积或边出现超过两次的输入。对齐各片法向符号后累加，得到单位法向。
2. 只使用一次的边构成外露边。用最长外露线段的平面投影定一轴，另一轴由法向叉乘得到。早期版本对所有顶点做主成分拟合，内部顶点分布不均会旋转坐标并改变截止值。
3. 取最小点号顶点为平移锚点 $x_0$，计算投影宽高 $w,h$。长度容差 $\tau=10^{-10}\max(w,h)+64\epsilon_{\rm mach}\|x_0\|$。要求 $\min(w,h)>\tau$，翘曲不超过 $\tau$，三角片总面积与 $wh$ 相差不超过 $2(w+h)\tau$。
4. 每条外露边的两端须在同一矩形边界线上。用长边确定 `axisU`，按空间参考方向固定符号，`axisV` 取 `normal` 与 `axisU` 的叉积。若有已核实的积分线，由应用层最终校正主模极性。

这是对已剖分面的几何检查，不能保证任意自交或重叠三角剖分均能识别。APM 识别失败时明确拒绝。[数值端口和 TFE](../../../src/app/PortSetup.cpp)也调用几何检测以打印尺寸，非矩形结果本身不会阻止数值本征求解。

## 4. 离散与投影

[build](../../../src/apm/AnalyticPortBuilder.cpp)排除轮廓边，按与体棱元相同的方向收集自由迹。零阶每片最多 3 个基，一阶最多 8 个，详见[棱元基](../../primitives/fem.md)。令

$$
M_{ij}=\int_\Gamma\psi_i\cdot\psi_j\,dS,\qquad
b_i=\int_\Gamma\psi_i\cdot\mathbf e_t\,dS,\qquad
M d=b .
$$

两组积分均用 7 点五次规则。质量项最高四次，正弦右端通常有求积误差。程序做稠密 Cholesky 和前后代入，再算

$$
\alpha=\sqrt{\max(d^TMd,10^{-300})},\quad
u=d/\alpha,\quad m=b/\alpha\approx Mu .
$$

质量主元低于 $10^{-30}$ 时拒绝。归一化下限是工程保护，不能代替主模和正功率检查。对精确积分的正交投影有 $d^TMd\le1$，使用近似正弦求积时不将这个界当作无条件的逐点断言。早期未重归一的版本曾出现 S21 为 $+0.13$ dB 的记录。对 $n_\Gamma$ 个自由迹，稠密质量求解仍需 $O(n_\Gamma^3)$ 时间和 $O(n_\Gamma^2)$ 存储。

## 5. 数据契约

[PortModeSolver::setPrecomputed](../../../src/fem/PortModeSolver.cpp)注入单模。`edgeDofs` 保存 $u$，用于积分线电压和极性。`couplingWeights` 保存 $m$，用于边界载荷和 S 投影。`quadrature` 保存 $\sum_i u_i\psi_i$ 的重构值、法向、面积权重。不能把连续正弦场直接配给离散 $m$ 做功率积分。APM 不提供[显式 TFE](../transfinite-element/README.md)所需的数值多模完整迹。

## 6. 与 NPM 的历史对照

两条路径在理想矩形上对应同一连续 TE$_{10}$。有限网格上 APM 保留解析截止，NPM 使用离散本征值。比较复 S 前先核对积分线、参考面和相位。以下保留早期 BP filter 的五点记录，未作为本次构建复跑。

| 频点 | NPM S21_dB | APM S21_dB | 偏差 |
|---|---|---|---|
| 40.0 GHz | -10.910 | -10.900 | 0.010 |
| 40.75 GHz | -0.000160 | -0.000325 | < 0.001 |
| 41.5 GHz | -0.0692 | -0.0718 | 0.003 |
| 42.25 GHz | -12.636 | -12.653 | 0.017 |
| 43.0 GHz | -29.32 | -29.34 | 0.02 |

旧表的偏差列沿用原记录。41.5 GHz 按展示值重算为 0.0026 dB，原表取约 0.003 dB。旧工况在 40.75 GHz 附近的 S11 深零点记有约 1–3 dB 的差异，应同时检查线性幅值和复数绝对差。旧页提及的 0.05 dB 通带阈值只适用于当时的对照条件。

## 7. 历史性能和扩展范围

早期 BP filter 记录约 1100 个端口自由度，NPM 每端约 1 s，两端约 2 s。APM 几何检测小于 1 ms，质量装配和 Cholesky 约 50 ms。此前对 $5\times10^4$ 个迹的耗时预测未在相同机器、线程、版本和内存条件下核实。改变截面尺寸后仍须更新离散投影和功率归一化，不能只替换解析截止值。

矩形 TE$_{mn}$/TM$_{mn}$、圆波导模、同轴 TEM、Floquet 周期端口、手工指定坐标轴及跨几何复用 ROM 都属于扩展设想。现有 [ALPS](../alps-sweep/README.md) 的普通波端口分支可读取 APM 的耦合与截止，仍受策略和无损条件限制。新端口拟合与带内选模开关要求显式 TFE，不能在 APM 上使用。

## 8. 当前验证入口

- [FemPortChecks.hpp](../../../tests/fastsweep/FemPortChecks.hpp) 的 `checkAnalyticCrossSection` 使用旋转且非均匀剖分的矩形，检查尺寸和真空截止，另含翘曲、重叠、缺口和单三角形反例。入口为 `ctest --test-dir build -C Release -R '^fastsweep_tests$' --output-on-failure --no-tests=error`。
- [Direct 解析对照](../../algorithms/direct.md)给出两档基阶的 20 mm × 12 mm 直波导命令和独立相位误差。数值端口的离散截面矩阵检查另见 [PortEigenReference.hpp](../../../tests/fastsweep/PortEigenReference.hpp)。
