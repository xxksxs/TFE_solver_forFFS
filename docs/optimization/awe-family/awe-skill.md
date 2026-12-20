# AWE 与场、端口 Padé 近似

AWE 在一个展开点求场的幂级数，再按目标量建立有理近似。Pillage 与 Rohrer 的 [Asymptotic Waveform Evaluation for Timing Analysis](https://doi.org/10.1109/43.45867) 是方法背景。场分量 Padé 可对照 Reddy 与 Deshpande 的 [NASA/CR-97-206261](https://ntrs.nasa.gov/api/citations/19980006278/downloads/19980006278.pdf?attachment=true#page=18) 式 (21)–(26)。该报告考察散射场，工程中的波端口投影和功率归一化另由本项目给出。

## 方程与源码

无损外积系统在 $t=f/f_*-1$ 上按[系数约定](paper-reproduction.md)递推前 $2q$ 个场矩 $x_0,\ldots,x_{2q-1}\in\mathbb C^n$。`--awe-order` 的 $q$ 默认 8。`--awe-expansion` 指定正频率 Hz，默认取首末输出频率的算术平均。见 [AweSweep::run 与 buildOffline](../../../src/sweep/awe/AweSweep.cpp)。

设 $c_k$ 为目标量的 Taylor 系数，$c_{k<0}=0$，$D_0=1$。令 $C(t)D(t)-P(t)=O(t^{L+M+1})$，比较幂次可得

$$
\sum_{j=1}^M c_{k-j} D_j=-c_k,\quad k=L+1,\ldots,L+M,\qquad
P_i=\sum_{j=0}^{\min(i,M)}D_jc_{i-j},\quad 0\le i\le L .
$$

[PadeApproximant::build](../../../src/sweep/awe/PadeApproximant.cpp) 解 $M\times M$ 的稠密方程，按 Horner 法求 $P(t)/D(t)$。目标 $[L/M]=[q-1/q]$。`pivotRatio` 是消元主元比，不能解释为奇异值条件数。本方法不执行逐极点留数分解或自动删极点。

| 模型 | 矩与求值 | 失败语义 |
|---|---|---|
| `wavenumber_port_pade`，默认 | 对前两个物理端口分别取 $c_k=m_i^Tx_k$，算出未归一化投影后用目标频率的实际因子和复入射幅度提取 S | `buildBestEffort` 只对有限奇异矩系统逐次减分母阶，最小 0。日志可见两路实际阶数 |
| `wavenumber_field_pade`，`--awe-field-pade` | 每个自由度分别取 $c_k=(x_k)_a$，复原场后交给 [ResultExtractor](../../../src/post/ResultExtractor.cpp) | 严格指定阶，恒零序列单独构造 $[0/0]$。其他奇异分量报 DOF 索引 |

“先投影再 Padé”和“先逐分量 Padé 再投影”一般不交换。两个投影均面向 `--s-output legacy`，不生成完整矩阵。默认端口路径没有可供任意位置查询的全场有理模型。逐场模式检查所有保留模的截止分支。端口模式会拒绝将未传播的入射展开点外推至传播点，因为此时所有阶的激励矩均为零，扣除入射波会产生虚假的全反射。传播侧展开仍保留低于截止的兼容占位，不能用这些点评价功率或误差。波导复核见[命令行回归](../../../tests/cli_smoke.py)。两条路径均须独立检查带边。

```text
在 f* 装配 A0、b0，建立求解会话
对 k = 0 … 2q−1 求 A0 xk = bk − Σ Ar x(k−r)
对两路端口投影或每个 DOF，构造对应 P 和 D
对每个输出频率，计算 t，检查分母，按当前端口约定恢复 S
```

近极点保护为 $|D(t)|\le10^{-14}\sum_j|D_j|\,|t|^j$。非有限矩、匹配误差或求值触发错误。即使分母通过此检查，附近高敏感仍可能放大截断误差。构建代价包括展开点分解、$2q$ 次逻辑求解、卷积作用及 $O(hq^3)$ 的 Padé 系统，$h=2$ 或 $n$。场矩存储 $O(nq)$，有理系数 $O(hq)$，每点求值 $O(hq)$，另计端口提取。高阶普通矩可能病态，须检查系数匹配与独立 Direct 误差。

## 复核

沿用[最小配对算例](../../algorithms/README.md#最小配对算例)的变量。第一条对应基线 A_5_0，5 点两路的最大复数差为 $2.19\times10^{-15}$。第二条用于单独检查逐场分支，不沿用第一条结果。

```powershell
& $exe @io @pd @outer --sweep awe --s-output legacy --sweep-points 5 --awe-order 8
& $exe @io @pd @outer --sweep awe --s-output legacy --sweep-points 5 --awe-order 2 --awe-field-pade
```

[MomentsAndPade.cpp](../../../tests/fastsweep/MomentsAndPade.cpp) 覆盖普通矩、精确有理响应、奇异降阶与非有限拒绝。独立验算可用 $1/(1-2t+3t^2)$，前三个系数为 $1,2,1$，$[0/2]$ 的分母应还原 $1,-2,3$。
