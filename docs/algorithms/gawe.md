# GAWE 单展开点投影

[Slone 等，2001](https://doi.org/10.1109/8.954940) 第 III 节式 (6)–(13) 用多项式方程、矩匹配和残差正交说明 Galerkin AWE。原文第 1509 页采用 $V^H$ 检验。BP-FEM 的 `--sweep gawe` 使用单点普通矩及 $V^T$ 检验，服务于无损、外积波端口双通道求解。它与 [MGAWE](../optimization/awe-family/mgawe-skill.md) 共用底层运算，参数映射独立。

## 从局部矩到全频响应

[GaweSweep::run](../../src/sweep/gawe/GaweSweep.cpp) 按 `--gawe-expansion` 指定的 Hz 或首末输出频率的算术平均确定 $f_*$。`toSinglePointMgawe` 只传一个展开点、`--gawe-order`（默认 12）和 `--gawe-drop-tolerance`（默认 $10^{-10}$）。[MgaweOptions](../../include/bpfem/sweep/mgawe/MgaweSweep.hpp) 的 `polynomialProjection`、`hermitianProjection` 均保留 false。

令 $\lambda=(2\pi f/c_0)^2$，$a=\max(\lambda_*,1)$，$t=(\lambda-\lambda_*)/a$。这里 $\lambda$ 的数值按 SI 单位计算。体项 $K-\lambda M=K-\lambda_* M-atM$ 在 $t$ 下精确一次，端口导纳、激励仍需各阶 Taylor 系数。全阶 $n\times n$ 方程的第 $k$ 个解系数为

$$
x_k=A_0^{-1}\!\left(b_k-\sum_{\ell=1}^{k}A_\ell x_{k-\ell}\right).
$$

[离线构建](../../src/sweep/mgawe/MgaweOffline.cpp) 选 `LambdaShift`，[局部矩](../../src/sweep/mgawe/MgaweMoments.cpp) 按[统一展开式](../optimization/awe-family/paper-reproduction.md)生成 $q$ 列。非零列先除以原二范数，再经两遍 Hermitian MGS。剩余二范数不大于阈值时舍弃，保留的 $V\in\mathbb C^{n\times r}$ 满足 $r\le q$。这一步与在线检验的左乘矩阵分开。

[GalerkinReducedModel](../../src/fastsweep/GalerkinReducedModel.cpp) 在目标频率用实际端口频率律解

$$
[V^TA(f)V]z(f)=V^Tb(f),\qquad x_r=Vz,\qquad m_i^Tx_r=(m_i^TV)z .
$$

预投影 $K,M$ 和端口向量以后，只需更新各频率标量系数。复对称检验要求 $V^T A V$ 可解，单靠 $V^HV\approx I$ 无法保证这一点。

```text
选择 f*，生成 q 个 λ 坐标的场矩
归一化，重正交，按相对余量删去相关方向
预投影 K、M 和端口
逐频恢复真实端口系数，求小系统，输出第一列的两路 S
```

单点需一次可复用数值分解及 $q$ 个逻辑右端。普通矩占 $O(nq)$ 空间，造基 $O(nqr)$，另计矩卷积与预投影。若有 $p$ 个秩一端口项，每点在线代价约 $O(r^3+pr^2)$，重构全场另需 $O(nr)$。遇到接近截止或宽带多谐振，局部基可能不足以容纳全带响应。该入口不做自动加点，也不接受 `--report-true-residual`。

## 区分单点 MGAWE

沿用[公共变量](README.md#最小配对算例)。第二条命令通过工厂设置 `polynomialProjection=true`，改用 $u=f/f_*-1$ 以及截断的端口频率律。两个局部变量满足 $t=(\lambda_*/a)(2u+u^2)$。在 $f_*>0$、解析且无秩截断时，有限阶换元矩阵为对角非零的三角矩阵，前 $q$ 个矩可张成同一空间。在线算子和有限精度删列仍可能不同。

```powershell
& $exe @io @pd @outer --sweep gawe --s-output legacy --sweep-points 5 --gawe-order 12 --gawe-expansion 9.5e9
& $exe @io @pd @outer --sweep mgawe --s-output legacy --sweep-points 5 --mgawe-points 1 --mgawe-order 12 --report-true-residual 1e-3
```

核对 `expansion_frequencies_hz`、`rom_dimension`、`deflated_columns` 和复数 S。基线 GA_5_0 的保留维数 12，复数最大差 $2.79\times10^{-15}$，只对应 GAWE。投影及相对删列回归见 [GalerkinProjection.cpp](../../tests/fastsweep/GalerkinProjection.cpp)。
