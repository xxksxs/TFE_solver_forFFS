# 超限元（Transfinite Element，TFE）专题

本页说明当前端口方程。两条路径使用相同的[数值截面本征模](../../algorithms/ports.md)。仅指定 `--port-method tfe` 会使用旧的秩一外积加载，保留全部自由端口迹。增加 `--tfe-formulation modal` 才启用显式模态自由度替换。截断模态后两者一般不等价，详见[方程核验与反例](../tfe-modal-equivalence-46.md)。

## 显式替换

在输入工程、网格、配对与独立输出路径参数之外，按需选用一组参数。下列 16 阶 WCAWE 是示例设置，其程序默认值为 12 阶。

```text
--port-method tfe --tfe-formulation modal --sweep direct --s-output matrix
--port-method tfe --tfe-formulation modal --sweep mgawe --mgawe-model paper --mgawe-points 3 --mgawe-order 12 --s-output matrix
--port-method tfe --tfe-formulation modal --sweep wcawe --wcawe-order 16 --tfe-modes-per-port 1 --s-output matrix
--port-method tfe --tfe-formulation modal --sweep alps --alps-model block --alps-order 12 --s-output matrix
--port-method tfe --tfe-formulation modal --sweep alps --alps-model block --alps-order 12 --s-output matrix --alps-port-adaptive --alps-eigen-adaptive
```

### 适用范围

- 零阶或一阶棱元，无损体材料。波端口截面各自均匀、无损、各向同性，保留原模态阻抗和参考面。每个 AEDT 端口声明一个主模。禁止集总端口、去嵌和阻抗变换。常规外壁为 PEC。[Perfect H](../../../src/fem/PecConstraints.cpp)按自然边界处理，不得与端口共边。它没有独立边界算子，`validatedModalElements` 检查注册的边界类时不会据此排除 Perfect H。下列波导对照不构成对所有磁壁组合的物理验证。
- [TransfiniteElementBuilder::build](../../../src/tfe/TransfiniteElementBuilder.cpp)按截止值排序，模式 0 为传播信号模。`--tfe-modes-per-port N` 为每端口保留模态总数，默认 1。其余 $N-1$ 个须全带倏逝。显式替换拒绝模态不足、保留模在带内跨截止等情形。程序不证明所有未保留模均为倏逝。物理端口有多个传播模时，本路径不提供完整广义多模 S。
- Direct 和固定 MGAWE paper 可显式选择双端口 `--s-output legacy`，按首端口工程激励输出第一列。未指定时默认完整矩阵。MGAWE 要求非零频宽。WCAWE 必须显式指定 `--s-output matrix` 且每端口一个保留模。
- 显式 TFE 的 ALPS 要求 oneMKL、`--alps-model block` 和完整矩阵。默认固定 12 个块步。新端口拟合与选模开关可以分别或同时启用，要求每端口一个保留模、非零频宽和中点展开。旧双通道 `--alps-adaptive` 不适用于此路径。参见 [CLI](../../../src/app/CommandLineValidation.cpp) 和[自适应记录](../../changes/2026-12-19-alps-adaptive.md)。

### 公式来源与变量

Zhu 与 Cangellaris，*Multigrid Finite Element Methods for Electromagnetic Field Modeling*（2006），第 198、200–203 页式（6.111）、（6.118）至（6.121）、（6.127）至（6.132）、（6.137）至（6.139）给出场与磁场配对、总波坐标、激励和矩阵。书中第 203 页明确指出，受激通道需从求得的总模态系数中扣除 1。

Liu 等，*Multi-mode Simulation for An Output Window of Gyrotron Based on Transfinite Element Method*（IVEC 2023），第 1 页式（5）至（7）使用相同的电场模态替换与双倍入射磁场项。式（7）下块记为 $S$，其读出要结合式（5）、（6）的总波含义。式（4）所印磁场边界项未显式带出后续方程中的 $j\omega\mu_0$ 尺度。本项目用[法拉第定律与弱式](../../primitives/fem.md#频域弱式)及专著的归一化配套核对。该论文演示多个传播模，本实现的信号通道范围更窄。

### 从全场到紧凑矩阵

1. 施加 PEC 后，设有 $n$ 个自由度，其中 $n_P$ 个自由端口迹。共保留 $m$ 个模式，$P$ 个物理端口。按内部、信号、附加模的顺序，紧凑维数为 $n_c=n-n_P+m$，内部维数 $n_I=n-n_P$。每端口的全部自由迹编号从 `traceDofs` 取得，即使所有保留模在某行的系数恰好为零，该行也要从内部空间排除。
2. 令实模态形状矩阵 $U\in\mathbb R^{n_P\times m}$ 满足 $U^T M_\Gamma U=I$。`prepareTrace` 检查自由迹不可跨端口共享、重复或落在 PEC 上，形状和弱式权重的交叉重叠逐项偏差须小于 $10^{-9}$。另在 $k_0^2=2k_{c,0}^2$ 检查单模数值功率与理论值的相对偏差小于 $10^{-9}$。这个辅助频率只用于检查归一化。
3. 在适当置换后写 $T_0=\operatorname{diag}(I,U)$，并在提升到原场时补回 PEC 零行。[单元装配](../../../src/tfe/ModalElementAssembly.cpp)直接计算 $K_c=T_0^T K T_0$、$M_c=T_0^T M T_0$。原单元非对角项若映射到同一紧凑对角，两份对称贡献均要计入。[全空间 CSR 参照构造](../../../src/tfe/ModalSystem.cpp)在已装配体矩阵上计算同一合同变换。两条路径均不重复加载原场端口外积。
4. `PortScaling::scales` 取 $\Delta_p=k_0^2-k_{c,0,p}^2$，$|Y_p|=\sqrt{\varepsilon_{r,p}/\mu_{r,p}}\sqrt{|\Delta_p|}$，$s_p=\sqrt{\omega\mu_0/|Y_p|}$。主模要求 $\Delta_p>8\epsilon_{\rm mach}k_0^2$，附加模要求 $\Delta_p<-8\epsilon_{\rm mach}k_0^2$。构造时检查工程中为正的频带端点，求值时也检查实际频率。传播模的 $s_p=N_p/\sqrt{2}$，$N_p$ 是代码 1 W 峰值场尺度。

令 $D=\operatorname{diag}(I,s_1,\ldots,s_m)$，$E$、$F$ 分别由传播模和倏逝模的紧凑坐标单位列构成，$a\in\mathbb C^P$ 为入射波向量。则

$$
\left[D^T(K_c-k_0^2 M_c)D+j\omega\mu_0 EE^T+\omega\mu_0 FF^T\right]y
=2j\omega\mu_0 Ea .
$$

附加倏逝模项是本项目对式（6.139）的实坐标扩展。对 $\exp(+j\omega t)$，外向衰减 TE 的载荷为正实 $|Y_p|$，乘 $s_p^2$ 得 $+\omega\mu_0$。它不接受入射，也不计作功率波通道。单位入射第 $k$ 列为 $S_{:k}=E^Ty-e_k$，峰值场为 $\sqrt2 T_0Dy$。

这一步限制了允许的迹。若该频点未限制的全场解的自由迹已在 $\operatorname{range}(U)$ 中，且受限方程非奇异，两个解可一致。保留全部迹并引入独立重叠量时，对辅助量作 Schur 消元也能恢复普通外积。这个恒等式不能说明降维后的显式替换等价于消元。

## 各算法使用的坐标

[Direct](../../../src/sweep/direct/ModalDirect.cpp) 逐频形成精确紧凑矩阵，并在后端支持时复用该频点的分解。`matrix(f)` 和 `apply(f,x,out)` 共用上三角项。`rhs` 每次清除旧激励。`lift` 只在需要原场时使用，详见 [Direct 基准](../../algorithms/direct.md)。

[MGAWE](../../../src/sweep/mgawe/ModalMgawe.cpp) 在公共 Chebyshev–Lobatto 网格上插值涉及端口的完整频变修正 $(D_{ii}D_{jj}-1)(K_c-k_0^2M_c)_{ij}$。体内二次项、辐射和激励一次项精确表示。每列独立构造局部残差矩，同一展开点共享分解，按 $V^H A V$ 投影。线性相关方向会被剔除。指定 `--report-true-residual 1e-3` 时用原紧凑方程的无穷范数复算相对残差，超标仍保留结果。该参数为示例报告门限。

[WCAWE](../../../src/sweep/wcawe/WcaweMatrix.cpp) 在未缩放的电场迹坐标建立波数 Taylor 级数。每口只保留一个传播主模，$e_p$ 选择相应紧凑迹自由度。取 $x=\sqrt2Dy$、$Y_p=\omega\mu_0/s_p^2$，单位入射 $p$ 时有

$$
A_e=K_c-k_0^2M_c+j\sum_qY_q e_q e_q^T,\qquad
b_p=2jY_p\sqrt2s_p e_p,\qquad
S_{qp}=\frac{e_q^T x_p}{\sqrt2s_q}-\delta_{qp}.
$$

所有列共享中心分解，各列独立递推与投影。请求场时才保留紧凑自由度到全局棱元的提升映射。中心回代残差与输出点的模型残差应分别记录。频变换元与有限阶截断一般不交换，全阶换元关系不足以保证两种降阶模型逐点一致。

[Block ALPS](../../../src/sweep/alps/ModalAlps.cpp) 在展开点 $f_*$ 用全部单位入射构造共享基 $V$。固定路径使用 $W(f)=D(f)^{-1}D(f_*)V$，按普通转置 $W(f)^T A(f)W(f)$ 投影。内部基分量保持不变，所有保留模按尺度比调整。第 $k$ 列紧凑解 $y=W(f)z_k$ 用于读出总波并按需重构场。

- `--alps-port-adaptive` 对 $D$ 的端口对角作拟合，实际投影和输出坐标使用拟合尺度，`liftField` 先换算后再按精确尺度提升。`residual` 将报告的紧凑解代回精确系统，不能用拟合误差代替。
- `--alps-eigen-adaptive` 可改变块步数与保留维数。严格选模、背景方向、响应判据和回退见[自适应实现与验收](../../changes/2026-12-19-alps-adaptive.md)。未选模而保留完整基时不能报告为成功压缩。

## 核验与历史

- [ModalTraceReference.hpp](../../../tests/fastsweep/ModalTraceReference.hpp)用独立 $7\times6$ 迹变换和两种端口填充，逐列检查矩阵、复激励、PEC、极性、附加模及峰值场。结合 [ModalDirect.cpp](../../../tests/fastsweep/ModalDirect.cpp)、[TfeEquivalence.cpp](../../../tests/fastsweep/TfeEquivalence.cpp) 与 [MgawePaper.cpp](../../../tests/fastsweep/MgawePaper.cpp)，在已构建仓库中执行 `ctest --test-dir build -C Release -R '^fastsweep_tests$' --output-on-failure --no-tests=error`。
- [2026-12-16 显式 TFE](../../changes/2026-12-16-modal-tfe.md)与 [2026-12-19 原生矩阵](../../changes/2026-12-19-native-matrix.md)保留原配置及历史实验。复跑时记录全场维数、剔除数、保留模数、紧凑维数、实际求解列和后端。
- [旧外积实施记录](tfe-plan.md)中的多模加载、旧 CLI 和 BP filter 历史值只按其当时范围解读。[早期理论源](tfe-theory-cn.tex)和 [PDF](tfe-theory-cn.pdf)含解析模张量积、增广系统与 Schur 设计。有关单保留模可还原 APM 的解释须结合[等价条件与反例](../tfe-modal-equivalence-46.md)，不能作为现行显式路径的实现说明。早期解析端口现位于 [APM](../analytic-port/README.md)。
