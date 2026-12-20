# 数学过程与源码

[扫频专题索引](../algorithms/README.md)提供统一符号、可运行命令、同网格复数比较和小算例实测。本页按执行顺序定位关键实现，从[命令行校验](../../src/app/CommandLineValidation.cpp)经[模型限制](../../src/app/ModelBuilder.cpp)、[策略工厂](../../src/factory/SweepStrategyFactory.cpp)进入方程与输出。AWE 族的论文式号与推导见[公式复现](../optimization/awe-family/paper-reproduction.md)。后端与扫频方法是两项独立选择。例如采用 PARDISO 的 Direct 逐频解全阶方程，采用 PARDISO 的 WCAWE 在展开点复用分解。

## 共用的全阶模型

以下外积方程限于无损体、传播波端口和未经参考面变换的散射参数。$k_0=2\pi f/c_0$，$K$ 是旋度刚度矩阵，$M$ 是介质质量矩阵，$m_p$ 为模态的耦合向量。$y_p$ 表示实际装配的端口导纳因子，$n_p$ 是单位功率场幅。单位入射列 $j$ 满足

$$
A(f)=K-k_0^2M+\mathrm{i}\sum_p y_p m_pm_p^T,\qquad
A(f)x_j=2\mathrm{i}y_j n_j m_j,\qquad
S_{ij}=\frac{m_i^T x_j}{n_i}-\delta_{ij}.
$$

以上方程写在未受约束的自由度上。PEC 完整行按零值约束处理。求和可以包含没有入射激励的端接模态。外部矩阵只按选定的可观测端口编号。均匀介质的截止与功率因子、集总端口、截止以下的额外模式、有损体分别使用对应实现，不能统一代入真空传播模公式。

| 环节 | 实现与检查 |
|---|---|
| 单元与装配 | [tetraGradients](../../src/core/Math.cpp) 使用局部边向量和有符号行列式。体积分使用正体积。[ElementData](../../src/fem/ElementIntegration.cpp) 在 11 个积分点分别复用基值和旋度。[assemble](../../src/fem/FEMAssembler.cpp) 装配实际频率，[buildAffineSystem](../../src/fem/AffineAssembly.cpp) 构造仿射分量。 |
| 数值端口 | [computeMultiMode](../../src/fem/PortEigenproblem.cpp) 解 $K_pv=k_c^2M_pv$，按质量范数归一化，形成 $m_p=M_pv$。[积分线](../../src/fem/PortIntegrationLine.cpp) 定向，[功率归一化](../../src/fem/PortNormalization.cpp) 随频率变化。 |
| TFE | [TransfiniteElementBuilder::build](../../src/tfe/TransfiniteElementBuilder.cpp) 调用上述数值多模特征求解，指定主激励模。它负责端口模态准备，三维体积分由 FEM 完成。默认外积路径保留端口迹，显式 [ModalSystem](../../src/tfe/ModalSystem.cpp) 用[单元级合同变换](../../src/tfe/ModalElementAssembly.cpp)消去这些迹，由模态坐标读出总波。两种方程的验证见 [TFE 专题](../optimization/transfinite-element/README.md)。 |
| 边界与输出 | [WavePortBC](../../src/bc/WavePortBC.cpp) 提供矩阵、入射和仿射贡献。[ResultExtractor](../../src/post/ResultExtractor.cpp) 接受场或端口投影。旧双通道模式还要除以实际复入射幅度。矩阵文件按频率、入射列、接收行排列。 |

## 扫频策略

### Direct 和 VF

[DirectSweep::run](../../src/sweep/direct/DirectSweep.cpp) 的普通矩阵输出用 `solveDirectMatrixSample`。VF 训练、控制及检查频率用 `solveFullOrderMatrixSample`。两者共用[全阶采样实现](../../src/sweep/FullOrderPortSampler.cpp)，后者保留逐列求解和按需计算导数的入口。[显式 Direct](../../src/sweep/direct/ModalDirect.cpp) 解紧凑系统，用总模态系数除以入射幅度，再从对应对角项扣除 1。Direct 两条路径都按[后端能力](solver-selection.md#direct-的多右端项)决定同频入射列能否合并回代。

[fitVector 与 VectorFitModel::evaluate](../../src/sweep/vf/VectorFitting.cpp) 用归一化变量 $s=\mathrm{i}f/f_{\rm scale}$ 拟合

$$
\widehat S(s)=D+\sum_{\ell=1}^m R_\ell/(s-a_\ell).
$$

极点跨通道共享，常数项和留数按通道确定。拟合结果已经是复数散射参数，输出时无需再次扣除单位入射。[VfSweep](../../src/sweep/vf/VfSweep.cpp) 调度常规拟合，[VfValidation](../../src/sweep/vf/VfValidation.cpp) 检查留出通道和普通自适应选点。[VfAdaptiveProbe](../../src/sweep/vf/VfAdaptiveProbe.cpp) 调用[探点算法](../../src/sweep/vf/VfProbeSampling.cpp)，[VfFullOrder](../../src/sweep/vf/VfFullOrder.cpp) 负责全阶诊断。留出样本缺失时保持 `not_evaluated`。通道数不符或复数误差非有限时报错，不能沿用旧误差。斜率诊断将每赫兹的解析导数与中心差分比较。训练、控制、冻结后的盲测和输出网格须分开计数。

[共享极点、采样和斜率](../algorithms/vector-fitting.md) 给出矩阵维数、QR 消元、松弛约束与 $dS/df$。归一化频率分母为最大训练频率。带导数时 $L/f_{\rm scale}$ 必须正且有限。`fixed` 的独立留出与 `adaptive` 的冻结判停集用途不同。`adaptive-probe` 冻结模型后才解盲检，验收还需通过覆盖、控制点和数值秩检查。`fit_poles_converged`、`fit_accuracy` 和 `fit_assessment` 分别记录不同条件。

### AWE、GAWE 与 MGAWE

[PolynomialPortMomentBuilder](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 给出局部算子和右端的系数。若 $A(t)=\sum_r A_rt^r$、$b(t)=\sum_r b_rt^r$，则普通矩递推为

$$
A_0 x_n=b_n-\sum_{r=1}^n A_r x_{n-r}.
$$

- [AweSweep::buildOffline](../../src/sweep/awe/AweSweep.cpp) 以 $t=f/f_0-1$ 生成 $2q$ 个矩。默认对两路端口投影分别做 Padé，目标阶为 $[q-1/q]$。逐场选项改为对场系数分别拟合。两通道实际拟合阶数以日志为准。详见[AWE 与 Padé](../optimization/awe-family/awe-skill.md)。
- [GaweSweep](../../src/sweep/gawe/GaweSweep.cpp) 将一个展开点和局部阶数交给 MGAWE 的独立调用接口。这里复用建模和评估逻辑。其选项由 `toSinglePointMgawe` 构造，不能据此把全部 MGAWE 命令行选项套到 GAWE 上。[GAWE](../algorithms/gawe.md) 以 $\lambda=k_0^2$、$t=(\lambda-\lambda_*)/\max(\lambda_*,1)$ 构造普通矩，在线按真实频率律用 $V^T$ 投影。
- [MgaweSweep](../../src/sweep/mgawe/MgaweSweep.cpp) 由[离线建模](../../src/sweep/mgawe/MgaweOffline.cpp)和[局部矩适配](../../src/sweep/mgawe/MgaweMoments.cpp)组织多个展开点，通过 [PolynomialMomentRecurrence](../../src/fastsweep/PolynomialMomentRecurrence.cpp) 生成局部矩，合并到同一入射列的全局基 $V$。[GalerkinReducedModel](../../src/fastsweep/GalerkinReducedModel.cpp) 解 $W A(f)V z=W b(f)$。命令行常规多项式模式在同一截止分支内选最近展开点，$W=V^T$。`--mgawe-2001` 使用最后一个多项式和 $V^H$，仍检验截止分支。真实残差驱动的工程模式可直接用频率系数。局部矩数与删去相关方向后的全局维数分别报告。
- [选点与判停](../../src/sweep/mgawe/MgaweAdaptive.cpp)和[多入射列](../../src/sweep/mgawe/MgaweMatrix.cpp)独立组织。第 4.6 节的[外积插值路径](../../src/sweep/mgawe/MgawePaper.cpp)与[显式 TFE-MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp)分别按相应方程计算。后者采用固定展开点、残差矩和共轭转置投影，真实残差直接对紧凑解应用 `ModalSystem::apply`。`chebyshev` 和 `residual` 在传统双通道下也可使用插值，前者生成普通矩，后者生成残差矩，二者使用普通转置。`paper` 采用共轭转置。详见[MGAWE 分支对照](../optimization/awe-family/mgawe-skill.md)。

### WCAWE

[WcaweSweep](../../src/sweep/wcawe/WcaweSweep.cpp) 在实际频率首末点的算术中点建模，$t=f/f_0-1$。首列求解 $A_0u_1=b_0$。后续列先由 [assembleCorrectedRhs](../../src/sweep/wcawe/PolynomialWcaweRecurrence.cpp) 构造校正右端，再求解 $A_0u_n=r_n$。

校正中，$A_1$ 作用于上一列，高阶 $A_r$ 作用于历史基的加权组合，右端系数也有自己的权重。权重由 [UpperTriangularBlockAction](../../src/sweep/wcawe/UpperTriangularBlockAction.cpp) 对历史上三角因子做连续子块回代。[appendCandidate](../../src/sweep/wcawe/WellConditionedBasisBuilder.cpp) 做双遍修正 Gram–Schmidt，正交内积使用共轭转置。约化方程的投影使用普通转置 $V^T$。

[离线适配](../../src/sweep/wcawe/WcaweOffline.cpp)构基，[预投影与在线求值](../../src/sweep/wcawe/WcaweProjection.cpp)计算频率响应。[矩阵路径](../../src/sweep/wcawe/WcaweMatrix.cpp)共用同一展开点的分解，各列独立递推。复核时既查上三角回代与独立矩投影，也查同一重构场对 Taylor 系统和实际频率系统的残差。MGAWE 与 WCAWE 在小频段给出相近的曲线时，可对比展开点、局部阶数、基维数及上三角校正记录。

[WCAWE 递推与检验](../optimization/awe-family/wcawe-skill.md) 按论文下标列出校正的作用次序。矩阵模式还支持单模显式 TFE。[electricExpansion](../../src/sweep/wcawe/WcaweMatrix.cpp) 在未缩放的电场迹坐标中构造中心方程，端口系数 $y_p=\omega\mu_0/s_p^2$，单位入射的峰值场右端系数 $2\mathrm{i}y_p\sqrt2\,s_p$，$s_p$ 为显式模态尺度。该坐标不同于 Block ALPS 的功率波坐标。先按各自定义读出原生 S，再作同网格对照。逐次回代的真实残差、多项式降阶残差、全阶物理方程残差和复数 S 偏差应分开检验。

### ALPS

[命令行](../../src/app/CommandLineValidation.cpp)默认将 `--sweep alps` 路由至[固定块步矩阵路径](../../src/sweep/alps/AlpsMatrix.cpp)。展开点 $f_*$ 默认为实际输出频率最小、最大值的算术平均。记 $k_*=2\pi f_*/c_0$，$A_0=A(f_*)$。构基用的近似特征问题和起始块为

$$
A_1u=\lambda A_0u,\qquad X_1=A_0^{-1}[b_1(f_*),\ldots,b_N(f_*)].
$$

外积端口用 $A_1=2k_*^2 M$。[显式模态 TFE](../../src/sweep/alps/ModalAlps.cpp) 用 $A_1=2k_*^2D_*MD_*$，此处 $M$ 是紧凑系统质量矩阵，$D_*$ 在内部为单位阵，在端口为展开点的模态尺度。[BlockLanczos](../../src/sweep/alps/BlockLanczos.cpp) 对保留块施加 $A_0^{-1}A_1$，在复对称双线性型下再正交化并消去相关方向。固定块步模式保留整个有效空间，Ritz 收敛情况只用于诊断。

[欧氏正交化](../../src/sweep/alps/AlpsProjection.cpp)得到共享基 $V$。各频率使用普通转置求解 $W(f)^T A(f)W(f)Z(f)=W(f)^T B(f)$。

- [外积路径](../../src/fastsweep/GalerkinReducedModel.cpp)用 $W(f)=V$，恢复实际端口导纳和单位功率激励。
- [显式模态路径](../../src/sweep/alps/ModalAlps.cpp)用 $W(f)=D(f)^{-1}D_*V$，内部行不变。这是本项目为保持物理场基 $D(f)W(f)=D_*V$ 而采用的坐标变换。体积分使用该物理基，传播模和倏逝模端接使用 $W(f)$ 的相应行，激励仅作用于传播模。紧凑解 $W(f)Z(f)$ 的信号行减去单位入射矩阵后得到 $S$。未启用拟合时，场重构与原方程残差使用同一紧凑解。详见[端口坐标推导](../optimization/alps-sweep/README.md#显式-tfe-的端口坐标)和 [ModalSystem](../../src/tfe/ModalSystem.cpp)。

矩阵路径的[两项自适应](../algorithms/alps-adaptive.md)限显式单模 TFE。`--alps-port-adaptive` 用归一化频率增量的幂基 Vandermonde 条件数选阶，以 Chebyshev 级数计算端口尺度。构基与投影使用拟合尺度，场提升前修正尺度比值，真实残差使用精确紧凑算子。`--alps-eigen-adaptive` 依据 [AlpsBandSelector](../../src/sweep/alps/AlpsBandSelector.cpp) 的 $f_*\sqrt{1+2/\lambda}$ 正频率映射、Ritz 残差、谱与响应稳定性选出带内方向及必要背景。候选还需独立投影预检。拒绝压缩时保留有效前缀，端口拟合若开启仍有效。`--alps-response-guard` 是显式放宽 Ritz 要求的独立选择，默认关闭。

[AlpsSweep](../../src/sweep/alps/AlpsSweep.cpp) 保留双通道接口。显式选择 [pade 分支](../../src/sweep/alps/AlpsPade.cpp)时，对 $\lambda=k_0^2$ 使用 $t=(\lambda-\lambda_0)/\max(\lambda_0,1)$，将端口和右端线性化为 $A_0+tA_1$ 与 $b_0+tb_1$。增广一个标量状态得到 $L_0+tL_1$。双边 Lanczos 使用 $G=-L_0^{-1}L_1$ 和 $G^T$，为两个端口投影分别建立 [Lanczos–Padé 模型](../../src/sweep/alps/LanczosPadeModel.cpp)。这里 $A_1$ 是关于 $t$ 的一阶导数，不等于 Block 的 $2k_*^2M$。增广和递推见[双边 Lanczos](../algorithms/lanczos.md)。

双通道 `legacy` 下，`projected` 正交化输入通道右基的场部分。`block` 使用全部有效分块方向，`ritz` 只选满足条件的带内 Ritz 方向，限诊断。这三条路径均投影原频率的方程，输出第一端口入射的 $S_{11}$、$S_{21}$。适用条件、块步数与自适应判据见 [ALPS 专题](../optimization/alps-sweep/README.md)，记录入口见[诊断](../../src/sweep/alps/AlpsDiagnostics.cpp)。ALPS 重建前清空已有模型和计时，失败后不能继续使用旧基。

## 复用边界

- WCAWE 追加一列时，旧基向量保持不变。正交误差只需更新新列与全部已有列及自身的内积，并保留历次最大误差。这一优化不改变两遍正交化。
- [solveWithProduct](../../include/bpfem/linalg/FactorizedSolveSession.hpp) 将同一算子、候选解和右端的已核验矩阵乘交给 WCAWE 递推。若没有可复用的乘积，由递推自行计算。线性收敛和矩递推残差仍分别判定。
- WCAWE 的组合缓冲区只在同一校正右端内复用，每阶先清零。只含端口项的高阶系数可在端口迹上计算组合。相关回归见 [testWcawePortCombination](../../tests/fastsweep/WcaweRecurrence.cpp)。
- MGAWE 自适应扩基时，通过 `releaseBasis` 取回基的存储并使上一轮投影失效。矩阵模式的 `evaluateMatrixColumn` 用同一组约化坐标完成端口投影和按需场重构，无需为每个输出点都保留全阶场。
- MGAWE 和 WCAWE 的端口向量由 [PolynomialPortMomentBuilder](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 按有效迹存储。Block ALPS 外积矩阵模式也使用稀疏端口投影，保留 AWE 和 ALPS 双通道的稠密入口。固定稀疏图上的 K/M 可共用同一个零基槽号，槽号不能跨图使用。

- [BacksolveWindow](../../src/sweep/BacksolveWindow.hpp) 对 ALPS、单列 WCAWE 和非模态 MGAWE 的相应调用区间取后端计数差，防止把前一轮回代计入本轮。拆批宽度不可还原时最大批宽记 0。WCAWE 全矩阵独立按组计数，共享调用只按一次汇总。显式 MGAWE 在上下文允许时于最后一个全阶会话结束后释放因子，保留跨展开点的符号分析复用。
- [Block ALPS 预检](../../src/sweep/alps/AlpsMatrix.cpp) 随离线工作计时。`preflight_vs_prefix_max_abs` 和首个超差通道保留候选被拒时的证据，`online_vs_prefix_max_abs` 只反映最终路径。一次预检的已算点数和 RHS 数不并入正式在线计数。字段由 [SweepDiagnosticsJson](../../src/post/SweepDiagnosticsJson.cpp) 写出。

## 核验入口

| 覆盖目标 | 操作入口 |
|---|---|
| 网格、梯度、端口投影、PEC 与仿射零阶 | [端口与装配测试](../testing/port-assembly-smoke.md) |
| AWE、GAWE、MGAWE、WCAWE 和 ALPS 的递推、投影及矩匹配 | [CTest 构建](../testing/build-checks.md)与[复现说明](../optimization/awe-family/paper-reproduction.md) |
| Direct、MGAWE、WCAWE 完整入射列、残差报告与输出身份 | [矩阵脚本](../../scripts/s_matrix_smoke.mjs)、[真实残差脚本](../../scripts/true_residual_acceptance_smoke.mjs) |
| Block ALPS 共享基、1 至 4 路入射、两项自适应与显式模态 TFE | [多端口全阶对照](../../tests/fastsweep/Lanczos.cpp)、[模态投影与场重构](../../tests/fastsweep/ModalDirect.cpp) |
| VF 极点拟合、盲测隔离、斜率与对照 | [VF 脚本](../../scripts/vector_fitting_smoke.mjs)与[数值验证](../validation/README.md) |
