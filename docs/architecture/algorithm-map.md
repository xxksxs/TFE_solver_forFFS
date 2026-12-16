# 数学过程与源码

本页描述仓库实际执行的方程、分支与对照方式。AWE 族的论文式号与推导见[公式复现](../optimization/awe-family/paper-reproduction.md)。后端与扫频方法是两项独立选择。例如采用 PARDISO 的 Direct 逐频解全阶方程，采用 PARDISO 的 WCAWE 在展开点复用分解。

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

### AWE、GAWE 与 MGAWE

[PolynomialPortMomentBuilder](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 给出局部算子和右端的系数。若 $A(t)=\sum_r A_rt^r$、$b(t)=\sum_r b_rt^r$，则普通矩递推为

$$
A_0 x_n=b_n-\sum_{r=1}^n A_r x_{n-r}.
$$

- [AweSweep::buildOffline](../../src/sweep/awe/AweSweep.cpp) 以 $t=f/f_0-1$ 生成 $2q$ 个矩。默认对两路端口投影分别做 Padé，目标阶为 $[q-1/q]$。逐场选项改为对场系数分别拟合。实际拟合阶数以诊断为准。
- [GaweSweep](../../src/sweep/gawe/GaweSweep.cpp) 将一个展开点和局部阶数交给 MGAWE 的独立调用接口。这里复用建模和评估逻辑。其选项由 `toSinglePointMgawe` 构造，不能据此把全部 MGAWE 命令行选项套到 GAWE 上。
- [MgaweSweep](../../src/sweep/mgawe/MgaweSweep.cpp) 由[离线建模](../../src/sweep/mgawe/MgaweOffline.cpp)和[局部矩适配](../../src/sweep/mgawe/MgaweMoments.cpp)组织多个展开点，通过 [PolynomialMomentRecurrence](../../src/fastsweep/PolynomialMomentRecurrence.cpp) 生成局部矩，合并到同一入射列的全局基 $V$。[GalerkinReducedModel](../../src/fastsweep/GalerkinReducedModel.cpp) 解 $W A(f)V z=W b(f)$。命令行常规多项式模式在同一截止分支内选最近展开点，$W=V^T$。`--mgawe-2001` 使用最后一个多项式和 $V^H$，仍检验截止分支。真实残差驱动的工程模式可直接用频率系数。局部矩数与删去相关方向后的全局维数分别报告。
- [选点与判停](../../src/sweep/mgawe/MgaweAdaptive.cpp)和[多入射列](../../src/sweep/mgawe/MgaweMatrix.cpp)独立组织。第 4.6 节的[外积插值路径](../../src/sweep/mgawe/MgawePaper.cpp)与[显式 TFE-MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp)分别按相应方程计算。后者采用固定展开点、残差矩和共轭转置投影，真实残差直接对紧凑解应用 `ModalSystem::apply`。见[模式对照](../optimization/awe-family/paper-reproduction.md)。

### WCAWE

[WcaweSweep](../../src/sweep/wcawe/WcaweSweep.cpp) 在实际频率首末点的算术中点建模，$t=f/f_0-1$。首列求解 $A_0u_1=b_0$。后续列先由 [assembleCorrectedRhs](../../src/sweep/wcawe/PolynomialWcaweRecurrence.cpp) 构造校正右端，再求解 $A_0u_n=r_n$。

校正中，$A_1$ 作用于上一列，高阶 $A_r$ 作用于历史基的加权组合，右端系数也有自己的权重。权重由 [UpperTriangularBlockAction](../../src/sweep/wcawe/UpperTriangularBlockAction.cpp) 对历史上三角因子做连续子块回代。[appendCandidate](../../src/sweep/wcawe/WellConditionedBasisBuilder.cpp) 做双遍修正 Gram–Schmidt，正交内积使用共轭转置。约化方程的投影使用普通转置 $V^T$。

[离线适配](../../src/sweep/wcawe/WcaweOffline.cpp)构基，[预投影与在线求值](../../src/sweep/wcawe/WcaweProjection.cpp)计算频率响应。[矩阵路径](../../src/sweep/wcawe/WcaweMatrix.cpp)共用同一展开点的分解，各列独立递推。复核时既查上三角回代与独立矩投影，也查同一重构场对 Taylor 系统和实际频率系统的残差。MGAWE 与 WCAWE 在小频段给出相近的曲线时，可对比展开点、局部阶数、基维数及上三角校正记录。

### ALPS

[AlpsSweep](../../src/sweep/alps/AlpsSweep.cpp) 默认采用 [pade 分支](../../src/sweep/alps/AlpsPade.cpp)，对 $\lambda=k_0^2$ 使用 $t=(\lambda-\lambda_0)/\max(\lambda_0,1)$，将端口和右端线性化为 $A_0+tA_1$ 与 $b_0+tb_1$。增广一个标量状态得到 $L_0+tL_1$。双边 Lanczos 使用 $G=-L_0^{-1}L_1$ 和 $G^T$，为两个端口投影分别建立 [Lanczos–Padé 模型](../../src/sweep/alps/LanczosPadeModel.cpp)。

`projected` 正交化输入通道右基的场部分。`block` 和 `ritz` 通过 [BlockLanczos](../../src/sweep/alps/BlockLanczos.cpp) 形成分块空间，前者使用全部有效方向，后者只选取满足条件的带内 Ritz 方向，限诊断。这三条路径均在[投影求解](../../src/sweep/alps/AlpsProjection.cpp)中保留原频率的导纳与激励，输出第一端口入射的 $S_{11}$、$S_{21}$。适用条件、块步数与自适应判据见 [ALPS 专题](../optimization/alps-sweep/README.md)，记录入口见[诊断](../../src/sweep/alps/AlpsDiagnostics.cpp)。 ALPS 重建前清空已有模型和计时，失败后不能继续使用旧基。

## 复用边界

- WCAWE 追加一列时，旧基向量保持不变。正交误差只需更新新列与全部已有列及自身的内积，并保留历次最大误差。这一优化不改变两遍正交化。
- [solveWithProduct](../../include/bpfem/linalg/FactorizedSolveSession.hpp) 将同一算子、候选解和右端的已核验矩阵乘交给 WCAWE 递推。若没有可复用的乘积，由递推自行计算。线性收敛和矩递推残差仍分别判定。
- WCAWE 的组合缓冲区只在同一校正右端内复用，每阶先清零。只含端口项的高阶系数可在端口迹上计算组合。相关回归见 [testWcawePortCombination](../../tests/fastsweep/WcaweRecurrence.cpp)。
- MGAWE 自适应扩基时，通过 `releaseBasis` 取回基的存储并使上一轮投影失效。矩阵模式的 `evaluateMatrixColumn` 用同一组约化坐标完成端口投影和按需场重构，无需为每个输出点都保留全阶场。
- MGAWE 和 WCAWE 的端口向量由 [PolynomialPortMomentBuilder](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 按有效迹存储。稀疏表示用于右端与投影，保留 AWE 和 ALPS 的稠密入口。固定稀疏图上的 K/M 可共用同一个零基槽号，槽号不能跨图使用。

## 核验入口

| 覆盖目标 | 操作入口 |
|---|---|
| 网格、梯度、端口投影、PEC 与仿射零阶 | [端口与装配测试](../testing/port-assembly-smoke.md) |
| AWE、GAWE、MGAWE、WCAWE 和 ALPS 的递推、投影及矩匹配 | [CTest 构建](../testing/build-checks.md)与[复现说明](../optimization/awe-family/paper-reproduction.md) |
| Direct、MGAWE、WCAWE 完整入射列、残差报告与输出身份 | [矩阵脚本](../../scripts/s_matrix_smoke.mjs)、[真实残差脚本](../../scripts/true_residual_acceptance_smoke.mjs) |
| VF 极点拟合、盲测隔离、斜率与对照 | [VF 脚本](../../scripts/vector_fitting_smoke.mjs)与[数值验证](../validation/README.md) |
