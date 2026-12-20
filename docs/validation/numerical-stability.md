# 数值稳定性与误差判读

本页给出 BP-FEM 的容差、单位、判据和适用边界。公式来源见 [AWE 族论文对照](../optimization/awe-family/paper-reproduction.md)、[端口约定](../algorithms/ports.md)、[ALPS 自适应](../algorithms/alps-adaptive.md) 和 [VF](../algorithms/vector-fitting.md)。CLI 默认值以 [SimulationConfig](../../include/bpfem/core/SimulationConfig.hpp) 和[组合校验](../../src/app/CommandLineValidation.cpp) 为准。文中夹具验收界限只约束对应的回归测试，不修改求解器默认值。

**判断一次运行是否可用，先核对输入与输出身份，再检查全阶求解、近似模型和散射参数。** 求解收敛、降阶基正交、投影后残差小或功率守恒，都不能单独保证逐频复数 S 准确。下面的近截止例在列功率偏差不到 $3\times10^{-15}$ 时仍有约 0.718 的复数 S 偏差。

## 1. 量纲和离散方程

采用 $e^{+j\omega t}$，频率 $f$ 用 Hz，$\omega=2\pi f$ 用 rad/s，$k_0=\omega/c_0$ 用 m⁻¹，$\lambda=k_0^2$ 用 m⁻²。几何以 m 参与积分。体弱式和单个传播 TE 模的端口项为

$$
A=K-\lambda M+j\sum_p Y_p m_p m_p^T,\qquad
b=2j\sum_pY_p N_p a_p m_p .
$$

$K$ 积分 $\mu_r^{-1}\operatorname{curl}W_i\cdot\operatorname{curl}W_j$，$M$ 积分 $\epsilon_r^\ast W_i\cdot W_j$。这里 $\epsilon_r^\ast$ 指有效复相对介电常数 $\epsilon_r(1-j\tan\delta_e)-j\sigma/(\omega\epsilon_0)$，$\sigma$ 用 S/m。磁损耗按 $\mu_r(1-j\tan\delta_m)$ 进入逆磁导率。PEC 约束切向自由度，PMC 对应无表面项的自然边界。对称双线性形式保留普通转置 $T$，复数欧氏范数和正交性用共轭转置 $H$。坐标、定向、材料、边界、激励以及传播端口数任一改变，都要重建比较基线。

| 检查对象 | 实现判据与边界 | 核对入口 |
|---|---|---|
| 四面体、单元积分 | 有限坐标、四个不同且有效的节点，$V>10^{-24}$ m³。梯度求逆另拒绝 $\lvert6V\rvert<10^{-30}$ m³。棱元方向取决于拓扑映射。体积合格仍可能有狭长单元及病态 Jacobian | [MeshValidation](../../include/bpfem/core/MeshValidation.hpp)、[Math](../../src/core/Math.cpp)、[ElementIntegration](../../src/fem/ElementIntegration.cpp)、[独立单元参考](../../tests/fastsweep/ReferenceTetrahedron.hpp) |
| 材料、约束 | 正有限的磁导率实部、有限损耗及可表示的逆。电导项的分母有 $10^{-300}$ 数值下界。不能把有损或有源配置按无损互易器件验收 | [材料映射](../../src/fem/MaterialAssignment.cpp)、[装配](../../src/fem/FEMAssembler.cpp)、[PEC](../../src/fem/PecConstraints.cpp) |
| 端口面、积分线 | 模态三角形面积必须大于 $10^{-30}$ m²。解析矩形以 $10^{-10}\max(a,b)+64\epsilon\lVert x_{\rm anchor}\rVert$ m 评估几何误差。积分线分段参数容差 $10^{-9}$，共面容差 $10^{-8}\max(L,\sqrt A)$ m，舍去绝对值不超过 $10^{-14}$ 的权重。电压须满足 $\lvert\sum v_i\rvert>10^{-12}\sum\lvert v_i\rvert$ 才可定极性 | [解析端口](../../src/apm/AnalyticPortBuilder.cpp)、[积分线](../../src/fem/PortIntegrationLine.cpp)、[端口基函数](../../src/fem/PortBasis.hpp) |
| 数值模态 | $K_tu=\nu M_tu$，$u^TM_tu=1$，$m=M_tu$。筛选 $\nu>\max(10^{-9}\ {\rm m}^{-2},10^{-10}\lvert\nu_{\max}\rvert)$。原生 Jacobi 以最大非对角元小于 $10^{-10}$ 和 $\max(100,50n^2)$ 轮上限控制。迹系数和质量加权系数分别保留绝对值大于 $10^{-18}$ 的项。无合格根时旧路径保留候选，显式 TFE 禁止用它替换端口。复核时同时算本征残差和质量正交性，检查保留模数与稀疏化后的迹 | [本征问题](../../src/fem/PortEigenproblem.cpp)、[独立本征参考](../../tests/fastsweep/PortEigenReference.hpp) |

$\epsilon$ 表示双精度机器精度。体积、矩阵主元和迹阈值都含有绝对尺度。整体改变几何单位或源幅度时，应先检查线性缩放关系，不能借更换单位规避非法输入。

[拓扑](../../src/fem/EdgeTopology.cpp) 和[基函数](../../include/bpfem/fem/TetraBasis.hpp) 按全局顶点号确定方向。零阶 6 个局部自由度，一阶 20 个。仿射四面体、分片常数标量材料下，质量被积式最高分别为二次、四次，11 点四次体积规则适用。端口 7 点五次三角形规则对相应多项式适用，解析正弦模态仍有数值积分误差。独立分数参考覆盖两档阶次、两种尺寸和 24 种点序的代表矩阵元。见[有限元离散](../primitives/fem.md)。

[约束处理](../../src/fem/PecConstraints.cpp) 只遍历网格列出的表面三角片。未另分配的单侧外表面按 PEC，内部材料界面需显式 Perfect E 才成为金属壁。Perfect H 要求单侧外表面，不与端口共边。[吸收](../../src/bc/AbsorbingBC.cpp)、[表面阻抗](../../src/bc/ImpedanceBC.cpp) 和[有限导电壁](../../src/bc/FiniteConductorBC.cpp) 目前为调用即报错的占位接口。[仿射装配](../../src/fem/AffineAssembly.cpp) 的无损标志要传递到相应降阶策略，不能将有耗体项直接套入无损系数。

## 2. 传播、截止和功率归一化

对归一化横向场和无损均匀截面，令 $\lambda_c=\nu/(\epsilon_r\mu_r)$、$\Delta=k_0^2-\lambda_c$。在 $\Delta>0$ 时，$Y=\sqrt{\epsilon_r/\mu_r}\sqrt\Delta=\beta/\mu_r$ 是弱式系数，单位 m⁻¹。场导纳为 $Y/(\omega\mu_0)$，时间平均功率积分为 $P=Y/(2\omega\mu_0)$，单位功率场幅 $N=P^{-1/2}$。在截止以上接近截止时 $N\propto\Delta^{-1/4}$，微小截止误差会放大至幅相与残差。

- [普通波端口](../../src/bc/WavePortBC.cpp) 与 [功率积分](../../src/fem/PortNormalization.cpp) 保留真空旧路径的特殊行为。信号模在截止及以下的边界系数取 $k_0$，功率归一化为零，无有效激励。旧式输出的占位值不能作为传播模 S。均匀非真空波端口要求高于截止。附加倏逝 TE 模的 $j\beta/\mu_r$ 取正实支。集总端口按 $\sqrt{2R}$ 归一，不能套用波导截止公式。
- [显式 TFE](../../src/tfe/ModalSystem.cpp) 用模态自由度替换端面迹，保留内部未知量。对主模使用 $D=N/\sqrt2$ 缩放，负载为 $j\omega\mu_0$，单位入射右端为 $2j\omega\mu_0$。附加倏逝模的负载为正实 $\omega\mu_0$。功率比偏差和模态重叠矩阵逐项偏差均需小于 $10^{-9}$。该路径直接做基变换与约束，未对内部变量进行 Schur 消元。可用[独立迹参考](../../tests/fastsweep/ModalTraceReference.hpp) 核对。
- [结果提取](../../src/post/ResultExtractor.cpp) 中 $S_{ij}$ 的 $i$ 为响应通道，$j$ 为入射通道。普通外积法将 $m_i^T x_j$ 除以接收端 $N_i$ 及入射复幅，再扣除 $\delta_{ij}$。显式 TFE 直接从总模态幅扣入射项。矩阵输出要求有效归一化并实际求每个单位入射列。旧式两通道输出只含给定激励下的 $S_{11},S_{21}$。端口换向会影响相位，不能事后按参考曲线翻转符号。
- [S 矩阵校准](../../src/post/SMatrixCalibration.cpp) 检查正实参考阻抗。入射变换 $P+QS$ 的消元主元以抵消前的系数尺度为基准，绝对值不超过 $64\epsilon\max_{ij}(\lvert p_i\rvert,\lvert q_iS_{ij}\rvert)$ 时拒绝。保留原参考面和原始复 S 供复算。

**三个截止判据用途不同。**

| 用途 | 实现 |
|---|---|
| 可计算性 | [Taylor 端口矩](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 在 $\lvert\Delta\rvert\le8\epsilon k_0^2$ 时拒绝展开。显式 TFE 主模要求 $\Delta>8\epsilon k_0^2$，附加模要求 $\Delta<-8\epsilon k_0^2$，检查整个带宽的端点 |
| 残差注记 | [nearModeCutoff](../../src/fem/PortModeSolver.cpp) 用 $\lvert\Delta\rvert\le10^{-8}\max(k_0^2,\lambda_c)$ 标记 `near_cutoff`。Direct、Galerkin、显式 TFE 的 MGAWE 和 ALPS 采用同一判据。对近截止或跨 Taylor 分支的点，近似残差可为空，仍须检查原系统 |
| VF 导数 | [FullOrderPortSampler](../../src/sweep/FullOrderPortSampler.cpp) 的导数观测要求频率高于相关模态截止的 1.01 倍。未采用导数的采样点仍可提供 S 值 |

[频点生成](../../src/core/Utilities.cpp) 要求有限正频率。显式 `--sweep-points 1` 取中点，截断至一点时优先用正的设置频率，否则取起点。多点网格含带端且须严格递增。内部插值、校验与盲检点还要各自检查可分辨性。用 CSV 的完整 Hz 数值匹配，日志的四舍五入 GHz 不足以判定重复。

## 3. 残差、容差与故障定位

| 对象 | 使用的量及默认值 | 证据与处理 |
|---|---|---|
| 全阶线性求解 | $\rho_2=\lVert Ax-b\rVert_2/\lVert b\rVert_2$，零 RHS 使用绝对范数，默认 `--tolerance 1e-7`。残差以原始矩阵和返回场计算，范数按实虚分量缩放。绝对残差与方程右端同量纲 | [SolveResidual](../../include/bpfem/linalg/SolveResidual.hpp)、[Direct](../../src/sweep/direct/DirectSweep.cpp)、[模态 Direct](../../src/sweep/direct/ModalDirect.cpp)。查 `run.json` 的逐频状态，以及 `incident_*/diagnostics.json` 的逐列值 |
| 迭代法 | 默认上限 400，GMRES 默认重启长度 30。递推或预条件后的估计用于迭代控制，终止时检查原系统。Jacobi 对不大于 $10^{-30}$ 的对角项置零逆，ILU(0) 对现有极小主元做保相位保护 | [GMRES](../../src/linalg/GmresSolver.cpp)、[BiCGSTAB](../../src/linalg/BiCGStabSolver.cpp)、[Jacobi](../../src/linalg/PreconJacobi.cpp)、[ILU](../../src/linalg/PreconIlu0.cpp)、[Schwarz](../../src/linalg/PreconSchwarz.cpp)。局部子域求解成功仍须看外层残差 |
| 直接法 | 复用分析、分解及多 RHS 时仍逐列验收。PARDISO 的迭代精化设置随求解路径变化。MUMPS 的 BLR 容差默认 $10^{-10}$，只管库内近似。WCAWE 的展开点线性容差取 $\min(\tau_{\rm linear},10^{-10})$，支持 MUMPS 最多两次原系统残差校正 | [PARDISO](../../src/linalg/MklPardisoSolver.cpp)、[MUMPS](../../src/linalg/MumpsBackend.cpp)、[会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)、[展开设置](../../src/sweep/wcawe/WcaweExpansion.hpp)。记录分析、数值分解、回代、校正和失败 RHS |
| 投影后的原系统 | 在原坐标回代 $x=Vy$，计算 $\rho_\infty=\lVert A(f)x-b(f)\rVert_\infty/\lVert b(f)\rVert_\infty$。WCAWE 的 TFE 使用电场迹坐标，显式 MGAWE、ALPS 使用缩放的模态坐标。坐标变换会改变数值范数 | [Galerkin](../../src/fastsweep/GalerkinReducedModel.cpp)、[模态 MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp)、[模态 ALPS](../../src/sweep/alps/ModalAlps.cpp)。只在相同方程、坐标与范数下比较残差数值 |
| Taylor 系统 | 以近似的 $A_T,b_T$ 代入上式。取值缺失、零右端或跨分支时不能推断逼近准确。递推、模型、原系统的残差分属三个层次 | [诊断输出](../../src/post/SweepDiagnosticsJson.cpp)。分别查 `wcawe_recurrence_residual_max`、`taylor_relative_residual` 和 `true_relative_residual` |

[验收逻辑](../../src/post/FastSweepDiagnostics.cpp) 中，`--report-true-residual 1e-3` 对支持的分支记录逐频判定。`--require-true-residual` 保留旧名称语义。二者不自动改阶、回退或改变进程成功状态。用 `true_residual_acceptance` 区分 `met`、`unmet`、`diagnostic_only` 与 `not_evaluated`。验收要求频点完整一致、所有绝对残差非负有限、至少一个非零 RHS 且所有有效相对残差不超限。零 RHS 只跳过相对量。根级每个指标分别取各入射列的最坏值，可能来自不同列。追查同一列必须读入射子目录。`maximum_relative_residual` 的来源随策略变化，逐频原系统汇总看 `maximum_sampled_true_relative_residual`。

即使原系统残差很小，病态矩阵仍可能造成较大场误差。取 $A=\operatorname{diag}(1,10^{-14})$，真解 $(1,1)^T$，近似解 $(1,0)^T$，有 $\rho_2\approx10^{-14}$，前向相对误差为 $1/\sqrt 2$。遇谐振、奇异或疑似秩亏时，先查最坏频点的残差、尺度、主元与参考解，再看输出泛函。单一残差界不能充当 S 参数误差界。

## 4. 各扫频策略的独立判据

### AWE、GAWE、MGAWE 与 WCAWE

设 $t=f/f_e-1$，$s=j\omega$，则 $s-s_e=s_et$。对 $s$ 的第 $r$ 阶导数转为 $t^r$ 幂系数时乘 $s_e^r/r!$。若以波数偏移为自变量，另用 $k-k_e=k_et$ 转换。对任一一致的局部变量，普通矩满足

$$
A_0x_n=b_n-\sum_{r=1}^n A_r x_{n-r}.
$$

[普通矩递推](../../src/fastsweep/PolynomialMomentRecurrence.cpp) 用相同零阶矩阵重复求解。端口系数、入射归一化和右端都随频率变化。每点 $q$ 个矩从 $x_0$ 开始。输出频点、展开点、矩数、保留基维数、分解次数与 RHS 数不能互换。

| 实现 | 数值检查及局限 |
|---|---|
| [AWE](../../src/sweep/awe/AweSweep.cpp)、[Padé](../../src/sweep/awe/PadeApproximant.cpp) | $2q$ 个系数匹配 $[q-1/q]$。默认端口投影可因分母方程奇异降低分母阶，逐场匹配另有严格检查。求值时分母绝对值不超过尺度的 $10^{-14}$ 会拒绝。输入模在展开点不传播、在求值点传播时拒绝外推，改用传播区展开点或切带。场 Padé 跨截止另有保护 |
| [GAWE](../../src/sweep/gawe/GaweSweep.cpp)、[多点矩基](../../src/sweep/mgawe/MgaweMoments.cpp) | 单点及多点原始矩经修正 Gram–Schmidt 合并，默认相对丢弃阈值 $10^{-10}$。Taylor 模型通常取同分支最近点多项式和 $V^T$ 投影，`--mgawe-2001` 用末展开点多项式和 $V^H$。显式 `chebyshev` 取插值后的原始矩，`residual` 取局部残差矩，两者均用 $V^T$ 且为双通道。对照时同时固定频率变量、系数和左投影 |
| [MGAWE 论文路径](../../src/sweep/mgawe/MgawePaper.cpp)、[显式 TFE](../../src/sweep/mgawe/ModalMgawe.cpp) | Chebyshev 插值矩阵及 RHS，递推的是当前子空间未解释的矩方向，再用 $V^H$ 投影。方向保留比较正交化后范数与丢弃阈值乘参考尺度，尺度取当前近似矩与候选方向范数的较大者。矩阵、右端插值次数和每点矩数各自记录。只检验插值节点会漏掉节点间误差 |
| [自适应 MGAWE](../../src/sweep/mgawe/MgaweAdaptive.cpp) | 常规模式对多项式残差要求严格小于 $10^{-2}$。`--mgawe-adaptive-true-residual` 用真实频率律，默认要求不大于 $10^{-3}$。从未用且可展开的超差点中找最坏点，近截止点可参与诊断但不作为展开点。预算耗尽或无合格新点时查看停止原因与超差列表 |
| [WCAWE](../../src/sweep/wcawe/PolynomialWcaweRecurrence.cpp)、[正交化](../../src/sweep/wcawe/WellConditionedBasisBuilder.cpp)、[三角校正](../../src/sweep/wcawe/UpperTriangularBlockAction.cpp) | 更新归一化历史时同步变换高阶矩阵和 RHS。MGS 用 $V^H$，复对称在线投影用 $V^T$。默认 $\tau_d=10^{-12}$，候选范数须大于 $\tau_d$，新对角须大于 $\tau_d\max(1,\lVert v\rVert_2)$，三角块也使用相对于 $\max(1,\max\lvert U_{ij}\rvert)$ 的保护。存在绝对下界，极端驱动尺度可改变实际秩 |
| [WCAWE 离线核验](../../src/sweep/wcawe/WcaweOffline.cpp) | 校正递推残差以 $\max(\lVert b_n\rVert_2,10^{-300})$ 为分母，容差 $10^{-10}$，Gram 偏差容差 $10^{-10}$。启用额外矩核验时[矩阵调度](../../src/sweep/wcawe/WcaweMatrix.cpp) 将组宽置 1，逐入射检查原始矩在所得空间外的相对分量，阈值 $10^{-8}$。报告实际保留阶、终止原因及附加求解数。小型[稠密求解](../../src/fastsweep/LinearAlgebra.cpp) 的部分主元低于 $10^{-30}$ 或非有限时失败，主元比只作诊断 |

### ALPS 与 Lanczos

- [双侧 Lanczos–Padé](../../src/sweep/alps/LanczosPadeModel.cpp) 的旧式通道模型按输入、输出向量构造传递函数。起始耦合近零、左右候选近双正交失效、前瞻投影误差超过 $10^{-8}$ 和极点重构异常需要分别定位。三对角消元解还要通过[原始行方程复核](../algorithms/lanczos.md#小主元和已计算解的核验)。该路径的线性化及通道求值与块投影模型有不同的适用范围。
- [Block Lanczos](../../src/sweep/alps/BlockLanczos.cpp) 保持 $Q^T A_0Q=I$，使用两遍正交化。默认 $\tau=10^{-12}$，若 $\lVert x_{\rm after}\rVert_2\le\tau\lVert x_{\rm before}\rVert_2$ 可判相关并丢弃。非零向量若 $\lvert x^TA_0x\rvert\le\tau\lVert x\rVert_2\lVert A_0x\rVert_2$，双线性归一化会失效。例如 $x=(1,j)^T$ 满足 $x^Tx=0$ 而 $x^Hx=2$。后续[投影](../../src/sweep/alps/AlpsProjection.cpp) 另做欧氏正交化。
- [端口自适应](../../src/sweep/alps/PortFit.cpp) 在 $n+2$ 个 Lobatto 节点上以 $d_s=(f-f_0)/f_0$ 构造幂基 Vandermonde 矩阵，条件数为最大与最小奇异值之比。$n$ 从 3 开始每次加 2，默认上限 21，首次 $\kappa_2\ge10^{12}$ 取前一阶，首阶即失败则拒绝。DCT-I 舍去末项得到 $n$ 阶拟合，离节点误差用于诊断。条件数门限只限制求系数的敏感度，无法保证色散拟合精度。拟合后传播模尺度必须为正。
- [谱自适应](../../src/sweep/alps/AlpsBandSelector.cpp) 用 $f=f_0\sqrt{1+2/\lambda_R}$ 的正频支处理 Ritz 值，按实部和虚部排序，带端余量 $64\epsilon f_{\max}$，保留重数。需有带内根及明确带外证据，谱变化不超过 $10^{-5}f_0$，连续两次全频复 S 最大变化不超过 `--alps-s-tol`，默认 $10^{-7}$。宽带外复根的尾部重叠会记录。块步数、Ritz 数、带内根数、背景方向和最终维数各自统计。
- 严格模式要求带内向量满足 $\lVert A_1u-\lambda_R A_0u\rVert_2/(\lVert A_1u\rVert_2+\lvert\lambda_R\rvert\lVert A_0u\rVert_2)\le10^{-8}$。显式开启 `--alps-response-guard` 后须区分响应保护和严格谱收敛。[矩阵调度](../../src/sweep/alps/AlpsMatrix.cpp) 还检查选基、投影预检与在线响应。查看 `alps_eigen_selection` 的状态、保留方向与回退，`selected` 仅说明当前拟合模型的选基满足条件。两种自适应独立，建议按固定、只选模、只拟合、两者全开四组控制变量。

近重根需核对整组子空间。以 $\operatorname{diag}(1,1,2)$ 的左上块为例，将两个非对角元扰动为 $10^{-12}$，单向量最大重合度可降至 $1/\sqrt 2$，前二维投影算子仍一致。实际端口用质量内积比较子空间，频率间还要跟踪极性和通道映射。只输出每端口一个主模时，若有其他传播模，不能据此认定全模态功率守恒。

### Vector Fitting

[共享极点拟合](../../src/sweep/vf/VectorFitting.cpp) 归一化到 $jf/f_s$，导数以每 Hz 表示，乘观察长度后参与拟合。默认 6 个极点、最多 10 次迭代。oneMKL 最小二乘秩判定使用 $64\epsilon$，通道等权的幅值尺度带 $10^{-3}$ 倍最大通道尺度的下界。极点变化比较使用 $10^{-7}\max(1,\lvert p\rvert,\lvert p'\rvert)$。核对分母和留数系统的秩、极点迭代停止原因、验证精度与盲检状态，四者不能互相替代。

[验证判据](../../src/sweep/vf/VfValidation.cpp) 对每个复数通道检查 $\lvert S-S_{\rm ref}\rvert\le \tau_a+\tau_r\lvert S_{\rm ref}\rvert$，默认 $\tau_a=10^{-4},\tau_r=10^{-2}$。区间选点评分的机器精度下界只用于评分。[固定及自适应采样](../../src/sweep/vf/VfSweep.cpp) 中参与选点的验证集有选择偏差。[探针采样](../../src/sweep/vf/VfProbeSampling.cpp) 要另看秩、覆盖及保留盲检。单个验证集命中阈值不能保证未采样处无窄峰。

## 5. S 参数误差及近零点

[compare_runs.py](../../scripts/compare_runs.py) 对齐同网格、同频点、同端口映射和同参考面的原始数据。先核对 `run.json` 的输入、输出与二进制身份，确认端口模式、激励、归一化和原始复相位。按频率和接收、入射通道索引配对，不能按行号或图上近似坐标拼接。

- 逐点复数差 $e_c=\lvert S-S_r\rvert$ 对幅相都敏感。幅值差 $e_m=\big|\lvert S\rvert-\lvert S_r\rvert\big|$ 适用于仅约定幅值可比时。二者均无量纲。
- 幅值相对百分数为 $100e_m/\lvert S_r\rvert$。参考幅值恰为零时留空并单列计数。默认 `--floor 1e-8` 标记近零及控制相位可用性，正的近零值仍需列出相对误差和绝对差。分母为 $10^{-16}$ 时，正交叠加 $j10^{-12}$ 的幅值误差约为 $10^{-12}$，相对误差约为 $999900\%$。
- 汇总时单列最大误差及频点、参考幅值、有效数和均方根误差。幅值相对 $L_2$ 为 $\sqrt{\sum e_m^2/\sum\lvert S_r\rvert^2}$，它是比值，与逐点百分数的均方根不同。不可用时留空。显示用 dB 下限不能回填复数比较。
- 对功率归一完整传播模，互易性检查 $\max\lvert S-S^T\rvert$，无损性检查 $\max\lvert S^HS-I\rvert$ 和逐列功率和，有耗被动系统关注最大奇异值是否超过 1。数值诊断见 [FastSweepDiagnostics](../../src/post/FastSweepDiagnostics.cpp)。缺少 SVD、存在未计传播模、有源介质或不匹配的参考阻抗时要单列适用限制。

## 6. 可复验的小型独立对照

[verify_dense_waveguide.py](../../scripts/verify_dense_waveguide.py) 只读 [216 单元矩形波导](../../tests/fixtures/rectangular-waveguide/waveguide.ngmesh) 和[工程模板](../../tests/fixtures/rectangular-waveguide/waveguide.aedt)，生成每端口单模的工程副本。最低阶、真空、PEC 侧壁、端面参考平面、两路各 1 W、0°、单线程、每带 9 点、每频率完整 $2\times2$ 复 S。测试网格不代表已收敛物理解。

在仓库根目录使用已构建的程序。下列命令分别对应启用 oneMKL 的版本和可用 GMRES 的版本，按构建树替换路径。脚本使用 Python 3.10 及以上，缺少可选 NumPy 时退出 77，按跳过记录。

```powershell
python -B -X utf8 scripts/verify_dense_waveguide.py --solver build/Release/bp_fem_solver.exe --backend direct --out build/dense
python -B -X utf8 scripts/verify_dense_waveguide.py --solver build-native/Release/bp_fem_solver.exe --backend gmres --out build-native/dense
```

每次在输出父目录下新建唯一子目录，保留 `command.json`、`cli.log`、各方法原始报告、`aligned.csv`、`summary.json`。失败返回非零，保留现场与 `failure.json`。将 `--solver <程序>` 换为 `--reuse <原唯一子目录>` 可只读复算。输出父目录须在复算输入树外。仅复读缺少 Direct 根汇总的历史数据时显式加 `--legacy-diagnostics`，仍核对线性状态、逐点 S、输入、程序一致性及文件哈希。新运行不接受这个旧格式开关。原生路径只验远离截止的数值外积 Direct，使用 GMRES、Jacobi 和重启长度 300。完整的 11 组配置需要 oneMKL，显式指定 PARDISO。

### 独立计算和门限

1. 由网格顶点重建有向边、PEC 自由边和两张截面。以 $W_{ij}=L_i\nabla L_j-L_j\nabla L_i$ 及 $\int L_iL_j\,dV=V(1+\delta_{ij})/[(d+1)(d+2)]$ 解析积分，独立消去 PEC。361 条边中 205 条自由，每端 21 条迹自由边。截面 Cholesky 化后求对称本征问题，去掉 4 个梯度零模。要求本征相对残差和质量正交偏差均小于 $10^{-12}$，截止差小于 0.001 Hz。显式 TFE 用内部 163 个自由度与 2 个模态合成 165 维全阶系统。
2. 直接求解两路 RHS，以复数 $S_{ij}$ 的最大绝对差验收。普通 PARDISO Direct 上限 $10^{-10}$，原生 GMRES 上限 $10^{-8}$。距离散截止仅 1 Hz 的测试对末位特征值非常敏感，单设 S 差上限 $2\times10^{-6}$。两种后端的线性容差始终为 $10^{-10}$。
3. 在 7.5–9 GHz 额外重建不降阶的近似方程。WCAWE 用 $(f-f_c)(f+f_c)$ 的二项式乘积独立展开 $\beta$ 和 $\sqrt{f\beta}$ 至 15 次。MGAWE 用 Chebyshev–Vandermonde 方程插值完整矩阵，本例的 RHS 是线性函数，8 阶插值可精确表示。ALPS 分别用真实端口尺度和 7 阶拟合尺度。对照的是完整近似方程与 ROM 的差，以及完整近似方程与真实频变方程的差。
4. 稠密模型残差须小于 $10^{-10}$。各 ROM 与相应完整模型最大复 S 差不超过 $10^{-8}$，同时选模和拟合的 ALPS 取 $10^{-7}$。逐频报告的原系统残差与完整模型回代的原系统残差差值须小于 $10^{-8}$，双自适应因额外压缩场空间，差值界用 $10^{-3}\max(10^{-3},\rho_\infty)$。每个点均须对是否超过 $10^{-3}$ 给出一致判定。WCAWE 还要检查 Taylor 残差小于 $10^{-8}$。此带固定块 ALPS 预期 `met`，其余四组预期 `unmet`。这个回归测试通过说明程序识别了超差。

### 历史实测与解释

以下为整合过程中同一份 oneMKL Release 构建的实测，程序 SHA-256 前缀 `0c3267e8bec4fe34`，采用原有快扫模型和 `--report-true-residual 1e-3`。表中是各方法相对同网格显式 TFE Direct 的最大复数 S 差。固定块和双自适应 ALPS 上限均为 12 步。WCAWE 使用中点 Q16，MGAWE 使用 `paper`、3 点各 12 矩、矩阵和 RHS 插值均为 8 阶。频带包含端点。

| 频带 | TFE-MGAWE | WCAWE | 固定块 ALPS | 双自适应 ALPS |
|---|---:|---:|---:|---:|
| 9–10 GHz | $6.69\times10^{-9}$ | $1.45\times10^{-12}$ | $6.74\times10^{-15}$ | $8.71\times10^{-7}$ |
| 7.5–9 GHz | 0.717949 | 0.0927313 | $2.86\times10^{-14}$ | 0.0848401 |
| 离散截止上方 1 Hz 至 9 GHz | 0.999892 | 0.0206847 | $6.79\times10^{-15}$ | 拒绝非正拟合尺度 |

离散截止约 7 484 566 337.8512 Hz，解析矩形 TE10 截止为 7 494 811 450 Hz，两者相差来自离散。数值外积和显式 TFE 各自对照独立稠密 Direct，前两带最大差不超过 $1.81\times10^{-13}$，1 Hz 案例约 $9.10\times10^{-8}$。这说明该处需要记录截止计算的有效数字。

**已核验的误差来源限于这张网格和这些采样点。**

- 7.5–9 GHz 的 MGAWE 与完整插值方程最大差约 $1.03\times10^{-12}$，完整插值方程与真实 Direct 差约 0.718。只抽取起点、中点、终点时这三个节点的最大差约 $6.60\times10^{-13}$，九点时在 7.875 GHz 暴露节点间误差。减少采样掩盖了偏差。
- WCAWE 与完整 Taylor 方程最大差约 $1.51\times10^{-13}$。7.5 GHz 的 Taylor 残差约 $3.14\times10^{-13}$，真实残差约 0.142。端口平方根在接近截止处的截断误差主导该例，递推精度合格仍会超差。
- ALPS 只选模时最大差 $2.73\times10^{-10}$，只拟合端口时 0.0848401，同时启用时仍约 0.0848401。独立不降阶的 7 阶拟合模型与只拟合路径相差约 $1.11\times10^{-13}$。此例需先检查端口色散拟合。没有依据将此行为外推到其他端口、网格或频带。

## 7. 边界复核与尚缺的证据

| 边界 | 已观察或可复核的结果 | 适用限制与下一步 |
|---|---|---|
| 跨截止与带外展开 | 旧 AWE 在 7.45 GHz 不传播点展开时，7.525 和 7.6 GHz 曾返回 $S_{11}=-1,S_{21}=0$，而 7.6 GHz 的 Direct 透射幅值为 0.999737。修正后该外推和 9–10 GHz 全传播带指定同一低展开点均被拒绝，报端口、展开与求值频率。换成 7.55 GHz 展开，同带传播点和 Direct 复差在 $10^{-13}$ 内 | 含非传播点的旧式双通道输出仍须剔除占位值。分支改变按截止分带。矩阵输出无有效入射时拒绝 |
| 单点、极窄、重复点 | 9.5 GHz 单点 Direct、WCAWE、固定块 ALPS 可用，Chebyshev MGAWE、双自适应 ALPS、VF 拒绝零带宽。带宽 0.25 Hz 或 8 个浮点间距取 5 点时，固定 TFE 的 MGAWE、WCAWE 与块 ALPS 均和 Direct 相差小于 $5.5\times10^{-15}$。自适应端口在首阶条件数检查失败，最窄带 VF 内部采样发生重复。一个浮点间距请求 5 点时直接拒绝 | 生成输出频率成功不保证内部节点可表示或插值可靠 |
| 动态范围和退化网格 | 旧式单入射、相位 23°、功率 $10^{-6}$ 至 $10^6$ W 抽测，AWE、双侧 Padé、WCAWE 归一化后各自相对 1 W 差小于 $2\times10^{-15}$。$10^{-40}$ W 时 WCAWE 和双侧 Padé 拒绝首方向，$10^{40}$ W 时分别偏离约 0.201 与 0.0615。几何按 $10^{-3},10^3,10^6$ 等比例伸缩并反向缩频，Direct 最大差小于 $9\times10^{-15}$，缩至 $10^{-6}$ 时触发体积保护 | 极端功率下的提前降秩可以复现，首向量、MGS、三角校正的独立检查见第 8 节。未改变容差或默认激励 |
| 窄峰、重根与正交化 | 取 $S_{11}=jt/(1+jt),S_{21}=1/(1+jt)$，$t=(f-9\,500\,050\,000)/500$，频率用 Hz。9.5–9.5001 GHz 两端采样只观察到约 0.01 的透射，1 kHz 网格能见到峰值 1。方形截面粗网格的前两离散截止约 7.2991 和 7.4642 GHz，网格已将理论简并分裂 | 窄峰为解析反例。方形夹具无法证明精确重根、全多模散射或真实窄带器件已验证。需对称细化、子空间对照和谐振区独立加密 |
| 异常输入、秩亏及恢复 | [解析测试](../../tests/io_parser_tests.cpp)、[CLI](../../tests/cli_smoke.py)、[稀疏契约](../../tests/SparseContracts.hpp)、[奇异与恢复](../../tests/SparseRecovery.hpp)、[VF](../../tests/vector_fitting_tests.cpp) 和[采样](../../tests/vf_probe_sampling_tests.cpp) 覆盖相关输入、非有限数、维数、秩、失败恢复与后端分支 | 核对本次构建实际注册和运行的测试。缺失 oneMKL 时显式 PARDISO、块谱求解和 VF 不可用。缺失 MUMPS 不能用其他后端代填。真实进程内存耗尽、全部外部库分配失败路径与大工程异常恢复未由本夹具验证 |

异常复核至少保存程序与输入哈希、完整命令、构建与线程、输出范围、频带和可复现的首个异常点。附端口 ID、入射列、展开阶、RHS 序号、原系统与模型残差、最坏通道及状态。先复现固定参数，再单独改变频点、展开位置、插值、端口尺度或基维数。对于新模型，应在同网格 Direct 和独立加密点通过后，再报告误差与性能。

## 8. 激励尺度、选模与求解失败的补充检查

本节为工程整合期间的独立实验。记录路径相对本机 `TFE-Direct/integrate20`。实验版本、脚本、输入与完整输出保留在对应目录，未把中间版本的观测冒充交付程序的性能。

### 功率与方向保留

对旧双通道波导改变 1 W、23° 的源幅度和相位，在每个方法内比较归一化后的复 S，再对照同功率的 Direct。`power/review.md`、`power/result/summary.csv`、`power/qr/order.csv` 包含 185 次运行，166 次有输出，19 次拒绝。WCAWE 的 64 次输出中有 12 次没有达到 $10^{-3}$ 的真实相对残差目标。双边 Padé 的 59 次输出无此项验收。压缩基维数变化时也要检查物理输出。

| 频带 GHz | WCAWE 在 1 W / 1 pW 的保留维数 | 五档功率间最大复差 | 同设置对 Direct 最大复差 |
|---|---:|---:|---:|
| 9–10 | 16 / 16 | 1.92e−15 | 1.45e−12 |
| 7.50–7.53 | 9 / 7 | 7.07e−15 | 4.71e−8 |
| 7.6–7.8 | 13 / 11 | 2.54e−15 | 3.28e−8 |
| 8–9 | 16 / 15 | 2.31e−15 | 1.46e−7 |

五档功率从 $10^{-12}$ 到 $10^{12}$ W，每档相差 $10^6$。对 9–10 GHz 扩展到极小和极大输入后，独立用普通矩 QR 预测的 49 次三角判定均与实际相符。$10^{-40}$ W 首方向触发绝对保护。$10^{40}$ W 时 $U_{11}$ 随源幅度变化，$U_{22}$ 约为 2.04，第三阶第一次两行校正时相对对角保护被触发。保留前两方向的独立转置投影复现至 $4.47\times10^{-14}$。在其他频带的 15 组中，有 7 组先触发 MGS。不能把所有降秩都归因于三角回代。常规功率下保留当前物理输入和数值保护，不用改变阈值掩盖大动态范围限制。

### 拟合、投影与数值退化

[数学核验](../engineering/math-review.md)给出超大数 Ritz 判定的解析反例、端口拟合与选模的分项对照。判据的归一化分母若溢出，不能据此报告残差为零。实际最高阶、保留维数、退回原因、预检最大复差与真实方程残差应一起保留。调换 WCAWE 的校正顺序可以在正交性良好的同时破坏矩匹配，需验证独立矩空间。

### 资源限制

`oom/review.md` 中的受限进程独立试验有 7 次预期失败、6 次正常或恢复对照。针对发布前 18 个位置检查失败状态与既有结果不受污染。两个直接后端的 8 次接口层故障与恢复检查最大原系统相对残差约 $2.99\times10^{-16}$。该测试不控制第三方库内部每笔分配。在系统拒绝创建进程、异常处理本身无法分配空间或突然断电时，不能承诺留下完整诊断。重新启动前应先按[输出约定](../primitives/output.md)核查状态、完整性及新输出目录。

[input_allocation_tests](../../tests/input_allocation_tests.cpp) 在专用测试进程中注入调用线程的分配失败。MSVC 的迭代器调试会在标准容器的 `noexcept` 初始构造中分配代理，直接注入会令运行库中止。调试版排除此尺寸，连带排除同尺寸的普通分配。发布版仍测试这一尺寸。记录见 `oom/debugfix`。压力测试中必须同时记录资源限额、失败点和恢复后的独立成功运行。


在[端口替换](../../src/fem/PortModeSolver.cpp)中，信号模和完整模组按同一次更新提交。复制或扩展缓存失败，旧权重及其耦合版本仍有效。在[固定矩阵会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)中，首次 CSR 压缩有时由统计入口触发。若在新系统替换期间失败，旧直接因子不可再回代，仍要允许一次全新求解。两路分配反例、动态约束和恢复检查见 [input_allocation_tests](../../tests/input_allocation_tests.cpp)。这类验证限定在 C++ 接口和可拦截的分配点，未测尽操作系统内存耗尽、强制终止和库内分配。交付版另有 13 个受限进程的[内存不足与恢复验证](../engineering/quality.md)。
