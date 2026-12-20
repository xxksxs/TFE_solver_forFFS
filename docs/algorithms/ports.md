# 端口、功率波与散射参数

本页维护端口的共同契约与普通 FEM 的边界方程。符号和单位见[物理量](../primitives/physical.md)，体弱式见[棱元装配](../primitives/fem.md)。显式替换后的独立方程见 [TFE 专题](../optimization/transfinite-element/README.md#显式替换)。

## 先选截面模，再选方程

[SimulationModel::preparePorts](../../src/app/PortSetup.cpp)先按每个物理端口的邻接体核对材料，再取得有向积分线、计算模态并校正极性。波端口采用均匀、无损、各向同性填充，导波方向沿截面法向，出射取外法向，入射取相反方向。截面应当平面、三角剖分有效且轮廓为金属壁。数值端口允许非矩形截面，未实现对任意曲面、简并极化或同轴 TEM 的通用识别。

| 入口 | 截面与载荷 | 输出边界 |
|---|---|---|
| `--port-method numerical`，默认 | 数值主模，普通全场方程。Direct、VF 可加 `--wave-port-extra-modes N` 个无激励 TE 端接，默认 0 | 每物理端口只读主模。附加模不增加矩阵通道 |
| `--port-method analytic` | [矩形 TE10](../optimization/analytic-port/theory-cn.md) 解析截止和有限元投影，普通单模外积 | 不支持任意几何或一般高次解析模 |
| `--port-method tfe`，默认 `--tfe-formulation legacy` | 数值本征模，每个保留模加一项外积，保留原场自由度。`--tfe-modes-per-port N` 是含主模的总数，默认 1 | 外积路径完整矩阵仅接受单保留模。多模加载不产生广义多模 S |
| `--port-method tfe --tfe-formulation modal` | [显式 TFE](../optimization/transfinite-element/README.md) 用数值模态替换全部自由端口迹 | 一路传播信号模，其余保留模须全带倏逝。WCAWE 和开启新自适应的 Block ALPS 只保留主模 |
| AEDT `Lumped Port` | 有向线电压与正实常数电阻，不求二维波导本征模 | 仅在支持的普通完整矩阵路径使用。禁止显式 TFE 和集总端口去嵌 |

[configurePortMaterials](../../src/app/PortSetup.cpp)对非真空波端口要求 AEDT 声明单模，普通方程只开放 Direct 和 WCAWE，旧 TFE 外积只许单保留模。显式 TFE 在自身的策略限制内接收非真空均匀填充。不能由全局选项可解析推断某一扫频策略接受全部端口组合，仍需查 [CLI 校验](../../src/app/CommandLineValidation.cpp)、[模型检查](../../src/app/ModelBuilder.cpp)和算法入口。

## 数值 TE 模的计算和保存

1. [computeMultiMode](../../src/fem/PortEigenproblem.cpp)取该 `faceId` 的面片，拒绝重复片和退化片。只在一片中出现的边是 PEC 轮廓。其余边及一阶面迹沿用三维全局编号。设有效迹数为 $n_\Gamma$，截面基为 $\psi_i$，用 7 点三角形求积形成实对称矩阵

   $$
   K_{ij}=\int_\Gamma(\operatorname{curl}_t\psi_i)(\operatorname{curl}_t\psi_j)\,dS,\quad
   (M_\Gamma)_{ij}=\int_\Gamma\psi_i\cdot\psi_j\,dS,\quad
   Ku=k_c^2 M_\Gamma u.
   $$

   这里 $K$ 是二维旋度刚度，几何本征问题不含填充材料。均匀介质通过 $k_{c,0}^2=k_c^2/(\varepsilon_r\mu_r)$ 和 $Y=\beta/\mu_r$ 进入传播、功率和载荷。

2. oneMKL 构建用 `LAPACKE_dsygv`。无 MKL 时分解 $M_\Gamma=LL^T$，对 $L^{-1}KL^{-T}$ 做 Jacobi 旋转，再由 $L^T u=y$ 回代。非正主元、非有限数或耗尽旋转预算均报错。Jacobi 用最大非对角绝对值 $<10^{-10}$，预算 $\max(100,50n_\Gamma^2)$，该判据依赖数值尺度。两路均求稠密全谱，存储 $O(n_\Gamma^2)$。MKL 稠密解通常按 $O(n_\Gamma^3)$ 估算。原生算法每次旋转搜索整个上三角，按预算给出 $O(n_\Gamma^4)$ 的最坏上界。只复制或回代选中的列不会把全谱求解变成部分谱算法。

3. `selectEigenpairs` 按升序保留 $\lambda>\max(10^{-9},10^{-10}|\lambda_{\max}|)$ 的前若干根，过滤旋度核及数值零模。若有迹但无合格根，旧兼容分支取最低根，负值下限设为零，不写完整 `traceDofs`。显式 TFE 无法接纳这种回退。没有自由迹时，零阶单三角端口可能得不到模态。[应用层](../../src/app/PortSetup.cpp)在选择默认矩阵或兼容输出前检查主模是否有非零耦合。[约束阶段](../../src/fem/PecConstraints.cpp)还检查原有非空耦合是否被 PEC 全部消去。两个检查分别针对离散迹缺失和约束后的零入射，均须与实际物理截止区分。近重根要比较质量内积下的子空间，单一模态向量可以变号或在简并子空间内旋转。
4. 按 $u^T M_\Gamma u=1$ 归一，置 $m=M_\Gamma u$。`PortMode::edgeDofs` 是形状系数 $u$，`couplingWeights` 是弱式和读出的权重 $m$。两份稀疏表分别保留绝对值大于 $10^{-18}$ 的项。`traceDofs` 对数值正谱模保存全部自由迹编号，包括恰好为零的方向。`quadrature` 保存有限元重构的场值、单位法向和面积权重，供[功率积分](../../src/fem/PortNormalization.cpp)使用。
5. [PortModeSolver](../../src/fem/PortModeSolver.cpp)在 `solve` 中缓存主模。`setPrecomputed` 替换后清除原多模，`setMultiMode` 同步选定激励模并检查索引。稀疏项不得重复、越界或非有限。配置阶段替换端口后要由装配器重取稀疏结构，不复用先前构造的仿射系统或降阶模型。

## 普通场方程

令 $A_v$ 为施加电壁约束后的体算子，$m_p$ 按三维编号零延拓并消去受约束分量，$p$ 可遍历多种保留模。$a_p$ 为入射功率波幅，未激励模式为零。传播模 $Y_p=\beta_p/\mu_{r,p}$，$N_p=\sqrt{2\omega\mu_0/Y_p}$。由[弱式](../primitives/fem.md#频域弱式)和总波的磁场符号得到

$$
\left(A_v+\sum_p C_p m_pm_p^T\right)x
=2\sum_{p\ \mathrm{driven}} C_p N_p a_p m_p,\qquad
C_p=jY_p \quad\text{（传播模）}.
$$

[WavePortBC::apply](../../src/bc/WavePortBC.cpp)对每个端口均加左端项，右端只加载激励模。实数 $m_p$ 的普通转置来自弱式。截断外积在未保留模方向上不增加载荷。Zhu 与 Cangellaris（2006）式（6.107）的端口质量项作用于完整切向迹。对单个归一主模，$mm^Tu=M_\Gamma u$，但对 $m^Tw=0$ 的非零迹 $w$，$mm^Tw=0$。因此两者只在相应保留空间有上述一致性。显式 TFE 进一步限制了允许的迹，见[代数反例与实际小网格](../optimization/tfe-modal-equivalence-46.md)。

每个模有 $s$ 个非零耦合权重时，上三角外积最多写 $s(s+1)/2$ 项。网格加密使端口块变稠密时，需把这一成本和体矩阵、求解器填充分别统计。

### 截止分支

- 普通 Direct 和 VF 的独立无激励 TE 端接及 Direct 的旧 TFE 高阶端接使用 `outgoingTeCoefficient`。令 $\Delta=k_0^2-k_{c,0}^2$、$g=\sqrt{\varepsilon_r/\mu_r}$。$\Delta<0$ 取正实 $g\sqrt{-\Delta}$，等于零时为零，$\Delta>0$ 取 $jg\sqrt{\Delta}$。物理依据是 $e^{+j\omega t}$ 下外向衰减支路。若附加模可传播，部分功率可经未输出的通道离开。
- 普通信号模完整矩阵要求实际输出频率上归一化有限且为正。非真空单模在最低输出频点也要通过检查。旧真空兼容路径在 $\Delta\le0$ 时 `wavePortAdmittance` 用 $k_0$，入射归一化返回零。`ResultExtractor` 在输入尺度为零时返回两个零，在输出尺度为零时将传输置零。不得把这样的兼容值解释为传播 S 参数。仿射降阶算法的截止处理要按对应专题核对。
- 显式 TFE 还检查工程频带两端及逐频尺度，并区分信号与附加模的截止裕度。仅知道请求频点数不足以判断该配置是否可用。

## 积分线与集总端口

[PortIntegrationLine.cpp](../../src/fem/PortIntegrationLine.cpp)按三角片分割有向直线段，逐段用两点 Gauss 积分得 $\ell_i=\int_L\psi_i\cdot d\mathbf l$。要求线段有限、非零、被网格覆盖。丢弃绝对值不超过 $10^{-14}$ 的权重。波端口检查 $|v|>10^{-12}\sum_i|\ell_i u_i|$，其中 $v=\ell^Tu$。若 $v<0$，同时翻转主模的形状、耦合及求积场值。两端口极性翻转对 S 的作用是同一行和列同时变号，自反射不变。旧多保留模式不允许用该接口单独定向，显式 TFE 允许对首个传播模定向。

CAD 边附着的积分线依赖 `--input-pairing` 提供端点及匹配的边 ID。普通波端口若未提供配对且无需重归一，缺证据时可发出警告并沿用求解器本征向量极性。波端口做阻抗变换、使用集总端口或已指定配对文件时，缺失所需证据会报错。不能只凭幅值吻合推断极性正确。

[工程解析](../../src/io/AEDTParser.cpp)只从当前边界直接下属的 `Modes/Mode1` 读取主模参数。`UseIntLine`、`IsAttachedToEntity`、`DoDeembed`、`DoRenorm` 等开关缺省关闭，显式赋值须为完整的 `true` 或 `false`。校准值使用单引号，附着边的 `EntityID` 必须为非负整数。同一作用域内读取的同名字段如果给出冲突值，导入会报错。其他子块中同名的模式不能为当前端口提供积分线或阻抗。

集总端口以 $\ell$ 代替 $m$，$C=j\omega\mu_0/R$，$N=\sqrt{2R}$。$R$ 必须是正实常量。去掉 PEC 后至少有一个非零电压迹。Direct、WCAWE 和固定 MGAWE 的适用组合由各策略进一步限制。该定义不含频率相关复阻抗或馈电结构的附加电磁模型。

## 信号读出和校准

[AEDTParser](../../src/io/AEDTParser.cpp)按端口 ID 排序。单位入射第 $k$ 列的普通场解为 $x_k$，则

$$
S_{ik}=\frac{m_i^T x_k}{N_i}-\delta_{ik}.
$$

[ResultExtractor](../../src/post/ResultExtractor.cpp)使用接收端自己的尺度。兼容模式首端口有复入射 $a_1$，则 $S_{11}=(m_1^T x/N_1-a_1)/a_1$，$S_{21}=m_2^T x/(N_2a_1)$。显式模态坐标直接读总波，扣除入射一次。第 $i$ 行、第 $k$ 列的 0 基存储下标为 `k * n + i`，CSV 中两个通道号分别加 1。`s_matrix_ports.json` 用于映射到实际 ID 和面号。

[RunPublisher::transformPortReferences](../../src/app/RunPublisher.cpp)保留原生 `s_matrix.csv`，先做参考面变换，再做正实阻抗变换，另写 `s_matrix_calibrated.csv`。向器件移动 $d_i$ 米时，$D_{ii}=\exp(j\beta_i d_i)$，$S_d=DSD$。波端口指定目标阻抗时须有 `Zpv` 及可核验积分线，原生值为 $v_i^2/(2P_{u,i})$。该电压功率定义与 TE 场阻抗的定义不同。集总端口采用原电阻。

令对角阵 $R_{ii}=\sqrt{Z_{\rm old,i}/Z_{\rm new,i}}$，$P=(R+R^{-1})/2$，$Q=(R-R^{-1})/2$。由电压、电流保持不变有

$$
S' (P+Q S_d)=Q+P S_d .
$$

[SMatrixCalibration.cpp](../../src/post/SMatrixCalibration.cpp)转置后用带主元消去求解右乘方程，拒绝非有限结果和过小主元。变换需要全部列，不能用一对 S11、S21 代替。`s_parameters.csv` 兼容列仍取原生矩阵。

顺序可用[直通连接测试](../../tests/s_matrix_calibration_tests.cpp)复核。两端参考阻抗为 450 Ω 和 50 Ω 时，由电压连续和电流守恒得到两端反射系数 $-4/5$、$4/5$，双向传输系数 $3/5$。先去掉两端不同的相移并统一极性，再将两端都归一到 50 Ω，应当恢复零反射、单位传输。对任意相干叠加入射，变换前后均应满足 $S^H S=I$。参考面移动使用原传播模的相位常数，阻抗不等时不能任意交换这两步。

## 核验入口

- [PortEigenReference.hpp](../../tests/fastsweep/PortEigenReference.hpp)用独立精确积分的 $2h\times h$ 两片矩形验证离散根。最低阶仅有对角边，$k_c^2=24/(5h^2)$。一阶六个迹中有一个旋度零模，另五个根分别检查本征残差、质量正交和 $M_\Gamma u$。不能将该粗离散根与连续 $\pi^2/(4h^2)$ 当成同一个期望值。
- [WavePorts.cpp](../../tests/fastsweep/WavePorts.cpp)、[ScatteringMatrix.cpp](../../tests/fastsweep/ScatteringMatrix.cpp)和 [s_matrix_calibration_tests.cpp](../../tests/s_matrix_calibration_tests.cpp)分别检查方向、端接、主模投影、频率导数和参考变换。[Direct](direct.md)给出端到端复数对照。
- 已构建后在仓库根目录运行 `ctest --test-dir build -C Release -R '^(fastsweep_tests|s_matrix_calibration_tests|io_parser_tests)$' --output-on-failure --no-tests=error`。测试包含特定波导和代数夹具，不能外推到所有极化、任意多连通截面或未建模高次传播模。
