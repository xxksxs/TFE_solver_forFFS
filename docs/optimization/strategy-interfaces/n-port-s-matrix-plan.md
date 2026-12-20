# BP-FEM 通用 N 端口 S 矩阵实施计划

> 这是当时的设计与验证记录。源码链接指向拆分后的对应实现，历史任务状态和数值按原记录保留。当前能力见[扫频算法与验证](../../algorithms/README.md)。

2026-11-25 · 首批实施与验收见[变更记录](../../changes/2026-11-25-n-port-s-matrix.md)

在现有无损快扫适用域内，让 WCAWE 和 MGAWE 对任意数量的单模传播波端口输出完整复数 S 矩阵。复用端口定义、装配、求解后端和发布接口。两种策略分别管理自己的构基、投影、在线求解与诊断。IOStructure 的四端口只用于验收。

## 数学与接口约定

- HFSS Driven Modal 使用 $b=Sa$。$S_{ij}$ 表示仅通道 $j$ 单位入射时通道 $i$ 的出射复幅值。矩阵维数是参与的端口模态总数。首批每个物理端口恰好一个传播模，所以有 $N$ 个独立右端项和 $N\times N$ 个复数元素。工程里的 `Edit Sources` 是场后处理所用的入射组合。 [HFSS S 参数](https://ansyshelp.ansys.com/public/views/secured/electronics/v261/en/subsystems/hfss/Content/HFSS/SParameters.htm) · [HFSS 求解过程](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v252/en/Subsystems/HFSS/Content/HFSS/TheHFSSSolutionProcess.htm) · [HFSS 后处理量](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v261/en/subsystems/hfss/Content/HFSS/SelectingSolutionQuantitiestoPlot.htm)
- 内部用有序的端口—模态表标识行和列。每个通道记录矩阵索引、AEDT ID、端口名称、NGMesh 面、模态编号、功率波约定和参考面。优先用 AEDT 原始名称和 ID 绑定，明确区分文件索引与 AEDT 内部编号。HFSS 对照按其导出的端口映射连接。
- 每列取 1 W、0°，其余通道零入射。保持所有端口的波导边界项，使用同一 $A(f)$ 分别求 $A(f)x_j(f)=b_j(f)$。每个接收端用自身模式的功率归一化提取总波幅，只在 $i=j$ 时扣除单位入射。实际抽象应共用现有边界和归一化公式。
- 首批接受 $N\ge 1$、唯一端口 ID 和面、每端口一个模，且所有目标通道在整个扫频区间均能作传播功率波归一化。对截止、截止以下、重复/缺失端口或请求多模的输入，矩阵入口报出对应模式或端口及原因。多模推广时，此接口用 $\sum_i m_i$ 计维。模态跟踪、倏逝波归一化和原生 TFE 的模态自由度替换另行验证。
- 迁移验证入口建议为 `--s-output matrix`，已有双通道任务可用 `--s-output legacy`。验收后，WCAWE、MGAWE 在首批支持的单模场景默认走完整矩阵，旧 CSV 可从矩阵中对应的 $S_{11}$、$S_{21}$ 派生供现有脚本使用。$N=1$ 的正式矩阵只含 $S_{11}$。矩阵请求按策略和端口配置检查能力。

## 实施顺序与验收

### 1. 公共端口、激励和结果接口

- [ ] 用现有矩形波导和小型合成系统补测试。对每个入射，断言 $A_0$ 数值与稀疏结构一致，$b_{j,0}$、高阶 Taylor RHS 与真实残差对应同一个 $j$。用 $S_{12}\ne S_{21}$ 的合成输出捕获行列转置，用乱序、非连续端口 ID 验证映射。
- [ ] 在 `Types.hpp`、`ISweepStrategy.hpp` 定义运行级通道表、显式入射描述和逐频复数矩阵。由 `AEDTParser`、`PortFaceResolver` 和 `Application` 在按面解析后验证通道。矩阵求解使用独立的入射描述，字段后处理仍可使用 AEDT 的源组合。
- [ ] 让 `WavePortBC`、`FEMAssembler`、`PolynomialPortMomentBuilder`、`GalerkinReducedModel` 和 `ResultExtractor` 在边界、Taylor 系数、真实残差和提取路径中贯通同一入射描述。先用已有第 1 列取出所有接收端口。加接收端口的观测与写出时，全阶求解计数应相同。 [现有激励校验](../../../src/post/ResultExtractor.cpp) · [端口边界](../../../src/bc/WavePortBC.cpp) · [Taylor 激励](../../../src/fastsweep/PolynomialPortMomentBuilder.cpp) · [真实算子系数](../../../src/fastsweep/GalerkinReducedModel.cpp)
- [ ] 用 `DirectSweep` 接通小算例和少量指定频点的全矩阵核对。同一频点装配一次，因式分解后端做一次分解和 $N$ 个 RHS，逐列核对解析解或独立标量解。增加一端口反射和两端口反向入射用例。 [Direct 入口](../../../src/sweep/direct/DirectSweep.cpp)

### 2. WCAWE 和 MGAWE 独立接入

公共接口稳定后，两项可并行。共用文件交由公共接口负责人合并。

- [ ] **WCAWE。** 在 `WcaweSweep` 中以首末采样频率的算术平均值为展开点，同一 `FactorizedSolveSession` 逐列执行现有标量校正递推。每列保有独立基、上三角校正与实际维数，完成全带求值和诊断后释放全阶基。用计数后端证明一次分解和 $Nq$ 个全阶 RHS，并逐列核对独立标量结果。四端口 Q12、Q16 满阶分别为 48、64 个 RHS，计数用例关闭独立矩检查。块 WCAWE 的联合块正交、秩亏处理和矩匹配属于单独的算法工作。 [当前会话](../../../src/sweep/wcawe/WcaweMatrix.cpp) · [端口投影](../../../src/sweep/wcawe/WcaweProjection.cpp)
- [ ] **固定 MGAWE。** 在 `MgaweSweep` 中外层遍历展开点、内层遍历入射列。每个展开点只保有一组当前数值因子，各列独立累积全局基并执行原投影。保留论文模式的转置及在线多项式选择规则。默认 3 点 × 12 阶按每列计算，四端口满阶预期为 3 次数值分解、144 个全阶 RHS。逐列核对 `local_orders=[12,12,12]`，实际 ROM 维数允许相关列剔除。显式点及不同局部阶数分别覆盖。 [当前构基](../../../src/sweep/mgawe/MgaweMatrix.cpp) · [分解会话](../../../include/bpfem/linalg/FactorizedSolveSession.hpp)
- [ ] **自适应 MGAWE。** 每列保有自己的选点、Taylor 或真实残差、点数预算和停止原因。每轮把待处理频率相同的列分到同一次分解。同频跨轮再次出现时按实际分解计数。测试共用起点、列间分叉和预算耗尽，核对每个选定点完成设定阶数。开启真实残差报告时，仍发布全部可计算的列并报告超差。 [论文自适应](../../../src/sweep/mgawe/MgaweAdaptive.cpp) · [工程真残差选点](../../../src/sweep/mgawe/MgaweAdaptive.cpp)
- [ ] 记录峰值内存。固定 MGAWE 同时累计各列基，单基存储约为 $16 n_{\mathrm{DOF}}\sum_j r_j$ 字节（双精度复数）。优先移交已完成的基并复用临时缓冲。若大模型需限制内存，可按入射列分批，事先记录批大小、预期额外分解和实际计数。

### 3. 输出、比较与其他策略

- [ ] 用 `OutputWriter` 输出 `s_matrix.csv`，列为 `freq_Hz,receive_channel,incident_channel,S_real,S_imag`。从 1 开始编号，按频率、入射列、接收行排序，每频点恰好有 $N^2$ 条唯一记录。通道表写入 `s_matrix_ports.json`。矩阵路径使用独立结果目录与 schema 4 的 `run.json`，绑定矩阵文件、通道表和存在时的派生 CSV 的 SHA-256。比较、归档和发布器一起接入，旧 schema 按其原有契约读取。对缺列、重复元素、非有限结果、错位频率、映射错误或篡改文件做拒绝用例。矩阵模式默认保存 S 数据，逐场输出需要单独指定入射列并绑定到文件名与元数据。
- [ ] 通用比较器读取原生 HFSS `.sNp`，验证端口顺序、频率单位、复数格式及参考阻抗。采用普通 CSV 加元数据保留 BP-FEM 原生功率波结果。交付标准 Touchstone 时，先明确并验证参考阻抗转换，再按格式规范导出并往返读回。单独测试两端口专用元素顺序和三端口以上的矩阵排列。 [HFSS 导出接口](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v261/en/Subsystems/HFSS/Subsystems/HFSS%20Scripting/Content/ExportNetworkDataSolutions.htm) · [Touchstone 规范](https://www.ibis.org/touchstone_ver2.1/touchstone_ver2_1.pdf)
- [ ] 按每端口模式极性、相量符号、参考面和波定义对齐复数结果。相位对齐参数基于端口定义或场模式证据，记录到比较元数据。幅值比较给出绝对差、相对 $L_2$ 和最大偏差的端口对与频率。深零点优先解读绝对差。适用时报告互易性 $S-S^T$ 和功率波无源性 $I-S^HS\succeq 0$，每个矩阵元素来自该列实算。 [HFSS 模式极性](https://ansyshelp.ansys.com/public/views/secured/electronics/v261/en/subsystems/hfss/Content/HFSS/DefineModeAlignmentandPolarity.htm) · [HFSS 参考面和归一化](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/HFSS/Content/HFSS/PortPostProcessingTabModalSolutions.htm)
- [ ] GAWE 可复用 MGAWE 的单展开点路径，再独立验证。AWE 与 ALPS 另接各自的输入、输出和降阶模型。ALPS 放在后续批次。

### 4. 正常 CLI 和 IOStructure 快扫验收

- [ ] 先用计数与 CLI 断言复现失败，再实施并复跑。用 1、2、3、4 端口覆盖矩阵维数，3 端口至少包含一个独立的可核对测试。继续覆盖单频、显式阶数和展开点、无效端口、某列数值失败、真实残差超差但结果可发布、旧双通道兼容路径。
- [ ] 在 MSVC Release + oneMKL PARDISO 下跑 `ctest --test-dir <build> --output-on-failure`、现有残差 CLI 烟测与新矩阵 CLI 回归。用 `bp_fem_solver --sweep wcawe --s-output matrix` 和 `bp_fem_solver --sweep mgawe --s-output matrix` 走实际入口，并继承工程现有的 AEDT、网格、阶数、端口方法与独立输出路径参数。
- [ ] Setup2 和 RefinedB 各使用对应网格与 HFSS Fast Sweep 的 90–100 GHz、101 点。WCAWE 分别按 Q12、Q16 运行，MGAWE 用各列默认 3×12。每次应发布 $101\times16=1616$ 个复数元素，重点查看主传输 $S_{31}$，同时验证其他列。正式报告使用同一频率网格和对应的 HFSS Fast Sweep 全矩阵。 [现有二通道基准和 HFSS 原档入口](../../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/WCAWE-HFSS-Fast-Sweep.md)
- [ ] 效率记录匹配的激励数、输出范围、硬件、线程、频点、精度口径与计时边界。BP-FEM 分开记录装配、符号分析、数值分解、回代、ROM 构建、在线和全流程，HFSS 记录可验证的 Fast Sweep 分阶段耗时。按相同任务与条件复测后再给加速倍数。

## 交接与放行

公共接口负责人管理 `core`、`app`、边界装配和通用发布协议。WCAWE 与 MGAWE 分派给各自算法负责人，归档与对照负责人在接口冻结后接入。实施用 `test-driven-development`，异常用 `systematic-debugging`，主 Agent 用 `verification-before-completion` 独立复跑。质量界限、共用自适应点集、多模/倏逝定义或默认计时开销若需变化，单列证据和选项后再决定。启用矩阵默认值以前，要求两档完整结果、矩阵身份校验、原有双通道兼容和发布回归全部通过。
