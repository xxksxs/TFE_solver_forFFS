# VF 与 AAA 插值扫频实现方案

> 这是当时的设计与验证记录。源码链接指向拆分后的对应实现，历史任务状态和数值按原记录保留。当前能力见[扫频算法与验证](../../algorithms/README.md)。

**目标** 在 BP-FEM 新增 VF 和 AAA 两种 Driven Modal 插值快扫。少量全阶有限元求解产生完整多端口复数 S 矩阵，两种算法分别拟合并在用户要求的频率网格求值。

**版本与范围** 2026-11-28，基线 HEAD 为 72318cb，接口以当前本地工作树为准。用户确认本轮只实施 VF。固定样点首版的实际 CLI、适用域及验证记录见 [VF 变更记录](../../changes/2026-11-28-vector-fitting-sweep.md)。下文保留原提案的文献和后续选项。

## 1. 原文依据

| 来源 | 落到代码中的内容 |
| --- | --- |
| 薛晨，《电磁有限元分析中的快速扫频技术研究》，电子科技大学硕士论文，2023 | 正文第 18 页式 (2-49)–(2-50) 给出逐入射列的 S 参数。第 29–35 页将 VF 扩展到共同极点，并用松弛及逐通道 QR 提速。第 41–44 页分别给出标量、set-valued、block AAA 和分母带常数的变体。第 50 页给出相邻两次拟合的子带积分差驱动外层 FEM 采样。第 51 页明确记载集成到 EMLAB 的是自适应采样和 VF。 本地文库条目 31，附件为《电磁有限元分析中的快速扫频技术研究_薛晨.pdf》。 |
| Gustavsen 与 Semlyen，1999，及 Gustavsen，2006 | 先借助共享权函数重定位极点，再冻结极点拟合残量。松弛版本用非平凡约束替代固定高频尺度。 [原始 VF](https://doi.org/10.1109/61.772353) · [松弛 VF，§IV](https://www.sintef.no/globalassets/project/vectfit/references/relaxed_vf.pdf) |
| Deschrijver 等，2008 | 逐通道 QR 消去临时残量块，再求共享权函数，避免构造随通道数迅速增大的全局稠密最小二乘矩阵。 [Fast VF，§III](https://www.sintef.no/globalassets/project/vectfit/fast_vf_paper.pdf) |
| Nakatsukasa、Sète 与 Trefethen，2018 | 重心表达、从既有样本贪婪挑选支撑点、Loewner 矩阵最小右奇异向量、伪极点清理。 [原始 AAA，§3、§5](https://people.maths.ox.ac.uk/trefethen/AAAfinal.pdf) |
| Lietaert 等与 Gosea、Güttel | set-valued AAA 对多个标量响应共用节点和标量权重，适合将 S 矩阵各元素按列展开。block-AAA 使用矩阵权重和矩阵分母，单独列为扩展。 [set-valued AAA，§2.2](https://www.unige.ch/math/vandereycken/papers/preprint_Lietaert_MPV_2020.pdf) · [block-AAA 原文](https://eprints.maths.manchester.ac.uk/2809/) |

学位论文正文页码加 9 即 PDF 物理页码。论文四端口耦合器给出部分通道，5.2.4 节中 VF 和 HFSS 插值扫频分别用了 12 和 11 个全波频点。表 5-1 记录的是 MATLAB 拟合环节耗时。两个数字只用于核对论文工况，BP-FEM 重新测定完整矩阵的精度、全波采样数和总时间。

## 2. 全阶样点、拟合支撑点与输出网格

1. **全阶采样。** 在一个实际频率装配一次，对同一算子分解一次，逐端口施加 1 W、0° 单位入射并取得所有接收端口。结果为列主序的现有 `SParameterMatrixPoint`。复用当前 CAD 积分线极性、端口功率波提取和网格配对。样本缓存保存频率、复数矩阵和诊断，场向量不随全带样本留存。
2. **固定点基线。** 首批 `--fit-sampling fixed` 在相同训练频点分别拟合。冻结一组与训练不重合的独立留出频率，另用同网格 Direct 求解。`--sweep-points N` 只生成最终输出网格。全阶采样数、VF 极点数、AAA 支撑点数和在线输出点数各自记录。
3. **自适应采样。** 基线通过后实现 `--fit-sampling adaptive`。以频带两端、算术中点和少量均匀内部点起步。论文复现选项保留“将两版复响应分别做高斯积分，再取差的幅值并除以带宽”。工程默认建议在样点划分的子区间用三点 Gauss 评估两版复数差的归一化均方根，按最差通道排序，在目标区间中点再做一次全阶求解。每三次分裂至少一次探索最宽未细分区间，并安排冻结的独立留出点，减轻振荡相消以及漏掉两个样点之间窄峰的风险。独立留出误差只说明已检查频率。
4. **预算与停止。** `--fit-sample-budget K` 包含训练、探索及验证的全部去重频率。建议固定点试验先用 9、13、17 个训练点各配同一组 6 个留出点，端点和邻近带边入选，VF 阶数与 AAA 支撑点上限受样本的秩条件约束。生产默认值待小算例试验后冻结。自适应对比使用相同总预算。用于比较两版曲线的高斯节点没有稀疏求解开销。若留出点转入训练，原点失去独立验收资格，另留未参与调参的核验点。
   固定采样用显式冻结的训练/留出频率表作为试验输入，两组共用其哈希。第一轮可分别尝试 VF 4、6、8 极点及对应的 AAA 5、7、9 支撑点上限。最终比较仍以真实样本预算和留出误差为准。
5. **发布。** 两种方法都在原生端口面拟合完整复数矩阵，沿用 schema 4、SHA-256、端口表及后续校准。VF 输出有理模型值，AAA 在其有效支撑点直接返回原始样值。结果只在拟合频带内求值。跨截止、重排保留模态或无法核实归一化时给出明确诊断。单点请求用 Direct 入口。首版提供网络参数。显式要求场文件或逐在线点全阶残差时说明此功能适用域。

## 3. VF 数学路径

使用 \(s=j2\pi f\)，以正实数缩放频率，保留实系统的共轭结构。首版用适当分布在频段的、带小负实部的共轭初始极点。采用
\[
S(s)=D+\sum_{k=1}^{p}\frac{R_k}{s-p_k},
\]
其中 \(D,R_k\) 都是 \(N\times N\) 矩阵。所有元素共享极点，分别拟合其常数项和残量。首版采用相对阶数允许直通项的 proper 有理模型。

- [ ] 先核验标准 VF 的两步。对 \(\sigma(s)S(s)\) 建立最小二乘，由 \(\sigma\) 的零点更新候选极点。冻结极点后重新求 \(D,R_k\)。
- [ ] 接入 2006 年松弛约束和 2008 年逐响应 QR。按式 (7)–(10) 求 \(\sigma(s)=\tilde d+\sum_k\tilde c_k/(s-q_k)\)，施加 \(\Re\sum_i\sigma(s_i)=K\)，由 \(\operatorname{eig}(\operatorname{diag}(q)-\mathbf 1\tilde c^\mathsf{T}/\tilde d)\) 更新极点。以实化共轭基处理实参数约束，检查数值秩及近零松弛常数。极点经反射或其他明确约束保持 \(\Re(p_k)<0\)，之后重新计算残量。数值异常记录具体迭代和原因。 [松弛 VF 原文](https://www.sintef.no/globalassets/project/vectfit/references/relaxed_vf.pdf)
- [ ] 建议将 `--vf-poles` 和 `--vf-max-iters` 分开。报告请求和实际极点数、收敛依据、已反射极点、残量求解秩。极点数与多端口状态空间维数分别记录。基线保留所有 \(N^2\) 个通道，互易性作为独立诊断。
- [ ] 测试已知多极点及直通项、共轭结构、窄共振、重复频率和阶数高于数据有效秩。先用明确构造排除符号和极点共轭错配，再测收敛与性能。

## 4. set-valued AAA 数学路径

将 \(S_{ij}\) 按列展开，以一套共同支撑点和标量权重表示整张矩阵
\[
\widehat S(z)=\frac{\sum_j w_j S(z_j)/(z-z_j)}
                    {\sum_j w_j/(z-z_j)} .
\]
对非支撑样本 \(z_i\) 和响应通道 \(c\) 堆叠
\[
L_{(i,c),j}=\frac{b_c^{-1}(S_c(z_i)-S_c(z_j))}{z_i-z_j}.
\]
\(b_c\) 是固定的训练通道尺度，使用正下限以保护近零通道。以最差归一化通道误差选择尚未入选的已知样点，取 \(L\) 的最小右奇异向量作为 \(w\)。

- [ ] 首版采用标准 \((m-1,m-1)\) 型。薛晨 §4.1.2.3 的 \((m-1,m)\) 型另做显式选择的复现实验。其分母额外加 1，权重求解使用非齐次最小二乘，并验收无穷远趋零。该约束属于这一变体的模型设定。
- [ ] `--aaa-max-support` 约束支撑点上限。跳过重复点，显式处理零权重、无可用自由度和极点近邻，支持在精确支撑点直接取存储样值。默认用正频段的归一化变量 \(z=(f-f_c)/b\)，其中 \(b\) 是半带宽。广义特征值提取有限极点后用 \(s=j2\pi(f_c+bz)\) 判定稳定性。以归一化扫频线段的距离以及分母和各项绝对值之和的相对大小识别近带极点和消去风险。
- [ ] 伪极点按跨通道残量尺度和邻近关系判定。清理时移除对应支撑点并重拟合，对比清理前后独立误差。正频带 AAA 首版报告稳定性和带内无源性指标。论文 §4.2 的共轭支撑点和稳定投影留作独立扩展，投影后重新验收。block-AAA 和用于电路仿真的全频无源化后置。

## 5. 接入顺序和验收

| 阶段 | 建议文件与交付证据 |
| --- | --- |
| A 全阶采样 | 把 [DirectSweep 的单频全矩阵路径](../../../src/sweep/direct/DirectSweep.cpp) 抽成无发布副作用的 `solveFullOrderMatrixSample(ctx, frequencyHz)`。拟新增 `include/bpfem/sweep/FullOrderPortSampler.hpp` 与对应源码。沿用 `FactorizedSolveSession` 和逐列回代。批量 RHS 可在确认峰值内存后单独优化。用一、二、四端口矩阵回归保住列顺序，并核验可分解直接后端的 \(K\) 次数值分解与 \(KN\) 个 RHS。 |
| B 稠密线代与拟合 | 在 `fastsweep` 分别新增 `VectorFitting`、`SetValuedAaa`。共用一层矩形秩揭示最小二乘/QR、SVD、广义特征值封装。优先用现有 oneMKL 的 LAPACK，Native 构建保留现有功能，对 VF/AAA 缺依赖给出明确诊断。CMake 注册 `tests/rational_sweep_tests.cpp` 及所需运行库。 |
| C CLI 和发布 | `Application.hpp`、`Application.cpp`、`SweepStrategyFactory.cpp` 增加 `--sweep vf|aaa`，固定走矩阵模式，选通各自拟合器。`ISweepStrategy.hpp`、`RunReport` 记录实采样事件。输出点现有的逐频回调保持原契约，训练点和留出点各自归档。拟新增 `fit_samples.csv` 并绑定哈希。 |
| D 自适应与算例 | 在相同的固定训练点通过后引入 §2 的外层选点。波导正常 CLI、RefinedB 工况、输出哈希和统计复算形成验收记录。 |

- [ ] **数值单测。** 用 \(1\times1\)、\(2\times2\) 和非对称 \(4\times4\) 合成复数矩阵，其中包含已知稳定极点、直通项、全零与弱隔离通道。条件适中的精确构造以独立点相对误差 \(10^{-8}\) 为验证目标。高 Q 窄峰、秩亏、过阶、近极点、跨截止和失败发布各设反例。运行 `ctest --test-dir $Build -C Release --output-on-failure`，验证 oneMKL 数值与 Native 缺依赖分支。
- [ ] **小波导 CLI。** 验证与同网格 Direct 的复数矩阵一致性、已知截止和相位、规定输出频带与点数、端口表及原子发布。留出精度用全矩阵复数 Frobenius 相对差和最差通道复数绝对差评价。逐元素容许误差试验可先用 \( |\widehat S_{ij}-S_{ij}|\le 10^{-4}+10^{-2}|S_{ij}| \)，通过精度和成本试验再冻结工程默认。高阻带与近零通道须同时报告绝对差。
- [ ] **RefinedB。** 沿用 406,035 四面体、四路单位入射、90–100 GHz 和 101 个输出点。Direct 只供训练和少量独立留出点，正式外部报告使用快扫对快扫。现有 HFSS 归档的真实类型为 Modal Fast Sweep，可作幅值参考。若做插值与插值的专项对比，另保存 HFSS Interpolating Sweep 的独立记录和计时边界。 [RefinedB 归档](../../../../../benchmark/comparisons/2026-11-26-ios-hfss-parity-modal/README.md) · [HFSS 扫频类型](https://ansyshelp.ansys.com/public/views/secured/electronics/v261/en/Subsystems/HFSS/Content/HFSS/FrequencySweepsinHFSS.htm)
- [ ] **诊断和停止语义。** 分别记录全阶采样、拟合、在线求值、总耗时、RHS 次数和峰值内存。把训练拟合、独立精度和运行成功分开。若预算耗尽或精度未达标但模型可有限求值，发布矩阵并标记 `unmet`；无独立数据时为 `not_evaluated`。实际求解失败或输出包含未消除极点/非有限值时保留失败诊断。采样点可报告全阶残差，插值点只报告能实测的 S 参数误差。全矩阵 \(\sigma_\max(S)\) 只用作带内离散无源性检查。 [S 矩阵被动性判据参考](https://www.sintef.no/globalassets/project/power-systems/publications/fast_passivity_assessment_for_s_parameter_rational_models_via_a_half_size_test_matrixjp3.pdf)

**实施次序** 先做共用采样和发布契约，两个拟合器可并行实现并交叉复核。CLI、统计和 CMake 指定单一集成负责人。双模型先通过固定点和波导，再加入外层自适应，最后跑 RefinedB。性能结论按同一留出精度所需的全阶频点数及端到端耗时给出。
