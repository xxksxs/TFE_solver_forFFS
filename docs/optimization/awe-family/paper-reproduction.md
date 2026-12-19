# AWE、MGAWE 与 WCAWE 公式复现

## 第 4.6 节的固定多点对照

本节下表描述原外积方程。选择 [显式模态替换](../transfinite-element/README.md) 时，仅支持固定 `--mgawe-model paper`。可输出完整矩阵。矩阵的端口交叉块和端口自块按频率更新并一起插值，激励在配对归一化下对频率为一次函数。真实残差按式 (6.139) 的紧凑坐标计算。

沿用 `--sweep mgawe --mgawe-points 3 --mgawe-order 12`，通过 `--mgawe-model` 选择路径。历史单列复现使用 `--s-output legacy`，要求双端口各留一个传播模，仅端口 1 激励、无损、带宽大于零。传统 FEM 的固定 `paper` 模式另支持 `--port-method numerical --s-output matrix`。每个物理端口保留一个全带传播模。以各列的单位入射分别插值激励，在每个展开点修正公共矩阵零阶项后只分解一次。各列独立进行残差矩递推、正交化和 Hermitian 投影，逐频读出全部接收端并扣除本列入射波。矩阵诊断的 `local_orders` 是各列请求阶数之和，逐列保留维数见 `incident_*/diagnostics.json`。其他非 Taylor 外积模式只支持旧单列输出。

| 模式 | 系数 | 局部递推 | 最终检验 |
|---|---|---|---|
| `taylor`（默认固定点） | 各点局部 Taylor | 原始矩 | Vᵀ |
| `chebyshev` | 全带插值 | 原始矩 | Vᵀ |
| `residual` | 全带插值 | 式 (3-6) 残差矩 | Vᵀ |
| `paper` | 全带插值 | 式 (3-6) 残差矩 | 式 (3-7) Vᴴ |

在频带归一化坐标 ξ 上，系统中 K−k²M 可精确表示到二次。保留端口耦合向量，使用相同 Chebyshev–Lobatto 节点插值导纳和激励。矩阵次数 `--mgawe-matrix-degree` 为 2 至 24，激励次数 `--mgawe-rhs-degree` 为 1 至 24，均默认 8。次数不同时在较高次数的网格上求系数，较低次项按目标截断。使用实坐标 ξ 替代 s=jξ 时相应幂次的 j 因子抵消。把同一套系数平移到各展开点，非节点处也使用插值的零阶项，在线仍使用这套全带系数。

残差矩在每个展开点的局部空间内计算投影系数，再回代残差系数，局部正交后汇入全局空间。线性相关的候选方向不计入有效维数，仍执行设定的各阶回代。`--report-true-residual 1e-3` 对照原物理方程，只作报告。插值次数、局部阶数、最终有效维数和输出频点数分别记录。详见[变更说明](../../changes/2026-12-16-sweep46.md)。

## 既有 Taylor 路径

在支持的无损 FEM 工程上，三种方法使用局部坐标 t=(k−k₀)/k₀。
对于 MGAWE 和 WCAWE，这也是论文变量 (s−s₀)/s₀（s=j2πf）。
缩放后的第 r 阶系数是原坐标系数乘以相应尺度的 r 次幂。
GAWE 使用单展开点的 MGAWE 工程路径，在归一化波数平方坐标构基，在线按实际端口频率律投影并使用普通转置。Slone 2001 的论文模式使用残差构基、Taylor 方程及共轭转置。ALPS 的单展开点 P1 模型见[ALPS 专题](../alps-sweep/README.md)。

| 论文 | 公式 | C++ 实现 |
|---|---|---|
| Reddy、Deshpande，NASA/CR-97-206261 | (21)–(22) Taylor 系数和场矩 | PolynomialPortMomentBuilder::buildTaylorSeries、PolynomialMomentRecurrence::generatePolynomialMoments |
| 同上 | (24)–(26) Padé 线性方程与求值 | PadeApproximant::build；AweSweep 的 --awe-field-pade 逐场分量求值后再提取 S 参数 |
| Slone 等，2001 MGAWE，第 III、V 节；2002 MGAWE，式 (9)、(12)–(16) | 局部矩、统一空间和在线投影。2001 使用共轭转置，2002 使用普通转置 | MgaweSweep::build、GalerkinReducedModel::build 和 solveReduced |
| 同上 | (19)、(25)–(27) 残差驱动选点 | --mgawe-adaptive，[MgaweAdaptive.cpp 中的 nextExpansion](../../../src/sweep/mgawe/MgaweAdaptive.cpp)。每个选定点计算设定数量的矩 |
| Slone、Lee、Lee，2003 WCAWE | (7)–(9) 校正递推和 MGS | PolynomialWcaweRecurrence、UpperTriangularBlockAction、WellConditionedBasisBuilder |
| 同上 | (2)、(4)–(5)、Algorithm 1 | [WcaweSweep::projectPolynomial](../../../src/sweep/wcawe/WcaweProjection.cpp) 预投影每阶矩阵和右端项，solveReduced 用 Horner 求各频率的降阶系统 |

参考原文：[AWE](https://ntrs.nasa.gov/api/citations/19980006278/downloads/19980006278.pdf) · [MGAWE 2002](https://bpb-us-w2.wpmucdn.com/u.osu.edu/dist/3/47088/files/2017/06/slon02a-1m1cnmt.pdf) · [WCAWE 2003](https://bpb-us-w2.wpmucdn.com/u.osu.edu/dist/3/47088/files/2017/06/slon03b-2med5w4.pdf)。
[MGAWE 2001 作者公开全文](https://www.researchgate.net/publication/3011305_Multipoint_Galerkin_asymptotic_waveform_evaluation_for_model_order_reduction_of_frequency_domain_FEM_electromagnetic_radiation_problems)。

2001 年原文从约化解的 Taylor 残差取基。设残差定义为 b−Ax_rom。
若前 n−1 阶已经匹配，则第 n 阶满足 A₀⁻¹rₙ=xₙ−x_rom,n。
后一项已在当前全局子空间内，所以对原始 xₙ 和校正残差候选做同样的全局 MGS，会得到相同的新方向。
这给出当前局部原始矩加全局正交化与原文残差构基之间的等价关系，前提是低阶矩匹配及约化 A₀ 可逆。
2001 版本的在线阶段使用最后一个展开点的多项式，2002 版本使用最近的展开点。

## 数学及参数约定

- Taylor 模型保留 λ=k² 的多项式系数，并以标量 Taylor 级数近似非多项式端口频率律。
  在每个传播支上，矩阵系数来自 sqrt(λ−kc²)，激励来自 λ^(1/4)(λ−kc²)^(1/4)。
  低于截止时保留 Direct 的既有导纳 jk₀ 和零入射激励。
- 展开点恰在截止处会报错。MGAWE 在与目标频点相同的截止分支上选最近的已有展开多项式。
  AWE 逐场路径和单点 WCAWE 在跨截止的频带上需要分段运行。
- AWE 默认保留端口投影 Padé 用法。--awe-field-pade 使用 [q−1/q] 构造场分量 Padé，
  在出现奇异子问题时报告自由度索引。恒零场分量直接求值为零。
- MGAWE 固定模式默认使用 3 个均匀展开点，每点计算 12 个局部矩。--mgawe-2001 按 2001 年论文使用最后一个展开点的多项式。
  可重复指定 --mgawe-expansion <Hz> <order>，逐点给出不同阶数。
  --mgawe-adaptive 将 --mgawe-points 当作展开点数上限，在每个选定点求完 --mgawe-order 个矩。扫频多项式残差容差 1e−2 仍用于决定是否继续选点。日志与 diagnostics.json 记录选点停止原因、完成的局部矩数和最大多项式相对残差。
  首点按式 (18) 取扫频序列中间索引，偶数频点时取两个中点中靠后的一个。后续选点按式 (19)、(27)
  对未收敛子带的端点索引加权并向上取整，频带边界取实际首末点。每次扩基后重新检查已接受频点，
  因为程序用最终统一 ROM 输出整段扫频。
- WCAWE 以最高 q−1 阶系数生成 q 个矩所需的基。在线多项式次数至少为 2，以精确保留体积分中的 k² 项。
  单展开点固定取首末输出频率的算术平均，单点取该频率。旧参数 `--wcawe-expansion` 会被忽略。
  构基回代使用用户要求的容差和 1e−10 中较严的一项。回代失败或递推残差超标时，本次运行报错。
  扫频真实残差不改变设定阶数。遇到线性相关或 U 子块近奇异而无法延续递推时，结果记录实际维数与终止原因。
  --wcawe-check-moments 用同一 A₀ 分解额外回代独立的传统矩，并检验其到基的相对投影残差。
  此选项会增加回代次数和内存。full_moment_projection_error 是该检查值。
  旧 wcawe_moment_matching_error 字段仍表示内部递推及基关系误差。
  [高阶端口校正](../../../src/sweep/wcawe/WcawePortCorrection.hpp)在体项系数为零的高阶矩阵作用中仅访问耦合自由度，非零体项仍作用于全空间。校正右端、展开点线性求解与逐频残差分开计时，见[本轮配对验证](../../changes/2026-12-16-wcawe-performance.md)。
- diagnostics.json 的 max_passivity_error 计算已输出端口功率超出 1 的正值，
  因此适用于只报告部分端口的单入射归一化情形。完整能量守恒需要所有传播端口的数据。

## 工程模式的真实算子残差

- `--sweep mgawe --mgawe-adaptive-true-residual` 启用工程原型。局部基来自端口 Taylor 矩，在线 ROM 直接投影求值无损 FEM 的真实端口频率律。真实残差按 $\|b(f)-A(f)Vz(f)\|_\infty/\|b(f)\|_\infty$ 计算。Taylor 残差使用同一降阶场和最近的同截止分支多项式，各自按其右端项归一化。残差采样只做稀疏矩阵向量乘法和端口秩一作用。
- `--mgawe-true-residual-tolerance <值>` 接受有限正数，默认 `1e-3`。`--mgawe-points` 限制全阶展开点数，`--mgawe-order` 限制每点矩数。首点取靠近中点的可用网格点，之后选择真实相对残差最高且尚未展开的可用频点。最终按 `stopping_reason`、`unmet_frequencies_hz` 和 `residual_samples` 检查达标情况。达到预算或找不到新候选时仍输出当前近似，进程退出码为 0，`true_residual_acceptance` 为 `unmet`。阈值判断的是方程残差，S 参数精度通过同网格 Direct 单独验收。
- 任一保留端口模满足 $|k^2-k_c^2|\le10^{-8}\max(k^2,k_c^2)$ 时，该频点标为 `near_cutoff`，从 Taylor 展开候选中排除。工程模式在线使用与 Direct 相同的分支和截止约定。缺少同分支多项式或频点处在此保护区时，Taylor 残差为 `null`。
- 真右端项为零时记录 `zero_rhs`，相对残差为 `null`，并用零场和零值占位 S 参数输出，避免把无入射波的频点计入验收。全频带右端项为零或所有非零右端项频点都落在截止保护区时，分别给出对应错误，进程退出码为 1。仍需采用现有无损波端口和至少双端口设置。
- `--sweep wcawe --wcawe-residual-diagnostics` 为论文 WCAWE 的同一个降阶场增加逐点真实和 Taylor 残差。WCAWE 继续使用单展开点、现有递推和在线多项式，跨截止需分段。展开点右端项为零时在稀疏分解前给出错误。诊断开启后会增加残差评估的时间和内存。

## 论文模式的真实残差报告

`--report-true-residual <正有限容差>` 适用于固定及自适应的 MGAWE 论文模式和 WCAWE。它用同一个 ROM 重构场计算真实无损算子残差和 Taylor 残差。真实残差口径为 $\|b(f)-A(f)x_\mathrm{ROM}(f)\|_\infty/\|b(f)\|_\infty$。零右端项的频点没有相对残差。实测超差、缺测或非有限残差以 `true_residual_acceptance` 的 `unmet` 以及 `unmet_frequencies_hz`、`residual_samples` 标记，可求得的 S 参数照常发布。跨截止无法选择论文多项式时仍报告分支错误。

旧选项 `--require-true-residual` 作为 `--report-true-residual` 的兼容别名。WCAWE 单独使用 `--wcawe-residual-diagnostics` 时只记录残差数值。工程 MGAWE 自适应模式继续使用自身的真实残差选点判据。

## 命令

以下示例以项目根目录为当前目录。先构建 oneMKL/PARDISO 的 Release 可执行文件。

```powershell
$solver = '.\build_pardiso\Release\bp_fem_solver.exe'
$common = @('--aedt','IOStructure.aedt','--mesh','current.ngmesh','--basis-order','0',
            '--port-method','numerical','--linear-solver','direct','--max-sweep-points','101',
            '--no-write-all-fields','--out','result_paper')
& $solver @common --sweep direct
& $solver @common --sweep awe --awe-field-pade --awe-order 8
& $solver @common --sweep mgawe --mgawe-adaptive --mgawe-points 8 --mgawe-order 8
& $solver @common --sweep wcawe --wcawe-order 12 --wcawe-check-moments
```

复现历史双通道误差时，在各求解命令加 `--s-output legacy`，将 Direct、MGAWE、WCAWE 输出写到同一个结果根目录，各策略生成自己的子目录。运行以下命令得到复数 S11/S21 的相对误差曲线、逐频点 CSV 和 JSON 汇总。逐点指标为 `|S_ROM - S_Direct| / |S_Direct|`。参考值为零时只报告绝对误差。

```powershell
node scripts/compare_ios_fastsweeps.mjs --direct --results-root result_paper
```

见 [MGAWE 与 WCAWE 审查及验证记录](../../changes/2026-11-20-mgawe-wcawe-audit.md)。
