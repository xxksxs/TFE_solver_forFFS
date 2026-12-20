# Vector Fitting、采样与端口导数

`--sweep vf` 先求若干全阶复数 S 矩阵，再对所有通道拟合共享极点。在线直接求有理函数值，不能从模型恢复场。[CLI 约束](../../src/app/CommandLineValidation.cpp) 要求 oneMKL 构建、`--port-method numerical`、矩阵输出且不写场。常规拟合至少两个严格递增的正频率。频率导数有更窄的适用域。诊断入口会直接计算全阶解，不运行 VF 拟合。

## 数据与共享极点

[FullOrderPortSampler](../../src/sweep/FullOrderPortSampler.cpp) 每个采样频率只装配一个矩阵，单位激励依次覆盖全部 $p$ 列。可复用分解后端共享该频率的因子，逐列检查线性求解成功再提取 S。内部按入射列连续存储，零基下标为 $j p+i$，$i$ 是接收行。对 $C=p^2$ 条通道，在最大训练频率 $f_s$ 下定义 $s=\mathrm{i}f/f_s$。程序使用无量纲极点 $a_k$、各通道实常数 $d_c$、实极点或成共轭对的留数 $r_{ck}$，

$$
\widehat S_c(s)=d_c+\sum_{k=1}^{q}\frac{r_{ck}}{s-a_k}.
$$

[Gustavsen 与 Semlyen (1999)](https://doi.org/10.1109/61.772353) 第 1053 页式 (4)–(8) 用辅助分母求零点，再固定极点回归留数。这里未加正比于 $s$ 的多项式项。实现的放松约束参照 [Gustavsen (2006)](https://doi.org/10.1109/TPWRD.2005.860281) 第 1589 页式 (9)–(10)。共享分母的 QR 消元参照 [Deschrijver 等 (2008)](https://doi.org/10.1109/LMWC.2008.922585) 第 384 页式 (8)–(11)。当前程序按正频率实有理模型组织，不等同于逐个复通道的独立 Padé。

### 从试探极点到留数

[VectorFitting.cpp](../../src/sweep/vf/VectorFitting.cpp) 的 `fitVector` 执行以下步骤。

1. 训练集取 $m$ 个不同频点。`startPoles` 在归一化频带中均匀布置共轭对，虚部取 $\pm\omega$，实部 $-0.01\max(\omega,0.1)$。只有一对时用中点。奇数阶额外取一个负实中点。若所有响应完全相同、纯实且没有非零导数，则直接返回常数。
2. `basisAt` 对每对共轭极点使用 $\phi_++\phi_-$ 与 $\mathrm{i}(\phi_+-\phi_-)$ 两列，$\phi_\pm=1/(s-a_\pm)$。其实未知量就是留数实部与虚部。实部和虚部拆为两行。每通道以训练值实、虚部绝对值最大者归一化，最低取所有通道峰值的 $10^{-3}$ 并防止零除。这样不会在传输零点按单个小值加权。
3. 以当前基行 $\phi$ 表示分子 $N_c=\phi x_c$ 与公共分母 $\sigma=\phi y$，最后一列对应常数。最小化各通道 $N_c-S_c\sigma$ 的离散二范数。`reducedDenominatorSystem` 仅对公共分子基做一次 QR，各通道乘同一实正交变换，消去 $x_c$ 后拼接剩余行。若有 $l$ 组斜率，实设计阵有 $2(m+l)$ 行、$q+1$ 列。
4. `denominatorCoefficients` 增加加权行 $m^{-1}\sum_j\operatorname{Re}\sigma(s_j)\approx1$，权重为已缩放样本矩阵的 Frobenius 范数。若求得的分母常数项 $|d_\sigma|<10^{-8}$，改为固定 $d_\sigma=1$ 重新解约化最小二乘。`leastSquares` 做列最大值缩放，调用 `dgelss`，相对秩截断 $64\epsilon_\mathrm{mach}$，随后还原尺度。
5. `relocatePoles` 若 $\sigma=d_\sigma+c^T(sI-A)^{-1}b$，由矩阵行列式引理，取 $A-bc^T/d_\sigma$ 的特征值作为新极点。复共轭对用实 $2\times2$ 块。实部映射为 $-\max(|\operatorname{Re}a|,64\epsilon_\mathrm{mach})$，合并数值重复极点并恢复共轭对。实际阶数可小于请求数。排序后极点数不变且每项移动不超过 $10^{-7}\max(1,|a_\mathrm{old}|,|a_\mathrm{new}|)$ 时停止，否则最多迭代 `--vf-max-iters` 次。
6. 固定最终极点，用所有训练行重新解各通道的常数和留数，反归一化。[在线求值](../../src/sweep/vf/VfSweep.cpp) 直接计算上式。稳定极点只约束有理模型的极点位置，不能证明无源性、互易性、全带精度或没有遗漏窄谐振。

由实方程数得 $C(2m-q-1)\ge q$，程序的 `minimumVectorFitSamples` 取 $m_{\min}=\left\lceil(q+1+\lceil q/C\rceil)/2\right\rceil$。这只是下界。即使有导数，非恒定响应仍需足够的不同值样本。固定与普通自适应的 CLI 另要求训练预算至少 $q+2$，探测模式还要检验实际数值秩。

## 采样、校验与退出

[默认参数](../../include/bpfem/core/SimulationConfig.hpp) 为 `--vf-poles 6 --vf-max-iters 10 --vf-samples 13 --vf-check-points 6 --vf-atol 1e-4 --vf-rtol 1e-2`。输出网格由 `--sweep-points` 或工程定义，采样频率无须落在该网格上。每个校验点、每条复通道均须满足

$$
|\widehat S_{ij}(f)-S^\mathrm{full}_{ij}(f)|
\le \mathrm{atol}+\mathrm{rtol}\,|S^\mathrm{full}_{ij}(f)|.
$$

[checkAccuracy](../../src/sweep/vf/VfValidation.cpp) 同时报最大复差及全部校验样本的相对 Frobenius 范数，后者在参考范数为零时无定义。通道验收用上式。幅值误差、训练误差和拟合极点收敛均不能替代这一检查。

| `--vf-sampling` | 训练集与验证集 | 停止与应读字段 |
|---|---|---|
| `fixed`，默认 | 含端点的均匀训练网格。校验点从细分区间内部选取，独立于拟合。允许零校验点 | 一次拟合，看 `fit_accuracy`。零点数时为 `not_evaluated` |
| `adaptive` | 初始 $q+2$ 点。冻结校验点，仅用于反复判停，不加入训练 | 达标或用尽 `--vf-samples` 训练上限，兼看 `fit_sampling_stop_reason` 与 `fit_accuracy` |
| `adaptive-probe` | 先预留盲检频率。种子、补秩、覆盖与模型分歧探测共用剩余整频预算。冻结模型后才解盲检 | 读 `fit_assessment` 及其分项。单有 `tolerance_met` 或盲检 `met` 仍不足 |

普通自适应的 [nextTrainingFrequency](../../src/sweep/vf/VfValidation.cpp) 在无上一模型或拟合次数为 3 的倍数时优先最大间隔。其余轮次比较连续两次拟合，以三点 Gauss–Legendre 权重 $5/18,4/9,5/18$ 估计区间归一化均方差，取最差通道评分。候选是所选区间中避开冻结校验点后的最宽子段中点。冻结校验集影响停止，不能再算独立盲检。

### 探测模式

[VfProbeSampling](../../src/sweep/vf/VfProbeSampling.cpp) 与 [VfAdaptiveProbe](../../src/sweep/vf/VfAdaptiveProbe.cpp) 的预算单位为不同全阶求解频率。每个频率有 $p$ 个 RHS，已解控制点转入训练时不再求解。指定 `--vf-seed-count` 至少 2、`--vf-max-gap-hz` 正值以及 `--vf-solve-budget`，不同时给 `--vf-samples`。总预算至少为盲检数加上种子数与 $m_{\min}$ 的较大值。种子默认均匀，`--vf-seed-layout chebyshev` 为含两端的余弦节点。盲检点在各等分段内按 $1/3,2/3,1/2$ 依次避让已占频点。

```text
清空本轮模型、样本和计数，预留盲检位置与预算，求全部种子
每次训练集变化且点数足够时尝试拟合，可用时保留新模型
    当前训练集未获满秩模型，则在可用宽区间补训练点
    重新检查未转入训练的控制点，最差超差点优先转入训练
    优先满足已观测最大间隔，再取得覆盖控制点
    尝试 q−2 阶辅助模型，在最大归一化分歧附近求控制点
    若无可用辅助分歧，要求不同训练区间的控制点
    达到条件或不能再取样时停止，冻结可用模型
对盲检点求全阶解并比较，不再改模型
```

间隔只计算已观测的种子、训练点与控制点。盲检不参与覆盖。分母、留数均满秩且所用训练集为最新、覆盖合格、控制合格、盲检合格四项共同决定 `fit_assessment=met`。若最新拟合失败但本轮有早先有限模型，查看 `fit_model_training_frequencies_hz` 和 `fit_training_frequencies_hz` 的差别。仅有有限模型可以带未达标告警输出。整轮没有有限模型则失败，保留可得的部分证据。普通两种模式同样可能告警后写结果，程序退出码无法说明拟合精度。

## 解析斜率和有限差分

`--vf-slope off|all|cost` 只适用于探测模式，默认不采斜率。依据 [FEMAssembler::validateWavePortFrequencyDerivative](../../src/fem/FEMAssembler.cpp) 和 [evaluateDerivative](../../src/sweep/FullOrderPortSampler.cpp)，要求无损体、仅信号波端口算子、原生真空单模、无额外模态、无重归一化和去嵌。每个端口均须 $f>1.01f_c$ 才取斜率。靠近截止时会留状态并跳过斜率。一般值采样不应套用斜率专用保护区。

令 $X=A^{-1}B$，$B_j=d_jm_j$，$S+I=C_0 X$，$(C_0)_i=m_i^T/N_i$，$N_i$ 是功率波换算因子。端口系数为 $\mathrm{i}g_p m_pm_p^T$，$G=\operatorname{diag}(g_p'/g_p)$，$H=\operatorname{diag}(1/(N_p d_p))$。因 $A^T=A$，$C_0A^{-1}=H X^T$。无损、固定模向量下，

$$
\begin{aligned}
G_{pp}&=\frac{(k_0^2)'}{2(k_0^2-k_{c,p}^2)},\quad (k_0^2)'=2k_0^2/f,\\
A'&=-(k_0^2)'M+\mathrm{i}\sum_p g_p' m_p m_p^T,\\
S'&=\tfrac12[G(S+I)+(S+I)G]-H X^T A' X .
\end{aligned}
$$

导数单位为每 Hz。$B'$ 和 $C_0'$ 中 $\sqrt f$ 的两项相消。保留本频点全部场列，用普通转置和一次质量矩阵作用即可组装每列的导数，不另做稀疏回代。拟合权长 $L=(f_{\max}-f_{\min})/20$，斜率样本为 $L S'$，极点基导数为 $-\mathrm{i}(L/f_s)/(s-a_k)^2$，常数项的导数为零。带导数时若 $L/f_s$ 下溢为零或非有限，拟合拒绝，评分不返回增益。不能用权重是否为零判断行类型。求值与评分也要先检查留数尺寸、有限稳定极点和相邻共轭配对。分母重定位必须使用 $L(S\sigma)'=LS'\sigma+S L\sigma'$。

`all` 对符合条件的非盲检点尝试斜率，只有训练点的斜率进入拟合。`cost` 对初始训练点先积累费用，在有下一候选的超差控制点上比较单位时间预估增益。`estimateVfObservationGains` 对当前固定极点基的缩放信息矩阵做带正则项的 Woodbury 更新，比较 101 个评分位置的平均方差下降量。费用使用最近至多三次有效测量的中位数。仅当斜率评分严格较高才选取。它是依赖计时的启发式准则，选点可能受机器负载影响。

在六维无量纲无损系统、两端口、$k_0=f$ 的独立验算中，取 $f=1$，中心差分步长依次为 0.002、0.001、0.0005，四通道导数最大绝对差依次为 $2.70\times10^{-6}$、$6.74\times10^{-7}$、$1.68\times10^{-7}$。这是对上式的二阶差分交叉检查，实际波导还需下述导数入口复核。

## 复核命令与证据

沿用[公共变量](README.md#最小配对算例)。前两条配对，后两条分别示范探测和导数检查。各次结果应按 `run.json` 区分。诊断专用频率不与 `--sweep-points` 同传。

```powershell
& $exe @io @pd @outer --sweep vf --s-output matrix --sweep-points 41 --vf-sampling adaptive --vf-samples 13 --vf-check-points 6 --vf-poles 6
& $exe @io @pd @outer --sweep direct --s-output matrix --sweep-points 41
& $exe @io @pd @outer --sweep vf --s-output matrix --sweep-points 41 --vf-sampling adaptive-probe --vf-seed-count 8 --vf-max-gap-hz 2e8 --vf-solve-budget 24 --vf-check-points 6 --vf-slope all
& $exe @io @pd @outer --sweep vf --s-output matrix --vf-diagnostic derivative --vf-diagnostic-hz 9.5e9
```

[当前波导基线](README.md) 中普通自适应实际使用 8 个训练频率、6 个冻结校验频率，一次拟合、四次重定位，最终 6 极点。校验最大复差 $8.31446\times10^{-6}$。与 41 个输出频点的 Direct 全矩阵比较，最大复差 $8.75489\times10^{-6}$。只用训练样本和已存归一化极点，独立按实矩阵最小二乘重估留数与常数后，重建 164 个复数值和发布结果最大差 $5.4\times10^{-15}$。这项复算验证频率尺度、留数表达和输出顺序。另见[从训练数据独立搜索极点与高精度复算](../engineering/vf-refit.md)，其中 Pillbox 的六个盲检点通过，但极点在第 60 步仍不稳定。

- [诊断](../../src/post/SweepDiagnosticsJson.cpp) 中 `fit_poles_converged` 只反映迭代。全阶残差看 `fit_max_sample_relative_residual`，不适用于没有场的拟合输出。拟合质量按上述模式读取。与 [VfOutput](../../src/post/VfOutput.cpp) 写出的 `fit_training_matrix.csv`、`fit_validation_matrix.csv` 和可选 `fit_probe_matrix.csv` 交叉核对，探测点可能已被转入训练，不能把各文件行数直接相加。
- 探测时显式给 `--vf-slope` 且有模型才写 `vf_model.json`，即使值为 `off` 也会写。采斜率时另看 `fit_slope_matrix.csv` 与 `vf_slope_stats.csv`。独立诊断 [VfFullOrder](../../src/sweep/vf/VfFullOrder.cpp) 的 `reference` 只求给定频点，`derivative` 还求 $\pm20,\pm10,\pm5$ MHz 的邻点并输出 `vf_derivative_check.csv`。所有邻点均须位于扫描区间和导数适用域内。在光滑区检查中心差分误差随步长减半约降至四分之一。
- 回归入口为[共享极点与导数拟合](../../tests/vector_fitting_tests.cpp)、[预算、重复调用与盲检](../../tests/vf_probe_sampling_tests.cpp)、[全阶诊断](../../tests/fastsweep/Diagnostics.cpp)。重用采样结果对象时，第二次失败不得沿用前次成功的模型或计数。

全阶成本按实际采样频率逐次累计装配、分解和 $p$ 列求解。$m+l$ 组观测下，每次重定位主项约 $O(C(m+l)q^2+q^3)$，设计与约化系统约占 $O(C(m+l)q)$ 存储，斜率还需暂存 $O(np)$ 场列。在线 $F$ 个频点求值约 $O(FCq)$。离线时间含采样、模型拟合和校验，探测模式还包括选点、拟合可求值检查及盲检。斜率和采样分项有包含关系，不能相加后再计入离线。
