# 多端口 VF 频率导数与自适应采样实施方案

> 这是当时的设计与验证记录。源码链接指向拆分后的对应实现，历史任务状态和数值按原记录保留。斜率试验选项见[当前参数](../../cli-reference.md#vf)，实现与适用域见[VF 解析斜率和有限差分](../../algorithms/vector-fitting.md#解析斜率和有限差分)。原拟的 `all` 和 `cost` 均有[实施及对照记录](../../changes/2026-11-28-vector-fitting-sweep.md#2026-11-30-频率导数试验)，保留试验入口不代表达到文末预定的加速目标。

**目标**　用同频点各端口的既有全波场计算完整复数 \(\mathrm dS/\mathrm df\)，验证它能否在相同扫频精度下减少全波分解和总耗时。先验证斜率和导数拟合，再决定是否实现成本选点。

**实现方式**　C++17、oneMKL、PARDISO 内存内模式。保留 BP-FEM 的共同极点 VF、数值波端口和 adaptive-probe 为基线。第一版面向原始模态参考面、互易无损体材料、传播中的数值单模波端口。额外终端模、端口参考面变换和适用域扩展另议。普通 VF 仍使用现有默认值及输出。

**现有基线**　仓库 HEAD `72318cb`。当前工作树包含尚未提交的 VF、端口和其他改动。执行时单独记录受影响源码清单、工作树快照、构建和二进制指纹。历史 RefinedB 配置及命令见 [run.json](../../validation/historical-evidence.md#refinedb-vf-20261129)，历史摘要是 26 次数值分解、104 次回代，盲测共 96 个复数元素。正式基线由本次同一二进制重跑。参见 [当前自适应探点方案](2026-11-29-vf-adaptive-probe-plan.md)。

## 1. 获得全矩阵斜率

- [ ] 在 `tests/fastsweep_tests.cpp` 增加 `fullMatrixFrequencyDerivativeMatchesDifferentiatedSolve`。用四端口复对称制造系统检验下式，并用近截止、非有限输出、激励列缺失、输入变换和额外终端模等用例确认导数资格判断。合成正常系统的导数相对 Frobenius 差要求小于 `1e-11`。覆盖非均一模态积分权重，以免将端口对角因子误写成标量。
- [ ] 在 `FEMAssembler` 增加 `applyLosslessVolumeMass(field, result)`，复用已缓存的单元质量项、材料权重和 PEC 约束。实现单列乘法，先对单元局部向量计算，再散回全局。保持一个列向量工作缓冲，避免为导数再保留一套全局稀疏矩阵。`WavePortBC` 提供当前主模的边界系数及导数，由同一模态和截止量生成。参见 [装配](../../../src/fem/FEMAssembler.cpp)、[波端口边界](../../../src/bc/WavePortBC.cpp)、[功率归一化](../../../src/fem/PortNormalization.cpp)。
- [ ] 扩展 `FullOrderMatrixSample`，增加可选的 `dSdfPerHz`、导数状态和单独耗时。`solveFullOrderMatrixSample` 的实验选项允许保留当前频率各入射场，在最后一列通过残差检查后，按实际激励与接收归一化计算导数，随后释放场。导数沿现有列优先顺序输出。未请求导数时走既有流程，支持域内的临近截止点可仅采样 S 并记录原因。试验用截止保护带为每个相关模态距截止频率至少 `1%` 的截止频率，作为启用导数的保守初值。实验入口显式拒绝超出首版支持的模型或变换并说明原因。 [采样器](../../../src/sweep/FullOrderPortSampler.cpp) · [S 参数提取](../../../src/post/ResultExtractor.cpp)

记 \(AX=B\)、\(S=CX-I\)、\(C=HB^{\mathsf T}\)，\(H\) 按各端口的实际入射系数和接收功率归一化独立计算。利用 \(A^{\mathsf T}=A\)，对 Hz 求导得到

\[
S'_f=C'_fX+H X^{\mathsf T}(B'_f-A'_fX),\qquad
A'_f=-2k_0 k'_0 M+\sum_p\gamma'_p u_pu_p^{\mathsf T}.
\]

\(u_p\) 是端口模态权重，\(\gamma_p\) 是装配用边界系数。转置按复对称离散系统定义，计算中不取共轭。\(B'_f\) 和 \(C'_f\) 均包含功率归一化导数。核对每个频点的分解和回代计数，启用导数前后分别应是一次数值分解和 \(p\) 次回代。来源为 [互易有限元灵敏度](https://ursi.org/proceedings/procGA05/pdf/DB2.1%280622%29.pdf)。

- [ ] 增加试验诊断 `--vf-diagnostic derivative|reference --vf-diagnostic-hz <逗号分隔的Hz列表>`。复用已校验的当前工程、全波采样器和端口模式。`derivative` 在每个中心频点输出原生完整 S、解析导数和 \(h=20,10,5\) MHz 的中心差分，中心点之外的求解只取 S。`reference` 仅在所列频率采集供盲验的原生完整 S。拒绝重复或越界的频点，也拒绝进入截止保护区的差分。输出到独立目录，列出全部实际求解频率、端口映射、原始复数结果、残差、计数和耗时。
- [ ] 先跑现有 9–10 GHz 两端口矩形波导 `9.5 GHz`，再跑 RefinedB `90.5`、`95.0`、`99.5 GHz`。每个 RefinedB 中心点核对 16 个复数导数元素。用相邻差分步长生成两组 Richardson 值，并要求两组结果的差在对应导数容差的一半以内。比较量 \(D=(10^9\,\mathrm{Hz})S'_f\) 的逐元素误差门槛为 \(|D-D_{\mathrm{ref}}|\le 2\times10^{-6}+10^{-4}|D_{\mathrm{ref}}|\)，该门槛属于斜率原型验证。参考值未稳定时标记为未判定，调查残差或步长。通过并证明额外分解与回代为零后进入第 2 阶段。

## 2. 将斜率用于同一个 VF 拟合器

- [ ] 在 `VectorFitting` 为现有 `fitVector` 增加可选斜率输入，按训练频率对应，可空的每项和 `SParameterMatrixPoint::values` 同维。无斜率时回归现有数值路径。对每个有斜率的频点，在极点迁移的实化 QR 系统中加入乘积法则的导数行，固定极点后同时用原值和导数行求残量。首轮只使用一阶导数。 [当前拟合器](../../../src/sweep/vf/VectorFitting.cpp) · [广义 VF](https://doi.org/10.1049/el:20057913) · [SobVF](https://arxiv.org/abs/1403.4655)

\[
N_f'=\sigma_f'S+\sigma S_f',\qquad
\frac{\mathrm d}{\mathrm df}\frac{1}{s-a_k}
=-\frac{j}{f_{\mathrm{scale}}(s-a_k)^2},\qquad s=j f/f_{\mathrm{scale}}.
\]

斜率行乘 \(\ell_f=(f_{\max}-f_{\min})/20\) 变成无量纲，RefinedB 中是 `0.5 GHz`。沿用原幅值通道缩放，比较拟合结果时沿用现有误差口径。既有完整秩检查继续用于原值和导数混合系统。首轮两组在同一极点阶数下使用相同初始频点，保留既有原值种子下限。

- [ ] 在 `tests/vector_fitting_tests.cpp` 增加已知有理函数的解析斜率、部分训练点无斜率、重复和维度错误、Hz 单位与 GHz 尺度、秩不足以及无斜率回归。在 `VfSweep` 增加实验参数 `--vf-slope off|all`，默认 `off`，只和 `adaptive-probe` 组合。`all` 为所有合格的非盲全波点采斜率，控制点的 S 与斜率仅在控制点晋升为训练点时进入拟合，冻结后的盲测只采 S。初始种子、超差补点、控制检查、预算和最大频率间隔沿用既有路径。显式启用斜率试验参数时，保存冻结模型的 `vf_model.json`，含 `frequency_scale_hz`、极点、直通项、极点优先残量和矩阵端口顺序。独立复算在 101 个已发布频率与 C++ 输出核对，再用同一冻结模型在外部盲测频率求值。
- [ ] 先复用 [现有 9–10 GHz 六极点窄陷波夹具](2026-11-29-vf-adaptive-probe-plan.md)。增加解析斜率，比较 `off` 与 `all` 对 9.41375 GHz 陷波中心及两侧的独立验证。沿用原测试的 80 MHz 最大间隔、24 点预算及 \(|S_{21}(f_{\mathrm{notch}})|\le10^{-4}\) 要求。RefinedB 首轮再对比 `off` 与 `all`。如果斜率未造成秩稳定性或漏峰问题，并在至少一个案例体现精度提升或少做全波分解，才进入第 3 阶段。

## 3. 有证据后实现按增量成本选择

- [ ] 在同一个试验参数中增加 `--vf-slope cost`。种子阶段使用第 2 阶段 `all` 方案获得初始模型与计时样本。在全波采样器释放当前各列场之前，用现有控制点比较函数核对刚采得的 S。若该点按当前模型超差且可以晋升，把它的 S 原值加入评分用的临时训练集，让采样器按评分决定是否生成斜率。实际晋升时提交原值和已生成的斜率。比较的下一个新频率使用现有探点器根据同一训练状态给出的候选。刚采得的控制点达标时可释放场，后续若因新拟合而晋升，可以只用原值。最大间隔超限、必须完成控制检查或斜率资格不满足时，走既有补点和检查流程。全波频率设硬预算，另行统计斜率次数。每个频点至多取得一份斜率，已释放的场不重求。
- [ ] 使用当前极点固定时的实化残量基，累加现有值与斜率观测的正规矩阵 \(M=J^{\mathsf T}J+\lambda I\)。按列缩放后使用 \(\lambda=10^{-8}\max(1,\operatorname{tr}(J^{\mathsf T}J)/d)\)，其中 \(d\) 是列数。对 `当前频率斜率` 与 `下一频率原值` 分别拼出两行 \(H_a\)。用同一 101 点评分网格上的平均预测方差代理 \(V=\operatorname{mean}_f\operatorname{tr}(G_fM^{-1}G_f^{\mathsf T})\)，比较每秒下降量 \([V(M)-V(M+H_a^{\mathsf T}H_a)]/\widehat T_a\)。用一次小型 Cholesky 分解和秩二更新求分数。评分只影响取点，VF 参数仍由原有 QR 路径求出。\(\widehat T_a\) 用同运行最近至多三次对应操作的中位数，斜率耗时含导数额外准备、相关场处理和投影，新点耗时含装配、分解和各路回代。记录为评分暂存场和实际评分的额外开销。没有可用计时、矩阵分解失败、分数无效或打平时，选择新点。记录两项分数、成本、实际选择和原因。
- [ ] 验证固定极点下的非负预测方差下降、两种选择均可出现、保护优先、预算及盲测隔离。该分数衡量现有极点模型上的局部变化，窄带共振和真实误差由独立盲测及解析夹具检验。成本意识与导数选择已有 [Miller 1996，§4](https://www.academia.edu/33143979/Adaptive_Sampling_MINIMIZING_THE_NUMBER_OF_FREQUENCY_SAMPLES_NEEDED_TO_REPRESENT_A_TRANSFER_FUNCTION_USING_ADAPTIVE_SAMPLING) 的明确先例。论文能否主张本项目这一具体策略的增益，取决于和 `all` 的实测比较。

## 4. 复测与保留条件

| 项目 | 固定设置 |
| --- | --- |
| RefinedB | 406,035 四面体、四路单位入射、原始模态参考面、90–100 GHz、101 输出点、22 极点、60 次极点迭代上限。沿用历史 AEDT、网格和配对清单，重核 SHA-256。 |
| 取点及硬预算 | 16 个均匀种子、最大间隔 1 GHz、最多 30 个不同全波频率，含 6 个冻结盲测频率。若首轮接近，再追加 13 种子试验，三个方案用同样的种子与参数。 |
| 精度 | 冻结后用同一组内部盲测及额外 12 个外部同网格 Direct 点验收。外部点预登记在每个等宽子带的 `sqrt(2)-1` 相对位置。若距任一实际采样频率小于 1 Hz，依次用预登记的 `sqrt(3)-1`、`sqrt(2)/2` 替补。确认所有模型已冻结、频率无碰撞后，由 `reference` 诊断一次生成，全方案共用。默认 `atol=1e-4`、`rtol=1e-2`，所有盲测复数元素需满足 \(\lvert S_{\rm fit}-S_{\rm Direct}\rvert\le\mathrm{atol}+\mathrm{rtol}\lvert S_{\rm Direct}\rvert\)。同时报告现有逐通道相对误差和矩阵 Frobenius 相对误差。 |
| 计时 | 同一二进制、四线程 PARDISO 内存内、关闭场文件。每组独立进程，最终比较各交替运行 3 次，报总耗时中位数和范围。内部盲测计入总耗时，公共外部 Direct 和诊断差分单列。记录实际全波频点、分解、回代、斜率数、评分与拟合开销、离线及在线耗时、峰值工作集。 |
| 外部对照 | 用现有 `compare_s_matrix.py` 与 RefinedB 保存的 HFSS 快扫按相同频点比较幅值。沿用原误差口径，HFSS 结果仅用于最终外部对照，不用于拟合或决定停止。 |

- [ ] 预定研究判据。三个方案按同一精度标准验收。`all` 对 `off` 的主要效率目标为少做至少 2 次全波分解、端到端中位耗时至少降低 10%、峰值工作集增加不超过 5%。若分解下降而总耗时未达目标，分开汇报算法和工程成本。`cost` 要在相同精度下比 `all` 再节省至少 5% 总耗时，且差距超过实测波动，才保留为论文主方法。达不到时优先保留简单的 `all` 试验路线，或在缺乏收益时保留现有 VF。上述百分比是预注册的实验判据，本轮不改变发布默认。
- [ ] 每个阶段通过 oneMKL Release 对应 CTest，最后回归 Native Release、VF CLI、矩阵 CLI 和归档校验。新增斜率矩阵按 `frequency_hz,receive_port,incident_port,re_per_hz,im_per_hz` 输出，和 `vf_model.json` 一起在正常发布时绑定 SHA-256。性能计时关闭中心差分诊断。归档原始样本、诊断、计时、盲测偏差、版本、命令和输入输出哈希，更新工程参考与变更记录。

正式复测以历史 `run.json` 的输入参数为起点。以下为执行时的构建、窄测试和 CLI 指令，`$refinedBInputs` 取历史命令的 `--aedt`、`--mesh`、`--input-pairing` 三组实参。斜率参数及诊断参数是拟新增接口。

```powershell
cmake -S . -B tmp/vf-derivative-20261130/mkl -DBPFEM_USE_MKL=ON -DBPFEM_REQUIRE_MKL=ON
cmake --build tmp/vf-derivative-20261130/mkl --config Release
ctest --test-dir tmp/vf-derivative-20261130/mkl -C Release -R 'fastsweep_tests|vector_fitting_tests|vf_probe_sampling_tests' --output-on-failure
$env:MKL_NUM_THREADS = '4'
$env:OMP_NUM_THREADS = '4'
$solver = './tmp/vf-derivative-20261130/mkl/Release/bp_fem_solver.exe'
$fixed = @('--linear-solver','direct','--pardiso-mode','incore','--basis-order','0','--port-method','numerical','--wave-port-extra-modes','0','--s-output','matrix','--no-write-all-fields')
& $solver @refinedBInputs @fixed --sweep vf --vf-diagnostic derivative --vf-diagnostic-hz '90500000000,95000000000,99500000000' --out tmp/vf-derivative-20261130/refinedb/derivative-check
$vf = @('--sweep','vf','--sweep-points','101','--vf-sampling','adaptive-probe','--vf-poles','22','--vf-max-iters','60','--vf-seed-count','16','--vf-seed-layout','uniform','--vf-max-gap-hz','1e9','--vf-solve-budget','30','--vf-check-points','6')
& $solver @refinedBInputs @fixed @vf --vf-slope off --out tmp/vf-derivative-20261130/refinedb/off-run-1
& $solver @refinedBInputs @fixed @vf --vf-slope all --out tmp/vf-derivative-20261130/refinedb/all-run-1
```
