# VF 自适应探点修改方案

本文保留 2026-11-29 的试验设计。24 点是当时的探索目标，具体预算、求解次数与盲检结果见[探点实测](../../changes/2026-11-28-vector-fitting-sweep.md#自适应探点)。实现已分到[探点调度](../../../src/sweep/vf/VfAdaptiveProbe.cpp)、[候选选择](../../../src/sweep/vf/VfProbeSampling.cpp)和[拟合器](../../../src/sweep/vf/VectorFitting.cpp)。读现行配置和判停条件请查[VF 专题](../../algorithms/vector-fitting.md)与[CLI](../../cli-reference.md#vf)。

**目标**　在完整复数 S 矩阵逐通道达到同一误差容差的条件下，减少实际全阶频率数，并避免固定少数验证点触发过早停止。

**实现边界**　C++17 和 oneMKL。沿用共同极点 VF、现有单频全矩阵采样器、原生模态端口及矩阵输出。新的试验入口为 `--sweep vf --vf-sampling adaptive-probe`，现有 `fixed`、`adaptive` 用作回归对照。工作树基线为 `72318cb` 加本地已实现的 VF。

**实施分工**　选点和预算、VF 数值诊断、CLI 与发布分别交由各自负责人；测试组独立准备反例及复测。主 Agent 负责协调接口、归并共享文件和复核。实现阶段使用 test-driven-development 和 verification-before-completion，若出现数值偏差再用 systematic-debugging。

## 1. 基线和本轮目标

- IOStructure RefinedB 的现有 `adaptive` 为 22 极点，24 个初始训练点加 6 个验证点，共 30 次全阶数值分解、120 次端口回代，101 个完整 4×4 输出，实测 202.069 s。6 点通过后结束，另用 17 个全阶频率复验全部 272 个元素达标。 [运行证据](../../../tmp/vf-adaptive-20261129/refinedb/verified-summary.json)
- 同一批数据离线抽点中，14 个近似等距点通过原有 6 点，却在 17 点盲测有 4 个元素超差。15 个近似 Chebyshev–Lobatto 点、16 个近似等距点均通过两组检查。这是候选筛选证据，实际 CLI 将在精确节点重新求解。 [抽点记录](../../../tmp/vf-sampling-review-seeds/seed-replay.json)
- 首轮先验证 16 点等距，15 点 Chebyshev–Lobatto 作为备选。RefinedB 探索目标为总实算频率数 **24 点以内**，每个正式盲测元素满足默认容差。先允许与基线相同的 30 点预算以定位问题，再按实际核验记录判断是否达到 24 点目标。同网格、端口、101 点输出及四线程 PARDISO 复测总耗时。

## 2. 接口和预算

| 参数 | `adaptive-probe` 的含义 |
| --- | --- |
| `--vf-poles Q` | 主模型请求极点数。Q≥3 时辅助评分模型取 `Q-2`。Q≤2 时按覆盖策略选探点。 |
| `--vf-seed-count N` | 初始训练点数。必须显式给定，和 Q 独立。 |
| `--vf-seed-layout uniform\|chebyshev` | 固定带边，内部使用等距或 Chebyshev–Lobatto。仅指定试验布局，默认 `uniform`。 |
| `--vf-max-gap-hz G` | 所有已实算的非盲测频率之间，允许的最大间隔，单位 Hz。试验模式要求为正的有限值。 |
| `--vf-solve-budget B` | 不同全阶求解频率的硬上限，包括起始点、控制探点和最终盲测点。 |
| `--vf-check-points K` | 预留最终盲测频率数，至少 1，沿用默认 6。 |
| `--vf-atol`、`--vf-rtol` | 沿用默认 `1e-4`、`1e-2` 和原生端口面复数误差。 |

`adaptive-probe` 下显式给出 `--vf-samples` 报参数冲突。该参数用于既有模式。输入阶段要求 `N >= 2`、`B >= N + K`。频带和端口建好后，验证起始与预留点可表示、唯一、处于全传播范围。预留盲测点从频带的 K 个等宽区间各取内点，默认取距左端三分之一处。若与种子发生舍入或归一化坐标碰撞，该区间依次取三分之二、二分之一处，仍冲突则报配置错误。候选选择避开已锁定的盲测坐标。盲测只在模型冻结后执行。若该组结果用于下一轮调参，正式对照另预留一组未进入调参的频率。

主模型使用当前 QR 消元后投影矩阵的行数条件确定最低可拟合点数 $N_{min}$。对 $n$ 个训练频率和 $C$ 个矩阵元素，要求 $2n>Q+1$ 且 $C(2n-Q-1)\ge Q$。22 极点时，四端口的行数下限为 13 点，单端口为 23 点。若 `B - K < max(N, N_min)`，在第一次全阶求解前拒绝配置。行数不足时先从最宽训练间隔补点。

沿用现有列缩放及 SVD 阈值，记录实际采用的分母系统和最终残量系统的有效秩与列数。松弛分母含常数项，固定常数分支按其实际列数检查。数值秩不足时用可用预算补训练点，保持主模型的请求极点数，并报告实际极点数。实常量快捷路径单独记录。

## 3. 选点和停止

1. **登记实际全阶解。** 用现有 `solveFullOrderMatrixSample(ctx, frequencyHz)` 做全矩阵采样。按可重复的 Hz 网格标识写入缓存，禁止重复解同一频率。起始点直接进训练。控制探点先比对再决定角色。盲测值只交给最终验收。频率接近到无法可靠区分时，用候选中的下一个可表示频率。
2. **覆盖优先。** 几何覆盖用带边加上已求出的起始点、训练点和控制探点计算。最宽未采样间隔长度为 $d$ 且 $d>G$ 时，按 $\lceil d/G\rceil$ 份等分，优先取最靠近中点的内节点，等距取较低频率。避开预留盲测频率和不可区分的浮点坐标。覆盖满足后，按须补齐的控制探点类型选点。
3. **找局部误差峰。** 对同一训练集建立 Q 与较低阶模型，在每个可用区间按 9 个等距内点扫描，得分最高点的相邻区间再按 9 个内点扫描一次。按所有 $S_{ij}$ 的最大复数分歧归一化排序，分母取 `atol + rtol * max(abs(S_main), abs(S_aux))`，给排序加机器精度下限。辅助模型无法有效拟合时按最大间隔选点。若等分，以更宽区间、较低频率依次决胜。 [同样本多模型选点](https://backoffice.biblio.ugent.be/download/417252/448306)
4. **实算并复用。** 探点用未加入该点的主模型预测值与同网格 Direct 复数 S 比较。逐元素容差为 $|S_{VF}-S_{Direct}|\le atol+rtol|S_{Direct}|$。超差即将已求值加入训练并重新拟合，通过的探点保留在缓存。每次重拟合后复查所有未晋升探点，如有超差将最严重者晋升。零容差按精确相等判定，诊断保留零分母状态。 [探点失败后复用全阶样本](https://pmc.ncbi.nlm.nih.gov/articles/PMC8724177/)
5. **两级停止。** 先核对主模型有限性和有效秩、最大间隔及控制误差。至少保留两处未晋升且在当前模型下仍达标的探点，分别由覆盖选点和分歧选点产生。覆盖满足后若缺覆盖探点，仍先查最大间隔。辅助模型不可用时，查两个不同训练间隔。通过后冻结模型，再在预留的 K 个频率执行盲测。预算先耗尽时，冻结可有限求值的主模型、用剩余的预留额度执行盲测并照常输出完整矩阵。盲测失败不参与回改。盲测超差标 `unmet`，覆盖、秩或控制有缺口也分别记录并标记总判定未通过。若没有可有限求值的主模型，保留分阶段原始采样并报告失败。最大间隔约束的是采样密度，未知窄峰的误差证据仍限于实测频点。 [局部有理模型的漏检与补采案例](https://biblio.vub.ac.be/vubirfiles/109360318/final_Author_version_Dries.pdf)

采样预算按已执行的不同频率计数，补点循环最多使用 `B-K`。逐间隔记录至少还需的覆盖点数 $\sum_i \max(0,\lceil d_i/G\rceil-1)$，作为下限供诊断。覆盖测试包括两带边相距 10 GHz、8 个等距种子、G=1 GHz 的病例，断言只剩少量预算时记录 `coverage_incomplete`。另测单个 `2.8G` 间隔，避开坐标冲突时只增两个点即满足覆盖。

## 4. 实施顺序、依赖和验收

### A. 选点与循环

由选点负责人修改 `include/bpfem/sweep/VfSweep.hpp` 和 `src/sweep/VfSweep.cpp`，复用 `FullOrderPortSampler`。如确定性候选函数需要单测，则放在 `include/bpfem/sweep/VfProbeSampling.hpp` 与 `src/sweep/VfProbeSampling.cpp`，由集成负责人登记 CMake。算法负责人单独负责 `include/bpfem/fastsweep/VectorFitting.hpp` 和 `src/fastsweep/VectorFitting.cpp` 中的秩诊断。

- [ ] 先写矩阵夹具测试，固定频带、种子、预算和真值。覆盖首轮通过、探点超差晋升、重拟合后通过点转为超差、重复候选、秩不足及预算耗尽。
- [ ] 实现独立的采样状态与选择顺序。核对每个探点只消耗一次全阶额度，冻结后的盲测结果对选点和模型参数均无影响。
- [ ] 用 `vector_fitting_tests` 验证 22 极点四端口时 12 点不满足行数门槛、13 点满足行数门槛，以及通道相关造成的数值秩不足。以模拟采样器验收窄陷波、控制点全部转训、盲测失败只改验收状态、两次运行选点一致。再断言预算连合法主模型都装不下时，发出任何全阶采样前即拒绝。

### B. CLI、诊断和发布

集成负责人单独编辑 `Application.hpp/.cpp` 中的 CLI 配置、`SweepStrategyFactory.cpp`、`RunReport.hpp/.cpp` 及 `FastSweepDiagnostics.hpp/.cpp`。输出验证负责人更新 `scripts/run_output_identity.py`、`scripts/archive_run.py` 和相关回归。接口确认后，B 的解析与输出测试可与 A 并行，连通验证等待 A。

- [ ] 接入新入口，覆盖不合法预算、冲突参数、缺少 oneMKL、端口不支持、带宽浮点分辨率不足和原有模式的默认行为。
- [ ] 在 `diagnostics.json` 增加选点序列、原因、更新前最大误差、晋升次数、最大间隔、有效秩和预算用量。`fit_accuracy` 报告冻结后盲测的精度，`fit_assessment` 汇总盲测、覆盖、秩和控制探点的验收结果。复用 `fit_training_matrix.csv` 和 `fit_validation_matrix.csv`，有控制点时写 `fit_probe_matrix.csv`。晋升点可同时出现在训练表及控制点记录中，预算按频率去重。将新表绑定到 `run.json` 的 SHA-256，校验归档拒绝替换。
- [ ] 运行 `node scripts/vector_fitting_smoke.mjs --solver <oneMKL exe> --native-solver <Native exe> --out <新目录>`、`node scripts/s_matrix_smoke.mjs --solver <oneMKL exe> --out <新目录>` 和 `python -B scripts/s_matrix_io_smoke.py`。oneMKL 与 Native Release 都运行 `ctest --test-dir <build> -C Release --output-on-failure`。

### C. 独立复测

主 Agent 冻结配置和盲测频率。验证负责人跑正常 CLI、收齐原始样点和输出身份，主 Agent 独立复算指标。技术验收和外部对照用同一组端口映射与频率范围。

- [ ] 波导复现原有输出兼容和两种停止路径。窄带高 Q 夹具取 9–10 GHz、2×2 互易矩阵，$S_{11}=0.04$、$S_{22}=-0.03$，$S_{21}=S_{12}=0.9\prod B(s;w,g,a)$。其中 $s=jf/\mathrm{GHz}$，$B=(s^2+2ags+w^2)/(s^2+2gs+w^2)$，三组 $(w,g,a)$ 取 $(9.21,0.07,0.7)$、$(9.41375,0.006,0)$、$(9.73,0.10,0.85)$。6 极点、8 个等距种子、4 个预留盲测点，试验总实算预算 24。解析夹具用 2.5 MHz 候选格，验收另用避开整个候选格和种子及盲测坐标的 0.5 MHz 解析参考格，并加入陷波中心和两侧 3、6、12 MHz。按默认逐元素容差与陷波中心 $|S_{21}|\le10^{-4}$ 验收。预算达限而精度未达时，必须正确报告失败。解析参考格用于回归校验。
- [ ] RefinedB 在同一构建上复测。`adaptive` 基线用 `--vf-poles 22 --vf-samples 27 --vf-check-points 6 --vf-max-iters 60`，按历史配置产生 24 起始点。候选分别用 `--vf-seed-count 16 --vf-seed-layout uniform`、`--vf-seed-count 15 --vf-seed-layout chebyshev`，共同用 `--vf-poles 22 --vf-max-iters 60 --vf-max-gap-hz 1e9 --vf-solve-budget 30 --vf-check-points 6`。三组保留各阶段点数。1 GHz 是该对照的覆盖参数。窄带解析测试的覆盖参数取 80 MHz，并靠带偏移陷波确保盲验另能检出更窄的结构。
- [ ] 用同一份稀疏 Direct 复数 S 验收 RefinedB 基线与候选。六个共同盲测频率预先登记并核对与各组起始点及基线验证点互不重合。等宽分段左端三分之一布局用于候选运行并同步提供给基线的独立验收。记录公共复核的求解耗时及其归属。正式报告按快扫对快扫口径，用 `python -B scripts/compare_s_matrix.py --solver-run <运行目录> --hfss <RefinedB 保存快扫 S4P> --port-map 1,2,3,4 --out <新目录>` 复核外部幅值。汇报最差归一化误差及其频率、收发通道、超差数、Frobenius 相对误差、全阶次数、回代数、峰值工作集、离线/在线/总时间。历史 WCAWE、MGAWE、HFSS 作为已注明口径的参考。
- [ ] 验收按**同一盲测精度**比较实际全阶次数和总时间。若候选放宽容差、错过窄峰或用更多全阶频率才通过，保留试验说明和既有策略供使用。确认精度和效率收益后再评估新默认。

使用说明更新到 [工程参考](../../engineering-reference.md#vf)，实测归入 [VF 变更记录](../../changes/2026-11-28-vector-fitting-sweep.md)。本方案的试验数、采集规则和范围在进入实现时作为验收契约。
