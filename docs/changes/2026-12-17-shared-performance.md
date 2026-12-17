# 跨算法 C++ 实现优化与配对复核

2026-12-17。以[前一轮 S6](2026-12-16-wcawe-performance.md) 为基准，比较共享计算路径的实现开销。各阶段均为 `4f912c8` 上的未提交工作树，版本以本机源码清单和 Release 程序 SHA-256 区分。保留算法默认值、端口与频率设置、投影约定和原有残差报告规则。

| 版本 | 源码 SHA-256 | 程序 SHA-256 |
|---|---|---|
| S6 | `c69a25b10ea29e3c13b3acc230a28a37d5d46361d80a1cfb2aed96015bd05f13` | `a44191fa91765a3b988afa8c027bb16d2ab0224ad9fc52a5b765ee591bb15d52` |
| M1 | `d29deeac2b5b5c554e4087d86b97c32932d2ecba0416d6c6a423cbae25256d00` | `d0905e9bce35a37856053b382ab5e4816bbde6e1537618cfd85d91a4b9c0fcec` |
| fin | `b01a4688a494b3c9f7f09cc7fc8eaa20246504f8ac928963828adc3d120f7ebc` | `712d6100196c9a02daac8355d1f13713bd8615e40139f3320fca74fee1ea65bd` |
| fin 无 MKL 和 MUMPS | 同上 | `fda813874998bccda3767cc3b4d4952f2a7b8594a8ff90a06f85500573cadbd3` |

## S6 与最终版的波导对照

在 `wg_bp_filter.aedt` 的同一 48710 四面体网格上，采用零阶基、双端口数值单模、40–43 GHz、PARDISO 内存内、MKL 与 OMP 各 4 线程。每条路径串行启动独立求解进程，轮换两个版本的先后顺序，各运行 3 次。共 48 次，原始记录在 `tmp/perf17/o1`–`o3`、`n1`–`n3`，汇总见 `wave-audit.json`。首轮 MGAWE 和 ALPS block 之间还运行了一对 Taylor 矩阵算例，因保留维数不同单独复核。

时间和进程峰值工作集各取三次中位数，采用[原有计时边界](2026-12-16-wcawe-performance.md)。时间变化以 S6 为分母。首列输出 S11、S21，矩阵输出四通道。各行只在同一路径的两个版本间比较。

| 路径 | 输出点数 | S6 / s | fin / s | 总时间变化 | S6 → fin 峰值 / MiB | 最大复数 S 差 |
|---|---:|---:|---:|---:|---:|---:|
| MGAWE paper 3×12 首列 | 21 | 6.170 | 5.402 | −12.46% | 307.87 → 307.61 | 1.596e−12 |
| ALPS block 首列 | 21 | 3.535 | 3.435 | −2.84% | 295.73 → 296.03 | 8.268e−13 |
| ALPS projected 首列 | 21 | 3.210 | 3.150 | −1.87% | 309.05 → 306.11 | 8.190e−13 |
| ALPS Padé 首列 | 21 | 4.021 | 3.962 | −1.46% | 322.04 → 321.12 | 2.416e−14 |
| Direct 矩阵 | 7 | 3.348 | 3.231 | −3.50% | 254.55 → 254.70 | 0 |
| Direct 首列 | 7 | 3.603 | 3.329 | −7.60% | 272.08 → 271.98 | 0 |
| WCAWE Q16 矩阵 | 21 | 4.423 | 4.319 | −2.36% | 285.89 → 286.25 | 8.915e−14 |
| VF 自适应探测矩阵 | 101 | 9.267 | 9.358 | +0.98% | 255.14 → 255.52 | 0 |

每行对两个版本做 3×3 交叉配对，核对网格、端口、分解和回代计数及模型诊断。全表最大复数差、逐频逐列功率和差、已有相对残差字段差分别为 1.596e−12、1.294e−12、5.589e−13，均低于 1e−9。绝对残差差值单列，最大 2.443e−9。没有残差样本的路径不作残差判定。

- MGAWE paper 正交化由 0.435 s 降至 0.102 s，投影由 0.477 s 降至 0.231 s。ALPS 三条路径和 WCAWE 的两版总时间范围有重叠，仅凭三次中位数无法认定稳定提速。
- VF 的逐频装配中位数从 1.516 s 降到 1.382 s，数值分解从 3.626 s 增至 3.701 s，回代从 2.709 s 增至 2.771 s，总时间略增。训练 18 点、留出验证 6 点、探测 4 点，探测与训练重叠 2 点，合计 26 个不同全阶频点、52 个 RHS。逐一核对三份 `fit_*_matrix.csv` 的频率、行列和复数，均未变化。

### Taylor 矩阵 MGAWE 的保留维数

双列固定 3×12，21 个频点，每次 3 次数值分解、72 个 RHS。首轮 S6 的 `o1` 保留 27/26 维，fin 的 `n1` 为 26/26 维，不计入等维计时。`rank.json` 在相同线程设置内两两核对 84 个复数和真实相对残差，结果如下。

| MKL/OMP 线程 | 记录数 | 各列保留维数 | 最大复数 S 差 | 最大功率和差 | 最大真实相对残差差值 |
|---|---:|---|---:|---:|---:|
| 1 | 4 | 两版均为 27/26 | 1.463e−12 | 1.206e−12 | 3.192e−12 |
| 4 | 6 | 仅 S6 的 `o1` 为 27/26，其余 26/26 | 4.523e−12 | 6.546e−12 | 5.826e−11 |

所有列的真实相对残差均满足 1e−3。S6 同版同线程数也出现保留维数变化，未确定具体成因。初次核验混计了根目录的 21 个频点汇总和两列各 21 个样本，计数断言失败。修正核验脚本后用 `--audit-only` 分开核对三份诊断，重读原始结果，未重跑求解器。

### 显式 TFE-MGAWE 的跨算例核对

`modal-fields-audit.json` 使用 Stop 和 Ridge 各自的原网格，固定 paper 3×12、首列 S11 和 S21、PARDISO 内存内，MKL 与 OMP 各 4 线程。顺序为 `caseOld/Stop`、`caseNew/Stop`、`caseNew/Ridge`、`caseOld/Ridge`。每版每例仅运行一次，均为 3 次数值分解、36 个 RHS，真实相对残差均满足 1e−3。早期 `modal-audit.json` 未读取绝对残差，以下采用重新读取两种残差的结果。

| 算例 | 频点 / 保留维数 | S6 → fin 总时间 / s | S6 → fin 峰值 / MiB | 最大复数 S 差 | 最大真实相对残差差值 | 最大绝对残差差值 |
|---|---|---|---|---:|---:|---:|
| Stop | 61 / 19 | 14.758 → 15.352 | 833.14 → 833.74 | 9.484e−12 | 1.018e−13 | 1.538e−8 |
| Ridge | 21 / 35 | 73.347 → 67.890 | 3334.34 → 3334.71 | 1.346e−12 | 3.644e−14 | 5.467e−9 |

两例正交化均缩短，Stop 总时间增加 4.03%，Ridge 减少 7.44%。数值分解时间也分别从 3.991 s 增至 4.728 s、从 33.554 s 降至 31.767 s。单次观测不能分离各项贡献或推断一般性能。

## M1 共享复向量运算

核对 `tmp/perf16/s6-src` 和 `tmp/perf17/m1-src` 的 `snapshot.json`，各 270 个输入。WCAWE 的向量操作移至 [VectorOps](../../include/bpfem/fastsweep/detail/VectorOps.hpp)，供 [Galerkin 投影与重构](../../src/fastsweep/GalerkinReducedModel.cpp)、[矩基合并](../../src/sweep/mgawe/MgaweMoments.cpp)、[论文 MGAWE](../../src/sweep/mgawe/MgawePaper.cpp) 与[显式 TFE-MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp) 复用。启用 oneMKL 且向量长度在 4096 至 `MKL_INT` 上限之间时用 BLAS，其余使用标量实现。逐次正交仍用共轭内积，投影按原选项使用普通转置或共轭转置，场按原系数线性重构。[4097 维复向量测试](../../tests/fastsweep/MgawePaper.cpp)区分两种测试空间，并检查近相关方向保留与重复方向剔除。

### 双端口波导

`tmp/perf17/ref` 与 `m1run` 使用上述波导的 21 点网格，以下为 S6 与 M1 的工程核对，未并入最终性能统计。

| 路径 | 输出 | 最大复数 S 差 | 真实相对残差最大差 | 绝对残差最大差 |
|---|---|---:|---:|---:|
| MGAWE paper 3×12 | 首列 | 1.617e−12 | 2.783e−13 | 1.216e−9 |
| MGAWE Taylor 3×12 | 矩阵 | 4.506e−12 | 2.052e−12 | 9.009e−9 |
| WCAWE Q16 | 矩阵 | 3.599e−14 | 1.245e−13 | 5.285e−10 |
| ALPS block | 首列 | 8.280e−13 | 未评估 | 未评估 |
| ALPS projected | 首列 | 8.367e−13 | 未评估 | 未评估 |

三条 AWE 族路径的逐频真实相对残差均满足 1e−3 的报告阈值。原 `wg.py` 将全部残差字段差值合并后以 1e−9 判定，两个 MGAWE 配对因绝对残差差值超限而未通过。上表分列核对，保留原脚本结论。ALPS 两条路径没有相应逐频样本。后续驱动分别核对频点、零右端及近截止标志，`dr` 只取相对残差字段的最大差值，绝对残差另列。

### 小算例回归

M1 的 CTest 7/7。`repeat-m1.json` 中稀疏求解器测试 1、2、4 线程各 10 次均成功。`pairs-m1` 的 18 组波导回归共 2075 个 CSV 和残差数值与 S6 相同。`cli-m1` 的 8 条成功路径复数差均为 0，Ritz 在 6 个块步后按原规则拒绝，未计入成功求解。

同一 S6 程序的 `ref2` 与 `ref` 复测中，矩阵 MGAWE 的最大绝对残差差值为 2.140e−7，相对残差字段最大差为 4.112e−11，最大复数差为 3.244e−12。可见同版复测也有绝对残差波动，现有数据无法将其全部归因于向量操作变化。`ref2` 与编译重叠，不计入性能统计。

## 最终版的 ALPS、Direct 与 VF 变更

- [双侧 Lanczos–Padé](../../src/sweep/alps/LanczosPadeModel.cpp)复用候选向量和原递推工作区，保留重正交之前的递推差检查。[Padé 通道](../../src/sweep/alps/AlpsPade.cpp)按需准备种子并累计实际构基时间。[物理投影](../../src/sweep/alps/AlpsProjection.cpp)接管局部右基，检查增广维数后移去末分量，沿用共轭正交。[块 Lanczos](../../src/sweep/alps/BlockLanczos.cpp)复用 Ritz 工作区。未改变选基与收敛判据。
- [逐频 FEM 装配](../../src/fem/FEMAssembler.cpp)按单元局部位置预先标记有效自由度，保留积分索引和散射顺序。普通 Direct 与 VF 的[全阶采样](../../src/sweep/FullOrderPortSampler.cpp)共用此路径，VF 的拟合与采样策略不变。[Direct 双通道输出](../../src/sweep/direct/DirectSweep.cpp)每频仍执行提取与场回调，只在最后频点保存最终场。

本机 `tmp/perf17/` 轻量探针核对如下。分配和查找计数只描述探针工作量，不能折算进程峰值或整机提速。

| 证据 | 观测 |
|---|---|
| `alps/mem.cpp`、`red.log`、`green.log` | 5000 维复向量，统计一次全长向量大小至额外不足 128 字节的分配。Padé 分配 45→16，块模型 30→27，日志中维数和残差一致。 |
| `alps/qr.log` | 长度 4095、4096、5000 均保留 12 列，新旧正交基分量最大差 2.82e−17，最大正交误差 5.33e−15。 |
| `kernel/red2/check.log`、`kernel/green2/check.log` | 波导夹具中零阶每次装配约束查询 4616→1296，一阶 38552→4320。Direct 开始第二频点时保留的上频场向量长度 361→0。 |

### 最终版回归

双后端 `build` 与无 MKL、MUMPS 的 `native` 各通过 7/7 项 CTest。`repeat-fin.json` 记录稀疏求解器 1、2、4 线程各 10 次成功。`pairs-fin` 的 18 组 2075 项数值与 S6 相同。`cli-fin` 仍为 8 条成功路径零差、Ritz 按原规则拒绝。`gc-fin` 在四端口 Q6 夹具上核对 PARDISO 和 MUMPS 的 1、2、4 列回代，合并结果相对各自逐列基准的最大复数差为 2.036e−15，最大真实相对残差差值为 1.120e−14。

`smoke-final/results.json` 的 8 项检查全部通过，覆盖依赖扫描与正反例、S 矩阵输入输出、APM 绕序、S 矩阵求解、真实残差验收、VF 和端口装配。

## 复查入口

在仓库根运行。本机 `tmp/perf17/` 中的配对脚本依赖冻结程序和原始算例，重新运行须改用新标签。CTest 面向当前构建。`wg.py` 复跑使用更新后的分字段判据，M1 初次记录见 `m1run/*/audit.json`。

```powershell
ctest --test-dir tmp/perf17/build -C Release --output-on-failure --no-tests=error
ctest --test-dir tmp/perf17/native -C Release --output-on-failure --no-tests=error
python tmp/perf17/sweep-pairs.py recheck-m1 m1
python tmp/perf17/cli.py m1 recheck-m1
python tmp/perf17/wg.py m1 recheck-m1 mg matrix wc block projected
python tmp/perf17/sweep-pairs.py recheck-fin fin
python tmp/perf17/cli.py fin recheck-fin
python tmp/perf17/groupcheck.py fin recheck-fin
python -B tmp/perf17/check17.py recheck-wave o1,o2,o3 n1,n2,n3 mg block projected pade direct legacy wc vf
python -B tmp/perf17/check17.py recheck-modal caseOld caseNew Stop Ridge
python tmp/perf17/smokes.py build recheck-final native
```
