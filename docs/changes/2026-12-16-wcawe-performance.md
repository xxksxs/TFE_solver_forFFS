# WCAWE 分项计时、性能优化与配对验证

2026-12-16。本轮从 `main` 的 `4f912c8117eaa9cb19e7ed096737b92e1b69e832` 开始，目标是定位建基和求解成本并复核各项改动对复数 S 和残差的影响。数学约定见[公式复现](../optimization/awe-family/paper-reproduction.md)，线程背景见[并行与性能](../optimization/parallelism-and-performance.md)。

## 基准与判据

本机 `tmp/perf16/` 存放各阶段源码清单、构建和原始输出。旧程序为[上一轮](2026-12-16-architecture.md)的 `tmp/arch16/final/Release/bp_fem_solver.exe`。旧程序内嵌的提交号为 `445b8ea` 且工作树标为 dirty，已按 Git 文件内容核对 `tmp/arch16/final-src/snapshot.json` 中的 265 项与本轮起点一致（允许 CRLF 与 LF 差别）。版本以源码清单和程序摘要绑定，不凭提交号单独判断。

| 版本 | 源码 SHA-256 | 程序 SHA-256 |
|---|---|---|
| 旧程序 | `6544f4cff89c929d832e7565479e48940313c39f275a5ce0abd971b5f37c752a` | `cf0fffb9cfa1a43b0601c0b050de846e8c02f9aaeab3000032046a493e0861a6` |
| S1 计时 | `3fe31dcfe66582c245055b2770e143a091cfbc0b4c0d764faa4e7073a583888f` | `b9e503a19a0ab6eda67cc084584c1a55fbc0245f1a8e9b1b27cc96076e0620fa` |
| S2 端口 | `ce3d1b09c7a8a7d0757847b1a0252db8a92b60f4586ecabd56d6aae2c78e6e09` | `4fbfff7325b3a5330449470d8fb596884a1e436ad6a85c15345056a78774f2ae` |
| S3c 同阶回代 | `b90722dd31623cda409b3da1b79e731bdd02003794009eb587bb8fe2c242ca1a` | `1809e239bc60b989408ee1fedc2c0193ab8c43c368722557b4c492a9a8732a81` |
| S4 向量运算 | `48c355a9b41e6f0c3192e009d405a948ac2be17f7bf054a2a8dc1cff6e5c8b34` | `7b621c440e08197b23c45f018c09e378b5261e10ffcf994af243a26c08d29923` |
| S6 稀疏矩阵乘 | `c69a25b10ea29e3c13b3acc230a28a37d5d46361d80a1cfb2aed96015bd05f13` | `a44191fa91765a3b988afa8c027bb16d2ab0224ad9fc52a5b765ee591bb15d52` |
| S6 native | `c69a25b10ea29e3c13b3acc230a28a37d5d46361d80a1cfb2aed96015bd05f13` | `e05d69b4144a1a2b92873ddc82c42db6a0c50a484dffc8712619d650f4919a3a` |

主算例为 IOStructure，406035 个四面体，零阶棱元，四个数值单模端口，90–100 GHz 等距 101 点，95 GHz 展开，WCAWE Q16，四列单位入射，完整 4×4 输出，关闭逐频写场。S1、S2 用 x64 Release、PARDISO 内存内、MKL 与 OMP 各 4 线程，关闭动态调节。输入、命令和线程取自 `launch.json` 与 `run.json`。每次核对 AEDT、网格、配对文件和端口映射摘要，校验输出摘要、各列保留 16 阶、停止原因及 1–16 阶诊断的完整性和有限性。

- **复数输出**按频点、接收行、入射列对齐 `s_matrix.csv` 的 1616 个复数。相对 `tmp/arch16/after/IO0` 的最大复数绝对差须不超过 1e−9。该目录只提供同离散版本对照，未用作本轮计时样本。另记录各频各列功率和与 1 的最大绝对差。
- **真实残差**单独加 `--report-true-residual 1e-3`，读取四份 `incident_*/diagnostics.json` 的全部 404 个样本。旧版 `reftrue/IOTrue` 的最大真实相对残差为 7.40104e−4（第 1 列，100 GHz），各列均为 `met`。配对时另检查新旧样本最大绝对差不超过 1e−9。常规计时组为 `not_evaluated`，空残差集合的汇总差值 0 无验收意义。
- **时间与内存**以 `total_elapsed_s` 和 `peak_memory_mb` 为准。成功路径从参数解析前到 `writeResults` 末尾取样，峰值为进程工作集 MiB，不含随后关闭日志、写最终 JSON 与发布目录。外部进程耗时、CPU 秒数、阶段之和与上述口径分开。诊断组只核验残差，不并入常规计时。

## 01 分项计时

[runSimulation](../../src/app/SimulationRunner.cpp) 在调用线程设置 [ProfileScope](../../include/bpfem/core/RunProfile.hpp)。`StageTimer` 以单调时钟记录进入至离开的经过时间，包括异常离开。并行积分从派发到收齐计一次，不累加各工作线程的 CPU 时间。[writeProfile](../../src/core/RunReportJson.cpp) 向 `run.json` 与 `timing.json` 写同一 `profile`。阶段对象的 `calls` 和 `elapsed_s` 跨调用和入射列累计，未观测阶段为 `null`。新增字段保留既有总时、阶段和离线／在线口径。

| 字段 | 边界及重叠关系 |
|---|---|
| `project_import`、`mesh_import`、`edge_topology`、`port_eigensolve` | 分别记录工程解析、网格读取、拓扑构建与端口广义特征求解。最后一项只覆盖特征求解入口。 |
| `affine_assembly`、`frequency_assembly`、`modal_element_assembly`、`modal_matrix` | 区分无损仿射装配、普通逐频装配、显式模态单元变换与显式频变矩阵。首次准备单元缓存的装配可包含 `element_integration`。 |
| `wcawe_taylor`、`wcawe_corrected_rhs`、`wcawe_triangular_action` | 分别记录端口 Taylor 系列、校正右端构造和后者内部的小型上三角块运算。块运算调用数与全阶分解回代次数分开。 |
| `linear_residual`、`wcawe_recurrence_residual` | 前者核验线性求解，后者检查递推，可复用前者的矩阵乘积。二者均不能代替输出频点处的真实残差。 |
| `wcawe_sample_residual`、`sparse_multiply` | 前者记录逐频残差评估，不含场重构。后者统计稀疏矩阵乘，可与线性残差、右端构造、投影及诊断重叠。 |
| `wcawe_mgs_candidate_copy_bytes` | 只计改进 Gram–Schmidt（MGS）从候选向量复制到工作向量的累计字节。不能用它估计峰值内存或总访存量。 |

分项时间不可彼此直接相加，也不能再加到阶段、离线、在线或总时间上。矩阵模式的离线时间包含共用工作和各列建基，在线时间累计所求各列。仅供残差诊断的场重构和残差计算排除在在线时间外。

## 02 高阶端口校正

[WcawePortCorrection](../../src/sweep/wcawe/WcawePortCorrection.hpp) 预建端口自由度并集和映射，在[校正右端](../../src/sweep/wcawe/PolynomialWcaweRecurrence.cpp)中复用紧凑缓冲。首阶基仍从完整展开点右端开始。后续激励系数只在端口支撑上组装，同一端口重复编号沿用稠密提升的末次权重。矩阵作用仍按全部原耦合项和既有顺序累加，不合并重复权重。不同端口先累加再缩放。

对二阶及以上矩阵系数，仅当该阶体项 `lambda[m]` 为零时在端口自由度上组合基向量。非零质量项和一阶算子保留全空间作用，通用多项式模型仍可使用原接口。此处的高阶指 Taylor 系数阶数，不增加波端口模态。展开点、校正公式、双遍正交、投影及停止规则不变。[递推测试](../../tests/fastsweep/WcaweRecurrence.cpp) 覆盖重叠端口、重复自由度、非零质量项、重复调用和非有限系数。

## S1 与 S2 的正反序核对

每个标签对应一次独立求解。时间单位为秒。校正右端取自 `profile.wcawe_corrected_rhs.elapsed_s`，回代取自 `factorized_rhs_solve_s`。每次 1 次数值分解，64 个全阶右端、64 次回代调用。四次均验证 4 次 Taylor 构造、64 次校正右端、900 次上三角块运算、64 次递推残差、308 次稀疏矩阵乘和 517087232 字节 MGS 候选复制。

| 目录 | 版本 | 校正右端 | 回代 | 离线 | 在线 | 总时间 | 峰值 / MiB | 最大复数差 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `time01/IO` | S1 | 8.293 | 25.703 | 61.685 | 0.09319 | 66.866 | 2902.95 | 6.000e−13 |
| `time02/IO` | S2 | 5.814 | 34.001 | 68.295 | 0.09578 | 72.038 | 2904.31 | 5.754e−13 |
| `rev02/IO` | S2 | 5.822 | 36.942 | 73.454 | 0.14426 | 76.207 | 2901.97 | 1.172e−12 |
| `rev01/IO` | S1 | 11.916 | 37.520 | 82.354 | 0.11859 | 86.112 | 2902.02 | 5.415e−13 |

两组 S2 的校正右端时间均较短。正序中 S2 总时间较长，反序中较短，回代时间也有明显波动。数据支持局部开销下降，暂不能据此认定整机提速。四次各频各列的最大功率和偏差均约 6.78543e−4。

另核对 `pairs-s2/audit.json` 对应的单模波导 5 频点回归。GAWE、MGAWE、WCAWE 共 18 组，PARDISO、OMP 与 MKL 各 1 线程，2075 个 CSV 和残差字段的最大绝对差为 0。

## 03 多端口同阶批量回代

[矩阵入口](../../src/sweep/wcawe/WcaweMatrix.cpp)按入射列分组。[离线递推](../../src/sweep/wcawe/WcaweOffline.cpp)对同一展开点、同一阶仍活跃的列合并回代，独立维护各列的基、上三角因子和终止状态。仅剩 3 列时拆成 2+1。[求解会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)对每个解计算原矩阵乘积与线性残差，逐列检查收敛，并向递推返回乘积。各列投影、在线输出和场回调仍按入射顺序执行。全局计数每次共享调用只记一次，列诊断记参与次数。

- S3c 的 `BPFEM_WCAWE_BATCH_WIDTH` 仅接受 `2` 或 `4` 请求合并，默认和其他值为 1。独立矩校验、单列入口或后端不支持时逐列处理。[分组预算](../../src/sweep/wcawe/WcaweExpansion.hpp)按每个额外入射列 `N × (q + 7) + 2q²` 个双精度复数估算，N 为未知量数，q 为请求阶数。预算 640 MiB，可从 4 缩至 2 或 1。估算不含共享矩阵、求解器因子及后端工作区，不能当作进程内存上限。
- [PARDISO](../../src/linalg/MklPardisoSolver.cpp) 的受检批量入口仅用于 Win64 ILP64、oneMKL 版本 API 三元组 `2025/0/3`、已完成内存内分解、维数大于 8、PARDISO 域线程数为 1、2 或 4 且不超过矩阵维数、`iparm_[7] == 2` 的组合。批量保持该改进设置。[MUMPS](../../src/linalg/MumpsBackend.cpp) 检查分解会话的 ICNTL(10)、ICNTL(11) 均为 0。普通 [Direct 的批量规则](../architecture/solver-selection.md#direct-的多右端项)保持不变。

### 小系统故障与保护

旧程序和早期重建版本的 `sparse_solver_tests` 在 2 线程首次运行均以 `0xc0000374` 退出，见 `repeat-old.json`、`repeat-clean03.json`。`kernel/repeat.cpp` 模式 23 只做 PARDISO 分解和释放，不发起回代。`kernel/dense.txt` 中维数 7、8 的复对称样本在 2、4 线程均复现，维数 9 同组正常。可将故障范围缩小到该运行环境下的小系统处理，未定位库内部的破坏位置。

S3c 对维数不超过 8 的 PARDISO 分析、分解、回代及释放使用局部单线程保护，离开时恢复调用线程原值。未更改进程默认线程数。[小系统测试](../../tests/sparse_solver_tests.cpp)覆盖维数 1、2、4、8、9。`repeat-s3c.json` 中 1、2、4 线程各重复 10 次，30 次退出码均为 0。S3c 的 CTest 7/7，分项计时测试 3/3，`pairs-s3c` 的 18 组 2075 个数值与旧程序一致。

### 四端口小算例

`gc-s3c/comparison.json` 使用四端口夹具，9–10 GHz 共 5 点，Q6，MKL 与 OMP 各 4 线程，逐频输出第 3 入射列的场。每行与同后端宽度 1 的结果比较。每次 1 次数值分解、24 个 RHS。每个后端的宽度 1 均调用 24 次。

| 后端 | 实际宽度 | 回代调用 | 80 个复数 S 最大差 | 20 个真实相对残差最大差 |
|---|---:|---:|---:|---:|
| PARDISO | 2 | 12 | 1.478e−15 | 1.824e−15 |
| PARDISO | 4 | 6 | 1.478e−15 | 1.824e−15 |
| MUMPS | 2 | 12 | 1.821e−15 | 1.120e−14 |
| MUMPS | 4 | 6 | 2.036e−15 | 4.334e−15 |

六次运行的真实相对残差最大为 3.177e−6，均满足本夹具 1e−4 的报告阈值。核实 30 份第 3 列 VTU 的频点、场文件路径及 E/H 实虚部分量均完整、有限。

### S3c 的 IOStructure 批宽对照

同一 S3c 程序按 1、2、4 的顺序在主算例各运行一次。只变更 `BPFEM_WCAWE_BATCH_WIDTH` 与输出目录，均为 1 次数值分解与 64 个 RHS。各阶段单位为秒。此表的复数差以本组 `bw1/IO` 为参照。

| 目录 | 最大批宽 | 回代调用 | 回代 | 离线 | 在线 | 总时间 | 峰值 / MiB | 最大复数差 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `bw1/IO` | 1 | 64 | 32.386 | 66.269 | 0.08870 | 69.517 | 2902.250 | 0 |
| `bw2/IO` | 2 | 32 | 36.284 | 66.815 | 0.09731 | 70.044 | 3067.484 | 7.319e−13 |
| `bw4/IO` | 4 | 16 | 25.018 | 59.665 | 0.12965 | 63.959 | 3420.855 | 7.319e−13 |

相对宽度 1，宽度 4 在这次运行中总时间少 5.558 s，峰值多 518.61 MiB。宽度 2 的调用数减半，总时间却略长。三次的最大递推残差与正交误差均低于 1e−10，未采集逐频真实残差。单轮结果无法说明稳定收益，默认保留宽度 1。

## 04 WCAWE 复向量运算

[WcaweVectorOps（现为共享 VectorOps）](../../include/bpfem/fastsweep/detail/VectorOps.hpp) 在启用 oneMKL、向量长度至少 4096 且能由 `MKL_INT` 表示时使用 BLAS。其他情况保留标量实现。[双遍 MGS](../../src/sweep/wcawe/WellConditionedBasisBuilder.cpp) 和 Gram 核验用共轭内积 Vᴴ（ZDOTC），每次正交更新和基关系重构用 ZAXPY。先完成当前向量更新再取下一个内积。[投影](../../src/sweep/wcawe/WcaweProjection.cpp)对展开点右端、展开点矩阵和质量矩阵使用普通转置 Vᵀ（ZDOTU），端口耦合仍按稀疏条目投影。

`timing/mgs04.cpp` 采用长度 9 和 8193 的复向量，检查近相关候选、重构、正交性、线性相关向量拒绝和非共轭投影。修改前 `mgs04_red.log` 数学检查已通过，但无上述 BLAS 调用。修改后 `mgs04_green.log` 与 `mgs04_green4.log` 各出现 9 次 ZDOTC、9 次 ZAXPY 和 1 次 ZDOTU，`mgs04_native.log` 无上述调用。四份日志均通过数学检查。探针支持核实执行分支，未用于估计整机耗时。

主算例 `time04/IO` 与 `bw1/IO` 各一次，均为实际宽度 1，最大复数差 8.858e−13。正交化时间从 3.973 s 降至 1.766 s，投影时间从 4.340 s 增至 4.781 s，总时间从 69.517 s 增至 70.621 s，峰值工作集从 2902.250 MiB 变为 2902.422 MiB。本次观测到正交化局部用时下降，未观察到投影或总时间的改善。

另在 `true4wide/IOTrue` 以 S4 宽度 4 进行真实残差核验，1 次数值分解、64 个 RHS、16 次回代调用。四列 404 个真实相对残差的最大值为 7.40104e−4，与 `reftrue/IOTrue` 逐项比较的最大差为 9.295e−14，同组 1616 个复数 S 与该残差参照的最大差为 1.535e−12。`audit.json` 中的复数差 7.630e−13 另以旧版常规组 `after/IO0` 为参照。此次 404 次残差评估共 30.872 s，未计入仅为残差所做的场重构。诊断组的总时间 93.346 s、峰值工作集 3420.969 MiB 单列保留。

## 05 后端参数筛选

本项仅在 `tmp/perf16/kernel/p5v1/` 临时重链接两份带参数控制与日志的后端源码。生产后端默认值保持不变。`run.json` 的源码摘要指向链接的 S4 基础构建，临时对象、源文件和编译参数以 `manifest.json` 为准。`probe_solver.exe` 的 SHA-256 为 `33a41588de91602699a8f3626dc1c002f8477f63fa9be65834b8616bf2b031a3`。

使用另一套双端口波导 `wg_bp_filter.aedt` 与绑定网格（48710 个四面体，66887 个未知量），零阶数值单模，40、41.5、43 GHz 三点，在 41.5 GHz 展开，完整 2×2 输出，批宽 2，MKL 与 OMP 各 4 线程，逐列报告真实残差。每次比对 12 个复数及 6 个残差。该模型和激励范围与四端口 IOStructure 分开统计。

### Q4 筛选

`wg-q4-b2` 含 7 个配置各 2 次。全部 14 次最大真实相对残差约 0.357，状态为 `unmet`，超过 1e−3 的报告阈值。下表仅用于筛选待复核的参数，列出两次中位数。每次 1 次数值分解、8 个 RHS、4 次回代调用。

| 标签 | 临时配置 | 总时间 / s | 峰值 / MiB |
|---|---|---:|---:|
| p0 | PARDISO 基准，`iparm_[24]=0`，分解阶段 `nrhs=1` | 2.533 | 282.838 |
| p2 | 仅改 `iparm_[24]=2` | 2.454 | 283.049 |
| pn | 仅改分解阶段 `nrhs=2` | 2.578 | 283.217 |
| m0 | MUMPS 基准，ICNTL(7)=7，实际排序码 4，ICNTL(27)=−32 | 3.267 | 256.363 |
| ma | ICNTL(7)=2，实际排序码 2 | 1.967 | 268.166 |
| md | ICNTL(7)=0，实际排序码 0 | 2.106 | 286.283 |
| mb | 仅改 ICNTL(27)=1，实际排序码 4 | 3.599 | 256.258 |

### Q16 复核

`wg-q16-b2` 仅对 MUMPS 的 m0 和 ma 各复跑一次，每次 1 次数值分解、32 个 RHS、16 次回代调用。最大真实相对残差均为 6.38e−6，状态为 `met`。ma 相对 m0 的最大复数差为 2.530e−14，最大真实相对残差差值为 1.251e−12。

| 标签 | 符号分析 / s | 数值分解 / s | 回代 / s | 总时间 / s | 峰值 / MiB |
|---|---:|---:|---:|---:|---:|
| m0 | 1.337 | 0.427 | 0.953 | 4.542 | 280.965 |
| ma | 0.077 | 0.443 | 0.832 | 3.117 | 292.773 |

时间差主要出现在符号分析。ma 的峰值工作集增加 11.81 MiB。该单次配对只覆盖此网格的三点结果，不能据此选择通用排序策略、判断全带残差或推断其他后端的收益。

## 06 复对称稀疏矩阵乘

[SparseMatrix::multiply](../../src/linalg/SparseMatrix.cpp) 在有序上三角 CSR 上缓存当前行输入和部分和，保留前序行已散射到该行的贡献。单独处理存在的对角，严格上三角两项一组读入，仍逐项依序相加，尾项单独处理，对称散射不取共轭。未使用并行散射。[测试](../../tests/sparse_solver_tests.cpp)覆盖缺对角、空行、动态与固定图中的零、别名、重新装配和消去误差敏感的累加顺序。

`kernel/spmv_probe.cpp` 在三种合成图上比较顺序参考循环、候选实现和实际矩阵乘。每次单线程预热一轮，轮换执行顺序测 11 轮，每次要求逐项等于顺序参考。按 `kernel/spmv_after.txt` 的三次独立记录先各取 11 轮中位数，再取三个中位数的中位数。下表为单次乘法耗时，不能外推整机收益。

| 行数 | 存储项数 | 列偏移范围上限 | 参考 / ms | S6 / ms | 缩短 |
|---:|---:|---:|---:|---:|---:|
| 65536 | 1037965 | 96 | 2.3591 | 1.6001 | 32.17% |
| 131072 | 1199786 | 65536 | 3.9617 | 3.5803 | 9.63% |
| 32768 | 1890256 | 4096 | 4.0481 | 3.6823 | 9.04% |

### S6 功能回归

- `repeat-s6.json` 中稀疏求解器测试 1、2、4 线程各 10 次，30 次退出码均为 0。`pairs-s6` 中 18 组波导回归共 2075 个 CSV 和残差字段与旧程序的最大差为 0。
- `gc-s6` 复用上述四端口 Q6 夹具，两后端的宽度 1、2、4 各运行一次。回代调用分别为 24、12、6 次，合并结果相对同后端宽度 1 的最大复数差为 2.036e−15，最大真实相对残差差值为 1.120e−14。六次均为 `met`，第 3 入射列的五个场文件均可读。
- `cli-s6` 中 15 组帮助和错误的退出码及去时间前缀输出一致。ALPS 的 Padé、块与投影模式、AWE、Direct、MUMPS Direct、MUMPS 模态 Direct 和 MUMPS WCAWE 共 8 条成功路径相对旧程序的最大复数差为 0。Ritz 在 6 个块步后 12 个候选均未达到阈值，两版按相同规则拒绝，未列入成功求解。

## 旧程序与 S6 的整机对照

在主算例以默认宽度 1 逐次启动独立进程，按 `ori1`、`opt1`、`opt2`、`ori2`、`ori3`、`opt3` 顺序运行。每次均为 PARDISO 内存内、MKL 与 OMP 各 4 线程，1 次符号分析、1 次数值分解、64 个 RHS、64 次回代调用。每列保留 16 阶。输出在各标签的 `IO/result_WCAWE_MATRIX/`。真实残差、跨算法复核、兼容构建和其他阶段数据均未计入此表。

| 版本 | 各次总时间 / s（按标签序号） | 中位总时间 / s | 离线中位 / s | 在线中位 / s | 峰值工作集中位 / MiB |
|---|---|---:|---:|---:|---:|
| 旧程序 ori | 61.648、65.384、71.478 | 65.384 | 61.97978 | 0.08538 | 2901.816 |
| S6 opt | 54.577、54.968、64.297 | 54.968 | 51.66019 | 0.09865 | 2902.496 |

总时间中位数缩短 10.416 s（15.93%），峰值工作集中位数增加 0.680 MiB（0.02%），基本持平。最初估计的优化目标为 45–50 s 和 2500–2700 MiB，本批均未达到。在线时间增加约 0.013 s。两版各三次存在波动，不据此断言其他机器或算例也有相同改善。

| 中位时间 / s | 符号分析 | 数值分解 | 回代 | 正交化 | 降阶投影 |
|---|---:|---:|---:|---:|---:|
| 旧程序 ori | 4.973 | 3.635 | 28.220 | 4.220 | 4.332 |
| S6 opt | 4.949 | 3.425 | 27.397 | 1.405 | 3.455 |

分项中位数分别计算。回代仍耗时最长。旧版没有分项 `profile`，无法直接从这六次运行拆出端口稀疏化和矩阵乘各自的整机贡献。默认组没有启用多列合并，未采用 05 的临时后端参数。

旧版 3 次与 S6 的 3 次组成 9 组交叉配对。每组核对 1616 个复数 S 与每频每列的功率和，最大复数绝对差为 1.398e−12，最大功率和差为 1.618e−12，均低于 1e−9。每版本自身各频各列功率和与 1 的最大偏差约 6.78543e−4。版本差异小只说明两版在本离散模型上结果相近，不能用它替代物理误差或残差验收。

### 真实残差与跨算法复核

`final-audit.json` 记录 9 组常规配对及下表前三次开启相同诊断的结果。S6 宽度 4 的补跑另存于 `tmp/perf16/finalwide/IOTrue/`。四次均核对 1616 个复数和四列 404 个残差，均满足 1e−3 的报告阈值。表中差值均以开启诊断的旧版 `reftrue/IOTrue` 为参照。

| 目录 | 版本与批宽 | 回代调用 | 最大真实相对残差 | 最大复数差 | 最大残差差值 |
|---|---|---:|---:|---:|---:|
| `reftrue/IOTrue` | 旧程序逐列 | 64 | 7.40104e−4 | 0 | 0 |
| `finaltrue/IOTrue` | S6 默认 1 | 64 | 7.40104e−4 | 1.482e−12 | 9.354e−14 |
| `true4wide/IOTrue` | S4 显式 4 | 16 | 7.40104e−4 | 1.535e−12 | 9.295e−14 |
| `finalwide/IOTrue` | S6 显式 4 | 16 | 7.40104e−4 | 1.535e−12 | 9.295e−14 |

`finalwide/IOTrue/same-mode.json` 逐项比较相同诊断设置下的结果。S6 宽度 4 与 S4 宽度 4 的复数 S、逐频逐列功率和与真实相对残差差值均为 0。与 S6 默认宽度 1 相比，三项最大绝对差分别为 2.241e−13、3.133e−13 和 6.472e−14。`finalwide/IOTrue/audit.json` 中的复数差 7.630e−13 以旧版常规组 `after/IO0` 为参照。S6 宽度 4 补跑仅验数值，1 次数值分解、64 个 RHS、16 次回代调用，未并入默认组计时。

`cross06` 另用显式 TFE、固定 MGAWE paper 3×12 和第一入射列复核共用稀疏矩阵乘。每例 3 次数值分解、36 个 RHS，逐频真实残差均满足 1e−3。分别以 `tmp/arch16/after/Stop0` 和 `Ridge0` 为参照。

| 算例 | 频点 | 保留维数 | S11、S21 最大复数差 | 最大真实相对残差 | 最大残差差值 |
|---|---:|---:|---:|---:|---:|
| Stop | 61 | 19 | 2.206e−12 | 7.795e−14 | 3.860e−14 |
| Ridge | 21 | 35 | 1.791e−12 | 1.659e−7 | 4.707e−14 |

上述 S6 诊断与跨算法复核期间另有兼容构建工作，只验数值，耗时和工作集均不参加性能比较。S6 启用 oneMKL 与 MUMPS 的 `build` 和同时关闭两者的 `native` 均为 Release，CTest 各 7/7。`smoke-final/results.json` 与同目录日志记录 8 项检查全部通过，含依赖扫描（175 个文件，0 处违规）、依赖正反例（2/2）、S 矩阵输入输出（12/12）、APM 绕序、S 矩阵求解、真实残差验收、VF 及端口装配。native 在 VF 检查中验证了缺少 oneMKL 时的报错。

## 复查入口

从仓库根运行。CTest、分项计时及重复测试面向当前双后端构建。其余命令使用本机实验目录中的脚本和冻结程序。复测需改用未占用的输出标签。`s2/Release` 只归档程序及依赖，不能直接作为 CTest 构建目录。

```powershell
python -B tests/run_profile_tests.py tmp/perf16/build/Release/bp_fem_solver.exe
ctest --test-dir tmp/perf16/build -C Release --output-on-failure --no-tests=error
ctest --test-dir tmp/perf16/native -C Release --output-on-failure --no-tests=error
python tmp/perf16/repeat.py recheck build 10 1 2 4
python tmp/perf16/sweep-pairs.py recheck-s2 s2
python tmp/perf16/pair.py recheck-s2 s2 IO
python tmp/perf16/sweep-pairs.py recheck-s3c s3c
python tmp/perf16/groupcheck.py s3c recheck-s3c
python -B tmp/perf16/compare.py bw1 bw2 bw4
python -B tmp/perf16/compare.py bw1 time04
python -B tmp/perf16/kcheck.py
python -B tmp/perf16/kernel/spmv_check.py tmp/perf16/kernel/spmv_after.txt
python tmp/perf16/sweep-pairs.py recheck-s6 s6
python tmp/perf16/groupcheck.py s6 recheck-s6
python tmp/perf16/cli.py s6 recheck-s6
python -B tmp/perf16/compare.py ori1,ori2,ori3 opt1,opt2,opt3
python tmp/perf16/pair.py recheck-true s6 IOTrue
python tmp/perf16/pair.py recheck-cross s6 Stop
python tmp/perf16/pair.py recheck-cross s6 Ridge
python tmp/perf16/smokes.py build recheck-final native
```

`compare.py` 以第一个标签为参照，全部 9 组交叉差值见已保存的 `tmp/perf16/final-audit.json`。`finalcheck.py` 为一次性生成脚本。保留原始清单和输出，复测时在新标签或独立目录生成新记录。若需恢复逐列回代，清除 `BPFEM_WCAWE_BATCH_WIDTH` 或设为 `1`。若需回退全部代码，使用已保存的旧程序或在独立目录重建对应源码并复核输入和程序身份。
