# BP-FEM 分批整改与验证

对应[整改清单](../superpowers/plans/2026-12-13-bpfem-refactoring.md)。本页区分原版复现、候选实现和独立复核。本批临时产物不纳入发行包。已转存的三份 RefinedB 运行记录可按[历史证据索引](../validation/historical-evidence.md)查找，其余本地证据仍按原工作区路径定位。后续问题分类见[已处理问题与回归入口](../engineering/repairs.md)。

## 01–02　基线

以 72318cb139f9d27e96d135f485a1092709ae8fde 上的实际本地文件为准。已对 306 个文件逐一复制和复核，包含未跟踪的代码、脚本和测试。参见[工作树](../../tmp/review-1213/status.txt)、[快照清单](../../tmp/review-1213/snapshot.json)和[参考输入](../../tmp/review-1213/base.json)。原版源码指纹为 `79ff7f37b848a98f63bc3b3d7e9536fa26eeead3f5eed52ab16b1bc8cc0ea49f`。

按清单附录 A，由快照目录独立配置 VS 18 2026、MSVC 19.51 x64 Release，设置 `/MP6 /EHsc`，禁用 MUMPS。最初 bm、bn 的 MSBuild /m:2 在构建检查阶段退出 1。新建 base-mkl 和 base-native，改用 /m:1 /nodeReuse:false 后成功。[oneMKL CTest](../../tmp/review-1213/base-mkl-ctest.log) 和 [Native CTest](../../tmp/review-1213/base-native-ctest.log) 均 6/6。均未复现稀疏测试访问冲突。使用快照内脚本执行 [CLI 和输出校验](../../tmp/review-1213/basechecks-results.txt)，矩阵 23 项、真实残差 26 项、VF 30 项、Python 11 项均通过。Native 的 VF 拒绝测试不代表执行了 VF 数值拟合。

按附录 B 复跑同一 RefinedB 406,035 网格、PARDISO 内存内 4 线程、4 个主模入射、90–100 GHz 共 101 点，逐项核验 1,616 个复数 S 参数的顺序、有限性、端口及哈希。每种仅运行一次，时间仅用于定位，不能作为优化收益。跨软件只比较与已保存 HFSS Modal Fast Sweep 的全矩阵幅值相对 Frobenius 偏差。历史组用于检查版本差异。

| 算法 | 分解 / RHS | 总耗时 s | 对 HFSS 幅值偏差 | 与历史批次最大复数绝对差 |
|---|---:|---:|---:|---:|
| WCAWE 95 GHz Q16 | 1 / 64 | 125.147 | 0.0924854% | 8.22e-13 以下 |
| MGAWE 3×12 | 3 / 144 | 184.381 | 0.0926184% | 1.04e-8 以下 |
| VF 22 极点，16 种子，6 盲点，斜率关闭 | 26 / 104 | 245.268 | 0.0926039% | 0 |

[本批核验记录](../../tmp/review-1213/ref0-audit.json)包含运行指纹、各项计时和峰值。各次 run.json 保存实际命令。后续同条件对照使用 ref0，不使用旧批次替代。

## 08　VF 盲点的独立复现

用原版 VfProbeSampling.cpp 和[合成探点测试](../../tmp/review-1213/vf-check.cpp)隔离选点过程。90–100 GHz、16 个等距种子、最大间隔 500 MHz、预算 45，1 个合成通道，覆盖检查故意触发控制点晋升。5 个盲点时共 37 次采样，5 次晋升，91、93、95、97、99 GHz 的最近训练点均仅相距 0.00018310546875 Hz。6 个盲点对照共 38 次，最近距离约 111.11 MHz。两次均在冻结后才访问盲测值。[事件与距离](../../tmp/review-1213/vf-check.log)。这是频率几乎重合的反例，没有证据表明正式六盲点算例发生相同问题。新策略需单独确认。

两种冲突处理只在临时副本中运行，合成通道在上述五个频率 ±1 MHz 内为 0.1，其余为 1，拟合回调固定返回 1。这里的“达标”仅涉及采样器流程，不反映真实求解器的 VF 拟合精度。

| 5 盲点方案 | 全阶采样次数 | 晋升次数 | 冻结前已观测最大间隔 | 盲测结果 |
|---|---:|---:|---:|---|
| 现行微移 | 37 | 5 | 约 333.33 MHz | 未达标 |
| [跳过冲突](../../tmp/review-1213/vf-skip.log) | 31 | 0 | 666.67 MHz | 未达标，候选耗尽 |
| [同区间改取三分点](../../tmp/review-1213/vf-third.log) | 37 | 0 | 444.44 MHz | 未达标，盲测发现控制点遗漏的窄变化 |

第三种保留了此例的覆盖和预算，最近训练点、控制点距盲点分别约 333.33 和 102.22 MHz。两种变体的六盲点对照均为 38 次采样、5 次晋升，均先冻结后盲测。三分点只验证这一构造，不能保证其他网格的最小距离。08 结项范围为复现和方案比较，生产策略保留原状。

## 03–07、09　优先缺陷和复核

[冻结源码清单](../../tmp/review-1213/p1-src.json)覆盖此批生产实现。之后另有脚本和测试探针调整。旧版测试基数按独立 PASS 行统计，真实残差脚本尾行的汇总路径不再重复计为测试。

| 项 | 旧实现的触发方式 | 交付和核验 |
|---|---|---|
| 03 | 普通两端口或四端口省略输出模式只生成首列 | Direct 受支持单模默认计算全矩阵。1、2、4 端口分别输出 1、4、16 项，每频点一次分解及 1、2、4 次 RHS。默认和显式矩阵逐项相同，旧路径夹具明确使用 legacy |
| 04 | 节点重复覆盖、坐标不全、缺点、重复顶点和退化单元可能静默通过 | NGMeshParser 和 FEMAssembler 共用 MeshValidation。保留背景剔除和 1e−24 体积下限。正常小单元和波导通过 |
| 05 | 选中另一 Setup 仍读第一组点数，9.5bogus 或 9.5mm 被解析为频率 | 按量纲解析。选定 9–10 GHz 的兼容限点测试取 4 点，显式单点 9.5 GHz。积分线、去嵌、错误单位、错误表达式均纳入检查 |
| 06 | 显式 Perfect E 失配仍能求解 | 拒绝缺面、端口同面、同一三角面多重冲突和不合法邻接。保留共边、内部 PEC 和介质交界面 |
| 07 | 未计算的诊断可能写 0，逐列功率不识别所有联合激励 | 维持列功率超限字段，未计算写 null。Direct 补计算。两列均为 (0.8, 0)ᵀ 的矩阵，列功率 0.64，最大奇异值平方 1.28。独立比较器沿用最大奇异值 |
| 09 | WCAWE 根诊断漏记正交化，矩阵场写入回调计入计算 | 同名量由同一累计值产生，分离矩阵场写入和报告型残差，保留选点残差成本。[22 次波导对照](../../tmp/review-1213/diag/p1diag/verification.json)核对 S 文件、场数量、列功率、逐列计时及总计时 |

独立配置 [Native](../../tmp/review-1213/p1native-ctest.log) 和 [oneMKL](../../tmp/review-1213/p1clean-ctest.log) 各 6/6。第一次增量 oneMKL 构建只通过 5/6，编译日志显示 WcaweSweep.obj 未重建，独立目录从冻结源码构建消除了不一致。[附录 A 四组脚本](../../tmp/review-1213/p1checks-results.txt)依次通过 32、26、30、12 项。额外执行 apm_winding 和 port_assembly，探针采用 input 构建修正后的 io_parser_tests，求解器用 p1-mkl。TFE 仿射测试显式关闭只适用于全阶的高次模端接，未修改生产约定。矩阵比较器和历史脚本区分完整矩阵与显式 legacy 目录。

补测 [oneMKL 加顺序 ZMUMPS](../../tmp/review-1213/p1-mumps-ctest.log)，6/6。该结果只覆盖 CTest，RefinedB 大网格对照使用 PARDISO。

## 10　应用入口分离

拆分 CommandLine、SimulationRunner 和 RunPublisher，将选项按职责分组，保留现有字段访问及报告键。各内部模块分别列出 CMake 源码清单，仍由 bp_fem_core 统一构建。通过 [7 组 CTest](../../tmp/review-1213/check10-ctest.log)。用 `python -B tmp/review-1213/equivalent.py check10 tmp/review-1213/input/Release/bp_fem_solver.exe baseline13_15` 对照 22 组运行，[69 个数值与场文件](../../tmp/review-1213/diag/check10/compare.json)逐字节相同。斜率事件表另按列核对，排除四个计时字段后事件、决策和评分一致。复用驱动时指定新目录，基线和候选的二进制指纹在各自 manifest.json 中。

## 2026-12-14　RefinedB 和模型生命周期复核

P1 冻结版本按附录 B 三组命令运行，使用 p1-mkl，结果在 ref1-*。原始 base-mkl 又独立重复 WCAWE 和 MGAWE（ref0b-*）。[本批审计](../../tmp/review-1213/ref1-audit.json)、[本批逐通道](../../tmp/review-1213/ref1-channels.json)、[原版重复逐通道](../../tmp/review-1213/ref0b-channels.json)均和同一 ref0 比较，每种配对 101×16 项。

| 方法 | P1 最大复数绝对差 | 原版自身重复最大差 | P1 对 HFSS 幅值相对 Frobenius 偏差 | 分解 / RHS | 端到端 s / 峰值 MiB |
|---|---:|---:|---:|---:|---:|
| WCAWE | 9.69e-13 | 1.06e-12 | 0.09248538% | 1 / 64 | 98.59 / 4040 |
| MGAWE | 7.06e-9 | 6.59e-8 | 0.09261841% | 3 / 144 | 231.80 / 4948 |
| VF | 0 | 未另跑 | 0.09260392% | 26 / 104 | 291.14 / 3269 |

WCAWE 四列维数 16，MGAWE 维数 30、31、30、31，与 ref0 一致。四列按求解次序累计的正交化时间分别为 9.0841516 和 18.1128253 秒，等于 timing、run 和根诊断值。WCAWE 在 97.4–97.9 GHz 的六个频点仍有逐列功率未超而最大奇异值超过 1 的现象。P1 的最大偏差都未超过这次原版自身重复的最大差；这两次运行不能估计误差分布。构建与实算有并行，三组耗时不作性能结论。

第 11 项由 SimulationModel 按对象依赖顺序持有模型，禁止复制移动，每次 run 从上下文构造当前策略。独立复跑 [7/7 CTest](../../tmp/review-1213/check11-ctest.log)，含同进程两种波导长度先后按 1、1.25、1 倍运行，Direct 与 WCAWE 中心频率复数全矩阵比较。[22 组等价检查](../../tmp/review-1213/diag/check11/compare.json)的 69 项字节检查、斜率事件和诊断键均通过。

## 12–14　有限元、端口和输出

- 12 把单元积分、约束和仿射装配分开，把端口特征问题、积分线和归一化分开。用 `mesh/p12/build.ps1` 链接本批 mkl/Release/bp_fem_core.lib，运行 `run.ps1 -Name audit12 -Run audit12` 后以 `check.py before audit12` 核对。[102 项逐字节一致](../../tmp/review-1213/mesh/p12/audit12-diff.log)。两种阶次、双入射、9/9.5/10 GHz 的比较覆盖 K、M、A、右端、约束、端口方向、截止、场及 S。第一轮混合工作树曾因 14 的失败用例只通过 6/7，后续以冻结版本验收。
- 13 AWE 和 ALPS 的端口投影交由 ResultExtractor 计算入射归一化和扣除。原有的主模选择、ALPS 任一端口截止时两通道均置零的约定不变。VF 已拟合结果不再经过此处。覆盖非单位功率和相位、方向反转、零传播和多模主索引。
- 14 将扫频文件操作移入 SweepOutput、VfOutput，分开 CSV、VTU 和场重构。空输出目录的 VF 诊断不再写入当前目录。额外审查发现旧接口的诊断文件打不开时仍可返回成功，[失败复现](../../tmp/review-1213/diag/base13_red14b-tests.log)后改为抛出异常。保留空目录内存计算。

以 p14-src 重新配置 p14-mkl，独立 [CTest 7/7](../../tmp/review-1213/p14clean-ctest.log)、[四组脚本](../../tmp/review-1213/p14checks-results.txt)通过，VF 的 Native 拒绝对照仍用 review-native。[22 组输出复核](../../tmp/review-1213/diag/check14/compare.json)与第 10 项同口径，69 项逐字节相同，事件、文件清单和诊断键无差异。

## 15–16　诊断职责与源码迁移

15 抽出各算法专有字段、共同的逐列汇总、后处理 JSON 写出和两份报告共用的计时写出。16 将算法专用源文件和主头移入各自目录，保留原头文件位置转发和 mor/AlpsSweep.hpp。工程内的 C++ 诊断结构布局已变化，旧目标文件必须重编。七个算法逐批 CTest 日志保存在 tmp/review-1213/input/16-*-ctest.log。

迁移 Direct 期间[一次增量构建发生访问冲突](../../tmp/review-1213/input/16-direct-ctest.log)，当时旧对象和刚刚修改的诊断头交错，重编后[7/7](../../tmp/review-1213/input/16-direct-rebuild-ctest.log)。缺少崩溃调用栈，混用旧对象是推断。独立冻结的 diag/src15 重新构建 [7/7](../../tmp/review-1213/audit15-ctest.log)，最初提前启动复测时稀疏测试程序尚未生成，未计入通过。补齐程序后以 `ctest --test-dir tmp/review-1213/diag/b15 -C Release --repeat until-fail:12 -R '^(fastsweep_tests|sparse_solver_tests)$'` [各复跑 12 次](../../tmp/review-1213/p15full-repeat.log)，未复现。

[15 跨版本数据核对](../../tmp/review-1213/diag/check15/additional-checks.json)包括 26 份诊断、56 项哈希、22 对计时和 14 个事件。[16 冻结输出对照](../../tmp/review-1213/diag/check16/compare.json)通过，包含字段名及事件校验。另以 `check-schema.py check14 check16` 独立核对 70 份 JSON 的 3920 个稳定项，排除时间、内存、路径、溯源和独立核验的输入输出等动态项。对照 diag/src15 到 p16-src 的所有 cpp，去除 include 行后内容均相同。

## 17–21　构建、几何与重复运算

17 以 p17-src 冻结。base、linalg、fem、post、algorithms、application 分为内部对象目标，对外仍为 bp_fem_core 静态库。三个独立目录 [Native](../../tmp/review-1213/in-17f-native-ctest.log)、[oneMKL](../../tmp/review-1213/p17-mkl-ctest.log)、[oneMKL 加 MUMPS](../../tmp/review-1213/in-17f-mumps-ctest.log) 均通过 7/7。原位 Native 测试混入 18 的平移反例，不计入验收。归档检查确认 74 个对象与编译清单一一对应，182 个文件的指纹为 `77ba0791281f09caeee9e5baa8fdd2da1a660e3f0accf0517df1f451ddb3fa06`。[四组脚本](../../tmp/review-1213/p17checks-results.txt)、[输出对照](../../tmp/review-1213/diag/check17/compare.json)均通过。

18 平移后用局部边向量和有符号行列式，保留原退化判据。独立以 affine-check.cpp 对直角及斜四面体的 24 种排列、每个偏移 1152 次校验。[原版](../../tmp/review-1213/affine-old.log)在 100 m 偏移最大误差 1.53184，[修后](../../tmp/review-1213/affine-review18.log)为 4.44e−16。RefinedB 的 406035 个单元[局部检查](../../tmp/review-1213/mesh/p18/real.log)最大误差 1.71e−11 降至 1.78e−15。矩形波导[单独变更](../../tmp/review-1213/mesh/p18/changes18.log)的复数 S 最大绝对差 3.73e−15。

19 对新列及自身增量检查，保留之前最大值。[独立计数驱动](../../tmp/review-1213/gram-audit.cpp)以临时 LinearAlgebra.cpp 计数，单遍、双遍 MGS 及多次重置，共 82 次对照完整 Gram。Q16 检查内积 [1496](../../tmp/review-1213/gram-old.log) 降为 [136](../../tmp/review-1213/gram-review19.log)，不含 MGS。两次基和 U 的二进制哈希均为 `627852c1fd88cf514ad3c91bb4eef7677d98aced8402af41a8bc25b720584cad`。

21 单元内按积分点缓存基值和旋度，各条目仍按原序累加。6 和 20 自由度从 [462、4620 次](../../tmp/review-1213/mesh/p18/red21.log)降到 [66、220 次](../../tmp/review-1213/mesh/p18/green21.log)。局部样本矩阵相同，formal18 与 formal21 的 102 项波导产物逐字节一致。本项与 18、19 合并的 [22 次小算例](../../tmp/review-1213/diag/checkPre20/delta-from-check17.json)复数 S 最大绝对差为 7.66e−15，无回代或分解次数变化。

20 仅在本次求解用同一个 A₀ 计算过残差时交还对应乘积；原稀疏收敛判据和递推残差各用自己的归一化。直接法四端口 Q16 调用 SparseMatrix::multiply 从 372 到 308，仍 64 次回代；双端口 Q6 独立验矩 96 到 84，仍 24 次回代。GMRES、BiCGSTAB 加 ILU0 分别保持 2650、1789 次。计数来自[临时原版](../../tmp/review-1213/diag/after19/records.json)及[候选](../../tmp/review-1213/diag/after20/records.json)。两个正式版本 b-pre20 和 p21-mkl 均 7/7，独立[后端复测](../../tmp/review-1213/audit20.log)核对基、S、残差和次数，[22 组 S 的差均为 0](../../tmp/review-1213/diag/check21/delta-from-checkPre20.json)。

## 22、25　暂未采用的缓存试验

[216 四面体试验](../../tmp/review-1213/mesh/p18/bench22/summary.txt)按 11 点、双入射、逐点分解，各组交替 3 个独立进程，计时包括装配、求解和 S 提取。零阶整轮中位数依次为原版 137.35 ms、预存 CSR 位置 137.48 ms、无损 K/M 复用 136.62 ms。对应一阶为 445.58、369.61、361.34 ms。后两者一阶首点代价更高，整轮区间存在波动。在 RefinedB 零阶上按 406035 个单元、3943549 个上三角非零项估算，两方案分别需额外 32.53、60.17 MiB 数据，不含分配器开销。未把无损试验引入默认装配，也未用于有损模型。

端口预积分对多次单独归一化有效，整轮中位数零阶 178.28 ms、一阶 389.38 ms，未能证实稳定收益。临时试验含均匀介质、集总、模态更新和截止两侧。[斜率差分复核](../../tmp/review-1213/mesh/p18/slope-summary.log)分别用 20、10、5 MHz 中心差分，解析斜率与原版最大绝对差 1.82e−24/Hz。保留现有生产端口积分。

## 23、26　MGAWE 所有权和重复求解

临时模型按右值接收全局基，需扩基时归还原存储。固定 3×12 原本就不复制。本次早停、预算耗尽、不同入射列异步扩展和多项式迭代四个样本中，临时基复制量分别由 23104、138624、138624、69312 字节降至 0。不能据此推算进程峰值下降。每频点复用本次求解坐标进行所需场重构和残差评估，不跨频率或模型更新保存场。

[原版计数](../../tmp/review-1213/input/mgprobe/before/audit.json)及[候选计数](../../tmp/review-1213/input/mgprobe/both/audit.json)中，双端口、11 点、固定 3×12 开启报告型残差的降阶求解从 44 次降为 22 次，同时选场时全阶重构 33 次降为 22 次。两者均关时仍为 22 次求解、无重构。独立命令 `python -B tmp/review-1213/mg-compare.py mgNew p26-mkl mgOld` 对照 p21-mkl，8 组复数表、场和非计时诊断一致。p26-mkl [CTest 7/7](../../tmp/review-1213/p26-mkl-ctest.log)，[22 组等价核验](../../tmp/review-1213/diag/check26/compare.json)通过。

## 24、28　矩递推与测试结构

24 复用本阶 A₁ 运算的输出存储，在后续组合前清零。仅对严格为零的质量项系数，按原顺序在耦合自由度上计算端口项，其他系数沿原完整路径。[候选清单](../../tmp/review-1213/diag/overlay24/manifest.json)五份文件均已核对。64 个阶次 RHS、局部矩、U、基和残差样本原始文件哈希均为 `f52e1cddfbe10895eece3f303179ff639385952974c3c8878d9cd2a7b8891982`。[合成 32768 维三轮](../../tmp/review-1213/diag/audit24-bench-32768-3.json)旧、仅复用、再加纯端口候选耗时中位数为 1.369、0.723、0.644 秒，范围重叠。最终 oneMKL [4 组后端及独立矩验证](../../tmp/review-1213/matFinal.log)与第 20 项修改前结果一致，包括回代数、残差、基检查和复数 S 文件。

28 [独立比对](../../tmp/review-1213/input/check28.log)确认原 fastsweep 入口改为调用 8 份独立编译的单元，保留全部 30 个旧测试函数体、原顺序和 219 处断言，另加 testWcawePortCombination。保留六个原有 CTest 名称和第 10 项的 application_tests。Native VF 拟合测试验证拒绝，oneMKL 实测拟合与陷波，通用取点测试两种均执行。

## 27　配对与计时边界

先在四端口小网格按 `python -B tmp/review-1213/paired.py pairsFinal p17-mkl final-mkl` 跑三轮，单线程，每轮先 17 后最终版，同一网格、参考面、入射顺序、101 点、每点 16 个复数。详见[逐次数据](../../tmp/review-1213/pairsFinal/raw.json)和[中位数及范围](../../tmp/review-1213/pairsFinal/summary.json)。以下三列为端到端秒数，中位数后列出最小和最大值。

| 方法 | 17 基线 | 最终 | 峰值工作集中位数 MiB，前 / 后 |
|---|---:|---:|---:|
| WCAWE Q16 | 0.384 [0.337, 0.680] | 0.367 [0.282, 0.407] | 16.62 / 16.66 |
| 固定 MGAWE 3×12 | 0.348 [0.292, 0.373] | 0.346 [0.284, 0.351] | 17.42 / 17.42 |
| VF 自适应探点 | 0.212 [0.212, 0.257] | 0.208 [0.201, 0.221] | 15.93 / 15.93 |

本组各区间重叠，未证实稳定整轮提速或峰值下降。小网格 VF 使用 6 极点、8 种子、3 盲点、预算 16，不能和 RefinedB 的时间直接相比。MGAWE 固定点组也不能代表 23 自适应分支节省的复制量。

## 29　文档与算法映射

[算法映射](../architecture/algorithm-map.md)列出全阶与端口约定、各策略对应数学过程、调用入口、适用域及回归。另更新依赖方向、构建清单、风险点、CLI、验证入口。按 `python -X utf8 -B tmp/review-1213/mesh/p29/verify.py` 复核 24 份文档、172 个链接、1 个锚点及测试注册，[未发现失效引用](../../tmp/review-1213/verified29.log)。Windows 默认 GBK 读取会失败，需要该命令中的 UTF-8 设置。

## 30　最终独立验收

以实际工作树创建 final-native、final-mkl、final-mumps 三个独立的 VS 18 x64 Release 目录。对三个目录执行 `cmake --build <目录> --config Release -- /m:1 /verbosity:minimal /nodeReuse:false` 和 `ctest --test-dir <目录> -C Release --output-on-failure`。均实际执行 7 组测试并通过。[Native](../../tmp/review-1213/final-native-ctest.log) · [oneMKL](../../tmp/review-1213/final-mkl-ctest.log) · [oneMKL 与顺序 MUMPS](../../tmp/review-1213/final-mumps-ctest.log)。Windows 编译仍有原有的 getenv 弃用提示和局部 series 同名遮蔽警告。

三套静态库各含 74 个预期对象，无重漏。[独立检查](../../tmp/review-1213/final-audit.py)按 182 个文件重算源码指纹，均为 `71da0e32b53d3bd4acd63043afea80c686d5598c1d0464d7889fb774292de224`。参见[二进制 SHA-256](../../tmp/review-1213/final-exes.json)、[相对于最初工作树的变更](../../tmp/review-1213/working-changes.json)。原有未提交修改、未跟踪文件均按最初工作树核对。未提交或推送。内部 C++ 类型布局和函数签名有变，复用库时须同步重编调用端。

在仓库根目录按附录 A 运行，以下命令的复跑使用新的输出前缀。矩阵、真实残差、VF 和输出身份[分别通过 32、26、30、12 项](../../tmp/review-1213/finalchecks-results.txt)。端口绕向、端口装配均通过。[22 组交叉核对](../../tmp/review-1213/diag/checkFinal/compare.json)以 p21-mkl 为参考，69 项数值、场、端口文件逐字节一致，斜率事件和诊断键一致。[MGAWE 8 组专项](../../tmp/review-1213/mgFinal.log)的 CSV、场、非计时逐列诊断均一致。

```powershell
$R = 'tmp/review-1213'
$E = "$R/final-mkl/Release/bp_fem_solver.exe"
$N = "$R/final-native/Release/bp_fem_solver.exe"
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
node scripts/s_matrix_smoke.mjs --solver $E --out "$R/finalchecks-s_matrix"
node scripts/true_residual_acceptance_smoke.mjs --solver $E --out "$R/finalchecks-true_residual_acceptance"
node scripts/vector_fitting_smoke.mjs --solver $E --native-solver $N --out "$R/finalchecks-vector_fitting"
python -B scripts/s_matrix_io_smoke.py -v
node scripts/apm_winding_smoke.mjs --solver $E --out "$R/finalport-apm_winding"
node scripts/port_assembly_smoke.mjs --solver $E --probe "$R/final-mkl/Release/io_parser_tests.exe" --benchmark ../../benchmark --threads 1 --out "$R/finalport-port_assembly"
```

### RefinedB 最终数值结果

按计划附录 B，输出根目录改为 `tmp/review-1213/refFinal-<方法>`，使用 final-mkl、4 线程、PARDISO 内存内、零阶、4 个数值主模端口、原始参考面，无额外端接模。仅采用配对的 IOStructure 406035 网格和已保存的 HFSS Modal Fast Sweep。每个方法均为 90–100 GHz、101 频点、4 个独立单位入射列、共 1616 个复数元素。下表耗时为本轮单次端到端实测，不能从这三行得出后端或算法的普遍速度排序。

| 最终版 | 全阶点 / 分解 / RHS | 对 ref0 最大复数差 | 对 HFSS 幅值相对 Frobenius 偏差 | 秒 | 峰值工作集 MiB |
|---|---:|---:|---:|---:|---:|
| [WCAWE Q16](../validation/historical-evidence.md#refinedb-wcawe-20261213) | 1 / 1 / 64 | 1.01e−12 | 0.09248538% | 75.36 | 4036 |
| [固定 MGAWE 3×12](../validation/historical-evidence.md#refinedb-mgawe-20261213) | 3 / 3 / 144 | 7.15e−9 | 0.09261841% | 136.16 | 4950 |
| [VF 自适应](../validation/historical-evidence.md#refinedb-vf-20261213) | 26 / 26 / 104 | 4.25e−13 | 0.09260392% | 170.76 | 3270 |

WCAWE 四列维数均为 16，MGAWE 为 30、31、30、31。VF 初始 16 个种子，1 个覆盖探点、3 个分歧探点，2 个控制点晋升，得到 18 个训练点。冻结后再计算 6 个盲点，全阶求解 26 次。与 ref0 的训练、控制、盲测频率数组完全一致，评估 met。复核命令为 `python -B tmp/review-1213/review.py refFinal` 和 `python -B tmp/review-1213/compare-ref.py refFinal`。[频率、端口、哈希、HFSS 和计时](../../tmp/review-1213/refFinal-audit.json) · [按接收行和入射列的复数差异](../../tmp/review-1213/refFinal-channels.json)。未做额外全带 Direct，也没有改动已发布的历史算例。

WCAWE 在 97.4 至 97.9 GHz、VF 在 93.7、95.5、98.1、98.2、99.2 GHz 的逐列输出功率均未超 1，但独立最大奇异值检查仍检出超量。诊断仅用于辨别检查口径，未据此缩放或裁切 S 矩阵。

### WCAWE 三轮交替复跑

上述 75.36 秒是三方法同批对照中的一次 WCAWE 运行。另以第 17 项构建 p17-mkl 为优化前基线、final-mkl 为优化后版本，独立做三轮，每轮先基线后最终版。二者均包含 P1 修复。输入、端口、线程、求解后端和输出范围沿用附录 B。每轮均为 101 点、16 通道，四列 Q16、一次分解、64 次回代。按每轮的前后版本直接配对，三轮内的最大复数绝对差为 9.26e−13。各次 S 文件、程序和输入哈希均由 `python -B tmp/review-1213/paired-wcawe.py 3` 复核。[三轮原始记录与统计](../../tmp/review-1213/paired-wcawe.json)

| 测量 | p17-mkl | final-mkl |
|---|---:|---:|
| 端到端原始值 s | 84.91、87.95、85.17 | 71.33、69.41、65.89 |
| 端到端中位数及范围 s | 85.17 [84.91, 87.95] | 69.41 [65.89, 71.33] |
| 正交化中位数及范围 s | 8.82 [8.28, 9.15] | 3.90 [3.73, 3.98] |
| 工作集峰值中位数及范围 MiB | 4038.94 [4038.93, 4039.89] | 4038.88 [4038.31, 4039.23] |

本机 RefinedB 的 WCAWE 端到端耗时中位数减少 18.50%，内存峰值范围重叠。该数字反映第 17 项之后的组合改动，没有分配给单项优化。每轮顺序固定，未控制系统负载。MGAWE、VF 的大网格最终版各运行一次，没有做三轮独立大网格计时，不据此给出提速比例。

### 交付边界

30 个清单项均按验收范围处理。08 只完成取点调查与比较，生产取点规则不变。22、25 只完成原型评估，未添加默认缓存。测试输出、临时驱动、快照和复核数据位于 `tmp/review-1213`，在该目录内单独忽略，不影响生产源码的跟踪。该目录不随 Git 克隆提供。保留本地结果且未触及原算例库。
