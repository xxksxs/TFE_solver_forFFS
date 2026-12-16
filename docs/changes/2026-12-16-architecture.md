# BP-FEM 架构调整与配对回归

## 范围和基线

2026-12-16。目标是隔离单元数据、模态变换和文件输出，减少稀疏装配与降阶求解的重复开销。保留原算法选择、默认参数、传播与截止判据、投影约定和超差报告行为。方程及适用域以[算法映射](../architecture/algorithm-map.md)、[显式 TFE](../optimization/transfinite-element/README.md)、[AWE 族](../optimization/awe-family/paper-reproduction.md)和 [ALPS](../optimization/alps-sweep/README.md) 为准。

本机 `tmp/arch16/` 保存各阶段源码副本、构建与对照数据。起点为 `445b8ea8d3477b61a8f508f2f9447031f1650715` 上已有未提交改动的工作树，含[先前的算法对照](2026-12-16-sweep46.md)与[模态替换](2026-12-16-modal-tfe.md)。仅检出该提交不能还原实测程序。下表按构建清单、程序摘要和 `run.json` 的来源字段区分版本。配置为 MSVC 19.51、x64 Release。除 native 同时关闭 oneMKL 与 ZMUMPS 外，其余均启用 oneMKL 和顺序 ZMUMPS。final 与 native 从同一 `final-src` 单独构建。

| 构建 | 源码 SHA-256 | 可执行文件 SHA-256 |
|---|---|---|
| base | `6c65a3cb8fdbb4b530edc40ea67066d2074c2a4fde65aa55ba2f432f6a456049` | `12fc5dca781d2042a46c34b99b7673e0ed6f1e39b3a1a3320c62b62af82b919a` |
| p0 | `b6b7c83f03fd4d88a4d65b5e39e2b08fa35dcacedde477ba67d6c57f0213c396` | `96a91a16122e90f8f43cb772a70909e8ddbd3b8dbfd1e937a1871b7577a24782` |
| p1 | `4f4d7bb0aa9584e12b71136a3d4c977625bb743d341257da7f76d3f647a10346` | `2d3545b6ed53aabfa1c6d3b3b1f20b7dbebe45943a23ffee4cc92d36309837b5` |
| final | `6544f4cff89c929d832e7565479e48940313c39f275a5ce0abd971b5f37c752a` | `cf0fffb9cfa1a43b0601c0b050de846e8c02f9aaeab3000032046a493e0861a6` |
| native | `6544f4cff89c929d832e7565479e48940313c39f275a5ce0abd971b5f37c752a` | `794946151faa0cd1707f6d9bbecacd2da1c80ffcb37621476adaafb833db3f58` |

## 24 项变更对照

| 编号 | 处理范围和复核边界 |
|---|---|
| 01–02 | 冻结上述工作树、配置、输入与输出。新增[依赖检查和正反例](../architecture/dependency-direction.md#依赖检查)，检查直接包含及算法写文件行为。 |
| 03–05 | [ElementData](../../include/bpfem/fem/ElementData.hpp) 提供只读单元切片。[模态装配](../../src/tfe/ModalElementAssembly.cpp) 从 FEM 移到 TFE，取消友元。[ModalSystem](../../src/tfe/ModalSystem.cpp) 的显式矩阵和直接作用共用频变条目计算，保留全空间参考构造。 |
| 06 | [SweepOutputSink](../../include/bpfem/core/SweepOutputSink.hpp) 接收同步借用数据，目录写入归后处理。保留场回调、原目录入口和空目录行为。 |
| 07 | MGAWE 的构基、局部矩、自适应和矩阵输出分开，WCAWE 的离线、投影与多列分开。文件以 [SweepSources](../../cmake/SweepSources.cmake) 为准。 |
| 08–09 | 固定[上三角 CSR](../primitives/linear-algebra.md) 按行排序去重，槽号仅在同一图内复用。动态装配仍用逐行哈希。每族单元矩阵连续存放，显式 TFE 完成变换后只由尚未退出的读者保有快照。 |
| 10–12 | 局部矩移入全局基，复用矩阵乘输出和投影工作区。[显式 MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp) 报告真实残差时复用右端、场和乘积缓冲，免建该频率的完整紧凑矩阵。展开点仍显式形成并分解矩阵。 |
| 13 | [SparsePortVectors](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 用于 MGAWE、WCAWE 的右端与投影，按原稠密提升的自由度顺序与重复编号规则处理。矩阵作用仍按原耦合列表累加。 |
| 14–15 | PARDISO 和 MUMPS 单列与批量入口共用各自的缓冲处理，符号分析策略不变。普通与显式 Direct 仅对[等价批量能力](../architecture/solver-selection.md#direct-的多右端项)成立的会话分批。迭代法、PARDISO 的 Direct 路径、VF 采样继续逐列。 |
| 16 | 复用投影中的单列乘积和已核验的递推缓冲，利用 Gram 的共轭对称性。WCAWE 的双遍正交和普通转置投影仍分别执行。 |
| 17–18 | [单元积分](../../src/fem/ElementIntegration.cpp) 采用连续分块，默认串行。按 [OMP 预算](../optimization/parallelism-and-performance.md)最多 4 个执行线程，结束后才散射和求解。未对共享 CSR 进行并发加法。 |
| 19–20 | [ALPS 与 VF](../architecture/algorithm-map.md) 分离建模、诊断与验证。CLI 的 [Parser](../../src/app/CommandLine.hpp) 分开读取参数、组合校验和帮助，保留外部入口。[环境读取](../../include/bpfem/core/EnvironmentValue.hpp)供线程预算和运行记录共用。 |
| 21 | [输出类型和兼容别名](../project-tree.md#入口与兼容性)共用定义，保留旧诊断头、Basis CSV 写入和稠密端口接口。新增虚函数和对象布局变更要求重新编译使用者。 |
| 22 | ALPS 重建前重置模型，VF 验证留出样本的通道数。核对计时采样位置，保留原阶段口径。 |
| 23–24 | 同步[模块布局](../architecture/module-layout.md)、[测试定位](../testing/README.md)及专题说明。各阶段的构建、配对和计时分列如下。 |

## 回归与复现

从仓库根运行。源码树和本机依赖条件见[构建说明](../testing/build-checks.md)。以下配对与计时脚本位于本机实验目录，未随仓库发布。重跑时使用新标签和新目录，保留原始日志。

```powershell
python -B scripts/check_module_dependencies.py
python -B tests/module_dependencies_tests.py
ctest --test-dir tmp/arch16/p0 -C Release --output-on-failure --no-tests=error
ctest --test-dir tmp/arch16/p1 -C Release --output-on-failure --no-tests=error
ctest --test-dir tmp/arch16/final -C Release --output-on-failure --no-tests=error
ctest --test-dir tmp/arch16/native -C Release --output-on-failure --no-tests=error
$env:OMP_NUM_THREADS='4'
ctest --test-dir tmp/arch16/p1 -C Release -R '^fastsweep_tests$' --output-on-failure --no-tests=error
ctest --test-dir tmp/arch16/final -C Release -R '^fastsweep_tests$' --output-on-failure --no-tests=error
python tmp/arch16/sweep-pairs.py recheck-p0 p0
python tmp/arch16/sweep-pairs.py recheck-p1 p1
python tmp/arch16/sweep-pairs.py recheck-final final
python tmp/arch16/cli.py p1 recheck-p1
python tmp/arch16/cli.py final recheck-final
python tmp/arch16/smokes.py final recheck-final native
```

- P0、P1、final 和 native 的 CTest 各 7/7，P1 和 final 另以 4 线程预算运行 `fastsweep_tests`，各 1/1。本轮依赖检查覆盖 171 个源文件，0 处违规，正反例 2/2。测试入口按编译条件覆盖后端。
- 波导夹具的 AEDT 改为单模，使用同一 NGMesh，5 个频点，PARDISO、MKL/OMP 各 1 线程。P0、P1、final 各与 base 对比 GAWE、MGAWE 和 WCAWE 共 18 组。每组检查输入、计数、模型、维数和停止状态。三轮各自核对的 2075 个 CSV 和残差数值最大绝对差均为 0。见 `pairs-p0/audit.json`、`pairs-p1/audit.json` 和 `pairs-final/audit.json`。
- CLI 驱动对 15 组帮助和错误逐一比对退出码和去除时间前缀后的输出，结果一致。`cli-p1/audit.json`、`cli-final/audit.json` 中各 8 条求解路径成功。Ritz 在 6 个块步后 12 个候选均未达到容差，基线、P1 与 final 同样拒绝，未算作成功求解。
- 其中 MUMPS 双端口普通与显式 Direct 每条路径均为 5 次数值分解、10 个 RHS，回代调用由 10 次变为 5 次，最大批大小由 1 变为 2。逐频复数 S 的最大绝对差分别为 2.397e−15 和 2.082e−15。PARDISO Direct 仍为 10 次调用，差为 0。
- 最终构建的 `smoke-final/results.json` 记录 8 项检查全部返回 0，包括依赖扫描与正反例、S 矩阵输入输出（12/12）、APM 绕序、S 矩阵求解、真实残差验收、VF、端口装配。`smoke-final/*.log` 保留逐项记录。VF 在 native 中核实了缺少 oneMKL 的报错。

## 积分与整机计时

P1 的独立积分测试重复小波导四面体，只计创建 `ElementData` 的耗时，拓扑、摘要和错误用例在计时外。1 与 4 线程预算交替各 5 次。下表报告中位数，末列为 K、M 与材料的双精度位模式摘要。与串行基准的摘要一致，两个无效区间仍报最先出错的单元。首轮与其他编译重叠，另跑的 `element-timing/isolated.json` 为本表依据。复跑命令为 `python tmp/arch16/element-timing/run.py candidate.exe recheck.json`。

| 基阶 | 重复单元数 | 1 线程预算 / s | 4 线程预算 / s | 比值 | 摘要 |
|---|---:|---:|---:|---:|---|
| 零阶 | 78000 | 0.381109 | 0.109234 | 3.49 | `600536263d251c76` |
| 一阶 | 14400 | 0.504363 | 0.154253 | 3.27 | `67b64ff695ae1556` |

一阶样本的 4 线程耗时范围为 0.119–0.357 s。该比值只描述这组重复单元的积分与分配，无法推算整机加速比。

[RunPublisher](../../src/app/RunPublisher.cpp) 成功路径从参数解析前计时，到 `writeResults` 末尾采集总时长和进程峰值工作集。后续关闭日志、最终 JSON 写入与目录发布在此口径之外。算法阶段的记录与进程总时长分别读取。只要不逐频上报，ROM 路径的逐频装配及求解累计值可为零。复核 `cli-p1` 和 `cli-final` 各 8 组成功运行，[writeSweepMetrics](../../src/core/RunReportJson.cpp) 列出的 15 个共用字段、进程总时长和峰值在 `run.json` 与 `timing.json` 中逐项相同、有限且非负。

### 大算例配对与数值核对

`tmp/arch16/audit-baseline+clean-after.json` 汇总每例各版本 3 次串行运行。旧版 base 剔除首轮 `baseline/*0`，采用 `baseline/*1`、`baseline/*2` 与 `clean/*0`。新版 final 采用 `after/*0` 至 `after/*2`。各次使用相同零阶基、PARDISO 内存内分解、MKL/OMP 各 4 线程并关闭动态调整。命令、环境和输入摘要见各目录 `launch.json` 与 `run.json`。复跑可在原实验目录旁使用新标签，沿用已保存的旧版参照。

```powershell
python tmp/arch16/bench.py final recheck-after 3 Stop Ridge IO
python tmp/arch16/audit.py baseline+clean recheck-after
```

Stop 和 Ridge 各用原 HFSS 网格、显式 TFE、固定 MGAWE paper 3×12、首列 S11 与 S21。IO 使用 IOStructure 的 406035 个四面体、数值单模端口、95 GHz 单点 WCAWE Q16 和全部 4×4 通道。下表按频率和通道对齐，分别取新版 3 次相对同一旧版 `baseline/*1` 的最大复数绝对差和最大真实相对残差之差。差值比较阈值为 1e−9。分解和 RHS 均为每次运行的计数。

| 算例 | 频段 / GHz | 频点 | 每次复数个数 | 分解 / RHS | 保留维数 | 最大复数差 | 最大残差差值 |
|---|---|---:|---:|---:|---:|---:|---:|
| Stop | 9.35–9.65 | 61 | 122 | 3 / 36 | 19 | 3.773e−12 | 1.095e−13 |
| Ridge | 9–11 | 21 | 42 | 3 / 36 | 35 | 1.180e−12 | 5.605e−14 |
| IO | 90–100 | 101 | 1616 | 1 / 64 | 4×16 | 7.861e−13 | 未评估 |

Stop 和 Ridge 的每个输出频点均有真实残差样本，两个版本均满足 1e−3 的报告阈值。IO 的 `s_matrix_ports.json` 哈希相同，每次均核对四列各自的 `diagnostics.json` 和 `basis_condition.csv`，各列达到请求的 16 阶，阶次 1–16 齐全且数值有限。该路径的 `true_residual_acceptance` 为 `not_evaluated`，汇总脚本对空样本写出的 0 不能作为残差证据。

### 总时长和峰值工作集

每项分别取 3 次中位数，总时长和 PARDISO 数值分解另列最小值与最大值。各阶段时间单位均为秒。分解包含在离线阶段内。显式 MGAWE 的真实残差诊断计入进程总时长，排除在离线和在线时间外。IO 的离线阶段包含共用工作与四列建基，在线阶段累计四列。

| 算例 | 版本 | 总时长（范围） | 离线 | 在线 | 数值分解（范围） | 峰值工作集 / MiB |
|---|---|---:|---:|---:|---:|---:|
| Stop | base | 20.237（16.917–23.772） | 15.001 | 0.00846 | 4.585（3.746–6.122） | 1029.59 |
| Stop | final | 13.683（13.576–14.037） | 11.066 | 0.00807 | 3.417（3.409–3.750） | 833.22 |
| Ridge | base | 89.212（73.282–104.023） | 78.900 | 0.03562 | 41.016（30.341–48.047） | 3937.35 |
| Ridge | final | 64.313（63.486–64.544） | 57.256 | 0.03160 | 28.541（27.741–28.632） | 3333.80 |
| IO | base | 76.977（72.290–84.685） | 73.109 | 0.10160 | 4.694（3.179–5.580） | 4039.84 |
| IO | final | 60.085（59.715–60.220） | 56.856 | 0.08331 | 3.460（3.267–3.794） | 2902.88 |

按未取整中位数计算，Stop、Ridge 和 IO 的总时长分别降低 32.39%、27.91% 和 21.94%，进程峰值工作集分别降低 19.07%、15.33% 和 28.14%。旧版自身的总时长波动较大，PARDISO 分解用时也明显波动。两版分时段串行运行，未交错控制时间漂移，无法将整段耗时差异全部归因于本次代码改动，也无法分离各项优化的贡献。

### 时间漂移复查

新版完成后，用原 base 程序按相同条件依次补跑每例 1 次，记录在 `tail/*0` 和 `audit-baseline+clean-after-tail.json`。这 3 次追加运行只用于复查时间漂移，不纳入上表中位数。最后一列按未取整时间计算，以补跑单次总时长为分母。

| 算例 | 旧版补跑 / s | 其中数值分解 / s | 新版总时长中位数 / s | 新版相对旧版补跑缩短 |
|---|---:|---:|---:|---:|
| Stop | 16.443 | 3.425 | 13.683 | 16.79% |
| Ridge | 71.351 | 29.785 | 64.313 | 9.86% |
| IO | 66.008 | 3.144 | 60.085 | 8.97% |

三例旧版补跑均比各自旧版前三次统计样本的最短总时间还短。新版总时间中位数仍较低，但差距明显收窄。单次补跑无法估计同一时段的重复性。

## 适用范围与回退

上述配对用于核对同一离散模型在代码变更前后的输出，不能据此证明网格收敛或扩展算法的物理适用域。重现串行积分可设置 `OMP_NUM_THREADS=1`，同时记录求解器线程条件。回退程序应选用保存的对应源码和依赖，在独立目录重建并复核输入指纹。保留本地旧构建和输出，不能用切换端口方程代替版本回退。
