# bp_fem_solver 命令行参考

本页是求解器可执行程序的参数清单。构建与依赖见[构建检查](testing/build-checks.md)，输出文件、单位和哈希见[输出约定](primitives/output.md)，比较与归档脚本见[工程参考](engineering-reference.md#hfss-比较)。

**先配对工程和网格，再指定输出范围。** 默认文件名沿用历史设置。仓库根目录的 `current.ngmesh` 配套 `IOStructure.aedt`，不能凭默认名把它和 `wg_bp_filter.aedt` 配对。需要全部入射列时写明 `--s-output matrix`，避免自动进入双通道路径。

## 运行入口

在仓库根目录使用 PowerShell。下例读取原始双模声明的矩形波导测试夹具，显式使用双通道输出，假设 oneMKL Release 构建可用。

```powershell
$exe = (Resolve-Path '.\build_pardiso\Release\bp_fem_solver.exe').Path
$w = 'tests/fixtures/rectangular-waveguide'
$out = Join-Path $PWD ('tmp/cli-' + [guid]::NewGuid().ToString('N'))
& $exe --help
& $exe --aedt "$w/waveguide.aedt" --mesh "$w/waveguide.ngmesh" --out $out `
    --sweep direct --s-output legacy --sweep-points 3 --linear-solver direct --no-write-all-fields
if ($LASTEXITCODE -ne 0) { throw 'BP-FEM run failed' }
```

完整矩阵须有每个端口只声明一个信号模的工程。使用[最小配对算例](algorithms/README.md#最小配对算例)的单模副本和变量，或显式传入实际工程与配套网格。真实 AEDT 可内嵌二进制数据，不能套用纯文本测试夹具的替换方法。

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--help` | 开关，默认关闭 | 遇到此项立即打印帮助并以 0 退出，不读取后续选项，不求解。先遇到的格式错误仍会报错 |
| `-h` | 同上 | `--help` 的短写 |

- 以空格分隔参数名和值。选项、枚举值区分大小写，路径含空格时加引号。不支持 `--name=value`、位置参数或用单个短横线缩写长选项。
- 下表的“整数”指可用 `int` 表示的整数。实数必须有限，允许科学计数法。数值须完整解析。频率参数一律用 **Hz**，例如 `9.5e9`。`3.5` 不能作整数，`9.5GHz` 不能作命令行实数。布尔开关不带值。
- 标量按读取顺序赋值，重复给值通常以后一次为准。互斥选项不能靠覆盖前值绕过。`--mgawe-expansion` 和 `--vf-diagnostic-hz` 可追加。建议只传当前策略的选项，有些历史参数会被解析、记录但未传给当前策略，另一些组合会直接报错。
- 正常发布返回 0。捕获到运行错误返回 1。解析期失败可能尚未创建目录。**退出码 0 不能证明降阶误差达标**，还须检查诊断、实际输出通道及频点。

## 输入与频率

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--aedt` | 路径，`wg_bp_filter.aedt` | AEDT 工程。提供设计、Setup、扫频、材料、边界和端口定义 |
| `--mesh` | 路径，`current.ngmesh` | NGMesh 四面体及表面网格。相对路径按启动目录解释 |
| `--input-pairing` | 路径，默认未提供 | 读配对清单，绑定 AEDT 与网格字节哈希，选择已记录的设计和扫频，并检查频带和适用的 CAD 积分线。缺省时记 `unverified` |
| `--basis-order` | 整数 `0` 或 `1`，默认 `0` | `0` 为最低阶棱元，`1` 为一阶层次棱元。改变求解空间 |
| `--sweep` | 默认 `direct` | `direct`、`awe`、`gawe`、`mgawe`、`wcawe`、`alps` 或 `vf`。策略与稀疏线性求解器单独选择 |
| `--sweep-points` | 正整数，默认未指定 | 精确指定输出点数，优先于点数上限。1 取频带算术中点，可与 Setup 频率不同 |
| `--max-sweep-points` | 整数，默认 `101` | 未显式指定点数时，正值取它与工程点数的较小者，非正值不截断。最终仅 1 点时取正的 Setup 频率，缺少有效值时 `buildFrequencies` 用频带起点 |

普通网格包含频带首末点并等距重采样。设置上限不会截取原网格的前若干点。多点须有非零带宽且能得到互异递增的浮点频率。只有一个输出点时，默认展开中点也落在该点。VF 诊断单独给频率。输出点数、展开点数、训练样本数和全阶分解次数分别统计。见[取点逻辑](../src/core/Utilities.cpp)与[AEDT 读取](../src/io/AEDTParser.cpp)。

### 配对清单

清单使用 UTF-8 无 BOM 的 `键=值` 文本，去掉首尾空白，忽略空行和以 `#` 开头的行，键不可重复。必要字段如下。

| 字段 | 用途 |
|---|---|
| `format` | 固定为 `bp-fem-input-pairing-1` |
| `aedt_sha256`、`mesh_sha256` | 对实际输入文件按字节计算的小写十六进制 SHA-256 |
| `design`、`setup`、`sweep` | 与工程内 HFSSModel、SolveSetups 及 Sweeps 中的名称对应。多设计时必须明确选择 |
| `variation` | 非空工况说明。程序保留此标签，不会据此重建几何或重算网格 |
| `start_hz`、`end_hz` | 有限正数，起点不高于终点，与所选带端分别按相对容差 `1e-12` 对照 |

可附 `port_line.<AEDT端口ID>=起始边ID,终止边ID,x0,y0,z0,x1,y1,z1`。边 ID 为非负整数，坐标用米。CAD 附着点用清单给出的几何证据，直接坐标按工程或网格单位解析。普通未配对、未要求重归一化的波端口若缺 CAD 证据，可告警并沿用原始模态极性。集总端口、指定目标阻抗或已提供清单时，无法解析所需积分线会失败。无 HFSSModel 分区的简化夹具走兼容解析，不宜据此断言已核实嵌套设计名。见[清单读取](../src/core/RunReport.cpp)、[端口准备](../src/app/PortSetup.cpp)与[多 Setup 正反例](../scripts/s_matrix_smoke.mjs)。

## 端口与输出

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--port-method` | `numerical`（默认，别名 `npm`）、`analytic`、`tfe`（别名 `transfinite`） | 数值 TE 模、本征截面可识别为矩形时的解析 TE10，或 TFE 数值模态。选择 `tfe` 后还须区分两种方程 |
| `--tfe-formulation` | `legacy`（默认）或 `modal` | 显式传此项须选 `tfe`。`legacy` 保留原场自由度并叠加模态载荷。`modal` 用显式模态坐标替换自由端口迹 |
| `--tfe-modes-per-port` | 正整数，默认 `1` | TFE 每端口**总模数**。外积全矩阵只允许 1。显式替换要求取得足量模式，附加模全带严格低于各自截止频率 |
| `--wave-port-extra-modes` | 非负整数，默认 `0`，至多 `INT_MAX−1` | 正值仅用于 `numerical` 的 Direct 或 VF。每个波端口在单个信号模之外增加指定个数的无激励 TE 端接。须有波端口且数值模式足够 |
| `--out` | 非空目录路径，默认 `result` | 提供输出根目录，成功后按策略发布子目录。重复使用同一路径会生成新目录，实际路径查 `Output directory` 与 `run.json` |
| `--s-output` | `matrix` 或 `legacy`，默认见下表 | 完整矩阵或首列双通道。此处的 `legacy` 与端口方程选项彼此独立 |
| `--field-incident` | 从 1 起的整数，写矩阵场时默认 `1` | 选中一个入射通道并请求写场。必须是矩阵路径且不超过物理端口数。其他列的 S 矩阵仍计算 |
| `--field-output-order` | 整数 `1`、`2`、`3`，默认 `max(1, basisOrder + 1)` | 设置 VTU 采样阶次，矩阵下也会请求写场。写三阶场须构建 `BPFEM_OUTPUT_PARAVIEW=ON`。不改变求解基阶 |
| `--write-all-fields` | 开关，逐频写出默认值为真，但矩阵默认不请求场 | 主动请求逐频场，受策略能力限制 |
| `--no-write-all-fields` | 开关，默认关闭 | 关闭逐频写出。矩阵单传此项不请求场。与上项同传时按最后一个开关决定 |

### 如何选择矩阵与端口方程

| 扫频策略 | 省略 S 输出选项 | 允许的显式选择及条件 |
|---|---|---|
| Direct | 优先矩阵 | 两种均可。单物理端口必须矩阵。显式模态替换下双通道要求正好两个物理端口 |
| AWE、GAWE | 双通道 | 只支持 `legacy`，不支持显式模态替换 |
| Taylor MGAWE | 优先矩阵 | 两种均可，不支持显式模态替换 |
| Chebyshev MGAWE | 见右栏 | `chebyshev` 和 `residual` 必须显式 `legacy`。`paper` 的普通端口须显式 `legacy`，或用 `numerical` 并显式 `matrix`。`paper` 加显式模态替换时默认矩阵，也可对双端口选 `legacy` |
| WCAWE | 普通端口优先矩阵 | 普通端口可选双通道。显式模态替换必须写明 `--s-output matrix` 且每端口恰好一个模 |
| Block ALPS，未开旧自适应 | 强制按矩阵要求校验 | 可显式选双通道。显式模态替换或新自适应只支持矩阵。新自适应另要求每端口一个模 |
| 其他 ALPS，包括旧自适应 | 双通道 | 只支持 `legacy`。不支持显式模态替换 |
| VF | 矩阵 | 只支持 `matrix` 和数值端口，不支持场输出 |

1. **矩阵**按工程端口 ID 升序确定物理通道。各端口独立施加 1 W、0° 入射，接收行在前，入射列在后。每个端口映射到不同的有效面，主模有自由耦合，AEDT 声明一个信号模，所有输出频点具有正的有限功率归一化。附加端接或倏逝模不新增 S 矩阵通道。
2. **优先矩阵**由[模型构建](../src/app/ModelBuilder.cpp)复核实际端口和最低输出频率。普通配置不能建立默认矩阵时可退到双通道。显式请求矩阵、单端口 Direct、指定场入射列、集总端口、参考面或参考阻抗变换时，不允许靠双通道满足要求。矩阵条件不成立且快速扫频请求了场时，应按所需范围明确选择兼容路径或修复输入。
3. **双通道**沿用工程激励。第一端口需要有限正功率和有限相位，其他端口不能有正功率入射。读取前两个端口，输出 S11、S21。低于或落在截止频率时出现的零占位不能当作归一化 S 值。AWE 的入射模若在展开点尚未传播，不允许把该零激励的展开用于传播采样点。见[端口校验与提取](../src/post/ResultExtractor.cpp)。
4. **场文件**在矩阵模式默认不写。单传场阶次、入射列或逐频写出开关即请求逐频写场。只要末频，请同时传 `--field-incident 1 --no-write-all-fields` 或按需要改列号。VF 禁止请求场。双通道的 Direct、显式 TFE-MGAWE 支持逐频场并保留末频场。GAWE、普通 MGAWE、WCAWE、ALPS 和逐场 Padé AWE 只返回末频场。普通端口投影 Padé AWE 无场。见[回调](../src/app/SimulationRunner.cpp)与[发布器](../src/app/RunPublisher.cpp)。

普通 Direct 可处理已支持的体损耗。快速扫频及显式模态替换要求无损体。波端口截面须均匀、无损，非真空均匀填充限 Direct、WCAWE 或显式模态替换的相应路径。集总端口限普通 Direct、WCAWE 和固定 Taylor MGAWE（不含 2001 变体），须有可用的有向积分线、正实常数阻抗和矩阵输出。显式模态替换使用原生波端口参考面和阻抗，在工程带端也检查传播或倏逝条件。适用域见[端口专题](algorithms/ports.md)及[显式 TFE](optimization/transfinite-element/README.md)。

## 稀疏求解器

`--sweep direct` 表示逐频全阶求解，`--linear-solver direct` 选择 PARDISO。后端取决于**实际编入**的库。启用查找但未找到 oneMKL 的构建不能使用 PARDISO、Block/Ritz ALPS、VF 或 MKL SpMV。启用 MUMPS 不能代替这些 oneMKL 依赖。检查 `run.json` 的 `build`、`linear_solver_backend` 和 `effective_preconditioner`。

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--linear-solver` | `auto`（默认）、`direct`、`bicgstab`、`gmres`、`mumps` | `auto` 有 oneMKL 时使用 PARDISO，否则使用 BiCGSTAB。强制 `direct` 或 `mumps` 时需要相应后端。`auto` 不会自动选择 MUMPS |
| `--max-iterations` | 正整数，默认 `400` | 迭代线性求解步数上限，与降阶步数、极点迭代分开 |
| `--tolerance` | 正实数，默认 `1e-7` | 线性求解相对残差容差。直接法也有结果检查。WCAWE 展开点回代采用 `min(此值, 1e-10)` |
| `--pardiso-mode` | `incore`（默认）或 `ooc` | 外存模式须有 oneMKL 并选择 `direct` 或 `auto`。优先沿用已有 `MKL_PARDISO_OOC_FILE_NAME`，否则在本次工作目录的 `pardiso-ooc` 中设置临时前缀 |
| `--mumps-mode` | `incore`（默认）、`ooc`、`blr` | MUMPS 内存内、外存或块低秩压缩。局部 MUMPS 不支持外存 |
| `--mumps-blr-tolerance` | 实数，`0 < t < 1`，默认 `1e-10` | 块低秩压缩容差，只在 `blr` 下生效。选择压缩不会关闭原线性残差检查 |
| `--precon` | `none`（默认）、`jacobi`、`ilu0`、`schwarz` | BiCGSTAB 或 GMRES 的预条件器。直接后端忽略非空预条件器并告警 |
| `--iterative-spmv` | `native`（默认）或 `mkl` | 迭代稀疏矩阵向量乘。显式 `mkl` 在无 oneMKL 的构建中报错，即使同时选了直接后端 |
| `--gmres-restart` | 正整数，默认 `30` | 仅 GMRES 的重启长度 |
| `--schwarz-subdomains` | 正整数，默认 `8` | Schwarz 请求子域数，实际数不超过系统行数 |
| `--schwarz-overlap` | 非负整数，默认 `1` | Schwarz 子域重叠层数 |
| `--schwarz-local-solver` | `pardiso`（默认）或 `mumps` | 仅 Schwarz 局部求解。须编入对应后端。局部 PARDISO 用内存内模式，局部 MUMPS 可用 `incore` 或 `blr` |

后端选择与依赖校验见[稀疏求解器工厂](../src/factory/SparseSolverFactory.cpp)。线程和批宽由环境控制，求解器没有 `threads` 命令行选项。对照实验须记录 `OMP_NUM_THREADS`、`MKL_NUM_THREADS`、`OMP_DYNAMIC`、`MKL_DYNAMIC` 及 `BPFEM_WCAWE_BATCH_WIDTH`。环境值不保证每阶段使用相同的实际线程数。详见[线程预算](optimization/parallelism-and-performance.md)与[多右端项和会话](architecture/solver-selection.md)。

## AWE 与 GAWE

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--awe-order` | 正整数，默认 `8` | `awe` 的目标 Padé 分母阶数 $q$，计算 $2q$ 个矩。目标 $[q-1/q]$，实际稳定阶数可能更低 |
| `--awe-expansion` | 正实数 Hz，默认输出区间中点 | AWE 单个展开点 |
| `--awe-field-pade` | 开关，默认关闭 | 为各场自由度分别构造 Padé，代替分别拟合输入、输出端口投影。展开点与输出频率不可位于任一模态截止点的不同分支 |
| `--gawe-order` | 正整数，默认 `12` | `gawe` 的局部矩数，线性相关方向可能被删去 |
| `--gawe-expansion` | 正实数 Hz，默认输出区间中点 | GAWE 单个展开点 |
| `--gawe-drop-tolerance` | 正实数，默认 `1e-10` | GAWE 基向量相对删列阈值 |

[AWE](optimization/awe-family/awe-skill.md)和 [GAWE](algorithms/gawe.md)都走双通道。GAWE 复用单点建模接口，使用自己的展开和删列选项，在线采用完整频率律。

## MGAWE

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--mgawe-model` | `taylor`（默认）、`chebyshev`、`residual`、`paper` | 决定频率模型、矩与投影。显式传入须选择 `--sweep mgawe`，各模型的输出限制见[矩阵选择](#如何选择矩阵与端口方程) |
| `--mgawe-points` | 正整数，默认 `3` | 固定均匀展开点数，或每列自适应展开点预算。固定 1 点取中点，多点含首末端。单频普通 Taylor 自动计划只用一个点 |
| `--mgawe-order` | 正整数，默认 `12` | 每点局部矩数。实际保留维数取决于相关方向和降阶过程 |
| `--mgawe-expansion` | 两个值，正实数 Hz 和正整数阶数，默认无 | 可重复，如 `--mgawe-expansion 9e9 5 --mgawe-expansion 10e9 6`。逐项追加并取代自动点数和局部阶数。固定模式专用，频率互异 |
| `--mgawe-drop-tolerance` | 正实数，默认 `1e-10` | 独立方向判别和全局基删列阈值 |
| `--mgawe-matrix-degree` | 整数 2 至 24，默认 `8` | 非 Taylor 的矩阵插值次数 |
| `--mgawe-rhs-degree` | 整数 1 至 24，默认 `8` | 非 Taylor 的右端插值次数 |
| `--mgawe-2001` | 开关，默认关闭 | 固定 Taylor 点构基，在线只用最后一个展开点的多项式，并使用共轭转置投影。显式展开时保留输入顺序 |
| `--mgawe-adaptive` | 开关，默认关闭 | 按当前 Taylor 多项式的相对残差选点，最大值严格小于 `1e-2` 时达标。点预算用完或没有新点也可停止 |
| `--mgawe-adaptive-true-residual` | 开关，默认关闭 | Taylor 构基，在线用原频率律。在可展开且未使用的超差点中优先选择真实残差最大者。非零激励、截止保护和点数预算均参与判定 |
| `--mgawe-true-residual-tolerance` | 正实数，默认 `1e-3` | 只配合真实残差自适应，参与选点与停止。与下节只报告的阈值用途不同 |

- **默认 Taylor** 用归一化波数变化量建立多项式。在线逐频选同一截止分支中最近的展开点，普通投影用 $V^T$。没有适用分支会报错。上表的 2001 模式和两种自适应三选一，也可全部关闭。两种自适应都不接受显式展开列表。起点是输出网格下标 `N/2`（从零起并向下取整），真实残差模式会寻找最近的合格点。查看分列的 `stopping_reason` 和未达标频率。
- **三种插值模式** 使用全带 Chebyshev–Lobatto 插值。`chebyshev` 取原始矩和 $V^T$，`residual` 取残差矩和 $V^T$，`paper` 取残差矩和 $V^H$。均需固定点、正带宽、带内展开、传播信号波端口，不能开启 2001 或自适应。双通道要求两个有效单模端口、仅首端激励。显式模态替换仅支持 `paper`，可在信号模之外保留倏逝模。
- **分列读数**以 `incident_<编号>/diagnostics.json` 的 `local_orders`、`expansion_frequencies_hz` 和 `rom_dimension` 判断每列实际工作。普通 MGAWE 矩阵根层的 `local_orders` 会合计在该次展开的各列局部矩数，不能当成单列阶数。

见[模型分派](../src/factory/SweepStrategyFactory.cpp)、[固定与自适应约束](../src/sweep/mgawe/MgaweSweep.cpp)、[分列构基](../src/sweep/mgawe/MgaweMatrix.cpp)与 [MGAWE 专题](optimization/awe-family/mgawe-skill.md)。

## WCAWE 与真实残差报告

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--wcawe-order` | 正整数，默认 `12` | 每列目标良条件基维数。提前终止时检查实际维数、原因和基诊断 |
| `--wcawe-drop-tolerance` | 正实数，默认 `1e-12` | 上三角 $U$ 对角及正交化中断阈值。与回代残差、正交性和递推残差的限值分开 |
| `--wcawe-expansion` | 兼容旧脚本，正实数 Hz，默认无 | **只记录并告警，数值被忽略**。展开点固定为实际输出频率首末算术平均，单点取该点 |
| `--wcawe-check-moments` | 开关，默认关闭 | 对已达到的阶数独立生成全阶矩，检查其到当前基的最大相对投影误差。超过 `1e-8` 会失败，增加回代工作量 |
| `--wcawe-residual-diagnostics` | 开关，默认关闭 | 仅 `wcawe`。逐频记录模型和原方程残差，增加场重构及算子计算。单传不设验收容差 |
| `--report-true-residual` | 正实数，默认未设 | 适用于 WCAWE、除真实残差自适应外的 MGAWE，以及 `projected`、`block`、`ritz` ALPS。以给定阈值检查真实相对残差，超差仍发布并报告 `unmet` |
| `--require-true-residual` | 旧别名，正实数，默认未设 | 与 `--report-true-residual` 行为相同并发出兼容告警，不能用作强制失败开关 |

矩阵路径每个入射列有自己的递推。`--wcawe-check-moments` 走独立逐列检查。MUMPS 支持必要时复用展开点分解做最多两次外部精化，原始与追加回代都计入成本。诊断和性能对照应固定检查开关。检查 `true_residual_acceptance` 及逐频结果，未评估、零右端和未达标不能当作通过。详见[展开点验收](../src/sweep/wcawe/WcaweExpansion.hpp)、[离线矩检查](../src/sweep/wcawe/WcaweOffline.cpp)、[WCAWE 专题](optimization/awe-family/wcawe-skill.md)和[残差口径](validation/residual-expectations.md)。

## ALPS

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--alps-model` | `block`（默认）、`ritz`、`projected`、`pade` | `block` 和 `ritz` 依赖 oneMKL。`pade` 为传统双边 Lanczos–Padé，`projected` 用右基投影完整方程。显式给此项须选 `--sweep alps` |
| `--alps-order` | 正整数，默认 `12` | `block`、`ritz` 的块步数上限，或 `pade`、`projected` 的标量 Padé 阶数。块步数、Ritz 对数目和投影维数分别记录 |
| `--alps-krylov-order` | 已弃用的正整数别名，默认无 | 映射到 `--alps-order`，两种写法不可并用 |
| `--alps-expansion` | 正实数 Hz，默认输出区间中点 | 指定单个展开频率。矩阵路径也核验展开点模态。新自适应要求展开点与中点之差至多为 $10^{-14} f_0$ |
| `--alps-adaptive` | 开关，默认关闭 | 旧双通道 `block` 或 `ritz` 的频带夹逼判据，不能与下列新自适应或完整矩阵合用 |
| `--alps-port-adaptive` | 开关，默认关闭 | 按幂基 Vandermonde 条件数选择端口模态尺度的 Chebyshev 拟合阶数 |
| `--alps-port-cond-max` | 大于 1 的实数，默认 `1e12` | 仅启用端口拟合时可传。首个条件数不小于阈值的候选被拒，取前一合格阶，首阶就失败则报错 |
| `--alps-port-max-order` | 3 至 63 的奇数，默认 `21` | 仅启用端口拟合时可传。从 3 起每次加 2，到上限仍合格时使用上限 |
| `--alps-eigen-adaptive` | 开关，默认关闭 | 连续检查带内 Ritz 谱、背景方向、全频完整复数 S 的变化和压缩误差。未满足条件时保留完整可用前缀 |
| `--alps-s-tol` | 正实数，默认 `1e-7` | 仅启用带内选模时可传。约束选模过程中的复数 S 最大绝对差，不能推断相对 Direct 或 HFSS 的总误差 |
| `--alps-response-guard` | 开关，默认关闭 | 仅启用带内选模时可传。允许采用 Ritz 残差有限但未通过严格 `1e-8` 判定的方向，仍须通过谱与响应检查。留意 `response_only` |

**旧双通道**复现传统分通道 Padé 时，写明 `--alps-model pade --s-output legacy`。只写 `--s-output legacy` 仍取 `block`。双通道投影模型须两个有效单模波端口、第一端口独立激励、全带和展开点都在截止以上。旧 `--alps-adaptive` 检查两侧已收敛根和带内未解根，`ritz` 无法认证覆盖或选不到合格方向时会失败。

**新自适应**的端口拟合和带内选模相互独立，可只开一项，也可同时开。要求 `--sweep alps --alps-model block --port-method tfe --tfe-formulation modal --tfe-modes-per-port 1`，矩阵输出，正带宽，中点展开。只开端口拟合仍使用固定块步路径。选模压缩的独立重投影预检若发现秩损失或响应不符，会恢复同一步未压缩的前缀并记录原因，已启用的端口拟合继续生效。查看 `alps_port_fit`、`alps_eigen_selection.accepted`、`status`、预检误差及实际维数。详见[双自适应判据](algorithms/alps-adaptive.md)、[传统双边路径](algorithms/lanczos.md)和[矩阵实现](../src/sweep/alps/AlpsMatrix.cpp)。

## VF

只在 `--sweep vf` 下可传本节选项。要求 oneMKL、无损体、真空数值单模波端口和完整 S 矩阵。常规拟合至少两个不同的正输出频点。不写场。全阶训练频率可以与输出网格不同。模型验证采用每个复数通道的 $|\widehat S-S|\le a+r|S|$。结果可在未达标时发布，须另读 `fit_accuracy`，探测模式还须看 `fit_assessment`。

| 参数 | 取值与默认 | 行为 |
|---|---|---|
| `--vf-poles` | 正整数，默认 `6` | 请求的共享极点数 $q$，实际数量可能更少 |
| `--vf-max-iters` | 正整数，默认 `10` | 每次拟合的极点迭代上限 |
| `--vf-sampling` | `fixed`（默认）、`adaptive`、`adaptive-probe` | 固定均匀训练、按固定留出点判停的自适应训练，或带预留盲检的探测采样 |
| `--vf-samples` | 整数，默认 `13` | `fixed` 的训练点数或 `adaptive` 的训练上限，须至少 $q+2$。`adaptive` 从 $q+2$ 点开始。`adaptive-probe` 禁止传入 |
| `--vf-check-points` | 非负整数，默认 `6` | 留出或盲检点数量。两种自适应至少 1。固定模式给 0 时 `fit_accuracy=not_evaluated` |
| `--vf-atol` | 非负实数，默认 `1e-4` | 复误差容限中的绝对项 $a$ |
| `--vf-rtol` | 非负实数，默认 `1e-2` | 复误差容限中的相对项 $r$ |
| `--vf-seed-count` | 至少 2 的整数，探测模式必填 | 初始种子频率数，含带边 |
| `--vf-seed-layout` | `uniform`（默认）或 `chebyshev` | 探测模式均匀种子或含两端的 Chebyshev–Lobatto 种子 |
| `--vf-max-gap-hz` | 正实数 Hz，探测模式必填 | 已观测频率间的最大允许间隔。盲检点不计入覆盖 |
| `--vf-solve-budget` | 正整数，探测模式必填 | 不同全阶求解频率的总预算，包括种子、补点、控制探点和预留盲检。每个频率仍求全部入射列 |
| `--vf-slope` | `off`、`all` 或 `cost`，默认不指定 | 仅探测模式可传。显式 `off` 为不取导数的配对入口。`all` 在合格非盲点尝试斜率，`cost` 按实测成本和预计收益选择，选点可受运行负载影响 |
| `--vf-diagnostic` | `derivative` 或 `reference`，默认关闭 | 独立运行全阶导数或全阶参考采样，无拟合。必须同时给诊断频率 |
| `--vf-diagnostic-hz` | 正实数 Hz 列表，默认无 | 单个值或逗号分隔的一个参数，如 `9.2e9,9.5e9`。可重复追加，排序后频率须在工程带内且互异 |

- **探测预算**。种子数、布局、最大间隔和全阶预算仅适用于 `adaptive-probe`。解析时检查至少覆盖种子及盲检，运行时还要求除去盲检后足以满足模型的最少训练点数。冻结后才做盲检。存在有限模型也可能返回覆盖、有效秩或控制探点未达标的结果。
- **斜率**。`all`、`cost` 仅用于原生参考面和阻抗，不能开启额外波端口端接。斜率要求每个端口 $f>1.01 f_c$，否则该点只采原值。普通无斜率拟合可在支持范围内进行矩阵参考面变换。
- **独立诊断**。只允许 `fixed`、原生参考面和阻抗、无额外模。不可同时传 `--sweep-points` 或 `--vf-slope`。单个参考频点可用 `reference`，点数上限不改变诊断列表。`derivative` 会另解各点正负 20、10、5 MHz 的中心差分样本，所有所需频率均须在频带内并满足截止保护。共用的固定模式参数校验仍生效。

拟合公式、最低训练样本数与判停见 [VF 专题](algorithms/vector-fitting.md)，诊断的补点与边界检查见[全阶诊断](../src/sweep/vf/VfFullOrder.cpp)。

## 维护与复核

[通用参数解析](../src/app/CommandLine.cpp)和[扫频参数解析](../src/app/CommandLineSweep.cpp)逐项读取参数，[组合校验](../src/app/CommandLineValidation.cpp)检查跨项约束。默认值来自[配置](../include/bpfem/core/SimulationConfig.hpp)和[ALPS 自适应选项](../include/bpfem/core/AlpsAdaptivity.hpp)。材料、模态、数值稳定性和资源条件还要由模型与算法检查。

新增选项时同步[帮助](../src/app/CommandLineHelp.cpp)、本页、[应用测试](../tests/application_tests.cpp)、相关专题及[变更记录](changes/README.md)。每个选项名在参数表首列独占一行。以下命令核对解析器中 `arg == "选项"` 的字面量、表中选项名和帮助中列出的名称。若改用注册表分派，需同步更新检查器。名称检查不覆盖默认值、取值、后端或求解语义，仍须运行[命令行正反例](testing/cli-smoke-tests.md)。

```powershell
python -B tests/cli_reference_tests.py
python -B scripts/check_cli_reference.py
python -B scripts/check_cli_reference.py --exe $exe
python -B scripts/check_doc_links.py
```
