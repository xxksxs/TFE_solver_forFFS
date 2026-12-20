# 工程与自动化参考

从[项目首页](../README.md)起步。本页说明如何选定输入、运行路径、复核对象和归档范围。具体参数及默认值由 [CLI 参考](cli-reference.md)维护，输出字段和格式由[输出约定](primitives/output.md)维护。

| 任务 | 首选入口 | 最先核对 |
|---|---|---|
| 换机或管理本地资料 | [工作区初始化与迁移](development-workflow/workspace-migration.md) | 区分正式检出、私有备份和另行安装的依赖 |
| 安装、构建与运行 | [构建检查](testing/build-checks.md) · [命令行](cli-reference.md) | 实际编入的后端与运行库 |
| 复现一组小算例 | [最小配对算例](algorithms/README.md#最小配对算例) · [命令行验证](testing/cli-smoke-tests.md) | 原夹具声明两个模式，矩阵例用单模副本 |
| 检查工程与网格 | [配对清单](cli-reference.md#配对清单) · [网格约定](primitives/mesh.md) · [端口校验](validation/port-validation.md) | 设计、设置、材料、端口 ID、方向、频率和输入哈希 |
| 选全阶或降阶方法 | [算法专题](algorithms/README.md) · [公式和代码](architecture/algorithm-map.md) · [后端选择](architecture/solver-selection.md) | 端口方程、有效入射列、实际维数、停止原因 |
| 读取和比较结果 | [输出约定](primitives/output.md) · [同网格复核](#同网格复核) · [HFSS 比较](#hfss-比较) | 最终目录、输出哈希、单位、参考面、通道映射、误差口径 |
| 新建归档或查旧记录 | [归档](#归档) · [历史原件与回放](#历史原件与回放) | 区分本次成功发布的目录、历史原路径和可独立回放的输入 |

## 输入、求解与输出数据流

```text
AEDT + NGMesh [+ input pairing]
    → Application / CommandLine → RunPublisher.begin
    → SimulationRunner → ModelBuilder / PortSetup
    → ProjectDefinition + Mesh + EdgeTopology + PortModeSolver + FEMAssembler
    → SparseSolverFactory + SweepStrategyFactory → SweepContext
    → Direct、全阶采样与 VF，或 AWE / GAWE / MGAWE / WCAWE / ALPS
    → 复数 S、可选场、诊断与计时 → RunPublisher.writeResults / complete
    → result_<SWEEP>[_MATRIX] 或带独立标识的同级目录
```

工程定义物理条件，网格提供有效体和表面拓扑，端口映射后才能判断矩阵是否可用。完整矩阵的各列是独立单位入射。双通道沿用工程第一端口的激励。HFSS 的 CSV、Touchstone 文件只参与外部比较。详见[应用入口](../src/app/Application.cpp)、[运行调度](../src/app/SimulationRunner.cpp)与[模型构建](../src/app/ModelBuilder.cpp)。

## 构建配置

仓库采用 CMake 和 C++17。用新目录分开存放 Native、oneMKL、MUMPS 及组合构建。依赖发现、DLL、版本和验证命令见[构建检查](testing/build-checks.md)。

### oneMKL/PARDISO

`BPFEM_USE_MKL=ON` 启用查找。基准要求 PARDISO 时同时设 `BPFEM_REQUIRE_MKL=ON`，核验实际 `build` 及 `linear_solver_backend`。MUMPS 由 `BPFEM_USE_MUMPS` 独立控制。

### 无 MKL

关闭 oneMKL 后，`auto` 选择 BiCGSTAB。可用时单独选择 MUMPS。Block/Ritz ALPS 与 VF 仍要求 oneMKL。无依赖构建的拒绝用例只能验证不支持时的行为。

### VTU 兼容选项

`BPFEM_OUTPUT_PARAVIEW` 控制 VTK Lagrange 四面体写出。默认兼容 VisIt 的一、二阶采样。三阶采样须开启此构建选项。场采样阶次不改变有限元基阶或 S 参数。

## CLI 基本约定

- 明写 `--aedt`、`--mesh` 和独立的 `--out`。**不能直接把默认的 `wg_bp_filter.aedt` 和仓库根目录的 `current.ngmesh` 当成同一算例。** 后者配套 `IOStructure.aedt`。有配对证据时使用 `--input-pairing`。
- `--sweep-points 1` 取带中点，`--max-sweep-points 1` 走 Setup 单点规则。需要同频对照时先核对实际写入的 Hz 列。说明和小算例见 [CLI 参考](cli-reference.md#输入与频率)。
- AEDT 可能混有二进制数据。保留原始字节和哈希，不用文本重编码改工程。频率必须有支持的单位。积分线无单位坐标按网格单位处理。非零去嵌距离要有明确长度单位，长度后缀见[工程量解析](../src/core/Utilities.cpp)。
- 保留的表面三角形必须对应有效四面体的完整面。只有符合背景与已排除 PEC 条件、未分配端口或显式物理边界的孤立三角形才会在映射后被移除。其余不一致应检查原网格与导出过程。见[拓扑检查记录](changes/2026-12-17-mumps-wcawe-stability.md)。

## 扫频策略

### 原生多端口基准

[单次全矩阵验收](../scripts/run_native_matrix.py)要求每一频率的全部接收行和入射列。先核对[策略、端口与输出组合](cli-reference.md#如何选择矩阵与端口方程)。显式写明 `--s-output matrix`，检查 `s_matrix_ports.json` 的物理通道和 `s_matrix.csv` 的 $F P^2$ 个复数。$F$ 为输出频点数，$P$ 为物理信号端口数。兼容 CSV 只含第一列的 S11、S21，不能证明所有列齐全。参见[多端口验证记录](changes/2026-12-19-native-matrix.md)。

### Direct

逐频全阶计算。普通路径可处理已支持的各向同性体导电率、电损耗角正切和磁损耗角正切，须有有效材料归属。明确使用旧首列和旧场接口时传 `--s-output legacy`。降阶基准需在同一网格、基阶、端口方程及频点下用 [Direct](algorithms/direct.md) 计算复数参考。

### AWE

普通 [AWE](optimization/awe-family/awe-skill.md) 拟合两路端口投影。`--awe-field-pade` 切换到逐自由度 Padé。两种路径的可用场和计算量不同。

### GAWE

[GAWE](algorithms/gawe.md) 复用单点 MGAWE 的建模接口，采用自己的展开选项和原频率律在线投影，输出双通道。

### MGAWE

[MGAWE](optimization/awe-family/mgawe-skill.md) 默认每列 3 个均匀展开点，每点 12 个局部矩，使用波数 Taylor 多项式。`--mgawe-model paper` 选择 Chebyshev 插值、残差矩和共轭转置投影。固定点、两种自适应与显式模态替换的限制见[参数表](cli-reference.md#mgawe)。比较时逐列核对展开点、完成的局部矩数与最终保留秩。

### WCAWE

[WCAWE](optimization/awe-family/wcawe-skill.md) 在求解候选向量前做上三角校正，单个展开点固定为实际输出区间中点。`--wcawe-expansion` 仅保留兼容告警。独立矩检查、残差核验和基准计时分开安排。见[实现约束](optimization/awe-family/wcawe-implementation-skill.md)与[回代精化记录](changes/2026-12-17-mumps-wcawe-stability.md)。

### VF

[Vector Fitting](algorithms/vector-fitting.md) 对所有通道共同拟合极点。数值波端口、无损体、完整矩阵且不写场。`fixed` 用固定训练网格，`adaptive` 用固定留出集判停，`adaptive-probe` 把探点与盲检计入全阶频率预算。`--vf-slope` 是探测模式的导数试验选项。`--vf-diagnostic` 只执行给定频率的全阶诊断。见[参数和示例](cli-reference.md#vf)、[初版验证](changes/2026-11-28-vector-fitting-sweep.md)、[探点方案](optimization/strategy-interfaces/2026-11-29-vf-adaptive-probe-plan.md)和[斜率方案](optimization/strategy-interfaces/2026-11-30-vf-derivative-sampling-plan.md)。

### ALPS

[Block ALPS](optimization/alps-sweep/README.md) 默认固定 12 个块步并要求完整矩阵。`--alps-model pade --s-output legacy` 复现传统双边路径。显式模态替换下的[端口拟合与带内选模](algorithms/alps-adaptive.md)可独立启用，与旧 `--alps-adaptive` 分开。先检查拟合阶数、选模是否接受和回退原因，再解释最终维数与时间。

## 端口方法

数值模、矩形解析 TE10 与 TFE 的几何要求见[端口专题](algorithms/ports.md)。`--port-method tfe` 缺省仍是数值多模外积，显式替换还需 `--tfe-formulation modal`。输出比较沿用 `tfeFormulation` 区分方程。缺少该字段的旧记录按 `legacy` 解释。见 [TFE 专题](optimization/transfinite-element/README.md)。

- 每个端口独立映射网格面。显式 PEC 不能覆盖端口三角面，允许与端口共边。外表面 Perfect H 为自然边界，不能与端口共边。Radiation 和未支持的 AEDT 边界在装配前拒绝。见[边界与端口记录](changes/2026-11-26-hfss-review-repair.md)。
- 显式 TFE 的附加模须全带倏逝。普通数值 Direct 或 VF 的 `--wave-port-extra-modes` 则加载无激励端接，在截止以下为衰减项、截止处系数为零、截止以上可带走功率。输出仍只覆盖各主模，评价能量守恒须说明观测通道。见[附加端接记录](changes/2026-11-30-wave-port-termination.md)。
- 对照之前同时核对积分线方向、极性、参考面、参考阻抗、功率归一化和物理通道顺序。缺少证据时显式标出无法核验的项目，不能仅根据幅值曲线认定端口方向正确。

## 线性求解器约定

`--sweep` 决定需要哪些全阶问题，`--linear-solver` 决定稀疏系统后端。显式 `direct` 指 PARDISO，`mumps` 指多波前直接法。BiCGSTAB、GMRES 可配 Jacobi、ILU(0) 或 Schwarz，直接求解忽略预条件器。构建依赖、外存、BLR、SpMV 与批量回代的实际限制见[后端选择](architecture/solver-selection.md)和[参数表](cli-reference.md#稀疏求解器)。

## 结果目录与文件

以终端的 `Output directory` 和 `run.json` 的 `result_directory` 定位本轮发布结果。首次使用 `result_<算法>` 或 `result_<算法>_MATRIX`，同名时另加运行标识。读取前检查目录已完成发布、`status=ok`，按[输出约定](primitives/output.md)核验网络参数、时间、诊断和输入身份。`.bpfem-pending-*` 及含 `run.json.pending` 的目录不可当作成功结果。已开始记录的失败运行可查 `run.log`、`run.crash.log` 和 `status=fatal`。

| 问题 | 核对位置 |
|---|---|
| 拿到的是哪组 S | 双通道 schema 3 看 `s_parameters.csv`。矩阵 schema 4 看原生 `s_matrix.csv` 与 `s_matrix_ports.json`。参考面或阻抗变换另写 `s_matrix_calibrated.csv`。单端口矩阵不产生双通道兼容表 |
| 是否满足精度目标 | 看 `diagnostics.json` 及有分列输出时的 `incident_<编号>/diagnostics.json`。`true_residual_acceptance=unmet` 表示超差仍发布。VF 还要看留出、覆盖、有效秩与控制点 |
| 是否生成了场 | 矩阵默认只算网络参数。逐频或只写末频、端口列及双通道各分支差异见[场选项](cli-reference.md#端口与输出) |
| 真实执行了多少工作 | 看 `timing.json` 与后端统计。分清符号分析、数值分解、回代向量数和回代调用数。一次调用可能处理多列。完整矩阵的共享工作不能重复累计 |
| WCAWE 是否精化 | 看 `basis_condition.csv` 与有逐项记录时的 `wcawe_linear_solves`。按列检查初始、最终残差和修正步数。`wcawe_logical_rhs_count` 含可选独立矩检查，实际回代量还需加 `wcawe_refinement_rhs_count` |
| 功率检查是否充分 | `max_passivity_error` 检查原生各列的正功率超量，未评估为 `null`。列检查不涵盖所有叠加入射。最大奇异值的幅值超量和平方后的功率超量分开报告 |

**时间和内存边界**。总时间从参数解析前开始，到[结果发布器](../src/app/RunPublisher.cpp)写完结果并记录日志摘要后采样，同时读取进程峰值工作集。关闭日志、最终时间与运行报告写入、目录发布发生在采样之后。逐频上报的装配和求解合计与降阶的 `offline_build_s`、`online_sweep_s` 分开读，正交化、投影等分项不能重复加总。

普通 MGAWE 和 WCAWE 矩阵在线开销包含按需场重构，排除写出回调及只供报告的残差计算。自适应选点所需的残差属于建模成本。Block ALPS 矩阵的在线部分累计逐频约化求解与复数矩阵形成，排除可选场重构、诊断和写出。自适应重投影预检计入离线。投影后释放全阶数据时的工作集不能代表整个进程峰值。

## 同网格复核

推荐用 [compare_runs.py](../scripts/compare_runs.py) 复算两个已发布目录。把 `$direct` 和 `$candidate` 设为实际目录，比较结果单独写入新目录。

```powershell
$comparison = Join-Path $PWD ('tmp/compare-' + [guid]::NewGuid().ToString('N'))
python -B scripts/compare_runs.py $direct $candidate --out $comparison
```

先核对 `summary.json` 的 `configuration_differences`、`timing_exclusions` 和实际通道范围，再读 `errors.csv`。默认要求相同工程、网格、配对证据和频率。`--shared-only` 只取相同频点，不会重算对应子集的耗时。`--first-column` 仅比较 S11、S21，双通道与完整矩阵不能据此宣称等工作量。`--allow-discretization` 用于明确计划的基阶或端口离散对照。近零点结合绝对误差，峰谷位置是采样网格上的极值。详见[比较口径](algorithms/README.md#符号和比较口径)。

## HFSS 比较

仓库内 [wg_bp_filter_S_parameters.csv](../wg_bp_filter_S_parameters.csv) 对应 40–43 GHz，[IOStructure_S_parameters.csv](../IOStructure_S_parameters.csv) 对应 90–100 GHz。两表都只有 S11、S21 的线性幅值，不能用来复核相位或其余矩阵通道。跨软件的参考方式和网格单独记录。

### 双通道幅值

[通用比较脚本](../scripts/compare_with_hfss.py)需要 NumPy、pandas 和 Matplotlib。以下命令假设 `$runDir` 指向已确认配套的波导滤波器结果。可重复传 `--solver`，或以 `--batch-root` 指向仅存同一批次结果的目录。

```powershell
$comparison = Join-Path $PWD ('tmp/hfss-' + [guid]::NewGuid().ToString('N'))
python -B scripts/compare_with_hfss.py wg_bp_filter_S_parameters.csv $comparison `
    --solver "Direct=$runDir/s_parameters.csv"
```

`--allow-physical-variation` 用于明确安排的端口或离散差异，`--interpolate` 用于共同频带内的插值，均需在比较记录中说明。旧版 `--allow-legacy` 只在工具支持的历史格式下使用。保留 `legacy-unverified`、`legacy-path-only` 或 `legacy-csv-only` 标记，不能绕过当前运行的哈希不符。

HFSS 双通道表需要明确的频率单位（Hz、kHz、MHz、GHz）和线性幅值列，例如 `mag(S(1,1))`、`mag(S(2,1))` 或 `S11_mag`、`S21_mag`。原表的 dB 列不能直接当线性值使用。为保护参考列，求解标签必须唯一，禁用 `hfss`。3 dB 带宽取首个全局传输峰所在连续采样段，另记合格段数。若峰值为零，则无可定义的相对带宽。段边界是输出采样频率，未推算采样间的真实截止点。

[IOStructure 历史工作流](../scripts/compare_ios_fastsweeps.mjs)默认读取 AWE、GAWE、MGAWE 和 WCAWE 的双通道目录，检查 101 个输出点。`--include-alps` 可加入 ALPS，`--direct` 另走 MGAWE、WCAWE 对 Direct 的复数检查，两者互斥。重跑时传 `--run WCAWE=<实际目录>` 等参数，使用此入口前确认旧式目录与基诊断布局匹配。当前完整矩阵优先使用全通道工具。 两个历史入口均对现代报告逐文件校验计时、根和各入射诊断以及 WCAWE 基条件文件。检查结果写入 `sidecarVerification`。旧档缺此绑定时标记 `legacy-unverified`。矩阵模式的历史图和条件表只解释第 1 入射列，完整矩阵另查各 `incident_i`。

### 完整矩阵幅值

[Touchstone 比较](../scripts/compare_s_matrix.py)读取原生 HFSS `.sNp`。下例仅当四端口顺序确实相同时适用。`$reference` 指向参考文件，`$runDir` 为本次已发布的完整矩阵目录。

```powershell
$comparison = Join-Path $PWD ('tmp/matrix-' + [guid]::NewGuid().ToString('N'))
python -B scripts/compare_s_matrix.py --solver-run $runDir --hfss $reference `
    --port-map 1,2,3,4 --out $comparison
```

`--port-map` 按 HFSS 文件索引列出对应 BP-FEM 通道编号。默认要求明确的模态标记和未重归一化数据，不接受固定参考阻抗头。文件头检查不能证明参考面与极性一致。参考定义不同或不明时，`--descriptive-only` 只作描述性对照。`s_matrix_comparison.json` 记录逐通道最大幅值差、相对二范数、BP-FEM 的复数互易差与最大奇异值。参见[原生矩阵记录](changes/2026-11-25-n-port-s-matrix.md)。

### 归档

[归档工具](../scripts/archive_run.py)接收成功的 schema 3 或 4 运行。`$caseDir` 必须已有 `project/` 和 `results/`，`$aedtName` 为 `project/` 直接子文件的名称。工程和网格参数均不能含目录分量。`$label` 是未使用的单级目录名。默认网格为 `current.ngmesh`，其他名称用 `--mesh` 指定。

```powershell
python -B scripts/archive_run.py $runDir $caseDir --label $label --aedt $aedtName
```

工具检查输入与算例的字节身份、相关输出和已有的运行摘要绑定，再逐文件核对并写出 `SHA256SUMS.txt`。归档时补记参考数据来源、端口映射、线程与精度目标。历史资料中未记录的指标保留为空。

### 历史原件与回放

[输出完整性](primitives/output.md#完整性检查)规定当前报告绑定哪些文件。上面的 [archive_run.py](../scripts/archive_run.py) 为已发布的运行新建算例归档。查询历史原件时，从[证据索引](validation/historical-evidence.md#如何核对原件)取相对 `TFE-FEM-solver/` 的原路径与摘要。配套工作区可在 `TFE-Direct/` 下使用本机只读工具。

| 要查的范围 | 操作和判读 |
|---|---|
| 一份历史文件 | 按索引示例传原路径与 `--sha256`。`in_place` 表示原件仍在，`archived` 表示查到包内成员。核对返回的字节数、摘要和批次 |
| 整合账本 | `python -B -X utf8 项目管理/维护/lookup_evidence.py --ledger` 核对[整合清单](engineering/README.md#证据位置)。单项路径须加 `TFE-Direct/integrate20/` 前缀 |
| 三例原生矩阵批次 | `python -B -X utf8 项目管理/维护/lookup_evidence.py --native` 使用 `exp7Native/manifest.csv` 与 `native-matrix-data.zip`。该包按清单的 `member` 定位，有独立于旧运行包的目录结构 |

仅检出源码时没有本机工具或实验包。缺项记为未核，遇到摘要冲突保留冲突记录。核对单个归档成员只能确认该文件身份。回放旧批次还需原工程与配套网格、实际命令、程序与依赖、线程环境和所用参考数据。先核对[旧批次资料](validation/asset-inventory.md#复验与整理操作)和[参数兼容性](cli-reference.md)，改用独立输出目录。改用新程序时单列版本差异，旧报告缺少的启动参数或摘要不回填。

## 模块边界

[模块布局](architecture/module-layout.md)说明对象目标、`bp_fem_core` 静态库与可执行程序的关系。[依赖方向](architecture/dependency-direction.md)说明所有权和跨层接口。应用层负责编排和发布，工厂负责策略与后端路由，算法层消费模型及求解会话，后处理负责提取和写出。扩展时从对应接口和[项目树](project-tree.md)定位改动，避免把具体后端接入应用入口。

## 测试与提交前检查

1. 运行[模块依赖检查及正反例](architecture/dependency-direction.md#依赖检查)、[参数与帮助检查](cli-reference.md#维护与复核)以及[构建配置对应的 CTest](testing/README.md)。记录实际启用项与未覆盖能力。
2. 数值改动检查同网格 Direct、带端与展开点的复数 S、矩或 Lanczos 递推残差、基正交性、删列与终止语义。另查[独立误差和适用域](validation/README.md)及 [AWE 系列验收](optimization/awe-family/validation.md)。
3. 性能对照固定输入、频率、基阶、端口方程、输出列和场选项、[线程预算](optimization/parallelism-and-performance.md)。分开统计[数值分解、回代列数与调用次数](architecture/solver-selection.md#direct-的多右端项)、全程耗时和峰值。基准结果与误差需一起记录。

## 文档阅读顺序

[文档入口](README.md) → [架构](architecture/README.md) → [物理与数值原语](primitives/README.md) → [算法专题](algorithms/README.md) → [测试](testing/README.md)与[验证](validation/README.md)。修改前阅读[开发流程](development-workflow/README.md)，交接时登记[变更记录](changes/README.md)。
