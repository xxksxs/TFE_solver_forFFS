# BP-FEM 求解器整改与重构实施计划

**2026-12-14 · 审核完成 · 30/30**　08 完成调查，22、25 完成试验，三项均保留原生产行为。详见[分批验证记录](../../changes/2026-12-13-bpfem-review.md)。

**目标**　先消除可能算错模型、少算入射列或误读结果的风险，再把七种扫频策略的数学过程与配置、文件和统计分离，最后用同条件复测决定是否保留性能优化。

**架构**　前处理交付一份只读物理模型，各策略独立决定展开点、近似、递推、投影、选点和停止规则。共享有限元装配、线性求解和端口物理。输出端按需接收投影、已归一化的 S 矩阵或场数据。

**环境**　Windows x64、C++17、CMake、MSVC、oneMKL、可选 MUMPS、CTest、Node.js 和 Python。下文路径均相对 `bp_filter/`。

**执行依据**　[依赖方向](../../architecture/dependency-direction.md) · [工程参考](../../engineering-reference.md) · [回归清单](../../testing/regression-checklist.md) · [数值验证](../../validation/README.md) · [多端口约定](../../optimization/strategy-interfaces/n-port-s-matrix-plan.md) · [VF 取点](../../optimization/strategy-interfaces/2026-11-29-vf-adaptive-probe-plan.md) · [VF 导数](../../optimization/strategy-interfaces/2026-11-30-vf-derivative-sampling-plan.md)

## 优先级与批次

| 优先级 | 数量 | 交付条件 |
|---|---:|---|
| P1 高 | 9 | 基线可复现，输入、矩阵和诊断没有已知的静默误判。涉及策略选择的事项先给证据再决定 |
| P2 中 | 12 | 算法和公共模块职责清楚，数值有回归保护，先消除 WCAWE 可证明的冗余 |
| P3 低 | 9 | 仅保留经配对实测有收益的优化，整理构建依赖和维护资料 |

**建议顺序**　第一批 01–02，第二批 03–09，第三批 10–17，第四批 18–21，第五批 22–27，第六批 28–30。每项独立验收。P1 待决项只挂起受影响的行为变更，其余工作可继续。30 是整个项目收尾时的必做复核。

**开工边界**　审阅通过前不执行以下命令。整改期间不新增算法、支持域、命令行参数或 DLL，不改论文模式、物理默认值、相对误差公式和自动回退策略。缺陷修复、等价重构、性能试验分别交付。保留原始归档，不覆盖旧结果，不提交或推送远端。

**重点复核**　多端口少算列见 03，错误网格继续求解见 04，单位倍率和多 Setup 混用见 05，端口与边界冲突见 06，盲测几乎与训练重合见 08。每项先固化触发条件，再验证修复。

## P1　计算与验证可信度

- [x] **01 · 锁定工作树和历史证据**　负责人为集成维护者。记录分支、完整 HEAD、已修改和未跟踪文件清单及 SHA-256。审查时 HEAD 为 `72318cb`，仅导出提交会漏掉 VF、校准和测试等文件。另存源码快照，排除构建和算例产物。记录编译器、依赖、线程、输入和二进制哈希。验收时用快照单独配置，确认 CMake 引用的源码齐全。
- [x] **02 · 建立修改前回归基线**　依赖 01。执行附录 A 的两套构建、CTest、CLI 和归档检查。保存附录 B 使用的矩阵、诊断、计时、端口表和输入指纹。逐项登记通过、失败或环境受限。稀疏后端测试曾出现访问冲突，若复现则单独记录退出码、栈和后端，不把旧故障当作已复现。
- [x] **03 · 统一 Direct 默认输出**　依赖 02。修改 `src/app/Application.cpp` 的 `tryDefaultMatrix` 与 `scripts/s_matrix_smoke.mjs`。先验证普通双端口、四端口无 `--s-output` 时是否仅输出首列。按已有完整矩阵约定，受支持的单模传播端口默认结果须与显式 `matrix` 一致。检查单端口 1 项、双端口 4 项、四端口 16 项及每频点激励数，保留显式 `legacy` 和已有不支持配置的规则。检查历史脚本对默认目录和场文件的依赖，同步文档。
- [x] **04 · 防止坏网格被忽略**　依赖 02。检查 `src/io/NGMeshParser.cpp`、`src/fem/FEMAssembler.cpp` 和 `tests/io_parser_tests.cpp`。分别构造重复节点、坐标截断、引用缺失、重复顶点和退化四面体。对有效模型域内的非法输入，在求解前指出实体 ID 和原因。单独验证背景剔除、合法小单元及正常波导。保留原几何阈值，若需调整另报证据。
- [x] **05 · 严格区分单位、频段和输出点数**　依赖 02。检查 `src/core/Utilities.cpp`、`src/io/AEDTParser.cpp`、`src/app/Application.cpp`。复测积分线、去嵌入两处对同一长度的换算，覆盖 mm、cm、mil、in、无单位坐标和未知单位。已支持的量纲一致，不支持的明确拒绝。多 Setup 配对用不同频段和点数，确认显式 `--sweep-points` 独立生效，1 点取中点，旧 `--max-sweep-points` 兼容行为另测。频段表达式无法解析时不得悄悄落到默认频率。
- [x] **06 · 完成显式 PEC 边界校验**　依赖 04。检查 `src/io/PortFaceResolver.cpp`、`src/fem/FEMAssembler.cpp` 的 `collectPecConstrainedDofs`。用 `tests/io_parser_tests.cpp` 验证端口与 Perfect E 同面、显式面失配、Perfect E/H 冲突均被拒绝。正常外壁、内部显式 PEC、介质交界面和既有 Perfect H 行为保持一致，不把端口与壁面共边误判为同面。
- [x] **07 · 校正无源性诊断口径**　依赖 02。对照 `src/sweep/{Direct,Wcawe,Mgawe}Sweep.cpp`、`src/fastsweep/FastSweepDiagnostics.cpp` 与 `scripts/compare_s_matrix.py`。保留逐列功率指标，完整矩阵以现有比较器的最大奇异值复核，区分 `σmax−1` 与 `σmax²−1`。未计算不能解释成零误差。测试矩阵取两列均为 (0.8,0)ᵀ，各列功率 0.64，最大奇异值平方 1.28。复核 RefinedB 的 97.4–97.9 GHz，禁止修改 S 值。现有 JSON 字段若要变更语义，先确认兼容方案。
- [x] **08 · 核实 VF 盲测隔离**　依赖 02。检查 `src/sweep/VfProbeSampling.cpp` 的 `reserveBlindGrid`、`availableNear` 和 `tests/vf_probe_sampling_tests.cpp`。用 90–100 GHz、16 等距种子、5 盲点，令覆盖补点命中盲点中点，跟踪后续控制点晋升。分别记录最近频距、实际全阶求解数、冻结与盲测顺序。比较跳过冲突区间和在同一区间另选候选点的影响。未经确认不引入新间隔阈值、不改变选点策略。原 6 盲点正式组另作对照。
- [x] **09 · 修正计时和诊断数据来源**　依赖 02。检查 `src/sweep/WcaweSweep.cpp`、`MgaweSweep.cpp`、`FullOrderPortSampler.cpp`、`src/core/RunReport.cpp`。先复查 WCAWE 正交化耗时在历史 timing 中为 8.0190735 s、diagnostics 中为 0 的现象。让同一运行的同名总量来自同一份计时记录，按列可加的字段核对求和。分别开关残差和场输出，统一离线、在线、诊断及文件写入边界，避免重复累加。总耗时保留端到端口径。

## P2　结构重构、数值稳定和 WCAWE 优化

- [x] **10 · 拆分主程序与配置**　依赖 03、05、09。将 `src/app/Application.cpp` 的参数解析、运行编排、结果发布分别迁至 `CommandLine.cpp`、`SimulationRunner.cpp`、`RunPublisher.cpp`。将 `include/bpfem/app/Application.hpp` 中的选项分组到 `include/bpfem/core/SimulationConfig.hpp`，对接现有各算法 Options。两个工厂和 RunReport 不再包含应用入口头文件。核对帮助、默认值、非法组合、报告参数和发布路径。
- [x] **11 · 统一模型传入与生命周期**　依赖 10。由 `src/app/ModelBuilder.cpp` 组织网格、拓扑、材料、约束和端口准备。调整 `include/bpfem/sweep/ISweepStrategy.hpp` 和 `src/factory/SweepStrategyFactory.cpp`，同一模型只由一处注入。保留可独立调用的 `buildOffline/evaluate` 行为，模型寿命覆盖所有引用，求解器和缓存不跨不同模型误用。以两个不同网格连续运行验证。
- [x] **12 · 分开有限元和端口内部职责**　依赖 11。将 `FEMAssembler.cpp` 按单元积分、约束、仿射装配拆分，将 `PortModeSolver.cpp` 按特征求解、积分线、功率归一化拆分。沿用原数值求积、自由度和符号。对零阶、高阶波导逐项比较 K、M、A、各入射 RHS、截止频率、端口方向和 PEC 自由度。
- [x] **13 · 统一端口到 S 参数的数学约定**　依赖 11。复用 `src/post/ResultExtractor.cpp` 的场、投影和单位入射列入口。逐个核对 AWE、ALPS 的归一化、入射扣除和截止行为再迁移。保留 ALPS 原有通道范围。VF 已拟合的 S 矩阵不二次归一化。测试任意入射相位、非单位功率、积分线反向、通道置换、校准及零传播功率。不得要求 ROM 为每个 S 点重构全阶场。
- [x] **14 · 分离算法计算与文件输出**　依赖 09、10。将 `VfSweep.cpp`、`WcaweSweep.cpp`、`MgaweSweep.cpp` 等中的目录和文件操作迁至 `src/post/` 的专用写入器。拆分 `OutputWriter.cpp` 的 CSV、VTU 和场重构。保留训练、探点、盲测、斜率、模型、每列诊断及失败现场。验证无输出目录可进行普通内存计算，选场按需流式写出，写失败不发布成功记录，替换 CSV 仍被拒绝。
- [x] **15 · 分离公共与算法专属诊断**　依赖 09、14。拆分 `include/bpfem/fastsweep/FastSweepDiagnostics.hpp`、`src/fastsweep/FastSweepDiagnostics.cpp` 和 `src/core/RunReport.cpp`。公共计时、后端次数、逐列摘要各有唯一来源，算法专属指标仅由对应策略生成。维持旧 schema、历史读取和输出哈希契约。核对缺项、未评估、未达标、计算失败四种状态。
- [x] **16 · 按算法整理源码归属**　依赖 11、13、14。按 WCAWE、MGAWE、VF、Direct、AWE、GAWE、ALPS 分批整理 `src/sweep/` 与 `src/fastsweep/` 及对应头文件。WCAWE 独立拥有校正递推、U 子块和投影，MGAWE 独立拥有多点矩、全局基和投影选择，VF 独立拥有采样与拟合。保留 GAWE 的单点委托、Direct 与 VF 共用的全阶采样、通用 Taylor 及线性代数。每迁移一种即更新 CMake 并回归，保留 `mor/AlpsSweep.hpp` 兼容入口。
- [x] **17 · 明确构建依赖**　依赖 12、15、16。在 `CMakeLists.txt` 中先按基础、有限元、算法、结果输出、应用拆成内部目标，再收紧链接可见性。保留 `bp_fem_core` 兼容目标、可执行文件名、后端编译选项、运行库拷贝和源码指纹。消除反向依赖后再拆库。两套干净构建均通过，可用时另验 MUMPS。暂缓 DLL 拆分。
- [x] **18 · 稳定四面体梯度计算**　依赖 12。为 `src/core/Math.cpp::tetraGradients` 建立平移、缩放、顶点置换和方向反转测试。比较 1 μm 直角四面体在 0、1、10、100 m 偏移处的解析梯度，验证梯度和为零。再用局部边向量和 Jacobian 计算，核对正常模型单元矩阵、场和复数 S。单独交付数值变更。
- [x] **19 · 增量检查 WCAWE 正交性**　依赖 16。调整 `WellConditionedBasisBuilder.cpp::appendCandidate`，旧列不变时只检查新列与历史列及自身，保留历次最大误差、双遍 MGS 和终止规则。`tests/fastsweep_tests.cpp` 逐阶与完整 Gram 矩阵对照。Q16 每列检查内积从 1,496 次降至 136 次，计数不含 MGS。基向量、U、阶数及 S 不变。
- [x] **20 · 复用 WCAWE 全阶乘法**　依赖 19。核对 `FactorizedSolveSession.hpp`、`SolveResidual.hpp` 与 `PolynomialWcaweRecurrence.cpp`。只在 A₀、候选解、RHS 完全相同时复用乘积或残差向量。保留两处各自归一化、零 RHS、非有限值、失败和独立矩验证逻辑。直接及迭代后端分别测，正常四列 Q16 最多省 64 次稀疏乘法，不减少回代次数。
- [x] **21 · 缓存单元积分点基函数值**　依赖 12、18。在每个单元每个积分点只求一次各基函数及旋度，复用到上三角项。维持积分累加顺序。6 和 20 自由度的 11 点积分分别验证求值次数 462→66、4,620→220。对比局部矩阵、全局装配、首次装配时间和峰值内存。

## P3　性能试验与工程收尾

- [x] **22 · 降低 VF 重复体装配成本**　依赖 21。对 `FEMAssembler::assemble` 和 `SparseMatrix::add` 分别评估预存单元到 CSR 位置、复用无损 K/M 两个候选方案。一次只试一种，比较首点和后续点的装配时间、常驻内存和整轮峰值。保留约束及逐频端口项，禁止将无损优化用于有损算例。依据配对数据选择或放弃。
- [x] **23 · 减少 MGAWE 自适应基复制**　依赖 16。检查 `MgaweSweep::runMatrix` 中临时 `buildModel` 与 `GalerkinReducedModel::build` 的所有权。临时只读访问与最终移交分开，扩基前结束借用。验证提前停止、预算耗尽和多列异步选点。对照固定 3×12，测复制字节、峰值和逐列 ROM 维数。
- [x] **24 · 复用矩递推工作区**　依赖 19、20。检查 `PolynomialWcaweRecurrence.cpp`、`PolynomialMomentRecurrence.cpp` 和 `PolynomialPortMomentBuilder.cpp`。分开优化临时向量和纯端口高阶项，禁止跨入射列残留。对小矩阵逐阶比 RHS、局部矩、U 和重构残差，再对照大网格内存及时间。
- [x] **25 · 避免重复端口积分**　依赖 12、13。固定模态下预计算与频率无关的积分部分，归一化保留频率、材料、模式、参考面和符号约定。更换模态时失效。比较多频多列、集总、均匀介质及截止附近结果，复核 VF 斜率与现有差分参考。
- [x] **26 · 消除重复的降阶求解**　依赖 13、15、16。检查 `MgaweSweep::finishColumn` 所在逻辑及 `GalerkinReducedModel::evaluateMatrixColumn/reconstructField`。仅复用同频同列同一算子的坐标，禁止模型更新后沿用。开启真实残差或选场时复核求解次数、输出场、复数 S 和残差。无诊断时不得增加全阶重构。
- [x] **27 · 验证性能收益和内存代价**　依赖 19–26 中拟保留的改动。使用附录 B 配对复跑，按同配置交替运行基线和候选，记录原始值、中位数及范围。先做小网格筛选，大网格候选建议各 3 次，超出既有算力预算先报成本。时间差落在波动范围内只记为未证实，显著增内存须另行评估。
- [x] **28 · 整理回归入口和测试归属**　依赖 17。按模块拆分 `tests/fastsweep_tests.cpp`，保留六个现有测试入口的全部断言，核对 `CMakeLists.txt` 和 `scripts/` 中的 CLI、输出身份及归档测试。区分 Native 能力拒绝测试与 oneMKL 实际算法测试。核验每个新增回归能在对应旧实现上暴露问题。
- [x] **29 · 更新模块与数学映射**　依赖 16、17、28。同步 `docs/architecture/`、`docs/project-tree.md`、`docs/engineering-reference.md`、`docs/testing/`、`docs/validation/` 和变更记录。按算法列出公式、实现符号、公共依赖及测试。说明 GAWE 单点委托、ALPS 双通道范围、TFE 实际角色和已弃用入口。不要把拟议 DLL 写成已实现。
- [x] **30 · 独立复核与交付**　依赖各拟交付项。主审核者从新目录复跑附录 A 和受影响的 B，核对变更清单、输入和输出 SHA-256、逐通道差异及计时。按已通过、未通过、未执行、待决分别结项。记录每批恢复点及未跟踪源码归属。未授权不得提交或推送。

## 分工与执行规则

| 责任范围 | 主责项 | 交叉复核 |
|---|---|---|
| 集成和构建 | 01–03、10–11、16–17、28–30 | 数值人员核对策略选择和结果一致性 |
| 网格、FEM 与端口 | 04–06、12–13、18、21–22、25 | 算法人员核对单元矩阵、RHS 和端口投影 |
| 结果与诊断 | 07、09、14–15 | 集成维护者检查发布、失败路径和归档 |
| 快扫与降阶 | 08、19–20、23–24、26–27 | 独立审核者按同一输入复算，验证无跨列污染 |

**共享文件**　`Application.cpp`、`ISweepStrategy.hpp`、`CMakeLists.txt` 由集成维护者唯一写入。`FEMAssembler.cpp` 由 FEM 负责人维护，`RunReport.cpp` 和诊断序列化由结果负责人维护。测试拆分前，`fastsweep_tests.cpp` 由集成维护者统一合入。可并行准备独立测试，文件迁移与同一模块的数值改动串行。

**每项操作**　先记录旧行为及证据。修复先写失败回归，确认能触发后做最小修改。结构调整先建立等价测试，纯移动与逻辑改动拆开。复跑目标测试、检查差异、交叉复核后再勾选。每项留下编号、文件和符号、命令、输入摘要、结果路径、差异解释、复核人和恢复点。

**回退**　相同工具链和输入的纯迁移优先核对数值 CSV 逐字节一致。浮点运算次序发生变化时，逐元素核对复数差、既有容差、矩阵范数、残差和端口映射。没有既定容差的差异先解释并审核，禁止临时放宽阈值。出现丢列、索引或极性改变、未解释的数值漂移、额外全阶求解、错误发布或崩溃时暂停该项，只撤回本批修改，保留原工作树和失败证据。

## 附录 A　待执行的低成本回归

下列命令在 `bp_filter` 的 PowerShell 中分段执行。每条检查退出码，失败保留现场。环境参考 [既有构建记录](../../changes/2026-11-26-hfss-review-repair.md)。每次使用新目录，不沿用历史二进制。

```powershell
$Run = Join-Path $PWD ("tmp/review-" + [guid]::NewGuid().ToString("N"))
$Mkl = 'C:/Program Files (x86)/Intel/oneAPI/mkl/2025.3'
$env:PATH = "$Mkl/bin;$env:PATH"
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
cmake -S . -B "$Run/native" -G 'Visual Studio 18 2026' -A x64 -DBPFEM_USE_MKL=OFF -DBPFEM_USE_MUMPS=OFF
cmake --build "$Run/native" --config Release -- /m:1 /nodeReuse:false
ctest --test-dir "$Run/native" -C Release --output-on-failure
cmake -S . -B "$Run/mkl" -G 'Visual Studio 18 2026' -A x64 -DBPFEM_USE_MKL=ON -DBPFEM_REQUIRE_MKL=ON -DBPFEM_USE_MUMPS=OFF "-DMKL_DIR:PATH=$Mkl/lib/cmake/mkl"
cmake --build "$Run/mkl" --config Release -- /m:1 /nodeReuse:false
ctest --test-dir "$Run/mkl" -C Release --output-on-failure
$Exe = "$Run/mkl/Release/bp_fem_solver.exe"
& $Exe --help
node scripts/s_matrix_smoke.mjs --solver $Exe --out "$Run/matrix"
node scripts/true_residual_acceptance_smoke.mjs --solver $Exe --out "$Run/residual"
node scripts/vector_fitting_smoke.mjs --solver $Exe --native-solver "$Run/native/Release/bp_fem_solver.exe" --out "$Run/vf"
python -B scripts/s_matrix_io_smoke.py -v
```

**验收口径**　两套配置须实际发现并执行测试。现有六组分别覆盖快速扫频、VF 拟合、VF 探点、输入、校准、稀疏求解。核对矩阵脚本是否隐含依赖旧 Direct 默认值，旧工作流用显式 legacy 夹具，另测新默认。保留波导近展开点与远离展开点检查，真实残差超差只报告，仍输出结果。不得按残差自动增阶、提前停阶或回退。数值秩退化、奇异、非有限值与真实残差超差分开报告。不得把未运行的后端列为通过。

## 附录 B　待执行的 RefinedB 数值与性能对照

使用 IOStructure RefinedB，406,035 个四面体，网格 SHA-256 为 `13f3850106841fdcd8757b742162711abfefe258bf78e51c4e7c3f0e2f516adf`。先核对配对文件、四个物理端口、主模、极性、参考面和输入哈希。以下命令继承附录 A 的 `$Exe`、`$Run`，每轮更换输出根。

```powershell
$Bench = (Resolve-Path '../../benchmark').Path
$Case = "$Bench/IOStructure_406035/project"
$Pair = "$Bench/comparisons/2026-11-26-ios-hfss-parity-modal/pairing/refinedb-input-pairing.txt"
Get-FileHash -Algorithm SHA256 -LiteralPath "$Case/current.ngmesh"
$env:OMP_NUM_THREADS = '4'
$env:MKL_NUM_THREADS = '4'
$BaseArgs = @('--aedt', "$Case/IOStructure.aedt", '--mesh', "$Case/current.ngmesh",
  '--input-pairing', $Pair, '--sweep-points', '101', '--linear-solver', 'direct',
  '--pardiso-mode', 'incore', '--basis-order', '0', '--port-method', 'numerical',
  '--wave-port-extra-modes', '0', '--s-output', 'matrix', '--no-write-all-fields')
& $Exe @BaseArgs --sweep wcawe --wcawe-order 16 --out "$Run/refinedb-wcawe"
& $Exe @BaseArgs --sweep mgawe --mgawe-points 3 --mgawe-order 12 --out "$Run/refinedb-mgawe"
& $Exe @BaseArgs --sweep vf --vf-sampling adaptive-probe --vf-poles 22 --vf-max-iters 60 --vf-seed-count 16 --vf-seed-layout uniform --vf-max-gap-hz 1e9 --vf-solve-budget 30 --vf-check-points 6 --vf-slope off --out "$Run/refinedb-vf"
```

| 检查项 | 比较方式 |
|---|---|
| 完整矩阵 | 90–100 GHz 共 101 点，每点 16 个复数元素，共 1,616 项。按频率、接收、入射配对。核对 S11、S21、主通道 S31 及其余 13 通道 |
| WCAWE | 95 GHz 单展开点，每列 Q16。正常基线预期 1 次数值分解、64 个 RHS。分开记录每列实际维数及终止原因 |
| MGAWE | 固定 90、95、100 GHz，每列 3×12。正常基线预期 3 次分解、144 个 RHS。区分递推阶数和保留维数 |
| VF | 分列训练、控制、晋升、冻结后盲测与实际不同全阶频点。晋升点不重复计费。斜率相关变更才按同配置另跑 all 和 cost，记录决策分支及实际成本 |
| 误差 | 内部以同网格同频点复数 S 核验，优先复用已核验的稀疏 Direct 参考。跨软件仅与 HFSS 保存的 Modal Fast Sweep 按既有幅值相对误差口径比较，保留零参考值处理。不安排全带 Direct 扫频 |
| 性能 | 同一机器、构建、线程、网格、输出范围和诊断开关。记录首点装配、符号分析、数值分解、RHS、正交化、投影、离线、在线、诊断、文件输出、总耗时和进程峰值工作集 MiB。子阶段不可重复相加 |

**历史证据仅供定位**　[WCAWE 计时](../../validation/historical-evidence.md#refinedb-wcawe-timing-20261127) · [WCAWE 诊断](../../validation/historical-evidence.md#refinedb-wcawe-diagnostics-20261127) · [MGAWE 配置](../../validation/historical-evidence.md#refinedb-mgawe-20261127) · [VF 九次核验](../../../tmp/vf-derivative-20261130/refinedb/verified/comparison-audit.json)。本地历史文件可能未纳入 Git，执行 01 时记录其实际可用性。后续复验结果见[分批验证中的 RefinedB 最终数值结果](../../changes/2026-12-13-bpfem-review.md#refinedb-最终数值结果)。
