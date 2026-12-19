# 工程与自动化参考

本文承接根目录 README 中不适合首次阅读的工程细节，供维护者、测试脚本和 AI 编码助手查询。项目用途、动机和主要能力请先阅读 [README](../README.md)。

## 输入、求解与输出数据流

```text
AEDT project + NGMesh tetrahedral mesh
        |
        v
AEDTParser + NGMeshParser + PortFaceResolver
        |
        v
ProjectDefinition + Mesh + EdgeTopology
        |
        v
PortModeSolver / AnalyticPortBuilder / TransfiniteElementBuilder
        |
        v
SimulationModel -> FEMAssembler + port modes + ResultExtractor
        |
        +--> DirectSweep / VfSweep -> full-order sampling -> Direct S or VF model
        |
        +--> AWE / GAWE / MGAWE / WCAWE / ALPS -> reduced model
        |
        v
ResultExtractor / VF evaluation -> calibration -> post writers -> RunPublisher
        |
        v
result/result_<SWEEP>[_MATRIX]/
```

HFSS CSV 只作为外部参考，不参与有限元矩阵装配。网格和自由度来自 `current.ngmesh`。

## 构建配置

项目要求 CMake 3.20、C++17 和支持 C++17 的编译器。Windows 推荐 Visual Studio 2022。

### oneMKL/PARDISO

```powershell
cmake -S . -B build_pardiso -DBPFEM_USE_MKL=ON
cmake --build build_pardiso --config Release
```

`BPFEM_USE_MKL` 默认开启。CMake 找不到 MKL 时会输出警告并退回 BiCGSTAB；需要 PARDISO 时应从 oneAPI 环境配置，或显式设置 `MKL_DIR`。

### 无 MKL

```powershell
cmake -S . -B build -DBPFEM_USE_MKL=OFF
cmake --build build --config Debug
```

### VTU 兼容选项

`BPFEM_OUTPUT_PARAVIEW=ON` 输出 ParaView 风格的 VTK Lagrange tetrahedron。默认关闭时，一阶/二阶场输出采用更兼容 VisIt 的单元类型。该选项不影响 S 参数。

## CLI 基本约定

```powershell
bp_fem_solver.exe `
  --aedt <project.aedt> `
  --mesh <mesh.ngmesh> `
  --basis-order 0|1 `
  --port-method numerical|analytic|tfe `
  --linear-solver auto|direct|bicgstab|gmres|mumps `
  --sweep direct|awe|gawe|mgawe|wcawe|alps|vf `
  --out result
```

主要参数：

| 参数 | 含义 |
|---|---|
| `--aedt` | AEDT 工程文件路径 |
| `--mesh` | NGMesh 网格路径 |
| `--input-pairing` | 在导入时校验 AEDT 和 NGMesh 的 SHA-256、设计、设置、频带和已记录的端口积分线 |
| `--basis-order` | `0` 为 Whitney/Nédélec 零阶棱元，`1` 为一阶层次棱元 |
| `--sweep-points` | 在所选频段均匀取指定点数。设为 1 时取频段算术中点 |
| `--max-sweep-points` | 兼容旧工作流，限制所选 Setup 和 Sweep 的点数。希望明确指定输出点数时使用 `--sweep-points` |
| `--port-method` | 数值端口、解析 TE10 或多模 TFE |
| `--tfe-formulation` | 仅适用于 `--port-method tfe`。默认 `legacy` 保留全部端口迹，`modal` 显式替换，支持 Direct、固定 MGAWE paper、固定 Block ALPS 矩阵及 WCAWE 显式矩阵（只保留每端口一个主模） |
| `--tfe-modes-per-port` | 每端口保留的 TE 模态总数，默认 1。显式替换时额外模式须全带倏逝 |
| `--wave-port-extra-modes N` | 数值 Direct 或 VF 每个波端口附加的无激励 TE 端接数。默认 0 |
| `--linear-solver` | 自动路由、PARDISO 直接法或迭代法 |
| `--precon` | `none`、`jacobi`、`ilu0` 或 `schwarz`，只对迭代法生效 |
| `--sweep` | 选择直接扫频或快速扫频策略 |
| `--report-true-residual <容差>` | 报告 MGAWE 论文模式、WCAWE 或 ALPS 投影模型的真实相对残差 |
| `--write-all-fields` | 支持逐点写场的路径为每个频点写 VTU。WCAWE 和 MGAWE 的 legacy 路径仍只交付最后一个场 |
| `--no-write-all-fields` | 如已请求场输出，只保留最后频点的场 |
| `--field-output-order` | 控制 VTU 采样阶数，不改变 S 参数 |
| `--field-incident` | 矩阵模式的入射场列，从 1 开始编号。请求写场时默认列 1 |
| `--out` | 统一结果根目录，通常为 `result` |

参数解析见 [CommandLine.cpp](../src/app/CommandLine.cpp)，扫频参数、组合校验和帮助见[模块布局](architecture/module-layout.md)，默认值见 [SimulationConfig.hpp](../include/bpfem/core/SimulationConfig.hpp)，端口与输入相关的运行条件见 [ModelBuilder.cpp](../src/app/ModelBuilder.cpp)。新增参数时必须同步 CLI 帮助、README/本文和 smoke test。

整数和实数参数要求提供完整的数值。部分解析的输入（例如 `2junk`、用于整数参数的 `0.5` 或带单位后缀的 `1e-10Hz`）以参数错误退出。

网格导入时，保留的表面三角形必须对应有效四面体的一个完整面。三条棱边分别存在仍不足以建立面上的自由度。端口映射完成后，仅当孤立三角形曾邻接背景、关联明确关闭内部求解的 PEC 对象且该对象没有体单元、所有关联面号均未分配端口或显式物理边界时，程序才移除该三角形并输出数量。其他孤立三角形触发导入错误。有效体间的内部界面继续保留。详见[拓扑检查记录](changes/2026-12-17-mumps-wcawe-stability.md)。

端口解析完成后，每个端口必须映射到不同的 NGMesh 面。完整矩阵模式逐端口独立施加 1 W、0° 入射，保留所有端口载荷，输出按接收端口行和入射端口列组织。Driven Modal 波端口的保留主模须全带传播。Direct 和 WCAWE 支持均匀、无损、各向同性波端口截面。Direct、WCAWE 和固定点 MGAWE 支持有向积分线定义的正实常数阻抗集总端口，可与各自支持的波端口混用。积分线须与网格关联，并有未受 PEC 约束的迹。双通道兼容模式使用工程的激励配置，要求第一个端口有有限的正入射功率及有限相位，其他端口保持无正功率入射。

支持指定外表面的 Perfect H，端口与 Perfect H 共边和未知或未支持的 AEDT 边界会给出错误。Direct 支持常数、各向同性体导电率和电／磁损耗角正切。接受这些参数的材料须有明确赋材。无损仿射扫频路径会拒绝有损输入。支持的端口、材料、边界与配对细节见[整改记录](changes/2026-11-26-hfss-review-repair.md)。

## 扫频策略

当前 AWE 逐场 Padé（`--awe-field-pade`）、MGAWE 固定点与自适应（`--mgawe-expansion`、`--mgawe-adaptive`、`--mgawe-2001`）以及 WCAWE 独立矩检查（`--wcawe-check-moments`）的参数和限制见[公式复现](optimization/awe-family/paper-reproduction.md)。

七种策略的数学过程、实际实现符号和共用步骤汇总在[数学过程与源码](architecture/algorithm-map.md)。

### 原生多端口基准

[单次全矩阵验收脚本](../scripts/run_native_matrix.py) 显式指定 `--s-output matrix`。每个频点须有全部接收行和入射列。数值端口的固定 MGAWE 论文模式可用 `--port-method numerical --sweep mgawe --mgawe-model paper --s-output matrix`。显式 TFE-WCAWE 要求 `--port-method tfe --tfe-formulation modal --tfe-modes-per-port 1 --sweep wcawe --s-output matrix`。两者都应写出 `s_matrix.csv` 和 `s_matrix_ports.json`。兼容文件 `s_parameters.csv` 只含第一列的 S11 和 S21，不能用于判断矩阵是否齐全。参见[验证条件和测量记录](changes/2026-12-19-native-matrix.md)。

### Direct

普通单模端口全带传播时，省略 `--s-output` 与显式 `matrix` 同样计算全部入射列。依赖旧 `result_DIRECT` 路径、首列激励和旧场文件的脚本应显式指定 `--s-output legacy`。不支持自动完整矩阵的普通配置保留旧兼容路径。显式要求完整矩阵、集总端口或需要参考面变换时，不能用不完整的列代替。

导入时会核对有效网格的节点、单元和显式 Perfect E 面。端口与 PEC 壁可以共边，同一三角面不能同时作为两者。积分线的无单位坐标使用网格单位。非零去嵌距离要求长度单位。两者的长度后缀均支持 m、cm、mm、um、nm、in、mil。频率字段中的未知单位、量纲错误或无法解析的表达式会报错。

```powershell
.\build_pardiso\Release\bp_fem_solver.exe `
  --aedt IOStructure.aedt --mesh current.ngmesh `
  --sweep direct --linear-solver direct --out result
```

### AWE

```powershell
.\build_pardiso\Release\bp_fem_solver.exe `
  --aedt IOStructure.aedt --mesh current.ngmesh `
  --sweep awe --awe-order 8 --out result
```

### GAWE

`GaweSweep` 将单个展开点和局部阶数传给 MGAWE 的离线建模接口。GAWE 使用自己的选项，输出沿用双通道模式。

```powershell
.\build_pardiso\Release\bp_fem_solver.exe `
  --aedt IOStructure.aedt --mesh current.ngmesh `
  --sweep gawe --gawe-order 12 --out result
```

### MGAWE

```powershell
.\build_pardiso\Release\bp_fem_solver.exe `
  --aedt IOStructure.aedt --mesh current.ngmesh `
  --sweep mgawe --mgawe-points 3 --mgawe-order 12 --out result
```

`--mgawe-points` 默认取 3 个均匀展开点，`--mgawe-order` 默认每点计算 12 个局部矩。单频运行只用该频点。所有局部矩向量进入同一个全局 Galerkin 空间。
每个已选展开点计算完设定阶数的矩。`diagnostics.json` 的 `local_orders` 记录完成的矩数，`rom_dimension` 记录去除相关列后的全局维数。自适应模式从 `--mgawe-points` 的预算内选点。

### WCAWE

```powershell
.\build_pardiso\Release\bp_fem_solver.exe `
  --aedt IOStructure.aedt --mesh current.ngmesh `
  --sweep wcawe --wcawe-order 12 --out result
```

`--wcawe-order` 是目标良条件基维数。实现必须遵守 `docs/optimization/awe-family/wcawe-implementation-skill.md`：候选向量在求解前加入上三角校正，禁止退化为“传统 AWE 矩事后 QR”。

单个展开点固定取实际输出频率首末的算术平均，单点运行取该频率。旧脚本传入 `--wcawe-expansion <Hz>` 时，求解器会提示该值已忽略。实际展开点见 `run.log` 和 `diagnostics.json` 的 `expansion_frequencies_hz`。

### VF

```powershell
.\build_pardiso\Release\bp_fem_solver.exe `
  --aedt model.aedt --mesh current.ngmesh `
  --sweep vf --sweep-points 101 --vf-poles 6 --vf-samples 13 --vf-check-points 6 --out result
```

VF 对完整复数 S 矩阵做共同极点拟合。`--sweep-points` 只控制有理模型的输出点数。默认采用 `--vf-sampling fixed`，使用 6 个极点、每次拟合最多 10 次极点迭代、13 个等距训练点和 6 个留出点。训练点包含频带两端。每个全阶频点对数值直接后端复用同一次分解。

指定 `--vf-sampling adaptive` 启用自适应选点。初始训练点数为极点数加 2，`--vf-samples` 表示训练点上限。另用 `--vf-check-points` 指定至少 1 个固定留出点。留出点独立于模型拟合，用于判断是否继续。超差时，每轮增加一个全阶训练点。选点结合相邻两轮拟合的子带变化和最宽间隔探索。达到留出容差或用完训练预算后发布。极点数由 `--vf-poles` 指定，补点时沿用该设定。

试验入口 `--vf-sampling adaptive-probe` 让初始样点数和拟合极点数独立。需要指定 `--vf-seed-count`、`--vf-max-gap-hz` 和 `--vf-solve-budget`。`--vf-seed-layout` 可取 `uniform`（默认）或 `chebyshev`（含带边的 Chebyshev–Lobatto 布局）。同一运行中的所有起始点、控制探点和冻结后的盲测点共用全阶频率预算。`--vf-check-points` 指定其中预留的盲测点数。

探点模式优先缩小最宽的未采样间隔，再对两个阶数的 VF 模型在预测分歧较大处做全阶核验。超差样本直接纳入训练，同一频率的完整 S 矩阵只求一次。冻结后才计算盲测点。诊断中的 `fit_accuracy` 是盲测结论，`fit_assessment` 同时考虑盲测、覆盖、有效秩和控制探点。达到预算仍可发布有限的完整矩阵，并记录未达标项。`fit_probe_matrix.csv` 记录存在的控制探点，也绑定 SHA-256。参见 [自适应探点方案](optimization/strategy-interfaces/2026-11-29-vf-adaptive-probe-plan.md)。

`--vf-slope all` 是 `adaptive-probe` 的导数拟合试验入口。它利用同频点各路入射场计算完整复数 `dS/df`，并在极点迁移和残量拟合中使用训练点斜率。非盲控制点的斜率在该点转为训练时才参与拟合。`--vf-slope off` 用于配对实验，两种显式策略均保存用于独立复算的冻结模型。`all` 另记录导数矩阵、耗时和跳过原因。省略该参数沿用普通 VF。首版使用无损体材料、原始功率归一化模态参考面和真空数值单模波端口，要求关闭额外终端模。距离任一主模截止频率不超过其 1% 时仅采原值。

`--vf-slope cost` 使用相同的初始训练点和盲点。在频率覆盖和预算允许时，临时保留首次超差的控制点电场，比较获取其斜率与新增一个候选频率的预测信息收益和实测增量成本。记录每个控制点的评分或跳过原因。评分在当前极点固定时计算，精度仍以独立盲测和现有控制检查验收。

`--vf-diagnostic derivative|reference` 搭配 `--vf-diagnostic-hz Hz[,Hz...]` 在 AEDT 频带内直接运行指定的全阶点。`derivative` 输出解析斜率和 20、10、5 MHz 中心差分，`reference` 输出所列频点的完整复数 S 矩阵。诊断单独运行并生成全阶采样及计时文件。派生文件和冻结模型都在 `run.json` 绑定 SHA-256。参见 [导数拟合方案](optimization/strategy-interfaces/2026-11-30-vf-derivative-sampling-plan.md)。

VF 要求 oneMKL 构建、无损体材料、真空数值单模波端口和覆盖频带的传播主模，并自动发布完整矩阵。支持现有的矩阵端口参考面后处理。场输出和单点请求使用 Direct。留出复数误差超过 `--vf-atol`（默认 `1e-4`）加 `--vf-rtol`（默认 `1e-2`）乘参考幅值时，若固定点流程已结束或自适应训练预算已用完，运行照常发布并报告 `unmet`。固定点模式下 `--vf-check-points 0` 报告 `not_evaluated`。留出点精度反映所检查的频率。

结果目录含 `fit_training_matrix.csv` 和可选的 `fit_validation_matrix.csv`。两表遵循原生矩阵的通道与参考面约定，SHA-256 记录在 `run.json`。采样频率、极点、留出误差和计时拆分见 `diagnostics.json`。数值验收与实现依据见 [VF 变更记录](changes/2026-11-28-vector-fitting-sweep.md)。

### ALPS

`--sweep alps` 默认采用固定 `block`，12 个块步，输出完整矩阵。所有物理端口的单位入射列共用同一展开点、同一个降阶空间和每个输出频率的一次稠密分解。默认展开点为实际输出频率上下限的算术平均，`--alps-expansion` 以 Hz 指定。`block` 和 `ritz` 都需要启用 oneMKL。适用的无损波端口、显式模态替换和诊断字段见 [ALPS 专题](optimization/alps-sweep/README.md)。

```powershell
.\build_pardiso\Release\bp_fem_solver.exe `
  --aedt IOStructure.aedt --mesh current.ngmesh `
  --sweep alps --alps-model block --alps-order 12 --s-output matrix --out result
```

复现旧版默认双边 Lanczos–Padé 须指定 `--alps-model pade --s-output legacy`。仅指定 `--s-output legacy` 仍使用 `block`，改为首端口入射的 S11、S21。`pade`、`projected`、`ritz` 或 `--alps-adaptive` 均走双通道接口，显式请求矩阵会报错。`--alps-order` 在 `block`、`ritz` 下计块步，在 `pade`、`projected` 下计标量 Padé 阶数。弃用别名 `--alps-krylov-order` 不可与它并用。

## 端口方法

- `numerical`：在端口表面三角网格上求解二维 H(curl) 广义本征问题，适用于任意可解析截面，是默认和工程校验路径。
- `analytic`：矩形波导 TE10 闭式模式，只适用于可可靠识别为矩形的端口。
- `tfe` 调用 `PortModeSolver::computeMultiMode` 生成数值端口本征模。默认由 `WavePortBC` 装配外积。显式选择 `--tfe-formulation modal` 后由 `ModalSystem` 装配内部场和总模态系数。每个物理端口保留一个传播信号模，其他保留模仅参与场计算。运行记录和两种比较脚本按 `tfeFormulation` 区分方程，缺少该字段的旧记录按 `legacy` 处理。详见 [TFE 专题](optimization/transfinite-element/README.md)。

Direct 和 VF 的数值单模波端口可通过 `--wave-port-extra-modes N` 在矩阵中加载按截止频率排序的后续 TE 模。附加模只提供端接，外部激励、功率归一化和输出 S 矩阵仍以每个物理端口的主模为准。附加模在截止以下按倏逝场端接，截止点处系数为零，截止以上按向外传播端接。截止以上的附加模可以带走功率，输出仍是主模间的散射矩阵。`run.json` 记录数量，运行日志列出实际加载的截止频率。若某个波端口的离散截面无法提供请求的模态数，运行会给出错误。

端口面识别、方向、激励端口和 S 参数索引必须联合验证，不能只根据 HFSS 曲线形状判断正确性。

AEDT 中声明的 `Radiation` 边界会在工程导入时报错。诊断包含边界类型、名称或记录标签，以及可读的 AEDT ID。求解器在装配前退出。

## 线性求解器约定

- `auto`：MKL 构建选择 PARDISO，否则使用 BiCGSTAB。
- `direct`：强制 PARDISO；无 MKL 构建应明确报错。
- `bicgstab`、`gmres`：迭代后端，保留 Jacobi/ILU0 扩展接口。

当前工作树还提供可选 MUMPS 后端、PARDISO out-of-core、Schwarz 预条件和 MKL SpMV 入口。构建依赖和组合限制见[求解器选择](architecture/solver-selection.md)。常规预条件器对频域 H(curl) 不定系统的效果需按具体算例验证。生产基准和 fast-sweep 离线阶段优先使用 PARDISO。支持分解复用的后端通过 `IFactorizedSparseSolver` 暴露 `factorize`、`solveFactorized` 和批量 RHS 能力。

## 结果目录与文件

`--out result` 首次成功时写入相应算法子目录。

```text
result/
  result_DIRECT/
  result_ALPS/
  result_AWE/
  result_GAWE/
  result_MGAWE/
  result_WCAWE/
  result_DIRECT_MATRIX/
  result_ALPS_MATRIX/
  result_MGAWE_MATRIX/
  result_WCAWE_MATRIX/
  result_VF_MATRIX/
```

Direct、WCAWE 和常规 MGAWE 在受支持的单模频带默认发布完整矩阵。固定 Block ALPS 默认强制校验矩阵条件，条件不满足时会报错。可用 `--s-output matrix` 显式要求完整矩阵，或用 `--s-output legacy` 选用可用的双通道路径。矩阵路径按端口编号从 1 开始，在 `s_matrix.csv` 中逐频率、入射列、接收行写入实部与虚部，在 `s_matrix_ports.json` 中记录对应的 AEDT ID、端口名、网格面、模态、极性和参考面。至少两个端口时另写兼容 `s_parameters.csv`，按第一列提取 S11 和 S21。单端口矩阵只有 S11。

矩阵求解诊断 `max_passivity_error` 记录所计算原生列的最大正功率超量 `max(0, sum_i |Sij|² − 1)`，未评估时为 `null`。该值为零仍需检查组合激励。完整矩阵可用 `scripts/compare_s_matrix.py` 复核最大奇异值，幅度超量 σmax − 1 和功率超量 σmax² − 1 不能混用。逐列统计与参考面变换后的矩阵须按各自口径解释。

WCAWE、MGAWE 矩阵模式的在线计时包括为请求的场所做的重构，排除场写出回调及只用于报告的残差计算。自适应选点依赖的残差计算属于建模成本。总耗时覆盖整个运行，正交化耗时包含在建模成本中，不能再加到总耗时上。

固定 Block ALPS 矩阵模式的 `online_sweep_s` 只累计逐频降阶矩阵和右端组合、全部入射列的降阶求解及复数 S 矩阵形成。诊断、场重构和写出另计入总时间。仅需 S 参数时，投影后释放全阶基和相应矩阵，日志中的 `full_order_released` 标记该阶段。释放前的分解和构基仍可能决定整个进程的峰值工作集。

成功运行的总时间从参数解析前开始，到 [RunPublisher::writeResults](../src/app/RunPublisher.cpp) 写完结果并输出日志摘要后采集，同时读取进程峰值工作集。关闭日志、写最终 `timing.json`、`run.json` 和发布目录发生在该采样之后。`total_assemble_s`、`total_solve_s` 汇总逐频上报值，未逐频上报的降阶路径按 `offline_build_s` 和 `online_sweep_s` 解读。

完整矩阵的展开点、阶数与残差按入射列保存在 `incident_<编号>/diagnostics.json`，WCAWE 每列另有 `basis_condition.csv`。根目录的 `diagnostics.json` 保存聚合诊断。矩阵模式默认发布网络参数。显式请求场文件时，同一运行写出选定入射列的场并保留完整矩阵，场文件与入射列写入 `run.json`。

MUMPS-WCAWE 在有逐项回代记录时，通过 [diagnostics.json](../src/post/SweepDiagnosticsJson.cpp) 报告以下字段。矩阵模式根目录汇总所有入射列，分列文件仅统计本列。无相应记录时省略这些字段。

| 字段 | 含义 |
|---|---|
| `wcawe_logical_rhs_count` | 原始右端项数，包含可选独立矩检查，不含精化。 |
| `wcawe_refinement_rhs_count` | 所有原始右端项的修正步数之和。 |
| `wcawe_linear_solves` | 每个原始右端项一条记录。`incident_channel` 和列内顺序 `rhs_index` 均从 1 起。布尔值 `moment_check` 标识独立矩检查。`initial_relative_residual`、`final_relative_residual` 记录展开点线性方程精化前后的相对残差，`refinement_steps` 为修正步数（0、1 或 2）。 |

同一统计范围内，前两项之和为实际回代右端项数 `factorized_rhs_solve_count`。批量求解时一次后端调用可处理多个右端项。修正回代不增加 WCAWE 阶数或输出频点数。详见[按需精化与复测](changes/2026-12-17-mumps-wcawe-stability.md)。

带可核实积分线的波端口按线方向定模态极性。请求支持的参考面移动或参考阻抗时，`s_matrix.csv` 保存网格端口面口径，`s_matrix_calibrated.csv` 保存经转换的复数矩阵。转换设置和输出哈希写入 `run.json`。旧工程如缺少 CAD 附着点坐标且未请求变换，程序报告求解器原始极性。提供配对文件后，工程和网格不一致会使运行失败。旧输入无配对文件时记录 `unverified`。

已有同名目录时，新运行发布到 `result_<算法>-<运行标识>`。控制台的 `Output directory:` 和 `run.json` 的 `result_directory` 给出本次最终路径。批处理从这两个位置获取路径。比较脚本可用 `--run WCAWE=<目录>` 等参数显式选中重跑结果。

成功标志为最终目录中的 `run.json` 且 `status` 为 `ok`。运行中的文件位于同一输出根目录下的 `.bpfem-pending-*`。失败返回非零，并在可写时保留 `run.log`、`run.crash.log` 与 `status: fatal` 的报告。诊断的真实残差是否达到阈值见 `diagnostics.json` 的 `true_residual_acceptance`。

给出 `--report-true-residual` 时，MGAWE 论文模式、WCAWE 以及 ALPS 的 `projected`、`block`、`ritz` 报告各输出频点的真实残差。超差时照常发布 S 参数，`diagnostics.json` 记录 `unmet` 和未达标频点。旧参数 `--require-true-residual` 作为兼容别名使用同一报告行为。 [残差口径](optimization/awe-family/paper-reproduction.md#论文模式的真实残差报告)

运行记录保存 AEDT、网格、源码与可执行文件的 SHA-256、编译特性、Git 源码状态和实际线性求解后端。双通道 schema 3 在 `outputs.s_parameters_sha256` 记录 S 参数 CSV 哈希。完整矩阵 schema 4 还校验矩阵与端口映射文件的字节哈希。Windows 用系统 CNG，Linux 和 macOS 用 OpenSSL Crypto。

通用输出：

- `s_parameters.csv`
- `field_last.vtu`
- `run.log`
- `run.json`
- `timing.json`
- `diagnostics.json`

WCAWE 额外输出 `basis_condition.csv`。矩阵模式用 `--write-all-fields` 请求逐频点场。给定 `--field-incident` 或 `--field-output-order` 且未开启逐频点场时，只写最后频点的场。批量只计算矩阵时省略场输出参数。

## HFSS 比较

- `wg_bp_filter_S_parameters.csv` 对应 `wg_bp_filter.aedt`，频带为 40–43 GHz。
- `IOStructure_S_parameters.csv` 对应 `IOStructure.aedt`，频带为 90–100 GHz。

旧 BP filter 的批量比较入口：

```powershell
python scripts/compare_with_hfss.py `
  wg_bp_filter_S_parameters.csv `
  result/result_BENCHMARK `
  --batch-root result
```

IOStructure 专用对比逻辑位于 `scripts/compare_ios_fastsweeps.mjs`。主要指标使用 S11/S21 幅值相对 L2 误差；深零点应同时报告绝对幅值误差，避免逐点相对误差失真。

完整矩阵对比使用原生 HFSS Fast Sweep 的 `.sNp`：

```powershell
python scripts/compare_s_matrix.py --solver-run $runDir --hfss $reference `
  --port-map 1,2,3,4 --out $comparison
```

`--port-map` 按 HFSS 文件索引列出对应的 BP-FEM 通道编号。工具按同频点比较每个矩阵元素的幅值，核验输入身份，并报告 BP-FEM 的复数互易差与最大奇异值。参见[完整矩阵实施记录](changes/2026-11-25-n-port-s-matrix.md)。

使用 `--direct` 时，脚本按 AEDT 和网格 SHA-256、棱元阶数、端口方法、TFE 模态数及实际频点匹配各次运行。各比较入口校验实际读取的 S 参数 CSV 哈希。schema 1 和 2 的历史运行需通过 `--allow-legacy` 显式启用，输出身份标为 `legacy-unverified`。没有输入指纹的历史报告按记录路径检查，标为 `legacy-path-only`。通用 HFSS 脚本也支持历史裸 CSV，并标为 `legacy-csv-only`。schema 3 的缺失或不符哈希会导致比较失败，显式历史兼容对此无效。HFSS CSV 的 SHA-256 用于定位参考数据。刻意比较不同端口方式时，通过通用脚本传入 `--allow-physical-variation`。频点需要插值时传入 `--interpolate`。

使用 `python scripts/archive_run.py <运行目录> <算例目录> --label <批次名> --aedt <工程文件名>` 可归档已完成的 schema 3 或 4 运行。脚本比较算例 `project/` 中 AEDT 和网格的 SHA-256，检查网络参数结果与其运行记录的绑定，逐文件核对并写出 `SHA256SUMS.txt`。默认网格文件名为 `current.ngmesh`。

## 模块边界

```text
include/bpfem/ + src/
  app/         CLI 与端到端应用流程
  core/        共享类型、日志、计时与运行报告
  io/          AEDT、NGMesh 和端口面解析
  fem/         H(curl) 拓扑、端口模和 FEM 装配
  bc/          边界条件
  linalg/      稀疏矩阵、PARDISO、迭代后端和预条件器
  fastsweep/   共享矩递推、端口 Taylor 系数、线性代数和 Galerkin 模型
  sweep/       全阶采样与 Direct/AWE/GAWE/MGAWE/WCAWE/ALPS/VF 专用实现
  factory/     求解器和扫频策略运行时路由
  post/        S 参数、CSV 和 VTU 输出
  apm/         解析端口模
  tfe/         数值多模端口、显式模态替换与紧凑频变系统
```

[模块布局](architecture/module-layout.md)列出六个对象目标与静态库 `bp_fem_core` 的关系。旧 ALPS 类型入口见[项目树说明](project-tree.md)。

公共数据结构优先放在 `include/bpfem/core/Types.hpp`。新后端应实现既有接口并通过 factory 注册，不要在 `Application.cpp` 或 sweep 中硬编码具体求解器。

## 测试与提交前检查

先运行[模块依赖检查及正反例](architecture/dependency-direction.md#依赖检查)。对照性能时固定 [FEM 线程预算](optimization/parallelism-and-performance.md)和求解器设置，分开统计[数值分解、回代列数与调用次数](architecture/solver-selection.md#direct-的多右端项)。

```powershell
cmake --build build --config Debug
cmake --build build_pardiso --config Release
ctest --test-dir build -C Debug --output-on-failure
ctest --test-dir build_pardiso -C Release --output-on-failure
```

修改 fast-sweep 数学过程后，至少检查：

- 展开点处与 Direct 的复数 S11/S21 一致性。
- 矩递推或 Lanczos 递推残差。
- 基正交性、矩匹配和 breakdown 语义。
- PARDISO 数值分解次数与 RHS 回代次数。
- HFSS 相对 L2 误差、总时间和峰值内存。

详细测试入口见 `docs/testing/README.md`，外部校验见 `docs/validation/README.md`，AWE-family 的强制条件见 `docs/optimization/awe-family/validation.md`。

## 文档阅读顺序

1. `README.md`：项目用途和快速开始。
2. `docs/overview.md`：工程数据流和扩展入口。
3. `docs/architecture/README.md`：模块依赖和风险点。
4. `docs/primitives/README.md`：物理量、网格、FEM 与线性代数约定。
5. `docs/optimization/awe-family/README.md` 或 `docs/optimization/alps-sweep/README.md`：算法专题。
6. `docs/testing/README.md` 与 `docs/validation/README.md`：验证和回归。

面向任务拆分和自动化修改的约定保留在 `docs/task-splitting/` 与 `docs/development-workflow/`，不应重新堆回根 README。
