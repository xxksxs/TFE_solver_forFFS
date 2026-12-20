# 历史记录　数值多模端口外积的实施计划

> **阅读范围（2026-12-20）**　以下保留早期以 TFE 命名的数值多模外积实现、命令和实验。它对应现行 `--port-method tfe --tfe-formulation legacy`，保留自由端口迹。显式替换、Block ALPS、自适应选模及其验证由 [TFE 专题](README.md)维护。旧理论稿中的增广系统与显式替换的区别见[等价条件](../tfe-modal-equivalence-46.md)。历史结果、HFSS 命名和阈值未在本页重新认证。

## 0. 与 APM 模块的关系

早期 `TransfinitePortBuilder` 所做的解析投影已归入 [AnalyticPortBuilder](../analytic-port/README.md)。`TransfiniteElementBuilder` 通过端口网格求解 H(curl) 数值本征模。旧流程在原场方程中加载多模外积。现有源码命名空间为 `fem::apm` 和 `fem::tfe`。

当前 CLI 仍支持 `numerical`、`analytic`、`tfe`，默认使用 `numerical`。详见[工程参考](../../engineering-reference.md)与[端口契约](../../algorithms/ports.md)。

## 0.1 端口模建立改为数值本征求解（2026-05 修订）

更早的 TFE 实现能并入多个模态外积。它采用矩形波导的解析模形状，经截面质量投影得到有限元系数。

**当时的数值模实现**　`TransfiniteElementBuilder::build` 直接调用 `PortModeSolver::computeMultiMode(faceId, N)`，对端口三角面网格装配 2D H(curl) 广义本征问题

```text
K_port v = k_c^2 M_port v
```

并取最低 N 个非伪 (k_c^2 > 阈值) 模。这一流程不要求矩形截面。没有验证其与 HFSS 内部本征算法同构。可用性还取决于均匀填充、平面剖分、TE 模、极化和截止条件。

当时记录的单保留模外积与 APM 的幅值差为 $10^{-4}$ 至 $10^{-3}$ dB。数值本征模和解析投影的截止值及形状均可能不同，这一量级不适合作通用精度指标。现在 [prepareTransfinite](../../../src/app/PortSetup.cpp) 的矩形检测用于日志，端口能否用于求解还要通过上述检查。

## 1. 当时的落地结果

| 目标 | 状态 |
|---|---|
| BP filter 例题与直接求解器 S 参数偏差 < 0.05 dB | 当时生成对比曲线（旧路径 `result/result_COMPARE/`），本表未给出满足该误差门限的统计量 |
| `--port-method tfe --sweep alps` 通过 | ✓ |
| 多模收敛：1/3/5/10 模 | ✓ |
| 非矩形截面端口 | 已接入端口网格，未认证所有截面 |

### 1.1 BP filter 历史幅值对照

`scripts/compare_with_hfss.py` 把 APM、TFE-1、TFE-5 三条曲线一起与
`wg_bp_filter_S_parameters.csv` 的 HFSS 幅值做对比。当时称它为“HFSS TFE 参考”，仅凭导出的幅值列无法确认内部端口公式。下列为当时 `--basis-order 1 --sweep alps --alps-order 12 --max-sweep-points 101` 的运行记录。

```
HFSS  |S21| peak @ 41.2000 GHz; 3-dB band 40.60 - 42.22 GHz (center 41.41 GHz)
APM   |S21| peak @ 41.2600 GHz; 3-dB band 40.21 - 41.95 GHz (center 41.08 GHz, shift -0.33 GHz)
TFE-1 |S21| peak @ 41.2600 GHz; 3-dB band 40.21 - 41.95 GHz (center 41.08 GHz, shift -0.33 GHz)
TFE-5 |S21| peak @ 41.2600 GHz; 3-dB band 40.21 - 41.95 GHz (center 41.08 GHz, shift -0.33 GHz)
```

#### 观察与证据边界

- **该存档工况的 TFE-1 与 TFE-5 输出接近（|Δ| < 1e-4 dB）。** 该历史记录称当时的截止以下分支沿用 `jk0`。现行 Direct 无激励高阶 TE 模已使用实数衰减端接。旧数据不能直接用于判断显式 TFE 的倏逝支路或一般多模功率平衡。
- **APM 与 TFE-1 的幅值差约 $10^{-3}$ dB**。当时推测原因是截面离散误差。若要区分模形状、截止值和降阶误差，需要补相同条件的全阶对照。
- **约 0.33 GHz 的历史通带漂移**　当时把 348k DOF 一阶网格与 HFSS 自适应网格之间的离散、材料和几何差异列为解释。现有这组三条曲线没有隔离网格、材料、端口、参考面和降阶误差，无法排除其他因素。

## 2. 当时的代码改动总览

```
include/bpfem/apm/AnalyticPortBuilder.hpp                  # 旧重命名（APM）
src/apm/AnalyticPortBuilder.cpp                            # 旧重命名（APM）
include/bpfem/tfe/TransfiniteElementBuilder.hpp            # 当时的 TFE 入口，委托给数值本征解
src/tfe/TransfiniteElementBuilder.cpp                      # 当时的 TFE 入口

include/bpfem/fem/PortModeSolver.hpp                       # 加 computeMultiMode + setMultiMode + multiMode
src/fem/PortModeSolver.cpp                                 # computeMode 改为 computeMultiMode 的薄封装；本征解共享

src/fem/FEMAssembler.cpp                                   # applyWavePorts/sparsityPattern 多模分支
                                                           # buildAffineSystem 展开为虚拟端口列表
include/bpfem/fem/FEMAssembler.hpp                         # AffineSystem 加 projectPortIndex/isExcitationMode

src/sweep/AlpsSweep.cpp                                    # 改为虚拟端口索引
include/bpfem/mor/AlpsSweep.hpp                            # 同上

include/bpfem/app/Application.hpp                          # PortMethod 改为 Analytic|Transfinite
src/app/Application.cpp                                    # CLI --port-method analytic|tfe + --tfe-modes-per-port
                                                           # TFE 路径不再要求矩形检测成功

CMakeLists.txt                                             # 加 src/apm + src/tfe
```

## 3. 历史 CLI 快照

以下为当时记录，包含已经变化的可选值和旧参数名。新运行查 [TFE 实参](README.md#显式替换)。

```
--port-method analytic|tfe        # 旧说明仅列这两项，当前仍支持 numerical
--tfe-modes-per-port N            # 默认 1（数值主模），递增即多模
--sweep direct|alps               # 不变；TFE 自动在 ALPS 多模 affine 路径上运行
--alps-krylov-order               # 不变
--alps-expansion <Hz>             # 不变
```

## 4. 旧外积的数值流程（每个端口面，独立运行）

Direct 对 TFE 无激励的高阶 TE 模使用出射波端接，截止以下的矩阵系数取实数衰减项。采用数值单模端口的 Direct 和 VF 可通过 `--wave-port-extra-modes N` 加载此类边界项，同时保留主模激励与 S 参数输出。该选项不进入 ALPS 的仿射模型。见[工程参考](../../engineering-reference.md#端口方法)。

1. 收集属于该 faceId 的所有表面三角片 → 端口网格。
2. 在端口网格上装配 2D H(curl) 棱元的刚度/质量矩阵 (`K_port`, `M_port`)：
   - 零阶 Whitney 棱元；一阶层次棱元下加上 EdgeFirst 与 FaceFirst 自由度。
   - 三角形使用 7 点求积，对总次数不超过 5 的多项式精确。体积分使用不同规则，见[有限元装配](../../primitives/fem.md)。
3. 调用 `LAPACKE_dsygv`（fallback 为 Jacobi）做广义本征解，得到全部 (k_c^2, v) 对。
4. 按 k_c^2 升序排序，过滤掉 k_c^2 < max(1e-9, 1e-10 × λ_max) 的伪零空间模（curl ker），取最低 N 个。
5. 对每个保留模做：
   - 在端口面 FE 空间内归一化 (v^T M_port v = 1)；
   - 计算 `couplingWeights = M_port v`（用于波端口算子和 S 参数提取）；
   - 在每个三角形求积点上重构 `e_t^FE = sum_i v_i N_i`，存入 `quadrature` 供坡印廷功率归一化使用；
   - 包装为 `PortMode { faceId, k_c^2, edgeDofs, couplingWeights, quadrature }`。
6. 将 N 个 `PortMode` 打包为 `MultiPortMode` 并通过 `PortModeSolver::setMultiMode(faceId, multi)` 注入；`FEMAssembler` 检测到多模条目时为每个模并入一个秩 1 端口算子。

## 5. 旧外积约定

以下是当时的接口和命名。当前端口装配已分离至 [WavePortBC](../../../src/bc/WavePortBC.cpp)，仿射数据由 [AffineAssembly](../../../src/fem/AffineAssembly.cpp) 汇总。显式 TFE 的额外迹要求见[关键不变量](../../primitives/invariants.md)。

- **`PortMode` 数据契约**：APM、TFE 两条路径都通过 `PortMode { faceId, cutoffWavenumberSquared, edgeDofs, couplingWeights, quadrature }` 与下游交付。`couplingWeights = M·dofs`，`quadrature` 在端口面 7 点求积上重构 `e_t^FE`。
- **多模并入只在 `applyWavePorts` 与 `sparsityPattern`**：TFE 通过 `setMultiMode(faceId, MultiPortMode)` 把模式列表塞进 `PortModeSolver` 缓存；`FEMAssembler` 检测到 `multiMode(faceId) != nullptr` 时循环每个模贡献一个秩 1 端口算子。`ResultExtractor::portProjection` 仍使用 `PortModeSolver::solve(faceId)` 返回的主模 `couplingWeights`（即 `setMultiMode` 同步填入的 `cache_[faceId]`），保持 S 参数提取行为一致。
- **AffineSystem 多模展开**：`buildAffineSystem` 按 (face, mode index) 展开虚拟端口；每个虚拟端口在 `portCoupling`、`portCutoffSquared`、`portFaceIds`、`projectPortIndex`、`isExcitationMode` 五个并行数组中各占一项。
- **入射只在 excitationMode**：每个物理端口最多一个虚拟端口被标记为激励 (`isExcitationMode == true`)。

## 6. 历史限制

本节只涉及当时的 ALPS 版本。现行 Block ALPS 的矩阵场输出和适用条件见 [ALPS 专题](../alps-sweep/README.md)。

- **lossless**：ALPS + TFE 仍要求 σ = 0，与 ALPS MVP 限制一致。
- **不写场 VTU**：`--sweep alps` 路径下不写 `field_*.vtu`。
- **本征求解器规模**：当前用稠密 LAPACKE_dsygv，对单个端口面网格而言通常 < 200 DOF，性能可接受；端口面变得很大（> 1000 DOF）时应换稀疏 ARPACK / Krylov-Schur。

## 7. 与历史 HFSS 幅值参考的对比

以下 `TFE-1` 和 `TFE-5` 使用旧外积方程。建议对所有运行明确指定 `--s-output legacy`，避免程序自动选择完整矩阵后改变文件目录。复跑前核实外部资产、后端、频点与 HFSS 参考的实际来源。

`../../benchmark/wg_bp_filter/results/hfss_s_parameters.csv` 保存了 HFSS 的 `mag(S(1,1))` 和 `mag(S(2,1))`，覆盖 40–43 GHz 的 101 个频点。在仓库根目录使用 oneMKL Release 构建运行以下 PowerShell 示例。三次 Direct 扫频使用相同工程、网格、频点和基函数阶次。APM 使用解析 TE10，TFE-1 和 TFE-5 分别为每个端口保留 1 和 5 个数值模。比较时用 `--allow-physical-variation` 允许这组有意设置的端口差异，频点直接对齐。该 AEDT 的端口 ID 为 6、7，面为 9、11，各声明一个模式。积分线附着 CAD 边 16、20 和 14。下面示例没有提供端点证据，按原生极性比较幅值。若要判断相位，应补充可核验的有向积分线和复数参考。第 1.1 节为旧一阶 ALPS 记录，下面的零阶 Direct 扫频只演示对比流程。

```powershell
$solver = '.\build\local-regression\mkl-Release\bp_fem_solver.exe'
$case = '../../benchmark/wg_bp_filter'
$out = 'result/port-comparison-' + [Guid]::NewGuid().ToString('N')
$common = @(
    '--aedt', "$case/project/wg_bp_filter.aedt",
    '--mesh', "$case/project/current.ngmesh",
    '--sweep', 'direct', '--linear-solver', 'direct', '--s-output', 'legacy',
    '--basis-order', '0', '--max-sweep-points', '101', '--no-write-all-fields'
)
& $solver @common --port-method analytic --out "$out/apm"
if ($LASTEXITCODE -ne 0) { throw 'APM run failed' }
& $solver @common --port-method tfe --tfe-formulation legacy --tfe-modes-per-port 1 --out "$out/tfe-1"
if ($LASTEXITCODE -ne 0) { throw 'TFE-1 run failed' }
& $solver @common --port-method tfe --tfe-formulation legacy --tfe-modes-per-port 5 --out "$out/tfe-5"
if ($LASTEXITCODE -ne 0) { throw 'TFE-5 run failed' }

$csv = 'result_DIRECT/s_parameters.csv'
$compareArgs = @(
    "$case/results/hfss_s_parameters.csv", "$out/compare",
    '--allow-physical-variation',
    '--solver', "APM=$out/apm/$csv",
    '--solver', "TFE-1=$out/tfe-1/$csv",
    '--solver', "TFE-5=$out/tfe-5/$csv"
)
python scripts\compare_with_hfss.py @compareArgs
if ($LASTEXITCODE -ne 0) { throw 'HFSS comparison failed' }
```

求解器在每组的 `result_DIRECT` 下发布 `s_parameters.csv` 和 `run.json`。比较脚本在 `$out/compare` 发布以下文件，并通过 `Output directory` 打印最终路径。

- `tfe_compare.png` 和 `tfe_compare_residual.png` 分别绘制 S11/S21 的 dB 曲线和线性幅度残差。
- `tfe_compare.csv` 记录逐频对比，`tfe_compare.txt` 和 `benchmark_summary.csv` 汇总相对 HFSS 的误差及 3 dB 带宽。
- `comparison_inputs.json` 记录各曲线使用的 CSV 路径、端口设置和频点对齐方式。

## 8. 当时的待办

物理端口逐列完整矩阵已在[后续版本](../../changes/2026-12-19-native-matrix.md)实现。每个端口多个传播模的广义矩阵仍属另一个范围。以下保留当时的设想和优先级。

| 任务 | 优先级 |
|---|---|
| 端口几何 user override（直接给 a, b, axes 用于报告） | 低 |
| 端口本征解换稀疏求解器（大网格） | 中 |
| TFE-N 多模 S 矩阵输出（不再只取主模 b_in/b_out） | 中 |
| ALPS + TFE-N 401 频点 baseline + CI | 高 |

