# 测试入口

在仓库根目录使用刚构建的测试程序。安装、依赖组合和一键回归见[构建检查](build-checks.md)。[CTest 注册文件](../../cmake/Tests.cmake)决定本次构建可运行的项目，测试数随依赖与配置变化。下面给出 PowerShell 示例，`$build` 换成实际构建目录。

```powershell
$build = 'build_pardiso'
ctest --test-dir $build -C Release -N
ctest --test-dir $build -C Release -L quick --output-on-failure --no-tests=error
if ($LASTEXITCODE -ne 0) { throw 'Quick tests failed or unavailable' }
```

| 要核对的范围 | 选取方式与前提 |
|---|---|
| 快速检查 | `-L quick` 含 C++ 单元测试、Windows 运行库预检和已注册的 Python 工具检查（包括 HFSS 线性幅值表）。启用完整集成时另有 Node 侧文件绑定检查。仅运行 C++ 时用 `-L unit` |
| 真实命令行 | `-L cli` 运行可用的 `cli_gmres`、`cli_direct`、`cli_mumps`。Python 3.10 及以上，启用 `BPFEM_PYTHON_TESTS`。oneMKL 还提供 `near_cutoff` 和 `run_profile`，按名称或 `-L integration` 选取 |
| 独立数值参考 | `-R '^dense_waveguide$'` 运行[稠密波导复算](../validation/numerical-stability.md#6-可复验的小型独立对照)。编入 oneMKL 时用 Direct，否则用 GMRES，两者覆盖不同。缺少 NumPy 时退出码 77，CTest 记为跳过 |
| Node.js 端到端 | `-L node` 需要 oneMKL 与 `BPFEM_INTEGRATION_TESTS=ON`。另设 `BPFEM_NATIVE_SOLVER` 可注册 VF，设 `BPFEM_BENCHMARK_ROOT` 可注册[端口装配](port-assembly-smoke.md)，二者独立。用 `-L benchmark` 选外部算例 |
| 本构建的全部回归 | `ctest --test-dir $build -C Release --output-on-failure --no-tests=error`。对照 `-N` 列表和实际日志，注明未注册、跳过、仅检验拒绝的分支及外部依赖 |
| 工程与性能 | 按[分级验证流程](../validation/validation-workflow.md)选择同网格基准，使用[配对脚本](performance.md)。记录逐轮计时和进程峰值，单元测试耗时不作为性能数据 |

按名称或标签筛选时保留 `--no-tests=error`，避免把空集合记为通过。某个 CTest 入口返回成功时，其内部仍可能有按构建能力跳过的子项。需要逐项证据可用 `-V`。本地回归脚本的 `-Suite quick`、`all`、`full` 影响配置时的注册项，详见[构建检查](build-checks.md)。

## 从失败项定位

| 入口 | 复核内容 |
|---|---|
| [application_tests](../../tests/application_tests.cpp) | 参数、模型、运行与发布。CTest 传入矩形波导夹具路径 |
| [input_allocation_tests](../../tests/input_allocation_tests.cpp) | 仅测试进程替换分配器。检查输入、RHS、端口缓存、统计和直接因子的失败隔离及再次使用。MSVC Debug 的注入限制见[资源限制](../validation/numerical-stability.md#资源限制) |
| [runtime_staging](../../tests/RuntimeStaging.cmake) | Windows 构建产物的同名冲突、供应路径变化、缺失文件、已停用运行库和无关文件保护 |
| [fastsweep_sidecars](../../tests/compare_fastsweeps_tests.mjs) | 完整集成时检查两条 Node 入口，覆盖旧结果、缺表、错放诊断、计时及各入射基条件表 |
| [hfss_csv](../../tests/compare_with_hfss_tests.py) | HFSS 频率单位、线性幅值、保留列名和不连通的 3 dB 区间 |
| [io_parser_tests](../../tests/io_parser_tests.cpp) | AEDT、网格、端口排序与激励、材料和墙面、四面体梯度。无参数运行夹具，用两个输入路径做工程导入检查 |
| [sparse_solver_tests](../../tests/sparse_solver_tests.cpp) | 稀疏结构、原始残差、预条件与分解会话隔离、批量回代、选择性精化。可选后端只在实际编入时核对 |
| [fastsweep_tests](../../tests/fastsweep_tests.cpp) | 下表所列有限元、模态与降阶回归。一个程序分派多个断言组 |
| [vector_fitting_tests](../../tests/vector_fitting_tests.cpp) · [vf_probe_sampling_tests](../../tests/vf_probe_sampling_tests.cpp) | 拟合、留出、探点、预算与盲检。区分 `fit-onemkl` 和 `fit-unavailable` |
| [s_matrix_calibration_tests](../../tests/s_matrix_calibration_tests.cpp) | 完整矩阵的参考面与阻抗变换 |
| [Python 工具与命令行](cli-smoke-tests.md) | 模块依赖、文档链接、帮助、发布、文件身份、Touchstone、对照指标与故障复现 |
| [workspace_manager](../../tools/workspace/test_manager.py) · [workspace_transfer](../../tests/workspace_transfer_tests.py) | [工作区初始化与迁移](../development-workflow/workspace-migration.md)的隔离回归。需启用 Python 工具测试，缺 Git 时迁移测试跳过 |

### 快速扫频测试定位

[Cases.hpp](../../tests/fastsweep/Cases.hpp)声明测试入口，[Checks.hpp](../../tests/fastsweep/Checks.hpp)与 [WaveguideFixture.hpp](../../tests/fastsweep/WaveguideFixture.hpp)提供公共断言和夹具。修改回归时同时核对分派调用与构建注册。仅声明函数或编入源文件不会执行断言。

| 实现 | 检查项 |
|---|---|
| [MomentsAndPade](../../tests/fastsweep/MomentsAndPade.cpp) · [GalerkinProjection](../../tests/fastsweep/GalerkinProjection.cpp) | 原始矩、P1 有限差分、Padé、Galerkin 投影、相对删列与低阶 WCAWE |
| [Lanczos](../../tests/fastsweep/Lanczos.cpp) | 双边 Lanczos、退化、分块全矩阵、端口拟合、带内选模、重投影预检和回退 |
| [TfeEquivalence](../../tests/fastsweep/TfeEquivalence.cpp) · [ModalDirect](../../tests/fastsweep/ModalDirect.cpp) | 两种基阶、模态变换与紧凑矩阵、倏逝模、非单位入射、完整复数 S、场回调与缓存寿命 |
| [MgawePaper](../../tests/fastsweep/MgawePaper.cpp) · [WcaweRecurrence](../../tests/fastsweep/WcaweRecurrence.cpp) | 插值与残差矩、显式 TFE、多列复用、增量 Gram、上三角校正和错误归一化反例 |
| [WavePorts](../../tests/fastsweep/WavePorts.cpp) · [ScatteringMatrix](../../tests/fastsweep/ScatteringMatrix.cpp) | 积分线、极性、高次模、均匀介质、截止、单位入射与矩阵频率导数 |
| [SolverLifecycle](../../tests/fastsweep/SolverLifecycle.cpp) · [Diagnostics](../../tests/fastsweep/Diagnostics.cpp) | 矩阵乘、会话计数、分批及尾列、诊断状态、分列统计、输出隔离及指定场与对应 S 列 |

### 并行单元积分

常规 `fastsweep_tests` 由 CTest 设定 `OMP_NUM_THREADS=1`、`MKL_NUM_THREADS=1`。在外层终端改环境值不会改变这个测试的配置。单独的 `fastsweep_parallel` 使用 4 和 1。在同一构建中分别核对名称与实际测试环境。

```powershell
ctest --test-dir $build -C Release -R '^fastsweep_tests$' -V --no-tests=error
if ($LASTEXITCODE -ne 0) { throw 'Serial fastsweep test failed' }
ctest --test-dir $build -C Release -R '^fastsweep_parallel$' -V --no-tests=error
if ($LASTEXITCODE -ne 0) { throw 'Parallel fastsweep test failed' }
```

也可绕过 CTest 直接运行同一个测试程序。下面按多配置构建定位，Ninja 单配置去掉 `Release/`。

```powershell
$testExe = (Resolve-Path "$build/Release/fastsweep_tests.exe").Path
$oldOmp = $env:OMP_NUM_THREADS
$oldMkl = $env:MKL_NUM_THREADS
try {
    $env:MKL_NUM_THREADS = '1'
    foreach ($workers in '1','4') {
        $env:OMP_NUM_THREADS = $workers
        & $testExe
        if ($LASTEXITCODE -ne 0) { throw "fastsweep_tests failed with OMP_NUM_THREADS=$workers" }
    }
} finally {
    $env:OMP_NUM_THREADS = $oldOmp
    $env:MKL_NUM_THREADS = $oldMkl
}
```

[单元积分](../../src/fem/ElementIntegration.cpp)还受硬件和单元数限制。`checkIntegrationBlocks` 的 8,193 个重复四面体用于检查尾块、末单元损耗与首个非法单元的报告顺序。该测试不衡量并行加速，也不保证实际启用了四个工作线程。

交接前检查[回归清单](regression-checklist.md)、[结果文件](output-file-checks.md)和[后续测试选题](future-unit-tests.md)。
