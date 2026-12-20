# BP-FEM 微波频域有限元求解器

BP-FEM 读取同一设计的 AEDT 工程与 NGMesh 四面体网格，用 C++17 棱元有限元计算频域电磁场和复数散射参数。可逐频求解，也可按器件和端口条件选用降阶或有理拟合扫频。

[用户手册](docs/engineering-reference.md) · [命令行](docs/cli-reference.md) · [算法与源码](docs/architecture/algorithm-map.md) · [工程整合与实测](docs/engineering/README.md) · [文档索引](docs/README.md)

**换电脑**可先检出仓库，直接使用下方夹具和[四项项目流程](AGENTS.md)。需要空白登记、实验目录或原有私有资料时，按[工作区初始化与迁移](docs/development-workflow/workspace-migration.md)选择对应步骤。外部算例和实验独立保管。

## 第一次运行

在仓库根目录打开 PowerShell。需要 CMake 3.20 以上和带 C++ 桌面开发工具的 Visual Studio。以下命令使用原生 GMRES，不需商业数值库。单配置和可选后端见[构建说明](docs/testing/build-checks.md)。

```powershell
cmake -S . -B build/first -DBPFEM_USE_MKL=OFF -DBPFEM_USE_MUMPS=OFF
if ($LASTEXITCODE) { throw 'Configuration failed' }
cmake --build build/first --config Release
if ($LASTEXITCODE) { throw 'Build failed' }
ctest --test-dir build/first -C Release -L quick --output-on-failure --no-tests=error
if ($LASTEXITCODE) { throw 'Tests failed' }

$w = 'tests/fixtures/rectangular-waveguide'
$out = Join-Path 'build/first' ('guide-' + [guid]::NewGuid().ToString('N'))
& .\build\first\Release\bp_fem_solver.exe --aedt "$w/waveguide.aedt" --mesh "$w/waveguide.ngmesh" `
    --out $out --basis-order 0 --sweep direct --s-output legacy --sweep-points 5 `
    --linear-solver gmres --gmres-restart 300 --precon jacobi --no-write-all-fields
if ($LASTEXITCODE) { throw 'Waveguide calculation failed' }
$r = Get-Content "$out/result_DIRECT/run.json" -Raw -Encoding UTF8 | ConvertFrom-Json
if ($r.status -ne 'ok' -or $r.sweep.Count -ne 5) { throw 'Expected a complete five-point sweep' }
$r.sweep | Select-Object freq_hz,linear_solve_status,@{Name='residual';Expression={'{0:E6}' -f $_.residual}}
```

这份小夹具声明两个模态，示例只求第一入射的 S11、S21。应看到 9 至 10 GHz 的 5 个频点，逐点检查 `converged` 和相对残差。复数结果在 `result_DIRECT/s_parameters.csv`。需要完整矩阵时，使用[单模配对算例](docs/algorithms/README.md#最小配对算例)和 `--s-output matrix`，对照 `s_matrix_ports.json` 核实每一列。外部工程请明确指定配套输入，尤其不要将仓库根目录的 `current.ngmesh` 与 `wg_bp_filter.aedt` 混配。

## 怎样选计算路径

- [Direct](docs/algorithms/direct.md) 全阶解可作为同网格的离散参考。`--sweep direct` 指逐频求解，`--linear-solver direct` 指 oneMKL PARDISO。另有 MUMPS、GMRES 和 BiCGSTAB，见[后端选择](docs/architecture/solver-selection.md)。
- [快速扫频](docs/algorithms/README.md)包含 AWE、GAWE、MGAWE、WCAWE、ALPS 和 VF。显式 TFE 需要同时指定 `--port-method tfe --tfe-formulation modal`。仅指定前者仍走端口外积。
- `--sweep alps` 默认用固定 12 步 Block ALPS，需要 oneMKL。两项[自适应](docs/algorithms/alps-adaptive.md)独立、默认关闭。复现旧双边 Padé 时传入 `--alps-model pade --s-output legacy` 和原阶数、展开点。
- 求解状态、[真实残差与模型残差](docs/validation/residual-expectations.md)、[全频 S 误差](docs/validation/s-parameters.md)分别检查。新运行应使用独立目录，按程序打印的实际结果路径取数。

维护者从[接手指南](docs/development-workflow/agent-handoff.md)、[修改规范](docs/development-workflow/change-policy.md)和[变更记录](docs/changes/README.md)进入。
