# 命令行回归

在仓库根目录运行 PowerShell。以下按 Visual Studio 多配置构建定位。将路径换成同一源码构建出的实际程序，Ninja 单配置省去配置子目录。只运行当前具备的组合，记录其余缺项。

## 最小正反例

[命令行夹具](../../tests/cli_smoke.py)用临时单模副本跑 9、9.5、10 GHz 的 Direct 完整矩阵。它核对中文及空格路径、原始参数与文件摘要、重复发布、互易性和列功率，还检查非法数值、无自由端口迹、PEC 消去全部耦合、缺失网格、UTF-8 端口名、亚赫兹场文件名和 AWE 无效入射展开。对直接后端另有故意不达线性容差的失败样本，检验失败前已经执行的分解和回代是否留痕。

```powershell
$build = 'build_pardiso'
$exe = (Resolve-Path "$build/Release/bp_fem_solver.exe").Path
& $exe --help
if ($LASTEXITCODE -ne 0) { throw 'Solver help failed' }
ctest --test-dir $build -C Release -L cli -V --no-tests=error
if ($LASTEXITCODE -ne 0) { throw 'Check the CLI tests and their registration' }
```

也可单独运行 Python 3.10 及以上版本的测试，便于复核某个后端。下例可使用无 oneMKL 的 Native 构建。传入 `--backend direct` 时须改用编入 PARDISO 的程序，`--backend mumps` 需要启用 MUMPS。Python 测试传给求解器的扫频策略均按具体子例选择。

```powershell
$native = (Resolve-Path '.\build_native\Release\bp_fem_solver.exe').Path
python -B -X utf8 tests/cli_smoke.py $native --backend gmres
if ($LASTEXITCODE -ne 0) { throw 'GMRES CLI checks failed' }
```

这些 Python 夹具会清理临时运行目录。需保留结果文件时按[单点运行](../validation/minimum-run.md)、[完整矩阵对照](../algorithms/README.md#最小配对算例)在新目录复跑。只查选项名和帮助一致性用[参数检查](../cli-reference.md#维护与复核)。

## oneMKL 端到端

[自动注册](../../cmake/Tests.cmake)中的 `near_cutoff` 和 `run_profile` 使用 Python。前者从实际端口表读取离散截止，在其上方 1 Hz 起步检查普通及显式 TFE 路径的逐频标记和真实残差。后者检查两份报告的计数、耗时边界、未使用阶段和可重叠阶段。即使这些断言通过，也应另行判断带边复数 S 误差。见[近截止数值对照](../validation/numerical-stability.md)。

Node.js 脚本可用 `ctest --test-dir $build -C Release -L node -V --no-tests=error` 运行。先按[构建检查](build-checks.md)启用相应项目。每次调用的目录见日志中的 `output`，在构建树 `it/` 下按随机标识保存。需要直接重现时可用以下命令。`$exe` 是前面的 oneMKL 程序，`$native` 是同源码的无 oneMKL 程序。

```powershell
$root = Join-Path $PWD ('tmp/cli-' + [guid]::NewGuid().ToString('N'))
foreach ($name in 'apm_winding','s_matrix','true_residual_acceptance') {
    node "scripts/$($name)_smoke.mjs" --solver $exe --out "$root/$name"
    if ($LASTEXITCODE -ne 0) { throw "Check $name in $root" }
}
node scripts/vector_fitting_smoke.mjs --solver $exe --native-solver $native --out "$root/vf"
if ($LASTEXITCODE -ne 0) { throw "Check VF in $root" }
```

| 入口 | 预期与限制 |
|---|---|
| [解析端口定向](../../scripts/apm_winding_smoke.mjs) | 矩形 TE10 夹具，翻转部分三角片绕序后复 S 分量不变。物理积分线换向是另一项检查 |
| [完整矩阵](../../scripts/s_matrix_smoke.mjs) | 单、双、四端口，默认与显式矩阵、原生首列兼容、参考变换、指定场、非真空截面及拒绝分支 |
| [真实残差](../../scripts/true_residual_acceptance_smoke.mjs) | 同网格 Direct 正常对照、远展开与近截止超差仍发布、跨截止拒绝。检查 `true-residual-acceptance-smoke.json`，见[判读方法](../validation/residual-expectations.md) |
| [VF](../../scripts/vector_fitting_smoke.mjs) | 训练、预算、盲检、斜率、模型与原始矩阵。手工省去 `--native-solver` 会跳过无 oneMKL 时的拒绝检查 |
| [端口与装配](port-assembly-smoke.md) | 需要外部 Pillbox、同构建的 `io_parser_tests` 和新目录。单独列出可用性 |

## ALPS 与场的专项复核

- 固定 Block ALPS 与双自适应按[配对命令](../algorithms/alps-adaptive.md#诊断与独立核验)做固定、只拟合、只选模、两者同时四组。使用同一个单模工程和显式 TFE Direct。检查 `s_matrix.csv` 全部列、拟合阶数、实际块步和保留秩、选模状态及回退原因。若原模板仍声明两模，默认 Block ALPS 的矩阵要求会使其被拒。复现旧双边路径另选[传统 Lanczos–Padé](../algorithms/lanczos.md)。
- 场导出按[场可视化](../validation/field-visualization.md)检查。保持 `--basis-order` 和入射列不变，改变 `--field-output-order` 时核对原始复数 S 不变。矩阵默认不请求场，`--field-incident` 会选定一列并请求场。VF 只给网络参数。
