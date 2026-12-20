# 端口与装配烟测

本页区分导入、同一方程下的装配一致性、实际 CLI 响应三层检查。先在仓库根目录指定**同一次构建**的 `io_parser_tests` 和 `bp_fem_solver`。以下使用 Visual Studio 多配置 Release，Ninja 单配置去掉 `Release/`。

## 不需要外部算例的检查

```powershell
$bin = (Resolve-Path '.\build_pardiso\Release').Path
$probe = Join-Path $bin 'io_parser_tests.exe'
$solver = Join-Path $bin 'bp_fem_solver.exe'
$w = 'tests/fixtures/rectangular-waveguide'
& $probe "$w/waveguide.aedt" "$w/waveguide.ngmesh"
if ($LASTEXITCODE -ne 0) { throw 'Input checks failed' }
foreach ($method in 'numerical','tfe') {
    & $probe --port-baseline "$w/waveguide.aedt" "$w/waveguide.ngmesh" $method
    if ($LASTEXITCODE -ne 0) { throw "Port baseline failed for $method" }
}
```

- 两路径参数进入 [inspectRealInputs](../../tests/io_parser_tests.cpp)，检查实际工程解析、网格读取、有效体材料、面映射和保留表面，列出点、三角片、四面体及端口。可换为已配对的外部输入。此入口不建拓扑、不执行求解，也不接受正式 CLI 的设计选择或积分线配对清单。涉及多设计时仍须用[正式入口](../cli-reference.md#配对清单)复查。
- `--port-baseline` 进入同文件的 `inspectPortBaseline`。限定无损双端口、零阶、首端主模单独激励，`numerical` 每端口一模，`tfe` 每端口两模。该探针按真空截面检查。逐频以一般复向量 $x$ 比较 $A_0x$ 与 $A(f)x$、$b_0$ 与 $b(f)$，并单查边界块，避免体刚度掩盖端口差异。相对二范数容差 $10^{-11}$，分母为零时用绝对量。
- 探针核对虚拟模路由、非零激励、PEC 过滤、被动模零入射及 PEC 零阶单位行和一阶齐次行。它使用 `WavePortBC({}, false)` 来匹配仿射约定。Direct 的额外 TE 模出射端接在截止以下可以与此不同。上述比较只检验同一约定下的作用量，不能证明两种端接等价。

## 包含外部 Pillbox 的完整烟测

需要 Node.js、PARDISO 和[算例库](../validation/asset-inventory.md#算例库与工程配对)。以下沿用上一段变量。`../../benchmark` 按实际仓库布局定位，独立工作副本应改为算例库真实位置。输出目录必须不存在。

```powershell
$benchmark = (Resolve-Path '../../benchmark').Path
$out = Join-Path $PWD ('tmp/port-assembly-' + [guid]::NewGuid().ToString('N'))
node scripts/port_assembly_smoke.mjs --solver $solver --probe $probe --benchmark $benchmark --out $out
if ($LASTEXITCODE -ne 0) { throw "Inspect port-assembly-smoke.json and logs in $out" }
Get-Content -LiteralPath "$out/port-assembly-smoke.json" -Encoding UTF8 -Raw |
    ConvertFrom-Json | Select-Object status,settings
```

[Node.js 脚本](../../scripts/port_assembly_smoke.mjs)先无参数执行探针的输入回归，再跑下列两组算例，每组分别检查普通数值单模和旧 TFE 双模外积。求解器选择 Direct、`--s-output legacy`、零阶，要求实际线性求解收敛且相对残差不超过 $10^{-7}$。脚本默认 `--linear-solver direct` 和 `--threads 2`，这里的线程参数由脚本设置子进程环境。实际后端见报告。

| 算例 | 物理检查及适用范围 |
|---|---|
| 均匀矩形波导 | 真空，PEC 侧壁，截面 20 × 12 mm、长 20 mm。9–10 GHz 等距五点。两模分别与 TE10、TE01 解析截止比较，容许相对差 1%、6%。要求 $\lvert S_{11}\rvert\le 0.05$。传播相位误差按模 $\pi$ 计算，限 0.10 rad，用于容纳独立实本征向量的符号差。检验端口物理极性另用[积分线测试](../../tests/fastsweep/WavePorts.cpp) |
| Pillbox 陶瓷窗 | 取 `pillbox_window/project/Project4.aedt` 与同目录 `current.ngmesh`。脚本只在副本中按字节保留原二进制段，替换扫频字段为 5.6–6.0 GHz 九点。要求 $\lvert S_{21}\rvert\ge0.01$。该受控频带和基阶不能代表原工程的全带 HFSS 参考 |

本测试要求保留的传播模恰好等于可观测的两个主模。逐点核对 $P=|S_{11}|^2+|S_{21}|^2$，单模 $|P-1|\le10^{-6}$，旧双模 $|P-1|\le5\times10^{-4}$。这些界限只用于这个夹具及这组兼容输出。未检验每一入射列、显式 TFE 或多传播模完整功率。见[历史物理基线](../changes/2026-11-20-port-assembly-smoke.md)及[当前验证流程](../validation/validation-workflow.md)。

自动运行时用[本地回归脚本](build-checks.md)的 `-Profile mkl` 或 `mkl-mumps`，配 `-Suite full -BenchmarkRoot $benchmark` 注册 `port_assembly_smoke`。另有[旧适配脚本](../../scripts/run-port-assembly-smoke.ps1)可经 `-SmokeScript` 在 CTest 后执行，按默认布局定位外部算例。两种入口只需选一种。保留实际输出、各组日志、报告状态及工程副本和原件的摘要。
