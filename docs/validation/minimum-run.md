# 最小验证运行

从仓库根目录打开 PowerShell。下面使用已编入 oneMKL 的 Release 程序、[波导模板](../../tests/fixtures/rectangular-waveguide/waveguide.aedt)及[配套网格](../../tests/fixtures/rectangular-waveguide/waveguide.ngmesh)。原模板每端声明两模。这里选普通数值主模、首端口入射和双通道输出，检查最低阶和一阶体基函数。仅需 Native 路径时，用[命令行回归](../testing/cli-smoke-tests.md)中的 GMRES 检查。

```powershell
$exe = (Resolve-Path '.\build_pardiso\Release\bp_fem_solver.exe').Path
$w = 'tests/fixtures/rectangular-waveguide'
$root = Join-Path $PWD ('tmp/minimum-' + [guid]::NewGuid().ToString('N'))
foreach ($order in 0,1) {
    $dest = Join-Path $root "wg$order"
    & $exe --aedt "$w/waveguide.aedt" --mesh "$w/waveguide.ngmesh" --out $dest `
        --port-method numerical --sweep direct --s-output legacy --sweep-points 1 `
        --linear-solver direct --basis-order $order --no-write-all-fields
    if ($LASTEXITCODE -ne 0) { throw "Direct failed for order $order" }
    $dir = Join-Path $dest 'result_DIRECT'
    $r = Get-Content -LiteralPath "$dir/run.json" -Raw -Encoding UTF8 -ErrorAction Stop | ConvertFrom-Json
    $s = @($r.sweep)
    if ($r.status -ne 'ok' -or $r.linear_solver_backend -ne 'PARDISO' -or
        $s.Count -ne 1 -or $s[0].freq_hz -ne 9.5e9 -or
        $s[0].linear_solve_status -ne 'converged' -or $null -eq $s[0].residual -or
        $s[0].residual -lt 0 -or $s[0].residual -gt 1e-7) { throw "Check $dir/run.json" }
    $s | Select-Object freq_hz,linear_solve_status,residual
    $csv = @(Import-Csv -LiteralPath "$dir/s_parameters.csv" -ErrorAction Stop)
    if ($csv.Count -ne 1 -or [double]$csv[0].freq_Hz -ne 9.5e9) { throw "Check $dir/s_parameters.csv" }
    foreach ($name in 'S11_real','S11_imag','S21_real','S21_imag') {
        $v = $csv[0].$name
        if ([string]::IsNullOrWhiteSpace($v) -or [double]::IsInfinity([double]$v) -or
            [double]::IsNaN([double]$v)) { throw "Invalid $name in $dir" }
    }
    $csv
    Get-Item -LiteralPath "$dir/field_last.vtu","$dir/timing.json","$dir/diagnostics.json" -ErrorAction Stop
}
```

- 两次都应读到 216 个有效四面体、两个端口、9.5 GHz。`--sweep-points 1` 取 9–10 GHz 中点。本夹具的 Setup 恰好也是该值，换工程时遵循[取点约定](../cli-reference.md#输入与频率)。
- 每个四面体的局部自由度分别为 6、20。检查首列 $S_{11},S_{21}$ 实虚部有限、两端主模传播和末频场。`--no-write-all-fields` 关闭逐频写出，兼容 Direct 仍保留末频场。命令中的残差界只检查本例的默认线性容差。文件存在之后还须[核对输出](../testing/output-file-checks.md)。
- 两种基阶对应不同离散空间。回归应按同一基阶配对。这里没有第二个入射列，无法验证互易性或全部矩阵通道。
- 接下来使用[单模派生工程](../algorithms/README.md#最小配对算例)运行两列单位入射，再核对[独立稠密解](numerical-stability.md)。仅对该纯文本夹具生成副本。真实工程的二进制段须按原字节保留。
