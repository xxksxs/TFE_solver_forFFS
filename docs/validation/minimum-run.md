# 最小验证运行

在仓库根目录使用 oneMKL Release 可执行程序和随仓库提供的双端口矩形波导。这里显式要求兼容输出，以便同时检查复数 S11、S21 和末频场。两次运行分别建模，保持网格、端口、频率与后端一致。

```powershell
$Exe = 'build_pardiso/Release/bp_fem_solver.exe'
$W = 'tests/fixtures/rectangular-waveguide'
$Root = Join-Path $PWD ('tmp/minimum-' + [guid]::NewGuid().ToString('N'))
foreach ($Order in 0,1) {
    & $Exe --aedt "$W/waveguide.aedt" --mesh "$W/waveguide.ngmesh" --out "$Root/wg$Order" --sweep direct --s-output legacy --sweep-points 1 --linear-solver direct --basis-order $Order --no-write-all-fields
    if ($LASTEXITCODE) { throw "Waveguide run failed for order $Order" }
}
```

- 9–10 GHz 频带的单输出点应为 9.5 GHz。局部自由度分别为 6 和 20。
- 检查实际端口、截止、后端和线性残差。两个结果目录分别是 `wg0/result_DIRECT/` 和 `wg1/result_DIRECT/`，均应含 `s_parameters.csv`、`field_last.vtu` 及运行记录。
- 比较代码改动前后时固定同一基阶。不同基阶对应不同离散空间，不能要求两者逐字节相等。
- 完整矩阵需要按每个端口的保留模式数核对条件。该夹具声明双模。[CLI 矩阵测试](../testing/cli-smoke-tests.md)使用单模副本检查各入射列。
