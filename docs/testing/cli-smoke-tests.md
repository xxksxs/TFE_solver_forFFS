# CLI 验证

下面以 Windows 多配置 Release 构建为例。使用相同源码的 Native 与 oneMKL 两套程序。每个脚本使用独立的新目录，运行后检查退出码。单频及一阶波导示例见[最小运行](../validation/minimum-run.md)。

```powershell
$Exe = 'build_pardiso/Release/bp_fem_solver.exe'
$Native = 'build/Release/bp_fem_solver.exe'
$Out = Join-Path $PWD ('tmp/cli-' + [guid]::NewGuid().ToString('N'))
& $Exe --help
node scripts/s_matrix_smoke.mjs --solver $Exe --out "$Out/matrix"
node scripts/true_residual_acceptance_smoke.mjs --solver $Exe --out "$Out/residual"
node scripts/vector_fitting_smoke.mjs --solver $Exe --native-solver $Native --out "$Out/vf"
python -B scripts/s_matrix_io_smoke.py -v
```

| 检查 | 关注点 |
|---|---|
| [完整矩阵](../../scripts/s_matrix_smoke.mjs) | 单端口、双端口、四端口列数，默认与显式矩阵，旧输出兼容、配对、选场、参考面与非法组合 |
| [真实残差](../../scripts/true_residual_acceptance_smoke.mjs) | 近展开点和远端，超差状态与结果保留，设定阶数与退出行为 |
| [VF](../../scripts/vector_fitting_smoke.mjs) | oneMKL 上对照小波导 Direct，检查预算、盲测、斜率和输出绑定。Native 验证缺少拟合能力时的处理。 |
| [矩阵文件](../../scripts/s_matrix_io_smoke.py) | 比较和归档使用的身份、行列与内容校验 |

## 端口、ALPS 和场

按[端口与装配](port-assembly-smoke.md)检查数值单模与 TFE 数值多模。解析 TE10 需要矩形截面，几何与方向测试见 [apm_winding_smoke.mjs](../../scripts/apm_winding_smoke.mjs)。非矩形端口的解析方式应被拒绝。高阶端口本征求解异常见[失败特征](../validation/failure-signatures.md)。

```powershell
$W = 'tests/fixtures/rectangular-waveguide'
& $Exe --aedt "$W/waveguide.aedt" --mesh "$W/waveguide.ngmesh" --out "$Out/alps" --sweep alps --alps-order 6 --sweep-points 5 --linear-solver direct --no-write-all-fields
& $Exe --aedt "$W/waveguide.aedt" --mesh "$W/waveguide.ngmesh" --out "$Out/field" --sweep direct --s-output legacy --sweep-points 1 --linear-solver direct --basis-order 1 --field-output-order 1
```

ALPS 检查 `result_ALPS/s_parameters.csv` 的五个频点、首端口入射的 S11/S21、展开点与诊断。Padé 阶数不能用来直接推定公共 ROM 的维数。场例检查 `result_DIRECT/field_last.vtu` 和复数 CSV。对照相同基阶、频点下的默认场输出，改变场采样阶数不应改变求解结果。若要验证三阶采样，需用 `-DBPFEM_OUTPUT_PARAVIEW=ON` 构建后再传 `--field-output-order 3`。
