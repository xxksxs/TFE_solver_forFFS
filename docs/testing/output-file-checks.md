# 结果发布与文件核查

文件字段、单位和写出条件由[输出约定](../primitives/output.md)维护。先记录本次程序的退出码和 `Output directory`，再检查以下项目。结果发布成功与数值达标分别判定。

## 核对一次实际运行

1. 目录应已发布，存在 `run.json` 且 `status=ok`。拒绝 `.bpfem-pending-*` 或含 `run.json.pending` 的目录。对已归档副本核对原始路径和归档清单。重跑产生的新目录与旧目录须分开。失败时保留控制台和已有的 `run.log`、`run.crash.log` 及失败报告。解析阶段拒绝可能尚无输出目录。
2. 核对本次程序和输入文件的 SHA-256、`input_pairing`、`options`、`problem`、端口顺序与 `sweep` 频率。核对 `timing.json` 与 `run.json` 的实际后端、工作量、总耗时和分解计数。命令行指定的预条件可能被直接后端忽略，检查 `effective_preconditioner`。
3. schema 3 查首列 `s_parameters.csv`。schema 4 查 `s_matrix.csv` 与 `s_matrix_ports.json`，每频有 $N^2$ 条有限复数，按入射列、接收行顺序完整排列。两端口及以上核对兼容 CSV 与原生矩阵第一列前两项，单端口不应有虚构的 $S_{21}$。参考变换另写 `s_matrix_calibrated.csv`。
4. 按[文件身份读取器](../../scripts/run_output_identity.py)核对 `outputs` 以及 `sidecars_sha256`。后者记录计时、根诊断和实际存在的逐列诊断、基条件表。旧报告可能缺少这一绑定，应记录其证据限制。当前声明了摘要的输出被替换或缺失时须报错。VTU、日志和 `run.json` 自身不在此表中，需按[归档步骤](../engineering-reference.md#归档)另留清单。
5. 查看根诊断和适用的 `incident_i/diagnostics.json`。核对每列的点数、阶数与终止原因，区分[线性、投影和原方程残差](../validation/residual-expectations.md)。VF 核对训练、控制、盲检、模型及可选的全阶或导数文件。场按[请求的列与频率](../validation/field-visualization.md)复查，不能只数文件。

在仓库根目录将 `$runDir` 设为本轮已发布的实际目录。下例使用与比较工具相同的读取器，校验摘要与文件结构，不会写入结果目录。原始工程和程序仍须与实验清单独立比对。

```powershell
python -B -X utf8 -c "import sys; sys.path.insert(0, 'scripts'); from compare_runs import load_run; r=load_run(sys.argv[1]); print(r.report_hash, r.report['schema'], len(r.samples), r.diagnostics.get('true_residual_acceptance'))" $runDir
if ($LASTEXITCODE -ne 0) { throw 'Run identity or structure check failed' }
```

单目录读取不验证每个通道的物理误差，也不重算校准变换。双目录、完整矩阵和外部幅值的比较见[工程参考](../engineering-reference.md#同网格复核)。

## 修改发布器或比较脚本之后

```powershell
python -B -X utf8 scripts/s_matrix_io_smoke.py -v
if ($LASTEXITCODE -ne 0) { throw 'S matrix or archive checks failed' }
python -B -X utf8 tests/compare_s_matrix_tests.py -v
if ($LASTEXITCODE -ne 0) { throw 'Touchstone checks failed' }
python -B -X utf8 tests/compare_runs_tests.py -v
if ($LASTEXITCODE -ne 0) { throw 'Comparison checks failed' }
```

[矩阵与归档反例](../../scripts/s_matrix_io_smoke.py)包括同布局文件被替换、缺行、伪造单端口兼容列、计时或 VF 数据被换掉。[Touchstone](../../tests/compare_s_matrix_tests.py)检查模态与终端声明冲突。[运行对照](../../tests/compare_runs_tests.py)检查输入不匹配、极性差异、频率交集和近零相位。程序侧还要运行[命令行正反例](cli-smoke-tests.md)，确认故障不会产生可误读的成功目录。
