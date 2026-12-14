# MGAWE 默认 3 点 × 12 阶

普通 `--sweep mgawe` 默认在扫频首点、中点和末点分别计算 12 个局部矩。单频运行在该频点计算 12 个局部矩。自适应模式的默认预算为 3 个展开点，每个已选点完成 12 个局部矩后再判断是否追加展开点。显式选项可覆盖点数、阶数或逐点配置。相关列在构造全局基时剔除，因此 `rom_dimension` 可以小于已完成的局部矩数之和。

CLI 和 C++ 入口的默认值均由 8 改为 12。使用说明见[工程参考](../engineering-reference.md)和[公式复现](../optimization/awe-family/paper-reproduction.md)。旧算例的阶数随各自运行记录保留。

## 验证

在本地工作树（基线 `72318cb139f9d27e96d135f485a1092709ae8fde`）使用 Windows MSVC Release、oneMKL PARDISO，设置 `MKL_NUM_THREADS=1` 与 `OMP_NUM_THREADS=1`。用 `scripts/run-local-regression.ps1 -Profile mkl -Configuration Release` 构建，通过初始缓存设置 `CMAKE_TRY_COMPILE_CONFIGURATION=Release`，避开编译器探测时的 PDB 错误。CTest 三组均通过，既有 `scripts/true_residual_acceptance_smoke.mjs` 的 26 项也均通过。

矩形波导五点 CLI 回归给出以下实测结果。阶数来自 `diagnostics.json`，分解及回代计数来自 `run.json`。旧可执行文件的默认路径完成 3×8、共 24 次全阶回代，在新的阶数断言处失败。

| 配置 | 展开点（GHz） | 局部阶数 | 数值分解 | 全阶回代 | ROM 维数 |
| --- | --- | --- | ---: | ---: | ---: |
| 固定默认 | 9、9.5、10 | 12、12、12 | 3 | 36 | 19 |
| 显式 `--mgawe-points 2 --mgawe-order 4` | 9、10 | 4、4 | 2 | 8 | 8 |
| 两个显式 `--mgawe-expansion` | 9、10 | 2、3 | 2 | 5 | 5 |
| 单频默认 | 9.5 | 12 | 1 | 12 | 12 |

用 IOStructure Setup2 的 290,856 四面体网格做 101 点快扫，CLI 省略 MGAWE 点数和阶数参数。

```powershell
& $solver --aedt $aedt --mesh $mesh --sweep mgawe --basis-order 0 --port-method numerical `
  --linear-solver direct --max-sweep-points 101 --no-write-all-fields --out $output
```

实际在 90、95、100 GHz 各完成 12 阶。一次符号分析、三次数值分解、36 次全阶回代，ROM 维数为 30，90–100 GHz 的 101 个 S 参数输出均为有限值。总耗时 66.90 s，其中离线构基 61.31 s。该次为默认配置验收。当前运行证据保存在本地 `tmp/mgawe-3x12-2026-11-25`。
