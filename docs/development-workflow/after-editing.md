# 编辑后验证

在仓库根目录按影响范围选择检查，保留命令、退出状态和实际覆盖项。源码或构建配置变化后重新构建受影响的目标。配置切换及依赖发现见[构建检查](../testing/build-checks.md)。

## 文字、链接和参数

```powershell
python -B scripts/check_doc_links.py
python -B scripts/check_cli_reference.py
```

第一项检查根 `README.md`、存在的 `AGENTS.md` 和 `docs/` 中的本地行内链接。核实本地原归档时加 `--with-archives`。代码块内的路径和命令另核。第二项核对选项名，改 CLI 时再按[维护与复核](../cli-reference.md#维护与复核)对实际程序检查帮助与行为。

## 构建和回归

以下示例在已配置 CMake、Ninja 和 x64 编译器的 Developer PowerShell 中运行。使用默认构建根和生成器。

```powershell
.\scripts\run-local-regression.ps1 -Profile native -Configuration Release -Suite all
ctest --test-dir build/local-regression/native-Release -C Release -N
```

[回归脚本](../../scripts/run-local-regression.ps1)会构建并执行测试，`-N` 只列注册项。`quick` 用于快速定位，`all` 运行该配置注册的常规测试。涉及可选后端时选相应的 `mkl`、`mumps` 或 `mkl-mumps`，含 oneMKL 的配置用 `full` 可加 Node.js 端到端测试。依赖和外部输入决定实际覆盖，详见[测试入口](../testing/README.md)。区分未注册、跳过、按预期拒绝和实际数值通过。

## 数值与性能

1. 先复现最小反例，再核验正常工况和相邻边界。用[最小运行](../validation/minimum-run.md)检查后端、激励、频点、有限性与线性残差。需要独立参考时用[稠密波导验证](../validation/numerical-stability.md#6-可复验的小型独立对照)。原生 GMRES 覆盖其中一部分，缺 NumPy 返回 77 表示跳过。
2. 用[同网格比较](../engineering-reference.md#同网格复核)核对复数 S，记录最坏通道和频率。采样包括带端、展开点之间及相关截止或谐振邻域。区分近似方程残差、原系统残差和 S 误差。超差报告和未评估状态分别记录。
3. 性能调整先确认两边满足同一精度目标、完成相同工作量。按[性能基准](../testing/performance.md)同机串行交替复测。[配对脚本](../../scripts/benchmark_pair.py)适用于共用求解参数的完整矩阵。保留含首轮在内的逐轮数据。先读 `timing_exclusions` 与 `failed_limits`，未配置限值时需根据实测另行判定。分列离线、在线、频域、总耗时和进程峰值，注明单位、中位数和范围。

## 工程归档

从本次 `Output directory` 核对[发布状态与身份](../primitives/output.md)。对已成功发布的 schema 3 或 4 结果，按[归档命令](../engineering-reference.md#归档)选已有 `project/` 与 `results/` 的算例。工程和网格须为 `project/` 下的直接子文件，使用未占用的标签，核对 `SHA256SUMS.txt`。另附参考数据来源、端口映射、配置、精度判断和未覆盖项。失败现场单独保留。
