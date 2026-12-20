# 编辑后验证

在仓库根目录按影响范围选择检查，保留命令、退出状态和实际覆盖项。源码或构建配置变化后重新构建受影响的目标。配置切换及依赖发现见[构建检查](../testing/build-checks.md)。

## 文字、链接和参数

从[文档地图](../overview/document-map.md#主要维护位置)确定主题的主说明页，按[修改规范](change-policy.md#文档同步与决策)保留设计草稿、假设、旧命令和实测各自的适用范围。只改文档时可在仓库根目录离线复查。

```powershell
python -B scripts/check_doc_links.py
if ($LASTEXITCODE -ne 0) { throw 'Document link check failed' }
python -B scripts/check_cli_reference.py
if ($LASTEXITCODE -ne 0) { throw 'CLI reference check failed' }
```

[链接检查](../../scripts/check_doc_links.py)覆盖根 `README.md`、存在的 `AGENTS.md` 和 `docs/` 中的本地行内链接。外部网页、纯文本路径和代码块内的命令另核。新增或移动专题后，从[文档首页](../README.md)沿实际链接查到新页，再核对旧路径与标题锚点、中文编码及相对路径。把核验结果和未覆盖项写入[变更记录](../changes/README.md)。

| 查证范围 | 如何核对 | 结果边界 |
|---|---|---|
| 仓库内链接 | 使用上面的链接命令，核对文件、大小写、标题和行号 | 跳过的 `tmp/` 与外部算例库链接不计入已检查数。只改文字和链接时无需构建求解器 |
| 历史原路径 | 在配有本机资料的仓库根目录运行 `python -B -X utf8 scripts/check_doc_links.py --with-archives` | 对仍写成链接的本机资料检查原址是否存在及指定行号。该选项不读压缩包、不验内容摘要。保留缺失报告 |
| 已归档或版本存疑的原件 | 按[历史证据索引](../validation/historical-evidence.md)核对原路径、清单、实际文件或包内成员的字节数与 SHA-256 | 另列原位、归档、版本不符和未核项。归档匹配不能消除原址缺失，也不能证明历史数值达标 |

### 参数行为抽查

[参数检查](../../scripts/check_cli_reference.py)默认比对解析器、帮助源码与参数表中的选项名。加 `--exe` 时取实际程序的帮助文本。两种方式都只核对名称。复核默认值、别名或互斥关系时，从[参数表与解析入口](../cli-reference.md#维护与复核)追到[默认配置](../../include/bpfem/core/SimulationConfig.hpp#L104-L133)、[组合校验](../../src/app/CommandLineValidation.cpp)和现有断言。以下是按改动选用的例子。

| 需区分的行为 | 可复查的正反例 |
|---|---|
| [WCAWE](../cli-reference.md#wcawe-与真实残差报告) 的目标阶数与实际展开点 | [应用测试](../../tests/application_tests.cpp#L170-L185)检查省略阶数时目标为 12、显式传 16 时记录为 16。[波导脚本](../../scripts/true_residual_acceptance_smoke.mjs#L270-L286)对照旧 `--wcawe-expansion` 传入与省略两组，核对实际中点、告警和相同的 S 表摘要 |
| 真实残差报告与 [MGAWE](../cli-reference.md#mgawe) 选点 | [旧别名解析](../../tests/application_tests.cpp#L279-L285)保留兼容标记。[波导脚本](../../scripts/true_residual_acceptance_smoke.mjs#L235-L245)核对超差仍发布，[组合反例](../../scripts/true_residual_acceptance_smoke.mjs#L287-L296)检查报告与真实残差自适应不能并用。另核 Taylor 默认路径与显式 `paper` 的[插值参数](../../tests/application_tests.cpp#L212-L252) |
| [ALPS](../cli-reference.md#alps) 的新旧自适应 | [应用测试](../../tests/application_tests.cpp#L310-L345)在 oneMKL 配置核对默认固定块矩阵、两个新开关分别启用和错误输出形式。两个新开关可以合用，旧 `--alps-adaptive` 与任一新开关[互斥](../../src/app/CommandLineValidation.cpp#L9-L22)。未编入 oneMKL 时，另看[缺依赖拒绝](../../tests/application_tests.cpp#L351-L354) |

上述链接说明测试意图。报告程序实测时，另按[命令行回归](../testing/cli-smoke-tests.md)记录实际构建、运行命令、退出状态和所验证的分支。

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
