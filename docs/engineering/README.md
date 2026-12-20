# BP-FEM 工程整合与验证

本轮以 2026 年 12 月 20 日在 `main` 的工作树为基线。起点提交为 `14e8a4ec4b0d07477659760f98dc491ce0c8c85b`。另有 21 份已修改文件及 6 份未跟踪文件，包含 ALPS 两个独立自适应开关。整合前的 450 文件快照与该提交有差异。复现原版应使用本地 `TFE-Direct/integrate20/base/source.zip` 并对照 `base/snapshot.json`，不可只检出提交号。

先读[整合总报告](../changes/2026-12-20-engineering-integration.md)，其中列有构建命令、版本范围和仍需注意的数值问题。

## 怎样查证

| 结论 | 依据 |
|---|---|
| 代码量、重复实现、异常恢复、构建和测试 | [工程质量复核](quality.md) · [已修复问题与复验入口](repairs.md) · [重复运行差异](repeatability.md) · [整合边界](../architecture/ADR-002-integration.md) |
| 实际调用链与数学约定 | [数学核验](math-review.md) · [公式和源码对应表](../architecture/algorithm-map.md) · [算法分支](../algorithms/README.md) · [稀疏后端](../architecture/solver-selection.md) |
| 哪些异常已处理，哪些仍需限制使用 | [技术债清单](technical-debt.md) · [数值稳定性](../validation/numerical-stability.md) |
| 如何判断数值误差 | [重构前后及同网格对照](accuracy.md) · [工程复验](cases.md) · [VF 逐步复算](vf-refit.md) |
| 如何复核时间与峰值 | [实测与波动](benchmarks.md) · [配对实验](../testing/performance.md) · [数据与内存流](../architecture/dependency-direction.md) |
| 旧工程、网格、快扫和离散解 | [资产清单](../validation/asset-inventory.md) · [算例选择与复现](../validation/validation-workflow.md) |
| 新环境如何重跑 | [构建矩阵](../testing/build-checks.md) · [测试清单](../testing/README.md) · [输入输出](../engineering-reference.md) |
| 继续维护 | [接手指南](../development-workflow/agent-handoff.md) · [架构决策](../architecture/README.md) · [故障定位](../validation/failure-signatures.md) |

## 证据位置

> **2026-12-20 归档后的查证方式**。下段保留整合时的存放位置。`integrate20/ledger/index.csv` 的 8,518 条记录中，6,978 项留在原位，另 1,540 项在本机归档 `20261220-old-runs/02-integration.zip`。
>
> 查单项时在清单的 `path` 前补 `TFE-Direct/integrate20/`，按[查证示例](../validation/historical-evidence.md#如何核对原件)用原路径与完整 SHA-256 核对。复核整份清单时，在配套工作区的 `TFE-Direct/` 下运行 `python -B -X utf8 项目管理/维护/lookup_evidence.py --ledger`。该工具和原始资料仅在本机提供。

额外实验保存在本地 `TFE-Direct/integrate20/`，与仓库、论文和历史实验分开。`PROGRESS.md` 逐阶段记录实际改动、失败和复测。`base` 保存整合前源码、构建和实跑，`dev` 为修复期间复测。`merges` 保存按文件审阅的独立增量。各实验子目录保留实际命令和结果，不能将不同目录中的时间或峰值拼成同一组。仓库外输入和历史证据不会随源码分发。
