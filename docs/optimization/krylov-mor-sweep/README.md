# 快速扫频模块（Krylov MOR）专题目录

本目录保留 2026 年 5 月跨装配、求解和后处理的 Krylov 降阶评审稿。当前可用算法、端口和输出组合见[扫频算法](../../algorithms/README.md)与[参数表](../../cli-reference.md#如何选择矩阵与端口方程)。

## 文档列表

| 资料与版本 | 用途及同步责任 |
|---|---|
| [英文理论源稿](theory.tex) · [英文 PDF](theory.pdf)，`13ae3b8`，Draft for review | 英文稿的修订者在本目录以 `pdflatex theory.tex` 编译，核对改动的公式、符号、标签和对应译段 |
| [中文理论源稿](theory-cn.tex) · [中文 PDF](theory-cn.pdf)，`13ae3b8`，评审稿 | 中文译稿使用 `ctexart` 和 `xelatex theory-cn.tex`。中文稿的修订者核对英文对应段及中文编译件 |
| [历史开发计划](plan.md)，2026 年 5 月起草、6 月修订 | 保留目标、非目标、模块布局、CLI、API 草案、风险、验收标准和分阶段交付。原拟的自动回退、精度和加速目标属于该计划 |

原稿允许任一语言作为修订起点，要求同步另一份。发起修订者负责两份源稿和编译件的版本记录，复核者按同名标签检查。2026-12-20 只核得两个 TeX 各有 12 个节和相同的 10 个标签序列，未逐式比对译文，也未重新编译。其他同名资料见[附件清单](../../references/README.md#附件清单)。

## 评审与放行

下列三步保留原型阶段的评审安排。原拟按需创建的 `reviews/`、`reviews/round-1.md` 和 `progress.md` 均未随本目录提供。现行修改流程见[修改规范](../../development-workflow/change-policy.md)。

- 第一步：阅读[理论源稿](theory.tex)与[开发计划](plan.md)，在 `reviews/round-1.md` 中记录修改意见。
- 第二步：作者按反馈修订两文。直到双方在评审记录中签字后，才允许进入实现阶段。
- 第三步：实现阶段开始后，本目录补充 `progress.md` 跟踪每个里程碑的完成情况，并把代码改动指向[开发计划](plan.md)中具体任务。

## 与现有文档的关系

- [优化专题索引](../README.md)接续[原型分期设想](../roadmap-phases.md)和[求解器与扫频优化](../solvers-and-sweeps.md)。旧入口见[优化路线](../../optimization-roadmap.md)。
- [不变量](../../primitives/invariants.md)覆盖端口归一化、对称装配、单位和稀疏图复用。[求解器选择](../../architecture/solver-selection.md)说明扫频策略与线性后端的关系。
- 原拟的 `Cavity h-convergence + Sweep MOR` 案例属于规划。当前可用的基准与验证范围见[数值验证](../../validation/README.md)。
