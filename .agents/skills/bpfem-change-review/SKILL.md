---
name: bpfem-change-review
description: 评审 BP-FEM 求解器仓库的具体变更，按影响选回归，或复核已授权的修改。用于核对行为契约、负例、检查结果及文档同步。单纯讲解算法、查旧算例或询问术语时无需进入变更流程。
---

# BP-FEM 变更复核

从本文件目录的 `../../..` 找到[仓库入口](../../../AGENTS.md)，按[接手指南](../../../docs/development-workflow/agent-handoff.md)核对实际 Git 根、HEAD、暂存与未暂存差异及新增文件。区分正式仓库、旧原型和实验副本。涉及运行结论时另核可执行文件来源、摘要与构建配置。

## 先确定范围

- 只要计划时列出拟检查项及其判据后停下。只审查时只读定位，给出证据和建议，不改文件，不擅自启动构建、回归或求解。
- 已获修改授权时，按[修改规范](../../../docs/development-workflow/change-policy.md)确定责任页和影响边界。构建、仿真、提交与推送各按用户授权范围执行。多人协作时为共享文件指定一位编辑者，由另一人复核输入和输出。

## 沿变更选择证据

1. 从变更文件追到入口、下游消费者和可观察行为，定位对应文档、正常对照和最小反例。按[检查入口](../../../docs/development-workflow/after-editing.md)与[回归清单](../../../docs/testing/regression-checklist.md)选能区分新旧行为的检查。文档链接与 CLI 选项分别用 `python -B scripts/check_doc_links.py`、`python -B scripts/check_cli_reference.py` 核对，已有回归脚本按实际后端和改动面选取。
2. 例如只审查输出绑定，先读[输出约定](../../../docs/primitives/output.md)及[文件核查](../../../docs/testing/output-file-checks.md)，沿发布器、摘要读取器与比较脚本检查。一份结构合法但已被替换的 CSV 应遭拒绝。只读时查现有负例和证据，不动实际输出。获准复测时使用隔离夹具，并保留未替换的正常对照。
3. 需要拆分任务时可用 `writing-plans`。出现偏差用 `systematic-debugging` 定位首个异常，适合回归的修复用 `test-driven-development` 先复现再修复。交付前用 `verification-before-completion` 核实声明。缺少工具时遵循仓库对应检查说明，标明未运行项。

按[交接模板](../../../docs/development-workflow/handoff-template.md)取用相关字段。审查发现注明文件及行号、契约依据、影响与复现条件。区分实际执行、历史证据和待执行命令，列出退出状态、证据位置、覆盖缺口、文档同步点和回退办法。发布成功、数值达标和性能可比分别判定。
