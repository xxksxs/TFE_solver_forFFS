# 开发与维护

按当前任务选读。通用要求和兼容原则见[修改规范](change-policy.md)，查上次工程整合的实测范围与遗留项见[工程记录](../engineering/README.md)。

| 阶段 | 要确定的事 | 入口 |
|---|---|---|
| 更换环境 | 只取代码、新建空管理区，还是按既有版本带回私有资料 | [工作区初始化与迁移](workspace-migration.md) · [构建环境](../testing/build-checks.md) |
| 接手任务 | 哪个仓库、哪个版本、哪些文件和证据可用 | [接手指南](agent-handoff.md) · [变更记录](../changes/README.md) · [文档迁移记录](document-migration-plan.md) |
| 编辑前 | 固定基线与输入，约定验收方法、文件负责人和复核人 | [编辑前准备](before-editing.md) · [按模块分工](../task-splitting/README.md) · [Git 变更建议](git-workflow.md) |
| 修改实现 | 追踪调用方、接口、公式、输出与相应测试 | [实现与接口检查](during-editing.md) · [扩展点](../overview/extension-points.md) · [公式变更](change-policy.md#公式变更) · [算法映射](../architecture/algorithm-map.md) |
| 编辑后 | 按风险选回归，核对文档、结果、性能和归档 | [回归选择](../testing/regression-checklist.md#按风险选择对应回归) · [编辑后验证](after-editing.md) · [性能基准](../testing/performance.md) · [工程归档](../engineering-reference.md#归档) |
| 复审与交接 | 分清已验证、失败、待核与后续决策 | [审查清单](review-checklist.md) · [架构决策](../architecture/README.md#架构决策记录) · [技术债清单](../engineering/technical-debt.md) · [交接模板](handoff-template.md) |

## 可选工具与旧名称

工具按当前会话实际提供的名称选用。缺少对应项时可直接沿上表工作，无需安装额外工具。任务只要求计划或只读复核时，交付到该范围为止。

| 需要 | 旧名称或任务说明 | 当前可选名称或项目入口 |
|---|---|---|
| 拆解工作并明确验收条件 | 计划模板可能提及 `superpowers:using-git-worktrees`、`superpowers:subagent-driven-development`、`superpowers:executing-plans` | 可用 `writing-plans` 拆分任务。缺少模板提到的配套工具时，按[编辑前准备](before-editing.md)确认工作树和分工，按已约定的范围逐项核验 |
| 查明偏差 | 从最小反例定位首次分歧 | `systematic-debugging`，或按[失败特征](../validation/failure-signatures.md)定位 |
| 为可复现的缺陷补回归 | `superpowers:test-driven-development` | `test-driven-development`，或按[修改规范](change-policy.md#新功能与修复)保留反例与修复后的复测证据 |
| 核对完成声明 | `superpowers:verification-before-completion` | `verification-before-completion`，或按[交付前复核](review-checklist.md#交付前复核)核实本次证据 |
