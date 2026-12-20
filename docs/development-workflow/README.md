# 开发与维护

新接手任务从[快速接手指南](agent-handoff.md)开始。通用要求见[修改规范](change-policy.md)，工程整合的实测范围与遗留项见[工程记录](../engineering/README.md)。

| 要做的事 | 入口 |
|---|---|
| 识别当前基线、配对算例、安排协作 | [编辑前准备](before-editing.md) · [Git 变更建议](git-workflow.md) |
| 接入功能、扫频策略、端口、求解器、CLI 或输出 | [实现与接口检查](during-editing.md) · [扩展点](../overview/extension-points.md) |
| 核对公式、改动数学约定、同步专题 | [公式变更](change-policy.md#公式变更) · [算法映射](../architecture/algorithm-map.md) |
| 运行回归、量测性能、归档算例 | [编辑后验证](after-editing.md) · [性能基准](../testing/performance.md) · [工程归档](../engineering-reference.md#归档) |
| 复审、记录决策、跟踪技术债 | [审查清单](review-checklist.md) · [架构决策](../architecture/README.md#架构决策记录) · [技术债清单](../engineering/technical-debt.md) |
| 交接任务或查找旧资料 | [交接模板](handoff-template.md) · [变更记录](../changes/README.md) · [文档迁移记录](document-migration-plan.md) |
