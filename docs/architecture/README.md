# 架构与工程边界

第一次追踪算例，先读[运行时数据流](../overview/runtime-flow.md)。判断某个模块能否替换、共享或提前释放数据时，按下表查证。

| 问题 | 权威页 |
|---|---|
| 哪些源文件编入同一个库，谁负责解析、装配、投影和发布 | [模块布局与构建产物](module-layout.md) |
| 哪些模块可以互相调用，对象由谁持有，改配置后哪些缓存失效 | [依赖方向与对象生命周期](dependency-direction.md) |
| 求解器、预条件和稀疏分解的能力如何选择 | [求解器选择](solver-selection.md) |
| 论文公式对应哪段代码，各策略共用哪些数学步骤 | [数学过程与源码](algorithm-map.md) |
| 怎样解释不同策略的峰值内存和复用限制 | [固定矩阵会话与全阶数据释放](ADR-001-solver-lifetime.md) |
| 整合后哪些流程共享，哪些数值约定必须分开 | [算法和交付边界](ADR-002-integration.md) |
| 计算异常应先检查哪个交接点 | [风险点与隔离方法](risk-points.md) |
| 新增策略、端口、后端或输出需改哪些位置 | [扩展点](../overview/extension-points.md) |

## 架构决策记录

- [ADR 001 · 固定矩阵会话与全阶数据的释放时机](ADR-001-solver-lifetime.md) 记录现行选择、备选方案、适用条件和验证入口。

跨模块所有权、依赖方向、接口兼容性或资源策略发生重要变化时，在本目录按 `ADR-编号-主题.md` 记录决定与理由，列明状态、影响范围、备选及成本、验证与替代关系。保留已被替代的记录，并链接新决定。日常实现差异与复测结果进入[变更记录](../changes/README.md)。

[早期接口设计](../optimization/strategy-interfaces/plan.md)和[扩展示例](../optimization/strategy-interfaces/example.md)保留历史背景。核对可执行能力请结合当前源码、[CLI 选项](../cli-reference.md)与[实际测试](../testing/README.md)。
