# 优化路线与历史规划

[优化专题索引](optimization/README.md)集中维护各主题的现行入口、设计稿和历史实测。旧链接仍可从本页进入。

- 复现现有功能先看[工程参考](engineering-reference.md)、[策略与端口组合](cli-reference.md#如何选择矩阵与端口方程)和[算例配对](validation/asset-inventory.md)。从[算法映射](architecture/algorithm-map.md)追踪实现和限制。
- 研究项目演进可读[原型差距分析](optimization/overview.md)和[四期设想](optimization/roadmap-phases.md)。早期目标分为数值核心、工程适用范围、大规模并行与多物理、产品化四类。工期、精度和性能目标是当时的估计，实际交付及测量另查[变更记录](changes/README.md)。
- 准备新改动时，按[扩展点](overview/extension-points.md)确定修改范围。核对[跨模块不变量](primitives/invariants.md)，从[实际注册的测试](testing/README.md)和[分级验证](validation/validation-workflow.md)选择证据。记录与旧版本的关系、适用边界和未验证项，历史计划中的复选框保留原貌。
