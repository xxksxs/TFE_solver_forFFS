# 架构文档索引

从一个输入文件追到最终散射矩阵，按下列顺序阅读。

1. [模块布局](module-layout.md)列出构建目标、源文件清单和运行入口。
2. [依赖方向](dependency-direction.md)说明模型所有权、策略注入、缓存与发布边界。
3. [求解器选择](solver-selection.md)区分扫频策略、线性求解后端和预条件器。
4. [数学过程与源码](algorithm-map.md)按算法列出公式、实现符号、共用步骤及复核入口。
5. [风险点](risk-points.md)列出修改端口、自由度与异常路径时需保持的约定。

[工程参考](../engineering-reference.md)记录 CLI、输出和比较口径。[接口化早期设计](../optimization/strategy-interfaces/plan.md)与[早期扩展示例](../optimization/strategy-interfaces/example.md)保留迁移背景。现有调用关系以本目录和当前源码为准。
