# 数值验证索引

先确认本次要证明的结论，再选择参考解。只要涉及端口或材料，先按[算例配对清单](asset-inventory.md#对照档应如何取数)核对原始输入。已构建程序从[矩形波导单点](minimum-run.md)开始，按[验证流程](validation-workflow.md)逐步扩大到全频带和工程算例。

| 要回答的问题 | 参考与判读 |
|---|---|
| 装配与线性求解是否正确 | [材料和单位](material-units.md)、[端口与激励](port-validation.md)、[原始系统残差](residual-expectations.md)。用独立单元积分、解析波导或小型稠密解排除实现共错 |
| 哪一步引入扫频偏差 | [数值稳定性与独立复算](numerical-stability.md)分别对照同网格 Direct、不降阶的近似方程和实际降阶结果 |
| 哪个频率、哪一列超差 | [散射参数比较](s-parameters.md)给出复数、幅值、相位、近零点和功率检查。[输出检查](../testing/output-file-checks.md)确认原始列、校准表和文件身份 |
| 场图或工程曲线异常 | [场可视化](field-visualization.md)、[常见失败特征](failure-signatures.md)。先排除输入错配、无效激励与不收敛 |
| 此前在哪些算例上验证过 | [科研资产清单](asset-inventory.md)、[算法与夹具基线](../algorithms/README.md)、[历史变更](../changes/README.md)。引用时保留对应版本、网格、实际点数和输出范围 |

[构建和测试](../testing/README.md)维护自动回归入口。[命令行参考](../cli-reference.md)维护参数和默认行为。[工程参考](../engineering-reference.md)维护比较与归档命令。
