# 回归与交接清单

## 开始前

按[审查清单](../development-workflow/review-checklist.md#开始前)固定版本、比较条件和输入身份，再按下表选取受影响的分支。

## 按风险选择对应回归

| 改动位置 | 回归入口与应保留的证据 |
|---|---|
| 构建、工具、帮助和文档 | [注册与分层](README.md)、[依赖检查](../architecture/dependency-direction.md#依赖检查)、[参数与链接](../development-workflow/after-editing.md#文字链接和参数)。保存配置日志、发现项目与实际执行结果 |
| 解析、FEM、端口 | [材料单位](../validation/material-units.md)、[端口装配](port-assembly-smoke.md)、[并行分块](README.md#并行单元积分)及[独立参考](../validation/numerical-stability.md#6-可复验的小型独立对照)。保留故障输入与正常对照 |
| 线性求解与扫频 | [求解器测试](README.md#从失败项定位)、[同网格复验](../validation/validation-workflow.md)。核对每个有效 RHS 的原始残差、局部阶数、保留维数、回退、实际入射列与全部可比复数 |
| 结果发布与后处理 | [CLI 正反例](cli-smoke-tests.md)、[文件身份](output-file-checks.md)、[场验证](../validation/field-visualization.md)。核对失败时的输出状态，旧结果应未被改写 |
| 性能与内存 | [配对复测](performance.md)与[求解器优化](../optimization/solvers-and-sweeps.md)。确认数值和工作量可比后再列逐轮时间、进程峰值、范围及中位数 |

## 交付前

按[交付前复核](../development-workflow/review-checklist.md#交付前复核)核对执行证据、未覆盖分支和回退方法。
