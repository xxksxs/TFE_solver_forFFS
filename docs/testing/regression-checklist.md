# 回归与交接清单

## 开始前

- [ ] 固定提交、未提交工作树、源码与程序摘要、编译器和依赖。各[构建配置](build-checks.md)分开，核对实际运行库与线程环境。
- [ ] 写清本轮改变的因素、基准的适用域、误差目标、阈值依据和性能计时边界。使用独立目录，保留修改前程序与数据。
- [ ] 核对[工程与网格](../validation/asset-inventory.md)的同批身份。注明体材料、墙面、基阶、有效单元、端口映射、模态、极性、参考面、功率、激励列数和实际频率数组。

## 按风险选择对应回归

| 改动位置 | 回归入口与应保留的证据 |
|---|---|
| 构建、工具、帮助和文档 | [注册与分层](README.md)、[依赖检查](../architecture/dependency-direction.md#依赖检查)、[参数与链接](../cli-reference.md#维护与复核)。保存配置日志、发现项目与实际执行结果 |
| 解析、FEM、端口 | [材料单位](../validation/material-units.md)、[端口装配](port-assembly-smoke.md)、[并行分块](README.md#并行单元积分)及[独立参考](../validation/numerical-stability.md#6-可复验的小型独立对照)。保留故障输入与正常对照 |
| 线性求解与扫频 | [求解器测试](README.md#从失败项定位)、[同网格复验](../validation/validation-workflow.md)。核对每个有效 RHS 的原始残差、局部阶数、保留维数、回退、实际入射列与全部可比复数 |
| 结果发布与后处理 | [CLI 正反例](cli-smoke-tests.md)、[文件身份](output-file-checks.md)、[场验证](../validation/field-visualization.md)。核对失败时的输出状态，旧结果应未被改写 |
| 性能与内存 | [配对复测](../optimization/solvers-and-sweeps.md)。确认数值和工作量可比后再列逐轮时间、进程峰值、范围及中位数 |

## 交付前

- [ ] 记录实际运行命令、工作目录、退出状态、输出路径、摘要、失败与跳过原因。测试入口通过不代表每个后端都被执行。
- [ ] 按[残差判读](../validation/residual-expectations.md)和[复数对照](../validation/s-parameters.md)分别判定。标记未评估、报告超差、缺测与精度不合格的结果。不要以失败前的时间宣称加速。
- [ ] 若出现无法解释的差异，先隔离首个偏差，再决定是否保留变更。保留原始基准、失败批次和回退方式。不要用重写参考输出消除差异。
- [ ] 同步唯一权威页和[变更记录](../changes/README.md)。按[交接模板](../development-workflow/handoff-template.md)标注本次复跑、仅复读旧档、受限项目和下一项直接核验。
