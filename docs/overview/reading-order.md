# 推荐阅读顺序

## 从命令行追到结果

1. 在[工程参考](../engineering-reference.md)确认输入配对、构建特性和输出范围。用[最小配对算例](../algorithms/README.md#最小配对算例)区分双通道与完整矩阵。已有结果可先打开该目录的 `run.json` 与 `timing.json`。
2. 对照[运行时数据流](runtime-flow.md)读 [runApplication](../../src/app/Application.cpp)、[runSimulation](../../src/app/SimulationRunner.cpp) 和 [buildModel](../../src/app/ModelBuilder.cpp)。关注模型构建后才确定的输出模式、频率和场选项。
3. 从 [makeSweepStrategy](../../src/factory/SweepStrategyFactory.cpp) 找实际策略，从 [makeSparseSolver](../../src/factory/SparseSolverFactory.cpp) 找线性求解器。先跟踪一个[普通 Direct 频点](../../src/sweep/direct/DirectSweep.cpp)及其[入射列](../../src/sweep/FullOrderPortSampler.cpp)，再对照目标算法。
4. 在[结果发布器](../../src/app/RunPublisher.cpp)区分运行中交付的场与诊断、策略返回的 S 参数、发布结束的最终报告。按[输出约定](../primitives/output.md)核实通道映射、验收状态和文件身份。

## 按任务跳读

| 任务 | 优先查阅 | 验证入口 |
|---|---|---|
| 解析、面映射或单位 | [网格和输入](../primitives/mesh.md)、[端口面解析](../../src/io/PortFaceResolver.cpp) | [输入测试](../../tests/io_parser_tests.cpp) |
| 单元矩阵、边方向或约束 | [有限元原语](../primitives/fem.md)、[关键不变量](../primitives/invariants.md) | [参考单元](../../tests/fastsweep/ReferenceTetrahedron.hpp)和[端口装配](../testing/port-assembly-smoke.md) |
| 端口极性、功率和显式迹替换 | [端口专题](../algorithms/ports.md)、[显式 TFE](../optimization/transfinite-element/README.md) | [端口验证](../validation/port-validation.md)、[紧凑系统对照](../../tests/fastsweep/TfeEquivalence.cpp) |
| 扫频公式、近似和自适应 | [算法索引](../algorithms/README.md)、[公式映射](../architecture/algorithm-map.md)、[Block ALPS 双自适应](../algorithms/alps-adaptive.md) | [降阶测试入口](../../tests/fastsweep_tests.cpp)、[残差定义](../validation/residual-expectations.md) |
| 线性求解、性能与内存 | [后端选择](../architecture/solver-selection.md)、[对象与缓存](../architecture/dependency-direction.md)、[释放时机](../architecture/ADR-001-solver-lifetime.md) | [线性求解测试](../../tests/sparse_solver_tests.cpp)、[计时与规模](../../tests/run_profile_tests.py) |
| 网络参数、场或归档 | [输出约定](../primitives/output.md)、[场可视化](../validation/field-visualization.md) | [输出检查](../testing/output-file-checks.md)、[运行比较测试](../../tests/compare_runs_tests.py) |
| 构建、测试和文档 | [模块布局](../architecture/module-layout.md)、[测试索引](../testing/README.md)、[修改规范](../development-workflow/change-policy.md) | [测试注册](../../cmake/Tests.cmake)、[链接检查](../../scripts/check_doc_links.py) |

继续维护前，先查[近期变更记录](../changes/README.md)和[安全规则](safety-rules.md)，明确本次要验证的分支与可以复用的证据。
