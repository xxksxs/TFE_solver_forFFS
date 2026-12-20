# 架构风险点

从症状选择排查顺序。下表列的是可能原因和可区分它们的检查。实际缺陷需保留触发输入、版本、输出、失败断言和复测证据。物理量、几何和矩阵的详细约定集中在[关键不变量](../primitives/invariants.md)。

## 从异常定位到交接点

| 观察到的异常 | 优先查什么 | 怎样隔离 |
|---|---|---|
| 工程可读，截止或谐振位置整体平移 | 设计、Setup、频带、长度单位、有效四面体、材料指派和截面介质 | 对照[配对清单](../cli-reference.md#配对清单)和[导入测试](../../tests/io_parser_tests.cpp)。用几何尺寸和填充介质单独复核截止。导入成功只说明输入通过已实现的检查 |
| 幅值相近，传输相位翻转 | [积分线方向](../../src/fem/PortIntegrationLine.cpp)、端口映射、参考面和阻抗 | 固定入射约定，只反转一端极性。比较同一物理通道的复数响应，再核对原生与校准矩阵。见 [WavePorts](../../tests/fastsweep/WavePorts.cpp)、[校准测试](../../tests/s_matrix_calibration_tests.cpp) |
| 端口有模式但右端为零，或旧通道全零 | 自由迹、PEC 覆盖、主模传播条件、首端口激励和功率归一化 | 对照 [preparePorts](../../src/app/PortSetup.cpp) 与 [cachedConstrainedDofs](../../src/fem/PecConstraints.cpp) 的消元前后耦合，再看 [ResultExtractor](../../src/post/ResultExtractor.cpp) 的低于截止占位行为。零右端的零解无法证明激励有效 |
| 更换端口或网格后出现旧结果 | 结构版本、几何缓存、已交付的仿射系统、算法保存的引用 | 用新模型重新计算，并按 A、B、A 顺序复用同一个工厂策略，比较三次结果。oneMKL 用例见 [checkModelLifetime](../../tests/application_tests.cpp)。逐项核对[失效规则](dependency-direction.md#缓存有效条件与失效) |
| 端口数正确但列顺序或相位不对 | 物理通道、虚拟模态、`faceId`、AEDT ID 和数组下标 | 用非对称的已知矩阵验证序列化，另把每列同独立入射对照。只检查互易矩阵可能看不出转置。见[矩阵测试](../../tests/fastsweep/ScatteringMatrix.cpp)、[输出工具测试](../../scripts/s_matrix_io_smoke.py) |
| 装配出现图外条目或非对角系数翻倍 | [预建图](../../src/fem/FEMAssembler.cpp)、边界 `declareSparsity`、[上三角写入](../../src/linalg/SparseMatrix.cpp) | 与独立稠密小矩阵和随机向量作用对照。普通非对角只写一次。显式合同变换把一对非对角折叠至紧凑对角时需两份贡献，见 [TfeEquivalence](../../tests/fastsweep/TfeEquivalence.cpp) |
| 场图跳变，网络参数看似正常 | 全阶与紧凑下标、提升系数、场通道和局部节点顺序 | 把导出前的原维场重新投影到所选 S 列。用相反定向的共享边核对 [VTU 读回](../validation/field-visualization.md)及[场与 S 对照](../../tests/fastsweep/Diagnostics.cpp) |
| 逐列改成批量后精度或工作量变化 | 后端批量能力、精化策略、原式逐列残差、实际回代次数 | 用同一矩阵和相同 RHS 分别做单列、整批和尾批。对照 [SolverLifecycle](../../tests/fastsweep/SolverLifecycle.cpp)。一次调用可以含多个向量，精化也会增加回代 |
| 程序退出正常，模型误差仍大 | 使用的方程、频率变量、残差类型和判停原因 | 按下节分离线性解、投影和物理频变方程的误差，再用同网格 Direct 核对全部目标频点的复数 S |
| 数值未变，内存或计时突增 | 同时存活的单元缓存、图、后端副本、因子、列基、场及预检备份 | 查[释放时机](ADR-001-solver-lifetime.md)和[计时边界](../overview/runtime-flow.md#时间和内存如何解释)。保持相同线程、诊断和输出内容，独立进程串行交替重复。库内估计不能代替进程实测 |

## 不同方程如何对照

- **高次模端接**　[PortSetup](../../src/app/PortSetup.cpp) 为 Direct 与 VF 选择全阶端接。[WavePortBC](../../src/bc/WavePortBC.cpp) 中无激励的出射高次 TE 模低于截止时贡献实衰减项，截止时为零。旧外积仿射路径的截止下约定不同。显式 TFE 又改变自由度与端口坐标。分别核对保留模数、端接、物理通道与可用频段后再解释误差。
- **线性收敛与物理误差**　[线性验收](../../include/bpfem/linalg/SolveResidual.hpp) 检验当前算子的 $Ax-b$。展开点回代合格只能证明对应线性求解的误差满足要求。用同一个重构场计算多项式残差和原频变方程残差。`--report-true-residual` 检查不达标时仍可发布结果。近零传输处同时给出绝对差。见[残差口径](../validation/residual-expectations.md)。
- **正交化与投影**　复对称矩阵按普通转置镜像。WCAWE 正交化使用共轭内积，约化投影用普通转置。MGAWE 的 `paper` 分支用共轭转置。比较两条相近曲线时，分别查展开点、递推右端、三角校正、独立矩投影误差和实际秩。公式及实现见[算法映射](algorithm-map.md)。
- **Block ALPS 自适应**　区分块步数、收敛 Ritz 对数、背景方向数和最终维数。查 `alps_port_fit` 与 `alps_eigen_selection`、压缩接受状态及预检和在线差异。恢复未压缩前缀时端口拟合仍可生效，不能直接记为固定步原模型。见[两项自适应](../algorithms/alps-adaptive.md)。
- **VF**　检查训练、覆盖探点、独立验证和最终输出各自的频率、预算与用途。导数保护带和端口截止判断各有适用范围。独立验证样本不能反馈到训练中再算作盲检，见 [VF 专题](../algorithms/vector-fitting.md)。

## 异常和输出身份

先核退出状态和[最终目录](../overview/runtime-flow.md#成功与失败的边界)，再交叉核对输入摘要、端口表、矩阵、诊断与计时。`run.json` 中的文件摘要只覆盖已记录的对象。归档日志、VTU 和外部参考时另存校验清单。复核时保留失败轮和未评估项。工具入口见[同网格复核与归档](../engineering-reference.md#同网格复核)。
