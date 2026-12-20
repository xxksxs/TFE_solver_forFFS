# 关键不变量

本页用于跨模块复核。公式和适用域分别见[物理量](physical.md)、[网格](mesh.md)、[体装配](fem.md)、[端口](../algorithms/ports.md)、[显式 TFE](../optimization/transfinite-element/README.md)和 [Direct](../algorithms/direct.md)。

## 输入、方向和自由度

| 必须保持 | 易漏的反例 | 核验入口 |
|---|---|---|
| 工程、设计、频带、网格、单位、端口 ID 和实际面对应 | sheet 只有相近包围盒、同一面分给两个端口、重复三角片、把米制点坐标按 mm 再缩放 | [io_parser_tests](../../tests/io_parser_tests.cpp)、[PortFaceResolver](../../src/io/PortFaceResolver.cpp) |
| 三角片共同邻接有效四面体。边按全局点号升序，面按排序后三点识别 | 三条边各自存在但不构成同一个体单元的面。翻转局部顶点后再次乘符号 | [EdgeTopology](../../src/fem/EdgeTopology.cpp)、[ReferenceTetrahedron](../../tests/fastsweep/ReferenceTetrahedron.hpp) |
| PEC 约束切向迹，不能覆盖端口面。外轮廓可共边 | 将 PEC 与端口的公共轮廓边视为自由迹，或把普通介质界面当成壁 | [PecConstraints](../../src/fem/PecConstraints.cpp)、[端口验证](../validation/port-validation.md) |
| Perfect H 是单侧自然边界，不得与端口共边 | 把内部界面或端口邻边上的磁壁当作已支持的对称面 | [io_parser_tests](../../tests/io_parser_tests.cpp) |
| 求解器、端口、场重构使用相同基函数。面基独立，积分精度足够 | $\lambda_a W_{bc}-\lambda_b W_{ac}=-\lambda_c W_{ab}$。一阶质量项四次，三角形三点规则不足 | [PortEigenReference](../../tests/fastsweep/PortEigenReference.hpp)、[FieldReconstruction](../../src/post/FieldReconstruction.cpp) |

设全局唯一几何边数、三角面数为 $E_g,F_g$，PEC 约束数为 $n_D$。`EdgeTopology::edgeCount()` 给原场维数 $n_v$。零阶 $n_v=E_g$，一阶 $n_v=2E_g+2F_g$。不同坐标下的矩阵、右端和解必须在各自空间内一致。

| 空间 | 维数 | 交接 |
|---|---|---|
| 普通 FEM，包括旧外积端口 | $n_v$ | PEC 在原维矩阵中保留单位对角。原场和 VTU 输入按原全局编号 |
| 显式 TFE | $n_c=n_v-n_D-n_P+m$ | $n_P$ 为被替换的自由迹数，$m$ 为保留模态总数。场导出前必须提升回 $n_v$，主模总波可直接读出 |
| 降阶 | 实际保留秩 $r$ | $r$ 与输入阶数、块步数、输出点数分别记录。需要原场时先恢复对应全阶坐标 |
| 单频完整矩阵 | $P\times P$ | $P$ 为物理信号通道数，每个端口一列单位入射。附加端接或倏逝模不增加输出行列 |

## 装配和对象生命周期

- **上三角与复对称**。普通装配每对非对角只加入一次。矩阵乘法按转置镜像，无共轭。显式 TFE 合同变换中若一个原非对角对折叠到紧凑对角，需计入两份对称贡献。用全空间变换对照[单元变换](../../tests/fastsweep/TfeEquivalence.cpp)。降阶检验采用 $V^T$ 或 $V^H$ 是各算法自己的定义。
- **几何缓存**。`ElementData` 对固定网格、阶次、基函数、体材料缓存两份几何上三角和材料系数。换网格、拓扑、材料、壁面或端口面定义时重建模型。更改损耗项后同时检查逐频系数、`lossless` 和磁场重构。
- **端口替换**。在配置阶段通过 `setPrecomputed`、`setMultiMode` 或 `setLumpedPort` 替换模式。`couplingRevision` 使缓存的装配结构失效，生产路径重新检查波端口和集总端口是否仍有非零自由耦合。`setBoundaryConditions` 使 PEC 约束缓存和稀疏结构同时失效，下一次装配重新核对。已交付的仿射数据、显式系统、分解和降阶基不会自动变更。几何快照可以由读取者共享，不意味着可在求解期间并发修改端口。
- **求解会话**。固定矩阵会话借用后端和矩阵。两者须比会话活得久，同一后端的会话不能并发。跨频可以按后端契约复用结构，数值因子必须对应实际数值矩阵。见 [SolverLifecycle](../../tests/fastsweep/SolverLifecycle.cpp)。

## 端口、功率与输出

1. 数值与解析波端口都以离散场质量归一。`edgeDofs` 是形状 $u$，`couplingWeights` 是 $M_\Gamma u$，`quadrature` 由有限元场重构。解析 TE10 先解质量投影再归一。数值 TE 模直接解广义本征问题。集总端口使用有向线积分权重和正实电阻。
2. 显式替换依赖完整 `traceDofs`，不能从稀疏非零项推断自由迹。$U^T M_\Gamma U=I$、主模功率、倏逝支路、极性、总波扣减和峰值场的 $\sqrt2$ 必须配套。见 [ModalTraceReference](../../tests/fastsweep/ModalTraceReference.hpp)。
3. 普通仿射端口数据的 `portFaceIds`、`portCoupling`、`portCutoffSquared`、`projectPortIndex`、`isExcitationMode` 按相同虚拟模态索引同步。最后一个标记还取决于工程是否激励。完整矩阵按物理端口逐列施加单位激励，不能按工程激励标记删掉其他列。
4. 核对真实截面的截止频率、积分线方向、参考面、目标阻抗和输出通道对应。只有同极性、同平面、同归一化的复数能直接相减。完整矩阵先写原生 `s_matrix.csv`，按需另写校准结果。`s_parameters.csv` 不能证明求解过其他列。见[矩阵校准测试](../../tests/s_matrix_calibration_tests.cpp)。
5. 全矩阵用每列功率 $\sum_i |S_{ij}|^2$、互易性 $S-S^T$、无损时的 $S^H S-I$ 分别检查。单列功率未超 1 对任意叠加入射的无源性只提供必要条件。目标为全部功率波的无源性时，进一步核对最大奇异值。仅用两个通道无法评价多端口的完整功率平衡。

## 残差和证据

[线性求解](../../include/bpfem/linalg/SolveResidual.hpp)检查当前系统的场、绝对残差、相对残差和状态。激励有效性须在求解前检查，零右端的精确零解不能代替端口验证。`--report-true-residual` 仅用于支持的降阶路径。查看实际输出的容差和验收状态，超标仍发布的样本不得算作达标。

- 原方程残差小只能说明在线性系统意义下的吻合。普通全场与紧凑 TFE 的残差坐标不同。泰勒模型残差不能替代原频变方程残差。近谐振还应直接检查复 S 误差。
- 与同网格、同端口的 [Direct](../algorithms/direct.md) 比较降阶偏差。与解析解或网格细化结果比较离散误差。跨软件未对齐相位时仅比较幅值。近零点报告绝对差，保留失败、缺失和未验证条件。
- 用[测试入口](../testing/README.md)查已注册测试，保留构建特性、实际后端、频率列表、输入和输出摘要。历史记录与本次实际运行分开。
