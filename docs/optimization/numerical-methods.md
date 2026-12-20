# 数值方法升级

本页保留高阶与网格自适应的早期方案。现行[有限元空间与装配](../primitives/fem.md)使用直边四面体和零阶或一阶层次基。下文的升阶、网格自适应参数、重排序开关与误差目标均为设想。快速扫频的自适应选点或选模不会更改有限元网格。

## 1. 高阶 H(curl) 向量元

**现状**：`EdgeTopology` 提供 `LocalDofKind::EdgeZero / EdgeFirst / FaceFirst0 / FaceFirst1`，每四面体 6（0 阶）或 20（1 阶）局部基函数。

**目标**：

- 至少支持 `p = 0, 1, 2, 3` 的 hierarchical Nedelec 第二族向量元（Demkowicz / Schöberl / Webb）。
- 支持四面体内 *p 可变*（每个单元独立阶数），为 hp 自适应铺路。
- 支持端口三角面元 0 ~ p 阶 H(curl) 投影。
- 引入 *interior bubble* 自由度（cell-based）以支持 p ≥ 2，并在 `EdgeTopology` 中加入 `LocalDofKind::Cell*`。

**关键改动**：

- `EdgeTopology`：扩 `LocalDofKind`，按阶数分配边/面/体 DOF；保留全局点号小到大的边方向不变量。
- `FEMAssembler`：用通用四面体 H(curl) 基函数生成器替换写死的 6/20 路径；要求局部矩阵自动按基函数族大小分配。
- `PortModeSolver`：端口面 2D H(curl) 投影同步升阶。
- `ResultExtractor`、`OutputWriter`：按高阶基函数重构端口投影与点场。

**风险**：

- 高阶基函数依赖 `localNodes` 排序，复核[全局方向、局部面基和求积](../primitives/invariants.md#输入方向和自由度)。
- 端口迹空间与体基函数需要匹配。早期估计的 0.1 ~ 1 dB 偏差没有对应的配对验证，不能据此判断升阶后的 S 参数误差。

## 2. hp 自适应

**目标**：

- **残差型 a posteriori 误差估计**：实现单元残差 + 面跳跃估计（Beck-Hiptmair-Hoppe-Wohlmuth 风格）。
- **目标量误差估计 (DWR)**：以 S 参数 / 端口耦合等为目标量，求伴随场，计算单元贡献。
- **细化策略**：
  - h 细化：四面体 longest-edge bisection 或 red-green refinement，保持非协调网格的 H(curl) hanging-node constraint。
  - p 细化：单元独立升阶。
  - hp：根据光滑度指示器（Texas 三选一、analyticity estimator）选 h 或 p。

**关键改动**：

- 新增 `fem/ErrorEstimator.{hpp,cpp}` 与 `fem/RefinementStrategy.{hpp,cpp}`。
- `EdgeTopology` 支持 *constraint matrix* 把 hanging-node DOF 映射到无约束基。
- 原拟开关为 `--adapt-passes N`、`--target-error 1e-3`、`--target-quantity S21|S11|none`。实际选项见[命令行](../cli-reference.md)。

**验证**：以矩形腔本征频率收敛、矩形波导 cutoff、SRR 等基准检测 h 与 hp 自适应的收敛阶。

## 3. 数值积分稳健化

当前[体积分](../../src/fem/ElementIntegration.cpp)采用 11 点四面体规则，[数值端口](../../src/fem/PortEigenproblem.cpp)采用 7 点三角形规则。求积须覆盖相应质量项的次数。

**目标**：

- 通用四面体 *Gauss / Grundmann-Möller / Stroud* 求积，按基函数阶 `2p + 2` 自动选阶。
- 端口三角形求积同步通用化，保持 `PortMode::quadrature` 与本征装配、功率归一化一致。
- 对曲边/曲面单元（Phase 2 几何升级）使用等参变换 + Jacobian 求积。

**关键改动**：

- 新增 `fem/Quadrature.{hpp,cpp}` 提供四面体/三角形求积规则表。
- `FEMAssembler` 与 `PortModeSolver` 通过统一接口取求积点。

## 4. 数值条件稳健化

- **basis scaling**：高阶 hierarchical 基函数应做合适缩放（边按边长，面按面积）以避免条件数随 p 增长。
- **质量集中可选**：低频或弱阻抗模式下提供 lumped mass，以加速 PEC 谐振诊断。
- **矩阵类型**。现行 [PARDISO](../../src/linalg/MklPardisoSolver.cpp)使用复对称类型 6。标量损耗可以使矩阵变为复数，同时仍满足普通转置对称。规划非对称路径前须核对实际材料张量、边界、稀疏存储及投影约定。

## 5. DOF 编号与稀疏图复用

[FEMAssembler](../../src/fem/FEMAssembler.cpp)缓存固定稀疏图，后端能否复用符号分析见[求解器选择](../architecture/solver-selection.md)。当前 PARDISO 设置 `iparm_[1] = 2`，下列值为早期建议。

**目标**：

- 加入 *RCM / nested dissection* 重排序（直接交给 PARDISO `iparm[1]=3` 的 OpenMP nested dissection）。
- 高阶时 `SparsePattern` 应在升阶后自动重建，并在 `FEMAssembler::sparsityPattern_` 缓存键中加入阶数与约束 DOF 集合。
- 提供 `--reorder amd|nd|metis` 选项。

## 6. 原拟验收条件

下列阈值和单调性要求仅为早期目标。单个散射通道随网格变化未必单调。实际复核应在固定模型、频点与端口定义下记录多级误差及谐振偏移，参见[验证流程](../validation/validation-workflow.md)。

原方案提出保持 `SolveResult` 契约，将矩形波导截止误差 < 0.1%、矩形腔本征频率误差 < 0.05% 和自适应 S21 曲线单调收敛作为三个目标。

## 7. 任务列表（Phase 1 ~ 2）

| 任务 | 优先级 | 估算 | 依赖 |
|------|--------|------|------|
| 高阶 H(curl) 基（p ≤ 2） | 高 | L | `EdgeTopology` 改造 |
| 高阶 H(curl) 基（p = 3 + 可变 p） | 中 | L | 上一项 |
| 通用 Gauss 求积 | 高 | M | 高阶基 |
| Hanging-node H(curl) 约束 | 中 | L | 高阶基 |
| 残差型 a posteriori 估计 | 高 | M | 高阶基 |
| DWR 目标量误差估计 | 中 | L | 残差型 + 伴随求解 |
| h-adapt 流程 | 高 | M | 估计器 |
| hp-adapt 策略 | 中 | L | h-adapt + p 可变 |
| 重排序 / 复对称-Hermitian 双路径 | 中 | M | 求解器层 |
