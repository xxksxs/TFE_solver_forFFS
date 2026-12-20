# 原型阶段的差距分析

以下清单和对照表记录早期原型，供追溯选题。产品特性、优先级和 0.1 dB 目标来自当时的设想，尚无覆盖任意算例的精度保证。现行功能按[策略与输入限制](../cli-reference.md)、[算法与源码](../architecture/algorithm-map.md)和[验证流程](../validation/validation-workflow.md)核对。

## 哪些原型判断已经变化

| 原型记录 | 现行入口 |
|---|---|
| 仅 PEC 与数值波端口，体损耗仅看电导率 | [端口与激励](../algorithms/ports.md)、[边界和材料实施记录](../changes/2026-11-26-hfss-review-repair.md)给出单侧 Perfect H、集总端口、波端口与体损耗的支持条件 |
| 仅逐频求解、无预处理 | [快速扫频](../algorithms/README.md)与[后端选择](../architecture/solver-selection.md)分别说明模型近似、PARDISO、MUMPS、迭代和预条件 |
| 仅 S11/S21、单线程、单一示例 | [矩阵和场](../primitives/output.md)、[单元积分](parallelism-and-performance.md)、[实际测试](../testing/README.md)和[算例清单](../validation/asset-inventory.md)说明当前范围 |

## 原型能力快照

- **几何**：无 CAD 输入，依赖外部 NGMesh 离线生成的网格。
- **网格**：仅四面体一阶单元，背景体被剔除，无曲面/曲边、无网格生成器、无网格自适应。
- **基函数**：H(curl) Nedelec/Whitney 棱元；零阶（每四面体 6 dof）+ 一阶层次（每四面体 20 dof）。
- **物理**：标量、频率独立的 ε_r、μ_r、σ；curl-curl 体装配；时谐 e^{+iωt} 频域。
- **边界**：PEC（切向场零 Dirichlet）+ 数值波端口（端口本征模 + 坡印廷归一化）。
- **激励**：仅波端口主模激励，幅值 √P_W、相位由 AEDT 给出。
- **求解器**：`SparseMatrix` 复对称上三角 CSR；`MklPardisoSolver` 直接法（pt 状态复用 symbolic）；`BiCGStabSolver` 迭代 fallback（无预处理）。
- **扫频**：均匀线性扫频，逐频点重装-求解；MKL 路径在稀疏图不变时复用 symbolic。
- **后处理**：S11 / S21（CSV）、`field_last.vtu` 与可选逐频点 VTU；PEC 切向幅值诊断字段。
- **并行**：单线程；MKL PARDISO 内部并行依赖 oneAPI 运行时配置。
- **可用性**：仅 CLI；无脚本 API、无 GUI、无工程文件格式。
- **验证**：以 `wg_bp_filter` 单一波导带通滤波器为示例；无规范化基准库与回归 CI。

## 原型与当时的目标特性对照

下表保留当时对 3D 电磁频域有限元软件的规划要求，右列沿用原型快照。

| 维度 | 当时拟对标的能力 | 原型 |
|------|---------------|------------|
| 基函数阶数 | 至少 2 阶向量元，普遍支持 hp 自适应 | 0 阶 + 1 阶层次，无自适应 |
| 网格自适应 | 残差 / 目标量驱动的 h / p / hp 自适应 | 无 |
| 几何输入 | STEP / IGES / Parasolid / ACIS + 内置布尔 | 无，仅外部 ngmesh |
| 网格生成 | 内置或集成 (Netgen/Gmsh/OCCT) | 无 |
| 边界条件 | PEC / PMC / 阻抗 / SIBC / ABC / PML / Floquet 周期 / 对称面 / 辐射 | 仅 PEC + 数值波端口 |
| 激励 | 波端口（多模）/ 集总端口 / 电压源 / 入射平面波 / 电流源 / 偶极子 | 仅波端口主模 |
| 材料 | 各向异性张量 / Debye-Drude-Lorentz 多极色散 / 铁氧体 / 薄层 / 表面阻抗 / 温度相关 / 非线性 | 标量、频率独立、各向同性、无损扩展 |
| 直接求解 | 多前端 / 多波前 / 64-bit indexing / out-of-core | MKL PARDISO 单节点 |
| 迭代求解 | AMS / HX 预处理、AMG、ILU、GMRES / FGMRES / BiCGStab | BiCGSTAB 无预处理 |
| 区域分解 | DDM (FETI-DP / IETI / OS-DDM) | 无 |
| 扫频 | 离散 / 插值 / AWE / Krylov 多端口 MOR / 自适应频带 | 仅均匀离散 |
| 本征求解 | 谐振腔 / 周期结构 / 特征模 (CMA) | 无 |
| 并行 | OpenMP + MPI + GPU；混合 | 单线程，仅 PARDISO 内部并行 |
| 后处理 | S/Y/Z/Touchstone、远场方向图、增益、轴比、RCS、近场、Q、群时延、表面电流、传输线参数 | S11/S21 + VTU |
| 多物理 | 时域 (DGTD/TD-FEM) / 热-电 / 电路联仿 | 无 |
| 优化 | DOE / 参数扫描 / 梯度 + 伴随 / 拓扑优化 | 无 |
| API/UI | Python/Lua/COM API + GUI + 工程文件 | 仅 CLI |
| 验证 | 数百个内部基准 + 收敛性 + 长期 CI | 单一示例 |

## 差距优先级矩阵

横轴：用户感知（"做这件事用户立刻发现"），纵轴：实现成本。优先做"高感知 / 中等成本"的项目。

```
高感知
   │
   │  集总端口 / 平面波       Python API
   │  PML / ABC               GUI
   │  Touchstone + 远场       优化框架
   │  二阶/三阶 hierarchical   分布式 DDM
   │  AWE 快速扫频            GPU
   │  hp 自适应               热电耦合
   │  AMS / HX 预处理         瞬态 DGTD
   │  各向异性 / 色散
   │  内置网格 (Netgen/OCCT)
   │  OpenMP 装配
低感知
   └─────────────────────────────────────────
        低成本                   高成本
```

## 演进哲学

1. **先把"可信"做透**：Phase 1 的目标是任何一个用户跑出来的 S 参数能与 HFSS / CST 在 0.1 dB 以内重合，并自动诊断收敛性。这意味着先补**高阶基函数 + PML/ABC + 误差估计 + AMS 预处理 + Touchstone/远场/Y-Z 输出 + 基准库**。
2. **再把"通用"做开**：Phase 2 解决"够不到"的工程问题——集总端口 / 平面波 / 电压源、各向异性 / 色散、AWE 快速扫频、内置 Netgen 网格 + CAD 导入、OpenMP 装配。
3. **最后做"规模与产品化"**：Phase 3 / 4 加 DDM、MPI、GPU、瞬态、热-电耦合、Python API、GUI、优化器、CI。

## 从旧规划转到当前开发

先核对面映射与边方向，再跟踪基函数、端口模式、装配与约束、求解会话、接收投影和输出。具体影响面随方程而变。显式 TFE 还涉及模态坐标与场提升，完整矩阵需保留入射列和接收行的身份。见[不变量清单](../primitives/invariants.md)与[扩展点](../overview/extension-points.md)。

其他主题见[优化专题索引](README.md)，原周期和退出条件见[分期设想](roadmap-phases.md)。
