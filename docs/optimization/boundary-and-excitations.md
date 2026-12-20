# 边界条件与激励的扩展设想

## 1. 已有实现与原计划的分界

- [PEC 与 Perfect H](../../src/fem/PecConstraints.cpp)由装配器识别。单侧外表面 Perfect H 是自然边界，不能与端口共边。端口与 PEC 可以共边，不能互相覆盖。
- [端口准备](../../src/app/PortSetup.cpp)区分数值、解析 TE10、TFE 及支持的集总输入。[WavePortBC](../../src/bc/WavePortBC.cpp)提供普通场方程的载荷。显式模态替换见[TFE](transfinite-element/README.md)。集总端口支持条件、积分线与端口功率见[端口专题](../algorithms/ports.md)。
- 多端口矩阵逐个信号端口施加单位入射。附加端接或倏逝模不自动增加输出通道。矩阵、场与模型组合见[CLI](../cli-reference.md#如何选择矩阵与端口方程)。

以下候选模型、类型和验收值来自原方案。ABC、表面阻抗和有限导体边界仍为占位，不能从类名判断可用。原稿中的集总端口和多模提案也不表示已支持通用电压源或广义多模输出。

## 2. 边界条件扩展矩阵

| 边界 | 物理含义 | 实现路径 |
|------|---------|----------|
| **PMC** | 完美磁壁 | H(curl) 自然边界，等价于不施加任何约束；用作对称面。 |
| **阻抗 / SIBC** | 表面阻抗 Z_s 或 Leontovich 边界 | 在端口/边界面上加面积分项 `(jωμ/Z_s) ∫ (n×E)·(n×W) dS`。 |
| **薄层 SIBC** | 多层金属/介质薄层等效 | 等效张量阻抗（双侧 Leontovich）或 *Karlsson-Kristensson* 透射条件。 |
| **ABC (1st/2nd-order Sommerfeld)** | 一阶/二阶吸收边界 | 在边界面加 `jk0 ∫ (n×E)·(n×W) dS`（一阶）或加二阶曲率项。 |
| **PML (Perfectly Matched Layer)** | 各向异性吸收层 | 在外围网格区使用 *complex coordinate stretching* 或 *Berenger split* 张量材料；`materials.md` 中扩张量材料后即可装配。 |
| **Floquet / 周期** | 单胞 + 主从映射 + 相移 | `EdgeTopology` 加 *master-slave constraint*，主自由度 = 从自由度 × e^{-jk·d}。 |
| **对称面 (PEC/PMC)** | 1/2 / 1/4 / 1/8 模型 | 利用 PEC/PMC 自然条件实现，自动检测对称面 faceId。 |
| **辐射面 (天线问题)** | 远场吸收 | PML 优先；ABC 作为低阶 fallback。 |
| **完美匹配端口 (Wave port match)** | 端口本征模匹配吸收 | 已实现，保持。 |

## 3. 激励扩展矩阵

| 激励类型 | 物理 | 实现路径 |
|---------|------|----------|
| **多模波端口** | 端口可激励 / 接收前 N 阶 TE/TEM 模 | `PortMode` 改为 `std::vector<PortMode>`；S 参数变为多模矩阵。 |
| **集总端口 (Lumped port)** | 跨两个金属面注入电压源/电流源 | 在端口截面（通常一段二维条带）施加 `E·t = V/L` 的均匀切向源 + 内阻；S 参数按 `Z_0` 归一。 |
| **入射平面波 (Plane wave)** | 散射 / RCS / 透射 | 整体散射场公式 (SF/TF) 或 *total-field/scattered-field* 分区；引入入射场体源 `(jωμ_r σ + ω²μ_0(ε - ε_inc))·E_inc`。 |
| **电压 / 电流源** | 馈电点 / 偶极子 | 在某一边或一组边上指定 `∫ E·t dl = V` 或 `J = J_0`。 |
| **电流环 / 偶极子探针** | 天线馈电 | 集中体电流源 RHS。 |
| **近场 / 远场等价源** | 二次散射 | Huygens 表面 + 等效电/磁流。 |
| **Floquet 端口 (周期天线)** | 单元辐射 / TX-RX | Floquet 模式 + Floquet 本征展开。 |

## 4. 原拟数据结构

以下为草图。已采用的端口、激励及墙面字段见 [Types.hpp](../../include/bpfem/core/Types.hpp)。

```cpp
enum class BoundaryKind {
    PEC, PMC, Impedance, ThinLayer,
    AbcFirstOrder, AbcSecondOrder, Pml,
    Periodic, Symmetry, Radiation
};

struct BoundaryDefinition {
    int faceId = -1;
    BoundaryKind kind = BoundaryKind::PEC;
    std::complex<double> impedance{};        // for Impedance / SIBC
    double thickness = 0.0;                  // for ThinLayer
    Vec3 periodicTranslation{};              // for Periodic
    std::complex<double> phaseShift{};       // for Periodic / Floquet
};

enum class ExcitationKind {
    WavePortMode, LumpedPort, PlaneWave,
    VoltageSource, CurrentSource, FieldImport
};

struct ExcitationDefinition {
    int id = -1;
    ExcitationKind kind = ExcitationKind::WavePortMode;
    int faceId = -1;
    int modeIndex = 0;
    std::complex<double> magnitude;          // sqrt(W) or V or A
    Vec3 incidentDirection{};                // plane wave
    Vec3 incidentPolarization{};             // plane wave
    double referenceImpedance = 50.0;        // lumped port
};
```

`ProjectDefinition` 同步增加 `std::vector<BoundaryDefinition> boundaries` 与 `std::vector<ExcitationDefinition> excitations`。

## 5. 装配影响

- `FEMAssembler` 重构为 `assembleVolume` + `assembleBoundary(BoundaryDefinition)` + `assembleExcitation(ExcitationDefinition)`，按多态分发。
- PEC 约束统一通过 `imposeZeroDirichlet` 走批量路径（已有），避免和阻抗边界耦合。
- 原设想将 ABC、PML、SIBC 一并列作边界质量项。若继续设计，应区分 ABC 或阻抗的表面积分与 PML 的体域变换，逐项核对[复对称存储的前提](../primitives/invariants.md)。
- 平面波散射场公式必须引入 `E_inc(r, f)` 体源 RHS；要求 `Mesh` 有体单元的材料对 `(ε_r, μ_r)` 与背景对比。

## 6. 多激励与多端口的实际进展

原拟扩展 `MklPardisoSolver` 并引入多 RHS 结果对象。当前[全阶采样器](../../src/sweep/FullOrderPortSampler.cpp)和[分解接口](../../include/bpfem/linalg/IFactorizedSparseSolver.hpp)分别处理入射列、因子复用与回代。逐列求解和一次批量回代都可得到完整矩阵，实际批宽取决于[后端能力](../architecture/solver-selection.md)。结果核对每列实算、接收投影和对角扣减。历史配置见[N 端口接入](../changes/2026-11-25-n-port-s-matrix.md)。

## 7. 原拟验收基准

- **PMC**：矩形腔 PEC↔PMC 频率对换。
- **阻抗 / SIBC**：解析铜壁波导衰减常数。
- **ABC**：自由空间偶极子辐射阻抗误差 < 5%。
- **PML**：PML 反射 < −60 dB（在工作频段中心）。
- **周期**：FSS 单元周期阵列与无限阵列解析解对照。
- **集总端口**：50 Ω 同轴线 S11 < −50 dB。
- **平面波**：金属球 RCS 与 Mie 解析在 0.5 dB 内重合。

## 8. 任务清单

| 任务 | 优先级 | 估算 |
|------|--------|------|
| PMC / 对称面 | 高 | S |
| ABC（1 阶） | 高 | M |
| PML（UPML 张量） | 高 | L |
| 多模波端口 + N×N 散射矩阵 | 高 | M |
| 集总端口 + Z₀ 重归一 | 高 | M |
| 阻抗 / SIBC 边界 | 中 | M |
| 平面波 (SF/TF) 激励 + RCS | 中 | L |
| 周期 / Floquet 主从 | 中 | L |
| 薄层 SIBC | 低 | L |
| 多 RHS 一次求解 | 高 | M |
