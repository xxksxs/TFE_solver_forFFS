# 解析端口模 (Analytic Port Mode, APM)

## 1. 背景与动机

数值端口模（Numerical Port Mode, NPM）在端口面网格上求解二维 H(curl) 本征值问题：

```
∇_t × (μ_r⁻¹ ∇_t × E_t) - k_c² E_t = 0     在 Γ_p
n × E_t = 0                                 在 ∂Γ_p
```

这一路径由 `PortModeSolver` 实现，对**任意**端口截面均适用，但要做一次小规模 LAPACK 广义本征求解 + 后续的 mass 投影。在 BP filter 基准上：每端口约 1100 dofs，对 LAPACKE_dsygv 一次开销 ~1 s，共两端口 ~2 s。

规则截面可以使用解析模并直接投影到端口面的有限元空间。APM 的截止值和入射模由解析表达式给出。现行 TFE 工程入口使用端口面数值本征模，详见 [TFE 专题](../transfinite-element/README.md)。

本 MVP 仅实现**矩形波导 + TE10 主模**，因为 BP filter 例题正是这种几何，物理可与 NPM 直接对照验证。

## 2. 数学模型（矩形 TE10）

设矩形端口截面在端口本地坐标 (u, v) 下满足

```
0 ≤ u ≤ a,    0 ≤ v ≤ b,    a ≥ b
```

其中 `a` 是宽度（长边），`b` 是高度（短边）。TE10 模解析形式：

```
e_t(u, v) = √(2 / (a·b)) · sin(π u / a) · v̂
```

其中 `v̂` 是沿短边的单位向量。该归一化保证

```
∫_Γ |e_t|² dS = 1
```

与 `PortModeSolver` 的 L2 模式形状归一化一致。

截止波数为

```
k_c² = (π / a)²
```

传播常数沿用工程约定 `β = √(k₀² - k_c²)`。

## 3. 端口几何探测

每个端口面的 (`origin`, `axisU`, `axisV`, `normal`, `a`, `b`) 由 `AnalyticPortBuilder::detectRectangular(faceId)` 自动估计。

1. 收集 `faceId` 上所有 surface triangles。
2. 对三角形外积确定同向符号，再按面积累计 `normal`。
3. 顶点投影到端口平面，做平面内 PCA：协方差矩阵的两个特征向量给出主轴。
4. 沿主轴的 bounding box 给出 `a`（长）、`b`（短）。
5. `axisU` 取长边方向，`axisV` 取短边方向，使 TE10 的 E 沿 `v̂`。

几何拟合会影响解析模的形状和截止值。当前矩形识别使用投影包围盒，审查中的剪切平行四边形也可能被接受。

## 4. 离散与 FE 投影

NPM 的离散本征向量以 `dofs^T M dofs = 1` 归一化。NPM 和 APM 都通过 `PortMode` 将 `couplingWeights = M·dofs` 提供给 `FEMAssembler` 和 `ResultExtractor`。

具体步骤（与 NPM 严格对应）：

1. **DOF 收集**：与 `PortModeSolver` 完全相同——枚举端口三角形的边 / 一阶面 DOF，按 outline 边（仅被一个端口三角形使用 → PEC 外轮廓）排除。
2. **装配端口面 mass M**：在 Wandzura 7 点求积下装配 `M_ij = ∫ N_i · N_j dS`。这一步是 SPD，规模 ~1000，Cholesky O(n³) 可控（每端口一次）。
3. **解析 RHS**：`b_i = ∫ N_i · e_t^analytic dS`，同一份求积。
4. **解 mass 系统**：`dofs = M⁻¹ b`（端口模在 FE 空间的最佳 L2 投影系数）。
5. **L2 重归一化**：

   ```
   α² = dofs^T M dofs   （Bessel 不等式：≤ 1，仅当 e_t 在 FE 空间内时取等）
   dofs ← dofs / α
   b    ← b / α
   ```

   这一步保证 FE 重构的端口模 `e_t^FE = Σ dofs_i N_i` 满足 `∫|e_t^FE|² dS = 1`。
6. **输出**：

   - `PortMode::couplingWeights = b`（即 `M·dofs`，与 NPM 接口完全相同）。
   - `PortMode::edgeDofs = dofs`（仅供 logging，下游不读其值）。
   - `PortMode::quadrature` 用 `e_t^FE`（不是 `e_t^analytic`），以保证 `poyntingPowerIntegral` 与 `applyWavePorts` / `ResultExtractor` 用同一份模式形状。

第 5 步的 L2 重归一**至关重要**：`b = ∫ N · e_t^analytic dS` 编码的是 `e_t^analytic` 在 FE 空间的投影，但 `dofs^T M dofs ≤ 1`（投影系数的 L2 在 FE 空间度量下小于 `e_t^analytic` 的 L2）。不归一会让 S 参数缩放偏差，曾在第一次实现中出现 `S21 = +0.13 dB` 的非物理结果。

## 5. 数据契约

```cpp
PortMode = {
    int    faceId;
    double cutoffWavenumberSquared;          // = (pi/a)^2
    vector<pair<int, double>> edgeDofs;       // dofs (L2 normalized in FE space)
    vector<pair<int, double>> couplingWeights;// = M * dofs
    vector<PortQuadraturePoint> quadrature;   // (e_t^FE, normal, area*w_qp)
};
```

APM 通过 `PortModeSolver` 的缓存给 `FEMAssembler::applyWavePorts`、`ResultExtractor::portProjection` 和 `poyntingPowerIntegral` 提供端口模。

## 6. 与 NPM 的对照

理想矩形的两条路径对应同一连续 TE10 模。给定有限网格，NPM 求离散本征模，APM 求解析 TE10 的 L2 投影。对照复数 S 参数时需要统一端口模的全局相位或符号。

早期实现的 BP filter 历史对照如下。

| 频点 | NPM S21_dB | APM S21_dB | 偏差 |
|---|---|---|---|
| 40.0 GHz | -10.910 | -10.900 | 0.010 |
| 40.75 GHz | -0.000160 | -0.000325 | < 0.001 |
| 41.5 GHz | -0.0692 | -0.0718 | 0.003 |
| 42.25 GHz | -12.636 | -12.653 | 0.017 |
| 43.0 GHz | -29.32 | -29.34 | 0.02 |

该历史工况在 40.75 GHz 附近的深零点记录到约 3 dB 的 S11 差异。此处适合同时查看复数绝对差和对数幅值差。

## 7. 历史性能记录与扩展方向

- **NPM**：每端口约 1 s（LAPACK 广义本征 + mass 投影），两端口 ~2 s 一次。
- **APM** 的历史记录为几何探测小于 1 ms，端口质量矩阵装配和 Cholesky 约 50 ms。大端口的耗时和多模扩展尚待实测。

主要价值不在 BP filter 这种小算例，而在以下场景：

- **大端口面**：端口面网格几何加密 / 高阶基函数让 NPM 端口面 dof 数到 5×10⁴ 以上，本征求解 LAPACK 单线程 O(n³) 开销超过 100 s。
- 支持更多解析模需要逐一实现 TE_mn、TM_mn 的形状、截止值及模态组合。
- **几何参数化扫描**：端口尺寸 (a, b) 改变只需重新评估解析公式；NPM 必须重新装配 + 求本征。

## 8. 适用范围与限制

| 场景 | APM | NPM |
|------|-----|-----|
| 矩形波导主模 | ✓（MVP） | ✓ |
| 矩形波导高阶模 | 计划中 | ✓ |
| 圆波导 / 同轴线 | 计划中 | ✓ |
| 任意截面 | ✗ | ✓ |
| Floquet 周期端口 | ✗ | 计划中 |
| 端口几何明显非矩形 | 拟合误差大 | 受网格影响 |
| 工程容差 0.05 dB 通带验证 | ✓ | ✓ |
| BP filter 历史深零点 | 与 NPM 差约 1–3 dB | 对照路径 |

## 9. CLI 与代码入口

```
--port-method numerical|analytic
```

代码：

| 角色 | 文件 |
|------|------|
| 公共类型 | `include/bpfem/apm/AnalyticPortBuilder.hpp` |
| 实现 | `src/apm/AnalyticPortBuilder.cpp` |
| 注入接口 | `PortModeSolver::setPrecomputed(faceId, PortMode)` |
| 应用层分流 | `src/app/Application.cpp`（`PortMethod::Analytic` 路径构建解析模并填入缓存） |

## 10. 待办

| 任务 | 优先级 | 估算 |
|------|--------|------|
| 多模 TE_mn / TM_mn（矩形） | 高 | M |
| 圆波导 TE_nm / TM_nm（Bessel 函数） | 中 | M |
| 同轴线 TEM | 中 | S |
| 端口几何 user override（直接给 a, b, axes） | 中 | S |
| 与 ALPS 协同：在端口拟合参数（a, b）扫描中复用 ROM | 低 | L |
| 验证基准入 CI（与 NPM 自动对比） | 高 | S |

## 11. 与 ALPS 的关系

ALPS 使用 `FEMAssembler::buildAffineSystem` 给出的 `(K, M, m_p, k_c²)`。`--port-method analytic --sweep alps` 可使用 APM 提供的耦合向量和截止值。展开点仍须满足 ALPS 的传播模约束。
