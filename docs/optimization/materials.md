# 材料模型扩展

本文给出从"标量、各向同性、频率独立"到商业级材料库的演进路线。

## 1. 本版材料与候选模型

[Material](../../include/bpfem/core/Types.hpp)保存常数标量相对介电常数、相对磁导率、体电导率以及电、磁损耗角正切。[体材料映射](../../src/fem/MaterialAssignment.cpp)按有效体查找材料。[普通 Direct](../algorithms/direct.md)的体方程包含这些损耗，显式 TFE 和无损仿射近似仍受各自的材料限制。波端口要求截面均匀无损。请按[材料与单位核查](../validation/material-units.md)分别检查截面和内部各体。

下列材料族、数据结构和验收值来自早期扩展方案。复数材料系数与一般张量或频率插值材料是不同的能力。现行损耗符号与相对量的换算见[体材料](../primitives/physical.md#体材料)。

## 2. 目标材料族

| 类别 | 典型应用 | 必要参数 |
|------|---------|---------|
| 各向异性张量 | 各向异性介质陶瓷、PML、晶体 | `tensor3<complex>` ε_r、μ_r |
| Debye 单 / 多极 | 生物组织、水 | (ε_∞, ε_s, τ) × N |
| Drude | 金属（光学频段） | (ω_p, γ) |
| Lorentz | 介质共振 | (ω_0, ω_p, γ) × N |
| 旋磁 / Tensor μ | 铁氧体（环行器、隔离器） | (μ_s, ω_0, α, H_dc, M_s) |
| 表面阻抗 / SIBC | 良导体表面 | Z_s(f) 或 σ + 厚度 |
| 薄层 (Two-sided sheet) | 金属化、薄电介质层、石墨烯 | 双侧 Y/Z 矩阵 |
| 温度相关 | 多物理 / 热电 | ε_r(T), σ(T), tan δ(T) |
| 非线性 | 强场 | ε(E), 三阶 χ(3) |
| 复合 / 频率插值 | 实验数据 | (f, ε', ε'', μ', μ'') 表 |

## 3. 候选数据结构

```cpp
enum class MaterialModel {
    Constant, Anisotropic,
    DebyePoles, DrudePoles, LorentzPoles,
    Gyromagnetic, ThinSheet, TabulatedFreq, UserCallback
};

struct PoleTerm {
    std::complex<double> a0, a1, a2;     // numerator
    std::complex<double> b0, b1, b2;     // denominator
};

struct Material {
    std::string name;
    MaterialModel model = MaterialModel::Constant;

    // Constant / Anisotropic
    std::array<std::complex<double>, 9> epsilonTensor{};   // 3x3 row-major
    std::array<std::complex<double>, 9> muTensor{};
    double conductivity = 0.0;

    // Pole-based dispersion
    double epsInf = 1.0;
    double muInf = 1.0;
    std::vector<PoleTerm> epsPoles;
    std::vector<PoleTerm> muPoles;

    // Gyromagnetic
    Vec3 dcMagneticField{};
    double saturationMagnetization = 0.0;
    double gyroDamping = 0.0;

    // Thin sheet
    double thickness = 0.0;
    std::array<std::complex<double>, 4> sheetAdmittance{}; // 2x2 Y matrix

    // Tabulated
    std::vector<std::tuple<double, std::complex<double>, std::complex<double>>> table;
};
```

## 4. 装配层影响

- `FEMAssembler` 中所有 `eps * I`、`mu * I` 替换为 `evaluateMaterialTensor(material, frequencyHz)`。
- 原建议为非对称问题增加 `mtype = 13` 路径。能否沿用复对称上三角要看离散算子是否满足 $A^T=A$。互易的对称张量仍可能满足该条件。若不满足，须同时调整[装配和矩阵存储](solvers-and-sweeps.md#2-直接法与存储)、矩阵乘、求解与投影。
- 拟议色散模型与电导率合并时，绝对介电常数的电导率项为 $-j\sigma/\omega$。按本工程的相对介电常数表示则为 $-j\sigma/(\omega\varepsilon_0)$。需核实原始数据是否已含相同损耗。
- 旋磁材料的 μ 张量会带来 *非对称* 矩阵，需要单独的本征求解器配合圆极化分量。

## 5. 色散扫频策略

- **逐频点装配**：每个频率 `f` 重新装配（已实现），扩展为按色散模型生成 ε(f) / μ(f)。
- **基函数与 ε(f) 解耦**：稀疏图 (`SparsePattern`) 不变，可继续复用 PARDISO symbolic。
- **MOR 友好型展开**：把 ε(ω) 写成关于 ω 的有理函数后，把矩阵展开成 `K + jωC + (jω)² M + Σ_p (1/(jω − s_p)) R_p`，便于后续 Krylov MOR（见 `solvers-and-sweeps.md`）。

## 6. AEDT 解析层影响

[材料解析](../../src/io/AedtMaterials.cpp)读取标量，以下为拟扩展的输入类型。

- 支持 AEDT 中 *FrequencyDependent dataset*。
- 支持 *Anisotropic* 张量 (`relative_permittivity[1,1] ... [3,3]`)。
- 支持 *Magnetic Saturation / DC bias / Damping*（铁氧体）。
- 支持 *Surface roughness*（Hammerstad / Groisse / Huray 模型）。

## 7. 验收基准

- **Debye 水**：1 GHz ~ 100 GHz ε(f) 与 Cole-Cole 模型重合。
- **Drude 金（光频）**：表面等离激元波数误差 < 1%。
- **铁氧体 Y 结环行器**：3 端口 S 参数与文献基准在 0.3 dB 内。
- **各向异性 PML**：内层反射 < −60 dB。
- **石墨烯薄层**：表面等离激元色散与解析关系 < 1% 误差。

## 8. 任务清单

| 任务 | 优先级 | 估算 |
|------|--------|------|
| 张量 ε / μ + 复非对称 PARDISO 路径 | 高 | M |
| Debye / Drude / Lorentz 多极 | 高 | M |
| AEDT 频率相关 / 张量 / 铁氧体解析 | 高 | M |
| 旋磁 μ + 铁氧体 | 中 | L |
| 薄层 / 两侧 Y/Z 表面 | 中 | M |
| 表面粗糙度 (Huray) | 中 | S |
| 温度相关 / 非线性接口 | 低 | L |
| 频率表插值材料 | 低 | S |
