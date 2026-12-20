# 后处理与结果扩展方案

## 1. 已有实现和草案的分界

- [结果发布](../../src/app/RunPublisher.cpp)区分首列双通道和完整矩阵。完整矩阵用 `s_matrix.csv` 与 `s_matrix_ports.json`。对每个频率先遍历入射列，再遍历接收行。若同时输出 `s_parameters.csv`，其中仅含第一列的 S11、S21。单端口没有这张兼容表。
- [参考变换](../../src/post/SMatrixCalibration.cpp)已按支持的工程设置处理参考面和正实阻抗，另存校准矩阵。变换前提见[端口读出](../algorithms/ports.md#信号读出和校准)。[Touchstone 比较](../engineering-reference.md#完整矩阵幅值)读取 HFSS 参考文件，不能据此认定支持下文的通用导出参数。
- [VTU 写出](../../src/post/VtuWriter.cpp)按构建选项和采样阶次使用 10、24 或 71 类单元。三阶采样需要 `BPFEM_OUTPUT_PARAVIEW=ON`。场阶次与求解基阶分别设置，见[场验证](../validation/field-visualization.md)。

以下保留早期扩展方案。候选命令和结构体见第 7、8 节，现行字段以[输出约定](../primitives/output.md)为准。

## 2. S 参数与电路兼容输出

| 输出 | 优先级 | 实现要点 |
|------|--------|---------|
| **Touchstone v1 / v2 (`.s2p`, `.s4p`, `.snp`)** | 高 | 每端口/每模一行；规范 `# Hz S MA R Z₀`；多模时使用 v2 `[Reference]` |
| **Y / Z 参数** | 高 | 由 S 矩阵和 Z₀ 直接换算（`Y = (I−S)(I+S)⁻¹ / Z₀`） |
| **VSWR / Return Loss / Insertion Loss** | 高 | 由 S 计算 |
| **群时延 τ_g(f) = −dφ(S21)/dω** | 高 | 在频率插值后做有限差分；与 AWE/MOR 联动得到解析 dφ/dω |
| **多端口 / 多模 S 矩阵** | 高 | `SParameterPoint` 升级为 `SParameterMatrix(numPorts, numModes)` |
| **端口去嵌 (De-embedding)** | 中 | 支持指定参考面平移距离 d，按 `S' = exp(jβd) S exp(jβd)` |
| **端口重归一化** | 中 | 支持任意 Z_ref 列表 |
| **失配损耗 / Mismatch loss** | 低 | 衍生量 |

## 3. 远场 / 增益 / RCS

| 输出 | 实现要点 |
|------|---------|
| **远场方向图 E_θ(θ,φ), E_φ(θ,φ)** | 在外围辐射面（PML 内表面或 ABC 上）取等效电/磁流，做 Stratton-Chu 远场积分 |
| **增益 / 方向性 / 效率** | `D = 4π U(θ,φ) / P_rad`；`G = 4π U / P_in` |
| **极化分量 / 轴比 (AR)** | 圆极化天线分析 |
| **EIRP / SLL / HPBW** | 派生量 |
| **RCS (单/双站)** | 入射平面波与远场积分，`σ = lim 4π r² \|E_s\|² / \|E_inc\|²` |
| **球面/笛卡尔 / UV 切片** | 输出格式：`farfield.csv`、`farfield.ffe`（FEKO 格式）、`farfield.ffs`（CST 格式） |

模块新增：

```
include/bpfem/post/
  Touchstone.hpp
  NetworkParameters.hpp
  FarField.hpp
  RCS.hpp
src/post/
  ...
```

## 4. 近场 / 体积场 / 其他场量

| 输出 | 实现要点 |
|------|---------|
| **近场 (E, H, S, J_d, J_s)** | 可研究指定位置的采样。按[当前相量约定](../primitives/physical.md#相量与单位)和[场恢复实现](../../src/post/FieldReconstruction.cpp)取 $\mathbf H=j\nabla\times\mathbf E/(\omega\mu)$，使用各单元的复磁导率 |
| **表面电流 J_s = n × H** | PEC / SIBC 表面 |
| **电导损耗密度 P_v = ½ σ \|E\|²** | 仅含体电导率项，其他材料损耗另核算 |
| **能量密度 / 能流 (Poynting)** | 物理诊断 |
| **场探针 (Field probe)** | 频率点 / 时间点 / 任意位置点列 |

输出格式：

- ParaView：升级 VTU 为二进制 + 压缩；增加 `XDMF + HDF5` 支持长扫频。
- Tecplot：可选 `.plt` ASCII。
- HDF5：统一频率维 + 多场量。

## 5. 谐振 / 滤波器 / 传输线参数

- **Q-factor**：从复本征值 `Q = ω_r / (2 |ω_i|)`；或从 S 参数 3 dB 带宽。
- **谐振频率自动检测**：S21 峰值 + 二次抛物线插值。
- **滤波器参数提取**：耦合矩阵、外部 Q、群时延。
- **传输线参数 (Z, β, γ, α)**：从波端口本征模与多端口 S（双端口 ABCD 反演）得到 `Zc(f)`, `γ(f)`。

## 6. 端口去嵌与参考面控制

商业级求解器允许：

- 指定每个端口参考面相对网格端口面的偏移距离 `d_ref`。
- 在求解后做 `S_meas → S_ref` 的相位补偿。
- 支持参考面跨越色散介质（需要本征模 β(f)）。

## 7. 原拟数据结构

下方草案的行优先 `data` 与现行 [SParameterMatrixPoint](../../include/bpfem/core/Types.hpp) 不同。读当前结果使用零基下标 `values[incident * portCount + receive]`，CSV 行列号从 1 开始。

```cpp
struct PortReference {
    int portId = -1;
    double deembedDistance = 0.0;         // m, positive = into device
    double referenceImpedance = 0.0;      // Ω, 0 means use port mode Zc
};

struct SParameterMatrixPoint {
    double frequencyHz = 0.0;
    int numPorts = 0;
    int numModesPerPort = 1;
    std::vector<std::complex<double>> data;   // row-major (numPorts*numModes)^2
};

struct FarFieldPoint {
    double frequencyHz = 0.0;
    double thetaRad = 0.0;
    double phiRad = 0.0;
    std::complex<double> Etheta;
    std::complex<double> Ephi;
    double directivity = 0.0;
    double gain = 0.0;
    double axialRatio = 0.0;
};
```

## 8. 候选命令行参数

以下开关没有进入[当前参数表](../cli-reference.md)。

```
--write-touchstone result/device.s2p
--reference-impedance "1=50,2=50"
--deembed "1=2mm,2=2mm"
--farfield "elev:-90:90:181;azim:0:360:361"
--rcs "azim:0:360:361"
--field-probe "0.0,0.5e-3,1.0e-3"
--write-fields-stride 5
```

## 9. 任务清单

| 任务 | 优先级 | 阶段 | 估算 |
|------|--------|------|------|
| Touchstone v1 / v2 输出 | 高 | P1 | S |
| Y / Z / VSWR / 群时延 | 高 | P1 | S |
| 多端口 / 多模 S 矩阵 | 高 | P1 | M |
| 端口去嵌 + 重归一化 | 高 | P2 | M |
| 远场方向图 + 增益 + 轴比 | 高 | P2 | L |
| RCS 单/双站 | 中 | P2 | M |
| 表面电流 + 体损耗 | 中 | P2 | M |
| Q 值 + 谐振检测 | 中 | P2 | S |
| 传输线 Z_c, γ 提取 | 中 | P2 | M |
| HDF5/XDMF 体场 | 中 | P2 | M |
| Tecplot / FFE / FFS 兼容 | 低 | P3 | S |
