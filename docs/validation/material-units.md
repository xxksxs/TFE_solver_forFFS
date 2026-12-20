# 材料与单位核查

[物理量与材料约定](../primitives/physical.md)给出相量符号、复材料系数和功率尺度。本页用于从输入追查到实际装配。记录工程中选中的设计、Setup、材料名、网格体号和单位转换，保留原始输入摘要。

## 先核对尺度

| 项 | 用什么核对 | 容易误判的情况 |
|---|---|---|
| 频率 | AEDT 频率字段、`run.json` 的 `sweep[].freq_hz` 与 CSV 的 `freq_Hz`。CLI 数值频率用 Hz，角频率为 $2\pi f$ | 日志显示 GHz，指令中不可附 GHz 后缀。单点 Setup 与扫频中点可能不同 |
| 几何 | [网格点和包围盒](../primitives/mesh.md#点单元与单位)已按米读取。以已知尺寸、单位换算和典型体积反查 | 对 `coords` 再按 `user_unit_name` 缩放一次会改变截止、相位和体积 |
| 积分线与参考面 | [端口准备](../../src/app/PortSetup.cpp)把无单位的直接坐标按 `user_units_per_one_meter` 换算，带长度单位时按后缀。配对清单的 CAD 坐标为米 | 非零去嵌距离须有长度单位。不能直接把 CAD 边号用作网格节点号 |
| 激励 | 源功率 W、相位度，复功率波幅模长为功率平方根。矩阵另按单位入射 | 输入功率、峰值场幅与归一化 S 的量纲不同。换源幅相后，归一化响应应在受支持的线性范围内保持一致 |

可用[矩形波导](minimum-run.md)做数量级检查。真空截面宽 20 mm、高 12 mm，主模连续截止 $c_0/(2a)$ 约 7.495 GHz。用离散本征值单独验证网格近似。主模截止差三个数量级时，先检查长度换算和端口尺寸。

## 追踪每个有效体

1. 在[材料解析](../../src/io/AedtMaterials.cpp)中确认标量字段。区分相对介电常数、相对磁导率、电导率（S/m）、电与磁损耗角正切。材料库中有某个材料，不能说明参与求解的体使用了它。
2. 在[体材料映射](../../src/fem/MaterialAssignment.cpp)中，从有效四面体的 `bodyId` 查体名、所选设计的对象赋材和定义。带作用域的设计缺少映射须排查。简化旧工程可能按同名材料或背景材料解释。排除的导出背景体和物理背景材料应分别记录。
3. 对照[积分缓存](../../src/fem/ElementIntegration.cpp)、[逐频装配](../../src/fem/FEMAssembler.cpp)与[无损仿射系统](../../src/fem/AffineAssembly.cpp)。改变材料后重建缓存。导电或有损体用支持损耗的普通 Direct 核验。检查正电导在当前相量约定下的质量项符号、磁导率倒数与磁场恢复的一致性。无损快扫不可直接套用。
4. 波端口另查截面所邻接的全部有效体。截面要求均匀无损，传播截止与归一化随填充改变。体内可支持某种损耗并不意味着端口支持同样条件。非真空填充的策略边界见[端口说明](../algorithms/ports.md)。

## 可执行核验

```powershell
ctest --test-dir build_pardiso -C Release -R '^(io_parser_tests|fastsweep_tests)$' -V --no-tests=error
if ($LASTEXITCODE -ne 0) { throw 'Inspect parser, material and assembly tests' }
```

[输入测试](../../tests/io_parser_tests.cpp)包含用不同体材料检验内界面切向迹、质量贡献与显式 PEC 的小算例，覆盖两种基阶。[端口测试](../../tests/fastsweep/WavePorts.cpp)检查介质填充的截止、功率及端接项。启用 oneMKL 的 [S 矩阵脚本](../../scripts/s_matrix_smoke.mjs)还用 $\varepsilon_r=1.21,\mu_r=1.1$ 的均匀填充，核对截止比 $1/\sqrt{1.21\times1.1}$。这些是受控夹具，实际器件仍须独立核实分区、材料单位及损耗来源。
