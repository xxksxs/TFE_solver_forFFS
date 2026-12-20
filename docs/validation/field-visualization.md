# 场可视化验证

先确认 `run.json` 的 `status`、`s_output`、`problem.field_output_order`、激励和场文件清单。矩阵里的一列由一个端口单位入射产生，同一频率换入射端一般会得到不同场。`--basis-order` 决定全阶离散，`--field-output-order` 只决定可视化采样。命令见[参数参考](../cli-reference.md)。场缺失或散射参数异常时先查[输出约定](../primitives/output.md)与收敛状态。

## 选择频点

- 完整矩阵默认只输出散射参数。请求 `--field-incident N` 或 `--field-output-order L` 可触发支持路径的逐频写场。只需末频应同时传 `--no-write-all-fields`。选择号从 1 开始，须落在 `s_matrix_ports.json` 的通道表内。仅一个通道写场不减少 S 矩阵的入射列数。
- 双通道路径由算法决定能否交付全场。Direct 和显式 TFE-MGAWE 支持逐频回调。普通 MGAWE、GAWE、WCAWE 和 ALPS 的兼容路径主要交付末频。普通 AWE 的端口 Padé 没有全场，`--awe-field-pade` 可提供末频。VF 拟合散射矩阵，不提供场。
- 路径以报告为准。矩阵场位于 `fields/incident_N/field_i.vtu`，末频单独导出时文件序号也从 1 开始。兼容模式保留 `field_last.vtu`。亚 Hz 间隔时多个频率可能舍入到同一整数，逐频文件用后缀消歧，按报告中的 Hz 配对。

## 点与单元

| 采样阶 L | 四面体局部采样点 | 默认 VTK 类型 | `BPFEM_OUTPUT_PARAVIEW=ON` |
|---|---|---|---|
| 1 | 4 个顶点 | 10 | 10 |
| 2 | 4 个顶点、6 个边中点 | 24 | 71，次数 (2,2,2) |
| 3 | 4 个顶点、6 条边各 2 个三等分点、4 个面心，合计 20 | 请求会被拒绝 | 71，次数 (3,3,3) |

`VtuWriter.cpp` 的 `sampleCoordinates` 和 `buildGrid` 使用一致的 VTK 局部边序、面序。公共顶点、棱和面上的点由邻接单元共享。三阶时，遍历方向和全局点号顺序相反的边要交换两个三等分点。`HigherOrderDegrees` 在类型 71 的 `Cells` 中给出。首选检查连接索引非负、不超过全局点数，并验证两相邻单元的反向边共享正确的两个点号。

[装配](../../src/fem/ElementIntegration.cpp)和[场恢复](../../src/post/FieldReconstruction.cpp)共用[四面体基与旋度](../../include/bpfem/fem/TetraBasis.hpp)。对每个单元的每个样点，在同一局部定向下按

$$
\mathbf E_h=\sum_\ell x_\ell\mathbf W_\ell,\qquad
\mathbf H_h=\frac{j}{\omega\mu_0\mu_c}\sum_\ell x_\ell\nabla\times\mathbf W_\ell
$$

重构。先用各单元的复相对磁导率算出 H，再将共享点上各单元的 E、H 分别取算术平均。$H(\mathrm{curl})$ 相容性约束 E 的切向迹。材料界面的法向 E、单元旋度和局部 H 可能发生跳变。共享点平均会平滑这种差异，不能用显示值代替单侧迹、端口功率积分、能流守恒或原系统残差。全场依次在单元内恢复，不保留两套全网格逐单元场副本。

## 读回核验

1. 用 ParaView 打开，选择 `E_real`、`E_imag`、`H_real`、`H_imag` 四个三分量点数组。检查数据范围、频率、入射面和有效单元数。频域复矢量的瞬时值为 $\operatorname{Re}(\mathbf E e^{j\omega t})$，单看实部容易漏掉相位作用。
2. 在单一 PEC 面且法向明确的区域检查 $\|\mathbf E-(\mathbf E\cdot\hat n)\hat n\|$。折角、材料交界的共享点有平均效应。主模场型与解析相位只在对应几何和模态前提下比较。
3. 修改输出时运行 `fastsweep_tests` 的 [VTU 夹具](../../tests/fastsweep/VtuFields.hpp) 和 `io_parser_tests` 的材料检查。两种输出构建分别运行，固定网格、基阶与激励，逐频复数 S 应一致。补验配置见[构建检查](../testing/build-checks.md)。

本轮对 216 单元矩形波导及其单模派生输入保留 44 对原始 VTU。包含两种基阶、普通场和显式 TFE 选列。配对文件逐字节一致，ParaView 6.0.1 实际读回，独立记录在 `TFE-Direct/integrate20/vtu/verification.csv` 和 `verification-final.log`。未在 VisIt 实测兼容性。
