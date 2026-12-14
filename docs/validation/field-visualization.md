# 场可视化验证

VTU 场文件用于定性检查电场和磁场分布，但必须结合求解残差和端口激励判断。

## 检查内容

打开 VTU 后检查：

- `E_real`、`E_imag` 在驱动端口外不应恒为零。
- `H_real`、`H_imag` 应与 `E` 在主模区域呈现 `H ⊥ E ⊥ k` 的几何关系。
- 场型应符合波导传播直觉。
- 强不连续应能由几何或边界条件解释。
- 端口面应呈现激励/吸收行为，而不是 PEC 零场行为。
- 检查 PEC 墙面是否干净时，在 ParaView 中用 Calculator 计算 `E_real - (E_real . n) * n` 的模长（n 为表面法向），不再以单独的 DataArray 提供。

## 注意事项

- VTU 输出来自边自由度重构，不是节点标量未知量。
- 一阶棱元默认按二阶采样，每四面体 10 个点。默认写出 VTK 类型 24。启用 `BPFEM_OUTPUT_PARAVIEW=ON` 后，高阶采样使用类型 71。
- 三阶采样需要 `BPFEM_OUTPUT_PARAVIEW=ON`。此时可用 `--field-output-order 3` 输出每四面体 20 个点以检查面基函数贡献。
- 同一基函数阶下不同 `--field-output-order` 输出的 S 参数 CSV 完全相同；该选项**只**改变 VTU 抽样密度。
- 不同单元的 Lagrange 节点**不共享**，因此在 ParaView 中默认会看到 cell 边界处的小幅跳变。这是 H(curl) 棱元的物理特性（切向连续，法向允许跳变），不是可视化 bug。
- 复频域场必须同时看实部与虚部；任一时刻的瞬时场为 `Re{(real + j·imag) · e^{+jωt}}`，单看实部会被相位旋转误导。
- H 场依赖材料 `μ_r`，跨材料界面跳变是物理结果。
- 检查可视化工具是否支持文件中的单元类型。类型选择见 [VtuWriter.cpp](../../src/post/VtuWriter.cpp)。
- 如果场看起来不传播，应先检查残差、端口激励和 PEC 约束。
- 可视化异常不一定说明输出代码错误，也可能是上游求解失败。

## 相关文档

- `../primitives/output.md`
- `../primitives/invariants.md`
- `s-parameters.md`
