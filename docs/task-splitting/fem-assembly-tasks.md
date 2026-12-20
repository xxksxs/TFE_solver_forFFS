# FEM 装配任务

先按[有限元装配](../primitives/fem.md)与[关键不变量](../primitives/invariants.md)确定改动影响的空间、矩阵项和单位。

| 修改点 | 核对位置与风险 |
|---|---|
| 边、面自由度 | [拓扑](../../src/fem/EdgeTopology.cpp)与[四面体基](../../include/bpfem/fem/TetraBasis.hpp)保持同一全局方向。局部编号变化不能再次翻号 |
| 材料、体矩阵 | [材料归属](../../src/fem/MaterialAssignment.cpp)、[单元积分](../../src/fem/ElementIntegration.cpp)、[逐频装配](../../src/fem/FEMAssembler.cpp)和[仿射装配](../../src/fem/AffineAssembly.cpp)。核对损耗项、单位与频率系数，不能把有损算例送入仅支持无损的模型 |
| PEC 与端口 | [约束](../../src/fem/PecConstraints.cpp)禁止 PEC 覆盖端口面，端口与 PEC 外壁共边的轮廓仍受约束。核对[端口边界](../../src/bc/WavePortBC.cpp)是否留下有效耦合。先声明固定稀疏图，再单写上三角 |
| 显式 TFE | [单元变换](../../src/tfe/ModalElementAssembly.cpp)中，两个原自由度映入同一紧凑对角时，两份对称贡献都要计入。对照[全场变换](../../tests/fastsweep/TfeEquivalence.cpp) |

在仓库根目录对已构建的 `$build` 检查串行与分块积分。

```powershell
ctest --test-dir $build -C Release -R '^(fastsweep_tests|fastsweep_parallel)$' --output-on-failure --no-tests=error
```

复核[并行预算与边界条件](../testing/README.md#并行单元积分)。涉及数值时，再按[独立复算](../validation/numerical-stability.md)检查单元参考矩阵、两种基阶、原系统残差和复数 S。
