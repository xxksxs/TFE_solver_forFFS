# AWE 系列快速扫频

四种策略均以展开点的全阶方程提取局部信息。其差别从展开变量、造基方式和在线方程判断。共用分解、正交化或端口投影时，仍须保留各自的数学约定。

| 专题 | 主接口及默认阶数 | 核对重点 |
|---|---|---|
| [AWE / Padé](awe-skill.md) | `--sweep awe`，8 | 未归一化投影或场分量各自构造有理式 |
| [GAWE](../../algorithms/gawe.md) | `--sweep gawe`，12 | 单点，波数平方坐标，真实频率律投影 |
| [MGAWE](mgawe-skill.md) | `--sweep mgawe`，3 点 × 12 | 统一空间、Taylor 与全带插值、残差选点 |
| [WCAWE](wcawe-skill.md) | `--sweep wcawe`，12 | 生成时通过上三角校正保持矩空间，单点 |

[公式复现](paper-reproduction.md)统一给出矩阵系数、单位、论文对照、真实残差和适用域。[同网格实验入口](../../algorithms/README.md)含四种方法与 Direct 的配对数据，另见[验收方法](validation.md)。[WCAWE 详细设计](wcawe-implementation-skill.md)与[推导](wcawe-theory-cn.pdf)保留早期 P1 和升级背景，现行行为见各专题。[Block ALPS](../alps-sweep/README.md)通过近似特征问题构基，[VF](../../algorithms/vector-fitting.md)直接拟合全阶复数 S 样本。

## 代码职责

- [SweepStrategyFactory](../../../src/factory/SweepStrategyFactory.cpp) 将 CLI 转换为具体策略的选项。单独构造 C++ 对象时，默认值可能和工厂填入的选项不同。
- [PolynomialPortMomentBuilder](../../../src/fastsweep/PolynomialPortMomentBuilder.cpp) 提供无损外积方程的端口系数和算子作用。[PolynomialMomentRecurrence](../../../src/fastsweep/PolynomialMomentRecurrence.cpp) 生成普通矩。[GalerkinReducedModel](../../../src/fastsweep/GalerkinReducedModel.cpp) 支持普通转置与共轭转置两种检验，保存投影矩阵、端口行和可用时的全阶基。
- [策略目录](../../../src/sweep/) 各自负责展开点、局部递推、模型选择和输出。显式 TFE-MGAWE 直接插值紧凑矩阵项，显式 TFE-WCAWE 使用电场迹坐标。不能从共用的 `fastsweep` 目录推断这两条路径也按外积公式装配。
- [诊断发布](../../../src/post/SweepDiagnosticsJson.cpp) 按模型写出具体可用的字段。`rom_dimension` 的统计单位取决于共享空间或分列空间。验收时还要核对实际回代数、输出点数和残差标记。
