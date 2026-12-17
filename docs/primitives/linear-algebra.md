# 线性代数原语

本文说明稀疏矩阵、右端项和求解器契约。修改 `src/linalg`、`CMakeLists.txt` 或求解器选择逻辑前应先阅读本文。

## SparseMatrix

`SparseMatrix` 是装配阶段使用的复数稀疏矩阵。

当前存储方式：

- 装配阶段可使用预构建 CSR 稀疏图，按固定 `(row, col) -> values[index]` 位置累加矩阵上三角非零元。
- 未提供预构建图时，仍可按行使用临时哈希表累加并在 `compress()` 时生成 CSR。
- 由于 FEM 主矩阵按双线性型对称装配，`add(r, c, v)` 会把下三角项折叠到上三角。
- 压缩后导出 0-based CSR：`rowOffsets`、`columnIndices` 和 `values`。
- 支持 `add`、`multiply`、单个 `imposeDirichlet` 和批量零约束 `imposeZeroDirichlet`。

[固定图](../../src/linalg/SparseMatrix.cpp)按行排序去重，保留显式零。`SparsePattern::slot(row,col)` 折叠到上三角后在行内二分查找，`addAt(slot,value)` 只适用于同一固定图的零基槽。`multiply(x,out)` 允许原地运算，使用复对称上三角恢复下三角，无共轭。原 `multiply(x)` 继续可用。MKL PARDISO 使用零基 CSR 和复对称矩阵类型。

矩阵乘从已有下三角贡献开始，若存在对角项则先处理它，再依序处理严格上三角项。两项一组读取输入时仍逐项累加，保留原求和顺序。空行也可能已有其他行的对称散射贡献。见[本轮 SpMV 验证](../changes/2026-12-16-wcawe-performance.md)。

`FEMAssembler` 会缓存固定稀疏图。只要约束 DOF 集合不变，扫频时每个频点复用同一套 `rowOffsets` 和
`columnIndices`，只重新填充 `values`。

## RHS 向量

RHS 是与矩阵同尺寸的复数向量。

主要来源：

- 波端口激励。
- 非零 Dirichlet 约束对 RHS 的修正。
- PEC 零 Dirichlet 约束会通过 mask 跳过装配并把受约束 RHS 项保持为 0。

普通全空间 RHS 长度等于 `EdgeTopology::edgeCount()`，即全局 H(curl) 自由度数。显式模态路径的 RHS 长度为内部自由度数加保留模态总数，详见 [TFE 专题](../optimization/transfinite-element/README.md)。

## SolveResult

所有求解器都应返回同一个结构：

- **field** 与求解系统同坐标的复系数。显式 TFE 需先 `lift` 才能用于原场输出。
- **iterations**：迭代次数或直接求解器的等效标记。
- **residual**、**absoluteResidual**、**status** 分别记录相对残差、绝对残差和求解状态。

下游模块不应依赖具体求解器类型。

## MKL PARDISO 求解器

`MklPardisoSolver` 使用 Intel oneMKL PARDISO 直接求解复数稀疏线性系统。

特点：

- 适合当前较难收敛的频域 Maxwell 矩阵。
- 使用 0-based CSR，与 `SparseMatrix` 压缩结果一致。
- 使用复对称矩阵类型，因此只需要上三角存储。
- 同一 CSR 稀疏结构下复用 symbolic analysis；扫频时通常只重复数值分解和求解。
- 通过 CMake 选项 `BPFEM_USE_MKL` 控制。

## BiCGSTAB fallback

`BiCGStabSolver` 是无 MKL 环境下的迭代 fallback。

注意：

- 高残差时结果不可信。
- 增加迭代次数不一定能解决病态矩阵问题。
- 修改 fallback 时也必须保证 MKL 路径仍能编译。

## 求解器修改清单

- 保持 `SolveResult` 契约不变。
- 保持 MKL 和非 MKL 两种构建可用。
- 求解后计算并报告残差。
- 先用小系统或单频点验证，再做全频扫。
