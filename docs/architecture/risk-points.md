# 架构风险点

本文列出架构层面的高风险耦合点。修改这些区域时应同时阅读相关专题文档和验证文档。

## 端口模式耦合

`PortModeSolver`、`bc::WavePortBC`、`FEMAssembler` 和 `ResultExtractor` 必须在
以下方面一致：

- faceId 匹配。
- 边方向：全局边按点号小到大，体单元和端口面的 `localNodes` 存储时也应按
  该方向排序。
- L2 模态归一化（模式形状）。
- 坡印廷功率归一化（依赖频率与 β，由 `powerNormalizationFactor` 给出）。
- 激励和投影定义。

`WavePortBC::apply` 和 `ResultExtractor::portProjection` 共用 `PortModeSolver`
缓存的 `couplingWeights = M_port v`，因此修改任何一处都要回归两条路径。

不要只修改其中一个模块而不验证其他模块。

## Dirichlet 约束副作用

PEC 零 Dirichlet 约束通过 DOF mask 批量施加。`FEMAssembler` 应先收集约束 DOF（`cachedConstrainedDofs()` lazy 缓存），体装配和端口装配跳过这些 DOF，
再调用 `SparseMatrix::imposeZeroDirichlet` 设置对角项。矩阵内部只存储对称上三角 CSR，因此修改 PEC 或约束逻辑时应检查：

- 被约束的边集合是否正确。
- 端口内部迹是否保留。与外壁共边的自由度仍可能受约束。
- RHS 是否在约束 DOF 上保持为 0。
- 上三角半存储中的对应列项是否被一次性清除。
- 端口集合、表面三角形或面映射变化后重新构造模型，避免使用旧拓扑、约束与单元缓存。

## 对称装配双计数

`SparseMatrix::add` 会把 `(row, col)` 规范到上三角位置。对称局部矩阵不能用完整双循环直接写入，
否则 `(i, j)` 和 `(j, i)` 会落到同一个上三角条目并被重复累加。体装配和端口吸收项都必须只写
局部上三角。

## 单位体系

频率、坐标、波数和材料参数必须保持单位一致。单位错误会直接造成截止频率、传播常数和场尺度错误。

## 场重构

VTU 输出来自边自由度重构，不是节点标量未知量。修改输出时必须理解边元场的重构方式。

## 边界条件和求解器

- [ModelBuilder](../../src/app/ModelBuilder.cpp) 注册边界。Direct 与 VF 使用无激励高次模的出射条件。仿射路径使用自己的高次模约定。两种端接在截止以下存在差异，比较前须确认端口条件相同。
- [SparseSolverFactory](../../src/factory/SparseSolverFactory.cpp) 选择后端。后端、特征求解和 VF 拟合各有编译条件，不能凭一处宏判断所有能力都可用。
- ALPS 离线建模也使用调用方的求解器。分解会话绑定具体算子和求解器，矩阵值改变后重新数值分解。相同稀疏结构只支持复用符号分析。
- 投影、正交化和端口观测使用的转置约定各自独立。WCAWE 正交使用共轭内积，投影使用普通转置。核对方式见[算法映射](algorithm-map.md)。

## 结果身份

检查 `run.json`、实际输出文件和端口映射的绑定。输出失败后检查本轮退出码和日志，不能用上一次的结果目录判断本轮成功。
