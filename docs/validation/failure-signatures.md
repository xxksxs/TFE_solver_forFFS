# 常见失败特征与定位顺序

先记录本次命令、实际程序与输入摘要、退出码、首个报错、频率、入射列和已有报告。保留原失败目录，在新目录改变一个条件复核。优先处理输入或数值异常，再解释器件曲线。

| 现象 | 第一项检查 | 用什么区分原因 |
|---|---|---|
| 构建成功却没有目标后端 | 检查 CMake 实际发现的库、程序路径、`run.json` 中的 `build` 与 `linear_solver_backend` | `auto` 可能使用迭代法。显式要求目标后端并核对[构建组合](../testing/build-checks.md)和[后端路由](../architecture/solver-selection.md)。缺库时的拒绝仅验证能力边界 |
| 工程可打开，扫频或端口不对 | 核对[配对清单](../cli-reference.md#配对清单)、体号、设计与端口映射 | 先用[导入探针](../testing/port-assembly-smoke.md)检查体和面，涉及多设计或 CAD 积分线时再用正式 CLI 和清单。不要重编码含二进制段的 AEDT |
| 全域零场，线性残差也为零 | 分别查源功率、传播条件、自由迹及 PEC 过滤后耦合 | `no mode coupling` 说明缺少模态耦合，`fully constrained by PEC` 说明约束消去了有效迹。兼容输出在截止及以下可能返回零占位。对照[零耦合反例](../../tests/cli_smoke.py) |
| 反射正常、传输为零或偏低 | 复核接收端号、截止与投影尺度，确认是主传输通道 | 对照[同离散 Direct](validation-workflow.md)。核对其他列、未观测的传播模与体损耗，最后才判断是否为物理阻带 |
| 幅值重合，复数误差大 | 看同一频率的相位、积分线极性及参考面 | 只翻转一个物理端口会同时翻转对应行和列的互传项。参考面移动通常产生频率相关相位。另查是否把校准后结果与原生表配对 |
| 高线性残差、迭代到上限或回代失败 | 查原矩阵、具体 RHS、`linear_solve_status`、迭代数、精化前后残差和实际预条件 | 区分非有限值、迭代停滞、病态放大与小主元。用同一小系统的独立解和[稀疏回归](../../tests/sparse_solver_tests.cpp)复查。保留原容差 |
| 展开点和递推通过，带边失准 | 固定频率和入射列对照原频变残差、Taylor 残差及 Direct 复数差 | [已知反例](residual-expectations.md#反例如何复现)区分模型截断与跨截止拒绝。另核对插值节点间误差、被删方向及实际秩 |
| 自适应提前停止或保留完整空间 | 查看触发停止的量、预算和 `stopping_reason` | [ALPS](../algorithms/alps-adaptive.md)分别查拟合阶数、带内根、预检与回退。[VF](../algorithms/vector-fitting.md)分别查训练、覆盖、控制与盲检。有效结果仍可能未达精度目标 |
| 场呈块状、异常振荡或与 S 列不符 | 先核对[场频点和入射列](field-visualization.md)，再核对重构坐标 | 检查单元梯度、全局边方向、上三角非对角是否重复计入、显式 TFE 是否先恢复原场。比较单元内值和节点平均值，排除显示插值 |
| 同名目录仍有旧结果或比较器报摘要不符 | 以程序打印的实际发布路径和 `run.json` 为准 | 查 `.bpfem-pending-*`、`run.json.pending`、`run.crash.log` 和[文件身份](../testing/output-file-checks.md)。不能以手改摘要或拼接旧文件消除错误 |

## 高阶端口本征问题

当 `LAPACKE_dsygv` 报 `info > N`，$N$ 为本次参与截面本征求解的自由度数，质量矩阵在 Cholesky 分解时未通过正定性检查。先核对三角片面积、自由迹数量和本征矩阵，再查以下历史原因。

- 面基相关。若把第二个面基写成 $\lambda_a W_{bc}-\lambda_b W_{ac}$，它等于 $-\lambda_c W_{ab}$，正好与第一个方向相反。检查[截面基](../../src/fem/PortBasis.hpp)与[体基](../../include/bpfem/fem/TetraBasis.hpp)是否同向且线性独立。
- 求积不足。一阶质量项达四次，旧三点二次规则不能精确积分。[现行截面积分](../../src/fem/PortEigenproblem.cpp)采用七点五次规则。可用[独立精确积分参考](../../tests/fastsweep/PortEigenReference.hpp)复核本征残差、质量正交与耦合权重。

两者是能产生类似症状的反例。不能仅凭错误码断定具体原因，也不能用对角扰动掩盖丢失的自由度。
