# 如何判读残差

先确定方程、坐标、频率、入射列和范数，再看残差阈值。求解器的 `status=ok` 说明已发布结果。求解线性系统、近似频率律和复数 S 精度各有独立证据。

## 版本与停止条件

| 版本与检查位置 | 阈值作用 | 如何判读 |
|---|---|---|
| [2026-11-24 审查版](../changes/2026-11-24-p1-run-correctness.md#论文扫频的显式真实残差验收) | 当时显式传入 `--require-true-residual` 可要求最终重构场达标 | 旧记录中的超差样例在暂存诊断标记 `unmet`，程序非零退出 |
| [2026-11-25 调整](../changes/2026-11-25-wcawe-project-summary.md#已定策略与实现)后的[现行报告](../cli-reference.md#wcawe-与真实残差报告) | `--report-true-residual` 与旧别名写入[同一可选阈值](../../src/app/CommandLineSweep.cpp#L24-L30)。旧名另有[兼容告警](../../src/app/SimulationRunner.cpp#L205-L210) | 超差仍发布并标记 `unmet`。报告阈值不触发加阶、重选点或失败退出。跨截止被拒另查模型适用条件 |
| 现行 WCAWE 展开点的[原系统回代](../../src/sweep/wcawe/WcaweOffline.cpp) | 每个右端使用[线性容差与递推上限中较严者](../../src/sweep/wcawe/WcaweExpansion.hpp#L36-L42)。支持修正的后端遇到残差过大时可[追加回代并复查原方程](../../include/bpfem/linalg/FactorizedSolveSession.hpp) | 仍未达标时停止求解，不能按上一行的报告选项继续发布 |
| 现行 [MGAWE 真实残差自适应](../cli-reference.md#mgawe) | `--mgawe-adaptive-true-residual` 用独立选点阈值，和两个报告选项[互斥](../../src/app/CommandLineValidation.cpp#L76-L84) | 查 `stopping_reason`。达到阈值、耗尽展开点预算、没有可用的超差频点都可停止。后两种仍需核对未达标频率，见[单列](../../src/sweep/mgawe/MgaweAdaptive.cpp)和[矩阵逐列](../../src/sweep/mgawe/MgaweMatrix.cpp) |

核对版本时，先查[默认配置](../../include/bpfem/core/SimulationConfig.hpp#L115-L133)和[解析与兼容测试](../../tests/application_tests.cpp)确认参数进入哪个字段，再看[波导回归脚本](../../scripts/true_residual_acceptance_smoke.mjs)怎样核对报告状态、发布的 S 表及受控拒绝。检查 WCAWE 校正次序请从[现行递推核对入口](../optimization/awe-family/wcawe-implementation-skill.md#现行递推核对入口)进入。

## 同一次扫频中的五种检查

令 $A(f)x=b(f)$ 为所选端口模型在频率 $f$ 的全阶离散方程，$\widetilde A,\widetilde b$ 为实际用于投影的算子和右端。记 $V$ 为试探基，$L$ 为算法选用的左投影，$y$ 为约化解，$\hat x=Vy$ 为相应坐标下的重构场。若基随频率变化，各量均在当前频率评价。

| 要回答的问题 | 检查对象 | 可以下的结论 |
|---|---|---|
| 每个全阶右端是否求准 | [线性验收](../../include/bpfem/linalg/SolveResidual.hpp)对本次实际矩阵与返回解算二范数相对残差。零右端改用绝对量 | Direct 看每个求解点。快扫看展开矩阵 $A_0$ 或全阶采样点，核对实际状态与右端数量 |
| 递推是否可信 | 例如 WCAWE 检查校正递推、基关系、正交性与可选的原始矩投影 | 只回答离线基与矩方程是否一致。见[WCAWE 核验](../optimization/awe-family/wcawe-implementation-skill.md) |
| 小系统是否解对 | $L(\widetilde A\hat x-\widetilde b)$。$L$ 可为 $V^T$ 或 $V^H$，须按算法选择。`reduced_solve_succeeded` 是状态位 | 约化方程的检验空间可能看不到全阶误差。状态位不能代替残差数值 |
| 重构场是否满足近似或原频变方程 | 用同一个 $\hat x$ 分别回代全阶模型与原系统。Taylor 量和真实量各用自己的 RHS 作分母，逐频回代用无穷范数 | 小模型残差和大原系统残差可同时出现。需检查端口色散、插值、截断、带边和展开距离 |
| 用户关心的量是否准确 | 同网格同频点比较全部可观测复数 S，再按需核对解析解、网格收敛或外部参考 | 每项结论限于所选离散空间、频率及通道。残差本身不给出 S 参数误差界 |

[普通外积回代](../../src/fastsweep/GalerkinReducedModel.cpp)在无损仿射系统上重算频率相关项。显式 TFE 中 [WCAWE](../../src/sweep/wcawe/WcaweMatrix.cpp)使用紧凑电场迹，[MGAWE](../../src/sweep/mgawe/ModalMgawe.cpp)和 [ALPS](../../src/sweep/alps/ModalAlps.cpp)使用缩放的模态坐标。端口拟合开启时，ALPS 还会把报告的模态幅带回精确系统。完整矩阵 Direct 的 `true_relative_residual` 来自线性求解二范数。不要把不同坐标或范数的数值直接排序。公式、默认容差及适用范围见[数值稳定性](numerical-stability.md)。

## 从报告追到具体频点

1. **全阶求解。** 读取 `run.json` 的 `sweep`。先看是否有实际线性求解统计，再看 `linear_solve_status`、`residual` 与 `absolute_residual`。仅在线求值的占位零值不计。WCAWE 再查 `wcawe_linear_solves` 中的列号、右端序号、精化前后残差、追加回代和独立矩检查标记。精化后仍超差的运行不能列入有效性能对照。
2. **逐频回代。** 查 `diagnostics.json` 的 `residual_samples`，对齐 `frequency_hz`、`zero_rhs` 和 `near_cutoff`。原方程看 `true_absolute_residual`、`true_relative_residual` 以及 `maximum_sampled_true_relative_residual`。`maximum_relative_residual` 可来自自适应内部判据。`taylor_relative_residual` 仅在有对应多项式、同一截止分支且远离截止等条件下可用。插值模型没有对应的 Taylor 数值时保持空值。
3. **入射列。** 完整矩阵各列的逐频诊断见 `incident_i/diagnostics.json`。根级各指标独立合并，绝对、相对和 Taylor 峰值可能来自不同列。某列缺失或非有限时，相应汇总量可能为空。要诊断同一组残差，固定列号和频率回看原始行。
4. **报告判定。** [报告选项](../cli-reference.md#wcawe-与真实残差报告)设置的是观察阈值。`met` 表示检查的有效样本达标，`unmet` 表示未达标或证据不完整。`diagnostic_only` 有观测、无验收阈值。`not_evaluated` 不支持作达标结论。结合 `unmet_frequencies_hz` 和原始样本判断。[显式报告判据](../../src/post/FastSweepDiagnostics.cpp)跳过零 RHS 的相对值，仍要求绝对值有限、采样完整并至少有一个有效 RHS。即使总体达标，也不能把被跳过的点解释成正常传播结果。
5. **算法停止。** 报告超差仍可保留计算结果。`--mgawe-adaptive-true-residual` 使用自己的选点阈值和停止条件，核对[预算及停止原因](../../src/sweep/mgawe/MgaweAdaptive.cpp)。[ALPS 选模](../algorithms/alps-adaptive.md)的相邻响应变化量和 [VF 留出或盲检](../algorithms/vector-fitting.md)都不能替代对 Direct 的全频误差。

## 反例如何复现

运行[命令行回归](../testing/cli-smoke-tests.md)中的 `true_residual_acceptance_smoke`。它使用零阶数值主模、首列双通道、PARDISO 与同网格 Direct。以下是脚本刻意构造的验收情形。

- 9–10 GHz 五点，中心 9.5 GHz、六阶。WCAWE 和 2001 模式 MGAWE 都应通过 $10^{-4}$ 的报告阈值。另查两路复数差及打开报告前后 S 是否相同。
- WCAWE 改用 7.485、10 GHz 两端点和八阶，MGAWE 保留五点并在 7.55 GHz 显式展开六阶。两者都应报告 `unmet` 并保存原结果。MGAWE 的实际展开阶数看 `local_orders`，显式逐点阶数可能与全局 `requested_order` 不同。
- 将 WCAWE 带下沿改到 7.4 GHz，跨过该夹具的离散主模截止。应受控拒绝且不发布成功目录。这与同一截止分支上可计算但超差的样本分开记录。

例如，在一次 PARDISO 回归中（程序 SHA-256 前缀 `7ea48a65089a`），`wcawe-broad-unmet-published/result_WCAWE/diagnostics.json` 的 7.485 GHz 样本有 Taylor 相对残差 $8.1463\times10^{-5}$，真实相对残差却为 $1.6286$。同一组两个频率、两条通道相对 Direct 的最大复数绝对差为 $0.6721$。这些数值说明检查不同方程的后果，不作为跨版本断言。该脚本还用旧别名 `--require-true-residual` 检查兼容性，行为与报告选项一致。

反例测试通过表示程序识别了预期的偏差或拒绝。若要进一步区分模型近似和投影截断，用[完整近似方程对照](numerical-stability.md#6-可复验的小型独立对照)独立求出未降阶的响应。
