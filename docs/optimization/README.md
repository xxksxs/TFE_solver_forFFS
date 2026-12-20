# 优化专题索引

**现行说明**用于选择本版支持的配置、定位源码和复核结果。**设计稿**保留拟议接口、备选模型、成本和验收设想。**历史记录**给出当时采用的版本、条件和结果。设想与实测分开读，缺少配对证据的数字只作待核实线索。

从[旧路线页](../optimization-roadmap.md)转入时，可先按目的选择[现行说明](#现在怎样运行和验证)、[候选设计与实施差异](#从设计稿追到实现)或[历史实测](#历史实测与原始证据)。其他专题见[文档地图](../overview/document-map.md)。

## 现在怎样运行和验证

| 需要确认 | 查阅位置 |
|---|---|
| 端口激励、附加端接、普通外积和显式模态替换 | [端口与功率波](../algorithms/ports.md) · [解析 TE10](analytic-port/README.md) · [TFE](transfinite-element/README.md) |
| Direct、AWE、GAWE、MGAWE、WCAWE 和 VF 的口径 | [策略与适用域](../algorithms/README.md) · [AWE 族](awe-family/README.md) · [VF](../algorithms/vector-fitting.md) · [公式对应源码](../architecture/algorithm-map.md) |
| ALPS 的默认矩阵路径与旧双通道复现 | [Block ALPS](alps-sweep/README.md) · [端口拟合与选模](../algorithms/alps-adaptive.md) · [双边 Lanczos–Padé](../algorithms/lanczos.md) |
| PARDISO、MUMPS、迭代后端与预条件、分解复用 | [求解器选择](../architecture/solver-selection.md) · [迭代法](../algorithms/iterative.md) · [优化与测量](solvers-and-sweeps.md) · [单元积分线程预算](parallelism-and-performance.md) |
| 工程输入、实际 CLI、矩阵和场、配对基准 | [工程参考](../engineering-reference.md) · [命令行](../cli-reference.md) · [结果文件](../primitives/output.md) · [测试](../testing/README.md) · [验证](../validation/README.md) |

新改动先核对[端口和矩阵组合](../cli-reference.md#如何选择矩阵与端口方程)、[输入配对](../validation/asset-inventory.md)、[扩展点](../overview/extension-points.md)及[跨模块不变量](../primitives/invariants.md)，再按[测试注册](../testing/README.md)和[分级验证](../validation/validation-workflow.md)选择证据。

## 从设计稿追到实现

| 历史文档 | 哪些地方后来变化了 |
|---|---|
| [接口化计划](strategy-interfaces/plan.md) · [早期 API](strategy-interfaces/api.md) · [阻抗边界草图](strategy-interfaces/example.md) | 四类接口仍可追踪，但注册位置、分解会话、残差契约和矩阵输出已有变化。新增策略查[主要扩展点](../overview/extension-points.md)。阻抗草图没有可运行的 CLI。 |
| [N 端口矩阵](strategy-interfaces/n-port-s-matrix-plan.md) · [HFSS 对照整改](strategy-interfaces/2026-11-26-hfss-review-repair-plan.md) | [矩阵接入](../changes/2026-11-25-n-port-s-matrix.md)、[工程与边界校验](../changes/2026-11-26-hfss-review-repair.md)和[后续矩阵复测](../changes/2026-12-19-native-matrix.md)的范围各不相同。 |
| [VF 与 AAA 提案](strategy-interfaces/2026-11-28-vf-aaa-interpolating-sweep-plan.md) · [探点](strategy-interfaces/2026-11-29-vf-adaptive-probe-plan.md) · [频率导数](strategy-interfaces/2026-11-30-vf-derivative-sampling-plan.md) | VF 的固定、自适应、探点及斜率试验见[参数](../cli-reference.md#vf)和[实测](../changes/2026-11-28-vector-fitting-sweep.md)。原提案中的 AAA 没有独立扫频入口。 |
| [Krylov MOR 理论](krylov-mor-sweep/README.md) · [历史开发计划](krylov-mor-sweep/plan.md) · [早期 ALPS](alps-sweep/plan.md) | 按具体模型核对[分块全矩阵](../changes/2026-12-17-block-alps-matrix.md)与[选模及回退](../changes/2026-12-19-alps-adaptive.md)。 |

## 历史实测与原始证据

- [早期 TFE 计划](transfinite-element/tfe-plan.md)和 [2026-12-16 第 4.6 节端口方程核验](tfe-modal-equivalence-46.md)对应 `legacy` 外积。截断模态后与[显式替换](transfinite-element/README.md#显式替换)一般不等价，不能直接套用到 `modal`。另查[显式 TFE 实施记录](../changes/2026-12-16-modal-tfe.md)。
- 2026 年 11 月的[两档双通道对照](../changes/2026-11-25-wcawe-project-summary.md)与[四端口矩阵验证](../changes/2026-11-25-n-port-s-matrix.md)采用不同线程和入射工作量。运行原件按[历史索引](../validation/historical-evidence.md)核对。
- 2026 年 12 月的[分批验证](../changes/2026-12-13-bpfem-review.md)、[原生矩阵复测](../changes/2026-12-19-native-matrix.md)与[整合对照](../engineering/README.md)分别保留版本、失败项与未覆盖范围。旧方案按[用途与年代](../history/README.md)查找，五份接口任务书见[第一阶段接口任务](../history/README.md#第一阶段接口任务)。

## 原型阶段的选题

[差距分析](overview.md)与[分期设想](roadmap-phases.md)保留原型时期对数值核心、工程适用范围、大规模并行与多物理、产品化的分期设想。原定工期、精度与性能目标只用于追溯当时的估计。下列专题中的候选开关、结构体和工期需结合首节说明阅读，原清单的勾选状态不追踪当前进度。

- 离散与模型包括[数值方法](numerical-methods.md)、[几何与网格](geometry-and-mesh.md)、[边界与激励](boundary-and-excitations.md)和[材料](materials.md)。
- 工程与研究方向包括[后处理](post-processing.md)、[并行化](parallelism-and-performance.md)、[可用性与接口](usability.md)和[验证体系](verification-and-ci.md)。

[多物理与瞬态](multiphysics-and-transient.md)仅保留原型阶段的远期设想。当前实现范围见[文档地图](../overview/document-map.md)。

新方案应写清假设和验证方法。实现后按[修改规范](../development-workflow/change-policy.md)更新相应现行说明与[变更记录](../changes/README.md)，保留原始实验口径。
