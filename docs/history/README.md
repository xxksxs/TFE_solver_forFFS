# 历史档案

这里按用途列出 22 份保留原址的旧文档。旧稿中的“当前”、命令、放行条件和性能数字按当时版本理解。日期优先取原稿署期。未署期的“入库”只表示 Git 中已出现该路径，不推断实际测量日期。另有[三份需分段阅读的记录](#需要分段阅读的记录)。

## 资料年代与查证入口

| 来源 | 本版入口 | 状态与材料边界 |
|---|---|---|
| 2026-05-27 [基线日志](CHANGELOG.md) · 2026-11-24 迁入的[旧首页](readme-baseline.md) | [变更记录](../changes/README.md) · [项目首页](../../README.md) · [工程参考](../engineering-reference.md) | 日志保留版本和原验证，后续变更只登记在变更记录中。旧入门命令、算例用途与 P1 单列性能限于原程序和输入 |
| 2026-11-24 入库的[文档迁移记录](../development-workflow/document-migration-plan.md) | [文档地图](../overview/document-map.md) · [算例来源](../validation/asset-inventory.md#对照档应如何取数) · [附件清单](../references/README.md#附件清单) | 记录已执行的迁移。旧滤波器与 HFSS 来源须按档复核，理论稿与 PDF 的同步状态逐组查证 |

2026 年 5 月的两份独立推导在 11 月迁入本目录。[ALPS 源稿](alps_fast_sweep_derivation.tex)与[配套 PDF](alps_fast_sweep_derivation.pdf)保留多端口有理模型和自适应推导。[Krylov MOR 源稿](krylov_mor_fast_sweep_principle.tex)保留多点投影与网络输出。对应的旧根目录 `krylov_mor_fast_sweep_principle.pdf` 可在保留 `13ae3b8` 的 Git 历史中查到，`72318cb` 删除该文件。[双语评审稿](../optimization/krylov-mor-sweep/README.md)属于另一份材料。

## 原型路线与早期模型

以下路径在 2026-05-27 的 `13ae3b8` 中已有记录，部分文档后来补入实现说明与测量记录。

| 原始材料 | 现行入口 | 如何判读 |
|---|---|---|
| [差距分析](../optimization/overview.md) · [四期路线](../optimization/roadmap-phases.md) · [多物理与瞬态设想](../optimization/multiphysics-and-transient.md) | [优化专题](../optimization/README.md#原型阶段的选题) | 当时的产品比较、工期、精度目标和远期研究方向只反映原型规划。时域与多物理没有本版求解入口 |
| [Krylov MOR 开发草案](../optimization/krylov-mor-sweep/plan.md)，2026 年 6 月修订 | [理论与计划版本](../optimization/krylov-mor-sweep/README.md) · [现行算法](../algorithms/README.md) | 评审步骤、预期加速和自动逐频回退保留为原设计 |
| [早期 ALPS 方案与测量](../optimization/alps-sweep/plan.md) | [Block ALPS 与旧双边路径](../optimization/alps-sweep/README.md) | 单展开点、双通道 Lanczos–Padé 测量只适用于相应旧配置。现行默认采用完整矩阵 |
| [数值多模外积实施计划](../optimization/transfinite-element/tfe-plan.md) | [TFE 端口方程](../optimization/transfinite-element/README.md) | 原名 TFE，保留自由端口迹，对应 `--tfe-formulation legacy`。旧命令与预算限于该路径 |

## 第一阶段接口任务

以下材料也在 2026-05-27 入库。这一阶段指策略接口拆分，与四期路线的阶段编号无关。候选签名、复选框和未指明配对输入的命令保留原貌。

| 原始任务或草图 | 现行入口 | 实现和验收边界 |
|---|---|---|
| [工厂分发计划](../optimization/strategy-interfaces/plan.md) · [阻抗边界草图](../optimization/strategy-interfaces/example.md) | [现行策略接口](../overview/extension-points.md#现行策略接口) · [早期签名](../optimization/strategy-interfaces/api.md) | 四类接口已有实现。阻抗草图不能单独编译，`--impedance-faces`、`--impedance-zs` 未接入 CLI |
| [第一步　稀疏求解器](../task-splitting/strategy-interfaces-step1-sparse-solver.md) | [后端选择](../architecture/solver-selection.md) | 原 BiCGSTAB 收敛目标须结合输入、预算与原系统残差核验 |
| [第二步　边界装配](../task-splitting/strategy-interfaces-step2-boundary-condition.md) | [装配与端口任务](../task-splitting/fem-assembly-tasks.md) | `PecBC` 是候选设计。现行 PEC 约束与端口加载分别处理 |
| [第三步　右预条件](../task-splitting/strategy-interfaces-step3-preconditioner.md) | [迭代求解](../algorithms/iterative.md) | 工厂分发计划中 41.5 GHz 的 Jacobi 组合未收敛。不能外推到其他配置 |
| [第四步　扫频策略](../task-splitting/strategy-interfaces-step4-sweep-strategy.md) | [扫频算法](../algorithms/README.md) | 可变输出长度属于旧设想。现行策略按请求顺序返回频率网格，内部采样另计 |
| [第五步　接口文档与示例](../task-splitting/strategy-interfaces-step5-docs.md) | [扩展点](../overview/extension-points.md) · [文档任务](../task-splitting/documentation-tasks.md) | 插件编译属于旧目标。按本版模块和注册位置核对能力 |

## 2026 年 11 至 12 月的方案和核验

| 日期与原稿 | 查实施或现行说明 | 结论边界 |
|---|---|---|
| 11 月 25 日 [N 端口矩阵计划](../optimization/strategy-interfaces/n-port-s-matrix-plan.md) | [原生矩阵复测](../changes/2026-12-19-native-matrix.md) · [参数组合](../cli-reference.md#如何选择矩阵与端口方程) | 首批是单传播模 WCAWE 与 MGAWE。完整矩阵须逐列真实入射，不能按兼容首列计工作量 |
| 11 月 26 日 [HFSS 审阅整改方案](../optimization/strategy-interfaces/2026-11-26-hfss-review-repair-plan.md) | [同日实施记录](../changes/2026-11-26-hfss-review-repair.md) | 旧表为审阅时状态。该次仍缺独立 HFSS 集总和混合端口对照 |
| 11 月 28 日 [VF 与 AAA 提案](../optimization/strategy-interfaces/2026-11-28-vf-aaa-interpolating-sweep-plan.md) · 29 日 [自适应探点](../optimization/strategy-interfaces/2026-11-29-vf-adaptive-probe-plan.md) | [VF 采样和判停](../algorithms/vector-fitting.md) · [探点实测](../changes/2026-11-28-vector-fitting-sweep.md#自适应探点) | 当时只实施 VF。AAA 保留为设想，24 点仅为该批探点目标，其他频带另核预算 |
| 12 月 16 日 [第 4.6 节端口方程核验](../optimization/tfe-modal-equivalence-46.md) | [显式 TFE](../optimization/transfinite-element/README.md#显式替换) | “当前”指显式替换合入前的外积实现。小网格反例只区分截断后的离散空间，不能用作 `modal` 或论文算例的误差 |
| 12 月 20 日 [工程整合计划](../superpowers/plans/2026-12-20-engineering-integration.md) | [整合总报告](../changes/2026-12-20-engineering-integration.md#版本边界与复核顺序) · [整合证据位置](../engineering/README.md#证据位置) | 基线含 `14e8a4e` 以外的 27 份工作树文件。区分原版、过渡候选与交付构建，不跨版本拼接结果 |

## 需要分段阅读的记录

以下三页另列，不计入前述 22 份。

- 2026 年 7 月入库的 [WCAWE 实现规范](../optimization/awe-family/wcawe-implementation-skill.md)的式 (7)–(9)、索引和校正次序仍约束实现。[现行保护与诊断](../optimization/awe-family/wcawe-skill.md)和早期 P1 单列预算分开核对。
- 2026-11-30 [VF 频率导数计划](../optimization/strategy-interfaces/2026-11-30-vf-derivative-sampling-plan.md)保留试验设计。`all`、`cost` 的[适用域](../algorithms/vector-fitting.md#解析斜率和有限差分)与[当时的实测](../changes/2026-11-28-vector-fitting-sweep.md#2026-11-30-频率导数试验)分别核对，保留选项不证明达到加速目标。
- 2026-12-13 [分批整改计划](../superpowers/plans/2026-12-13-bpfem-refactoring.md)保留 30 项审核状态。[分批验证](../changes/2026-12-13-bpfem-review.md)中 08 为调查，22、25 为试验，三项保留原生产行为。

[11 月 25 日 WCAWE 报告](../changes/2026-11-25-wcawe-project-summary.md)、图和源包在仓库内。运行原件另按[历史证据索引](../validation/historical-evidence.md)查找，缺包时标为未核。从旧书签进入时查[兼容入口表](../overview/document-map.md#兼容入口)。
