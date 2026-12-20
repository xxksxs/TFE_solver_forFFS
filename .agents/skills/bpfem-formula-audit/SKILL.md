---
name: bpfem-formula-audit
description: 核对 BP-FEM 论文公式与实际源码、端口方程或降阶分支。适用于追查 MGAWE 与 WCAWE 是否误用同一递推、TFE 是否显式替换端口自由度、ALPS 如何选模等问题。只查命令行参数、汇总已有数据或润色文字时无需逐式核查。
---

# BP-FEM 论文公式与算法实现核查

从[公式映射](../../../docs/architecture/algorithm-map.md)找到执行入口，按[数学不变量](../../../docs/primitives/invariants.md)核对约定。只读审查时使用已有资料，未执行的算例写成验证建议。单查参数用[命令行参考](../../../docs/cli-reference.md)，无需获取论文或启动实验。

## 先确定原文和实际分支

1. 记录待核结论、原文版本、页码、式号和适用条件。保留原页定位，列出可独立复核的第二依据，说明两者的符号转换。只有摘要、转述或旧推导时，标明原式未核。按需选用 `research-to-paper` 的实现与验证环节、`nature-reader` 定位原页、`citation-management` 核对版本、`paper-reproduction` 设计复现。
2. 核对[仓库](../../../AGENTS.md)提交与工作树、可执行文件来源、实际命令、输入和输出诊断。沿参数解析、模型限制、策略工厂和执行入口追到结果发布。只有当前源码时可以说明可走的分支，旧运行具体走了哪条仍须当时的证据。
3. 逐式对齐频率变量、单位、相位、索引起点、向量维度和系数是否已除阶乘。从矩阵和激励装配追到离线构基、投影、逐频求解及端口恢复。分别检查正交化与投影所用的普通转置或共轭转置，记录实际保留秩、入射列、参考面、功率归一化及入射项扣除位置。

## 仅追查涉及的路径

- **AWE 族**。从[策略对照](../../../docs/optimization/awe-family/README.md)区分共享算子和独立递推。[MGAWE](../../../docs/optimization/awe-family/mgawe-skill.md)查实际模型、插值对象、局部矩或残差矩及多点合并方式。[WCAWE 式 (7)–(9)](../../../docs/optimization/awe-family/wcawe-implementation-skill.md#现行递推核对入口)对照[现行源码](../../../docs/optimization/awe-family/wcawe-skill.md#由公式定位到源码)，检查连续三角子块的回代次序、右端首元素和矩阵整向量校正。用不交换的子块区分次序，用复基区分两种转置。
- **端口方程**。仅有 `--port-method tfe` 不能断定已显式替换。核对该版本实际的 `--tfe-formulation`，区分保留自由端口迹的 `legacy` 和显式替换的 `modal`，再查紧凑维数和总波读出。按[TFE 公式来源](../../../docs/optimization/transfinite-element/README.md#公式来源与变量)交叉核对 Zhu 与 Cangellaris 专著及 Liu 等原论文的场配对、激励尺度与散射量定义，注明传播模和附加模的适用范围。
- **ALPS**。先分清[近似特征问题与完整方程投影](../../../docs/optimization/alps-sweep/README.md)和[双侧 Lanczos 路径](../../../docs/algorithms/lanczos.md)。对[双自适应](../../../docs/algorithms/alps-adaptive.md)分别查端口拟合和选模记录，区分块步数、收敛 Ritz 对、投影维数与实际回退。
- **矢量拟合**。按[VF 专题](../../../docs/algorithms/vector-fitting.md)分开全阶采样、模型拟合、输出求值与独立检查，查清哪些频点参与训练。

## 区分等价变换与实现偏差

两条曲线接近时，先核对[散射参数口径](../../../docs/validation/s-parameters.md)，区分复数差与幅值差。将基对齐到同一物理坐标后比较子空间，可查主角度或相互投影残差。基不同但空间相同时，再检查换基后投影矩阵、右端和输出映射是否一致。分别列出合理共享、约定转换和可能误用的依据。仅凭曲线接近无法判定串用。

为仍有歧义的步骤给出最小可区分反例和各假设下的预期观测。例如选展开点外的频率，在同网格、同频点、同端口方程和同一入射列下对照 Direct 复数 S，同时区分[模型残差与原系统残差](../../../docs/validation/residual-expectations.md#版本与停止条件)。保留不利点，标明哪些观测已实测。

按结论列出原式与符号、文件和行号、实际分支、适用条件与反例。区分原文已核、源码已核、运行已证实和待验证推断，说明缺失资料、可能影响及下一步建议。
