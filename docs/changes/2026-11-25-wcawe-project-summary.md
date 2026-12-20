# BP-FEM 项目审查与 WCAWE 对照汇总

> 这是当时的设计与验证记录。源码链接指向拆分后的对应实现，历史任务状态和数值按原记录保留。当前能力见[扫频算法与验证](../algorithms/README.md)。

2026-11-25。审查覆盖 AEDT 与网格输入、端口及有限元装配、扫频与降阶、稀疏解法以及结果发布和归档。代码基线为 `72318cb139f9d27e96d135f485a1092709ae8fde`，整改保留在未提交的本地工作树。数值扫频结果采用两档 IOStructure 的 WCAWE 与 HFSS Fast Sweep 对照，每档 101 点。 [项目审查](2026-11-24-bpfem-project-audit.md) · [端口与出参整改](2026-11-24-p1-run-correctness.md) · [正式算例报告](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/WCAWE-HFSS-Fast-Sweep.md)

## 已定策略与实现

| 项目 | 现行行为与验证 |
| --- | --- |
| MGAWE 与 WCAWE 的实现边界 | 两者共用网格、端口和 PEC 的物理定义，以及 S 参数提取。MGAWE 将各展开点的局部矩并入统一 Galerkin 基，WCAWE 在单展开点使用上三角校正递推，并投影各阶多项式系数。展开点、投影空间和在线方程相同时，两种方法可以在精确算术下给出相同响应。曲线形状无法单独判定递推是否正确，应结合局部矩、基与在线方程的核验。 [MGAWE 构基](../../src/sweep/mgawe/MgaweMatrix.cpp) · [WCAWE 构基](../../src/sweep/wcawe/WcaweOffline.cpp) · [公式与适用条件](../optimization/awe-family/paper-reproduction.md) |
| WCAWE 展开点 | 固定取实际输出频率首末的算术平均，单点运行取该点。旧 `--wcawe-expansion` 输入会被忽略并记录提示。烟测用 9、10 GHz 两个输出点核实展开点为 9.5 GHz，再验证单点展开及旧参数启用前后的 CSV 字节一致。 [策略入口](../../src/sweep/wcawe/WcaweSweep.cpp) · [CLI 烟测](../../tmp/rg-1795577522214/residual-smoke/true-residual-acceptance-smoke.json) |
| 阶数与停止条件 | MGAWE 每个已选展开点完成配置的矩数。局部 16 阶用例从旧版提前停在 13 阶改为完成 16 阶。相关列仍可剔除，`local_orders` 与 `rom_dimension` 各自记录。自适应模式完成本点矩计算再判断是否追加展开点，`--mgawe-points` 仍是点数上限。WCAWE 尝试构造设定维数，近奇异 U 或数值相关可使实际维数降低，并记录击穿位置和原因。回代失败、递推验证失败或无可用基时仍报错。 [MGAWE 局部递推](../../src/sweep/mgawe/MgaweMoments.cpp) · [WCAWE 停止条件](../../src/sweep/wcawe/PolynomialWcaweRecurrence.cpp) · [旧版失败记录](../../tmp/hard-order-1795525766482/red/true-residual-acceptance-smoke.json) · [整改后记录](../../tmp/rg-1795577522214/residual-smoke/true-residual-acceptance-smoke.json) |
| 真实残差 | `--report-true-residual <容差>` 用最终重构场报告真实无损算子残差，超差仍正常发布并在 `diagnostics.json` 记录 `unmet` 和频点。旧 `--require-true-residual` 是兼容别名。该报告阈值不触发提前停阶、加阶或重选点。工程 MGAWE 的自适应选点另有残差准则。超差发布用例核验了输出与无报告选项的同配置 CSV 哈希一致。 [MGAWE 报告](../../src/sweep/mgawe/MgaweSweep.cpp) · [WCAWE 报告](../../src/sweep/wcawe/WcaweSweep.cpp) · [CLI 烟测](../../tmp/rg-1795577522214/residual-smoke/true-residual-acceptance-smoke.json) |
| ALPS | look-ahead 接受新候选时，在模型可用和极点分解前逐列核对整个 $T=W^TGV$，包括三对角线外元素。归一化差超过 `1e-8` 或出现非有限值即终止构建。循环置换与非相邻投影反例覆盖分离和成对算子入口。普通五点 ALPS 回归成功，且无 look-ahead、47 个 RHS 和 25 次回代调用，与该用例修复前一致。块递推及其高阶矩匹配另行验证。 [投影检查](../../src/sweep/alps/LanczosPadeModel.cpp) · [单测](../../tests/fastsweep/Lanczos.cpp) · [普通路径回归](../../tmp/ag-1795576734133/ordinary-alps.json) |

AWE 审查区分了先投影端口矩的默认 Padé 与按自由度建模的逐场 Padé。GAWE 使用单展开点的工程 Galerkin 路径，在线使用实际端口频率律。ALPS 保留现有端口 P1 线性化和标量 Lanczos–Padé 模型。上述路径纳入实现审查和小波导功能验证。 [AWE 路径](../../src/sweep/awe/AweSweep.cpp) · [GAWE 路径](../../src/sweep/gawe/GaweSweep.cpp) · [ALPS 端口线性化](../../src/sweep/alps/AlpsPade.cpp) · [项目审查覆盖](2026-11-24-bpfem-project-audit.md#模块覆盖)

## 项目稳定性整改与回归

| 模块 | 改动与已覆盖的运行条件 |
| --- | --- |
| 端口面和激励 | 解析直接面编号及 sheet 后检查最终 NGMesh 面是否重复。输出 S11/S21 要求第一物理端口有有限正功率和有限相位，其他物理端口无正功率激励。小波导的重复面、缺激励、零功率、仅后端口入射和多个物理端口入射五种输入均受控失败。波导和 Pillbox 的单／双模装配烟测通过，共覆盖 28 个频率位置上的边界装配、功率与残差检查。 [端口解析](../../src/io/PortFaceResolver.cpp) · [激励校验](../../src/post/ResultExtractor.cpp) · [整改记录](2026-11-24-p1-run-correctness.md) · [装配烟测](../../tmp/p1v-mwun1swq/f-port/port-assembly-smoke.json) |
| CLI 输入 | 整数与实数参数验证整个输入，拒绝多余后缀及非有限值。回归覆盖 `--max-sweep-points 2junk`、`--basis-order 0.5`、`--tolerance 1e-10Hz`，均返回非零并点明错误参数。 [CLI 解析](../../src/app/CommandLine.cpp) · [CLI 烟测](../../tmp/rg-1795577522214/residual-smoke/true-residual-acceptance-smoke.json) |
| APM 与材料 | APM 将同一端口平面上的反向三角形法向对齐后累计，混合绕序波导五点烟测通过。无损仿射装配对非零电导率统一标记为不适用，正、负电导率都由单测验证，快扫入口按现有无损限制拒绝。 [APM 法向](../../src/apm/AnalyticPortBuilder.cpp) · [APM 回归](../../tmp/p2apm/apm-green-final.log) · [材料装配](../../src/fem/FEMAssembler.cpp) · [材料单测](../../tests/io_parser_tests.cpp) |
| ILU(0) 与稀疏后端 | ILU(0) 检查输入向量长度，正常向量和原地调用通过，错误长度受控拒绝。早期小波导后端矩阵包含 PARDISO、ZMUMPS、GMRES、BiCGSTAB 及预条件配置。40 个配置中 21 个成功、19 个受控失败。OOC、BLR 与 Schwarz 的证据限于代表夹具功能。 [ILU(0)](../../src/linalg/PreconIlu0.cpp) · [ILU(0) 单测](../../tests/sparse_solver_tests.cpp) · [后端回归](../../tmp/linalg-mwun1swq/cases-vhb1aj/summary.json) |
| AEDT `Radiation` | 工程导入时明确拒绝该边界，诊断给出类型、名称或记录标签，以及可读的 AEDT ID。面记录和对象记录分别经 WCAWE、Direct 验证，四项均在读网格前退出 `1` 且无成功发布。有效边界的控制用例通过。辐射边界的物理装配延期。 [导入检查](../../src/io/AEDTParser.cpp) · [整改前记录](../../tmp/rg-1795577522214/red.json) · [整改后记录](../../tmp/rg-1795577522214/green.json) |
| 结果身份与发布 | schema 3 在 `run.json` 记录实际写出的 S 参数 CSV 字节 SHA-256，并保留 AEDT、网格、源码和可执行文件的身份。比较和归档校验被读取的 CSV，替换文件或缺失 schema 3 指纹会被拒绝。显式历史兼容仅服务旧 schema 的比较。四个入口共 32 项身份回归，10 项允许、22 项受控拒绝。并发同名运行各自发布。 [指纹写出](../../src/core/RunReport.cpp) · [身份回归](../../tmp/p1v-mwun1swq/f-output/status.json) · [项目审查](2026-11-24-bpfem-project-audit.md) |

11 月 24 日审查版本的 Windows `native Debug`、`native Release`、`mkl Release`、`mkl-mumps Release` 各通过 3 项 CTest，共 12 项。11 月 25 日加入展开点、阶数及残差策略、ALPS 投影保护和 Radiation 导入检查后，最新 Windows `native Release` 与 `mkl Release` 各通过 `fastsweep_tests`、`io_parser_tests` 和 `sparse_solver_tests`，共 6 项，另有 26 项 CLI 烟测通过。最新 CLI 烟测与下文两次 WCAWE 运行使用的可执行文件 SHA-256 一致。 [11 月 24 日构建记录](2026-11-24-bpfem-project-audit.md#复验入口与记录) · [11 月 25 日构建日志](../../tmp/rg-1795577522214/release-build.log) · [11 月 25 日 CLI 烟测](../../tmp/rg-1795577522214/residual-smoke/true-residual-acceptance-smoke.json)

## WCAWE 与 HFSS Fast Sweep 正式结果

两档均用零阶棱元、数值波端口和单线程 PARDISO，唯一展开点为 95 GHz。HFSS 参考来自 2020.1.0 的原生四端口 Touchstone，沿用导出时的端口归一化。导出头与求解记录分别确认 `HFSSDesign1 / Setup2 : Sweep` 和 `HFSSDesign1 / RefinedB : Sweep`，两条皆为 Fast Sweep。每档 NGMesh 的 SHA-256 与相应 HFSS 网格导出记录一致。比较在 90–100 GHz、0.1 GHz 间隔的完整网格上完成，合计 202 个配对频点，无插值。Setup2 的历史幅值 CSV 与原生 Touchstone 的频率、S11 和 S21 幅值逐项相同。 [Setup2 求解记录](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/reference-setup2/setup2.profile) · [RefinedB 求解记录](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/reference-refinedb/refinedb.log) · [比较方法与身份](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/comparison_summary.json)

逐点相对幅值偏差为 $100\lvert\lvert S_\mathrm{WCAWE}\rvert-\lvert S_\mathrm{HFSS}\rvert\rvert/\lvert S_\mathrm{HFSS}\rvert$，全带相对 L2 为幅值差向量的二范数除以 HFSS 幅值向量的二范数，再转为百分数。参考幅值在全部采样点均非零。 [逐点数据](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/comparison_points.csv) · [幅值叠图](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/s_parameter_magnitudes.pdf) · [逐点相对偏差图](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/s_parameter_relative_deviation.pdf)

| 档位 | 通道 | 全带相对 L2 | 最大相对偏差及频率 | 该点绝对幅值差 | 全带最大绝对幅值差及频率 |
| --- | --- | ---: | --- | ---: | --- |
| Setup2 | S11 | 0.747% | 28.96%，90.2 GHz | 0.002414 | 0.004978，99.8 GHz |
| Setup2 | S21 | 1.054% | 5.29%，100.0 GHz | 0.0002025 | 0.0002088，90.0 GHz |
| RefinedB | S11 | 0.881% | 33.35%，90.2 GHz | 0.005526 | 0.005569，90.1 GHz |
| RefinedB | S21 | 0.269% | 1.16%，90.3 GHz | 0.00006663 | 0.00006663，90.3 GHz |

两档 S11 的最大相对偏差都发生于 90.2 GHz，该点 HFSS 参考幅值分别约为 0.00834 和 0.01657。局部相对偏差须结合该点绝对幅值差判断。原始相位随逐点表保留，Setup2 的 S21 原始序列呈接近 180° 的整体相位差，端口模符号和参考相位尚未完成独立对齐。因此这些统计衡量幅值吻合程度。两档网格和 WCAWE 阶数同时变化，结果应逐档解读。两档 HFSS 记录均注明自适应阶段未收敛，其中 RefinedB 末次 Max ΔS 为 0.07956，设置目标为 0.01。 [Setup2 自适应记录](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/reference-setup2/setup2.profile#L87) · [RefinedB 自适应记录](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/reference-refinedb/refinedb.log#L54) · [逐点数据及统计](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/comparison_summary.json) · [正式算例报告](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/WCAWE-HFSS-Fast-Sweep.md)

| 档位 | 有效四面体 | WCAWE 请求阶数／实际维数 | WCAWE 数值分解／RHS 回代 | 离线构基 | 在线 101 点 | WCAWE 全流程 | HFSS Fast Sweep 阶段 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Setup2 | 290,856 | 12／12 | 1／12 | 29.143 s | 0.0169 s | 33.564 s | 57 s |
| RefinedB | 406,035 | 16／16 | 1／16 | 50.680 s | 0.0111 s | 56.382 s | 77 s |

WCAWE 全流程从已有网格出发，包含工程读入和结果导出。HFSS 使用 4 核，表中只取归档的频率扫频阶段。线程资源和计时范围不同，本报告按各自阶段记录耗时。 [Setup2 WCAWE 运行记录](../validation/historical-evidence.md#setup2-wcawe-20261125) · [RefinedB WCAWE 运行记录](../validation/historical-evidence.md#refinedb-wcawe-20261125)

整理本报告时，运行归档的 `replay.py` 复算了 202 个配对频点，逐点 CSV 字节及汇总 JSON 与归档一致。按三个清单逐项复核了比较目录 19 个文件、Setup2 与 RefinedB 两个运行目录各 7 个文件的 SHA-256。原始 Touchstone、工程、网格、输出及可执行文件的对应指纹可在汇总 JSON 和运行记录中追溯。 [复算脚本](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/replay.py) · [比较清单](../../../../benchmark/comparisons/2026-11-25-wcawe-hfss-fast-sweep/SHA256SUMS.txt) · [Setup2 清单](../../../../benchmark/IOStructure/results/2026-11-25-wcawe-hfss-fast-sweep/SHA256SUMS.txt) · [RefinedB 清单](../../../../benchmark/IOStructure_406035/results/2026-11-25-wcawe-hfss-fast-sweep/SHA256SUMS.txt)

## 未覆盖与后续

- 优先扩展 WCAWE 验证。在相同网格、后端与频点下做阶数收敛和近截止压力测试，同时检查真实残差、U 对角和实际基维数。跨截止仍需按传播支分段。待端口参考面、模符号和归一化对齐后，再评估复数相位。 [WCAWE 实现规范](../optimization/awe-family/wcawe-implementation-skill.md) · [验证口径](../optimization/awe-family/validation.md)
- 原生 TFE 与广义 S 矩阵单列。现有 `--port-method tfe` 路径用数值波端口模装配多模算子，已做的烟测覆盖这一实现。模态自由度替换、倏逝支路、多激励和广义散射矩阵仍需各自的公式与基准。 [TFE 实施记录](../optimization/transfinite-element/tfe-plan.md)
- ALPS 后续处理完整块 look-ahead、矩匹配和奇点策略。Radiation 的物理边界装配、APM 对剪切端口的识别及有损快扫另做验证。 [ALPS 方案](../optimization/alps-sweep/README.md) · [项目边界记录](2026-11-24-bpfem-project-audit.md#需决策的范围)
- 已核验范围为列出的调用路径、夹具和 Windows MSVC 构建。原文算例的全面复现、Linux／macOS 运行验证和大型模型上的 OOC、BLR、Schwarz 性能仍无本批验证。 [构建与测试入口](../testing/README.md) · [审查覆盖表](2026-11-24-bpfem-project-audit.md#模块覆盖)

## 2026-11-25 同批附件

[报告 PDF](2026-11-25-wcawe-project-summary/WCAWE-project-summary.pdf) · [幅值图](2026-11-25-wcawe-project-summary/figures/s_parameter_magnitudes.pdf) · [逐点相对偏差图](2026-11-25-wcawe-project-summary/figures/s_parameter_relative_deviation.pdf) · [LaTeX 源稿](2026-11-25-wcawe-project-summary/report.tex) · [源稿与两幅图的压缩包](2026-11-25-wcawe-project-summary/WCAWE-project-summary-LaTeX.zip)
