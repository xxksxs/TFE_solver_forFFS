# 项目目录与科研资产清单

> **2026-12-20 整理前快照**。下文统计来自 `main` 的 `14e8a4ec` 及当时未提交的工作树。部分文件随后已归档，表内件数、容量和原路径仅描述冻结时的状态。本机查现有算例与实验，请打开 `TFE-Direct/项目管理/项目总览.html`，查原件请按[历史证据索引](historical-evidence.md)核对版本和完整摘要。复核整合批次另见[证据位置](../engineering/README.md#证据位置)。

这份清单用于选取可比输入、找回原证据和评估整理风险。目录均相对项目总根 `TFE-FEM-solver/`，下文用 `T/` 表示 `TFE-Direct/`，用 `R/` 表示实际仓库 `TFE-Direct/bp_filter/`。算例库 `benchmark/`、旧样例 `example/` 和 `T/` 是三个平级目录。仅克隆仓库无法取得外部算例。

## 快速选择

| 任务 | 首选入口 | 需要同时携带的证据 |
|---|---|---|
| 最小导入与波导验证 | `R/tests/fixtures/rectangular-waveguide/` | `waveguide.aedt`、`waveguide.ngmesh`，216 个有效单元，9–10 GHz，5 点。原夹具声明两模。单模派生工程需单列输入身份 |
| 工程级双端口 | 下文 VF 档的 WG、Pillbox 或 WR22 | 同一行的工程、网格、配对清单、模态参考。三者的 HFSS 参考均为插值扫频 |
| 四端口 Fast Sweep | `benchmark/IOStructure/project/` 或 `benchmark/IOStructure_406035/project/` | 选对应的 Setup2 或 RefinedB 配对清单和 Modal RI 参考 |
| 双端口 Fast Sweep 与规模验证 | `T/exp7Fast19/`、`T/exp7Fast500k/` | 对应档位的 `inputs/`、快扫 `FastBand.s2p`、Profile、运行日志。若复核三轮历史计时，按批次另取 `T/exp7Selected36/` |
| 降阶误差 | 相同网格、基阶、端口、频率和校准条件下的 Direct 复数矩阵 | 区分同网格全阶误差、跨软件幅值差、不同网格间变化。完整矩阵逐列核验，不用互易性补列 |

## 统计范围与证据强度

统计取 2026-12-20 本地整合基线，分支 `main`、基准提交 `14e8a4ec4b0d07477659760f98dc491ce0c8c85b`，含冻结时尚未提交的工作树。按文件逻辑长度汇总，MB 和 GB 分别除以 10⁶ 和 10⁹，四舍五入至三位。包含隐藏文件及版本库元数据，排除新增整合工作目录 `T/integrate20/`，无重解析点跟随。空目录、磁盘分配量和后续增量不在统计内。

| 范围 | 文件数 | GB | 用途 |
|---|---:|---:|---|
| `benchmark/` | 817 | 1.799 | 五组工程与跨批比较档 |
| `example/` | 1,333 | 3.994 | 旧工程、旧代码、构建和旧运行 |
| `T/` | 106,694 | 73.482 | 当前仓库、实验、工程及论文资料 |
| 合计 | 108,844 | 79.275 | 79,275,215,390 字节。下表均为子集 |

- `T/integrate20/inventory/` 中的 `files.csv`、`groups.csv`、`categories.csv` 三表数量与字节数逐组相符，`errors.csv` 无错误行。`inputs.json` 为原始工程字段、网格散列及分体计数。分类按路径和扩展名有先后顺序，个别目录含多类资产。清单的目录口径优先于分类名。
- 冻结包 `T/integrate20/base/source.zip` 按 `snapshot.json` 收录 450 件。核对目录索引，仅一份 Python 缓存位于下表正式目录和根输入范围而未进入该包。包内还可能有辅助文件，450 不能当作 C++ 文件数。
- 分项复核见 `T/integrate20/assets/` 的 `snapshot.json`、`children.csv`、`pairs.csv`、`touchstone.csv`、`archive-summary.json`、`run-bindings.csv`。对 31 组输入记录检查文件与网格表头，其中 23 组有配对清单且工程、网格摘要匹配。记录包含同一输入在不同批次的复用。优先采用冻结索引中的大网格摘要，缺少摘要的备选网格才按需流式核对。
- 抽核历史 schema 4 完整矩阵共 84 份，29,520 个复数条目。涵盖 11 月 26 日 Modal 4 份、11 月 30 日 VF 4 份、`bench17/triple` 13 份、`exp7Native` 45 份、`expAlpsMedian3` 18 份。核对配对及已声明输出摘要、算法与关键计时/求解计数、端口数与面号唯一性、全部通道有限性和第一列 S11/S21。参考频率逐点差小于 0.01 Hz 是这份清单的抽查口径。正式比较使用比较脚本自身的频率检查。历史文件完整性不能证明物理收敛，亦不能替代当前构建重跑。

## 仓库内的保留边界

`R/` 合计 91,230 件，52.344 GB。下表按冻结时物理位置归类。

| `R/` 下位置 | 文件数 | MB | 保留理由与建议 |
|---|---:|---:|---|
| `src/`、`include/`、`cmake/`、`tests/`、`scripts/`、`docs/`、`CMakeLists.txt`、`README.md`、`.gitignore`、`.gitattributes` | 446 | 5.173 | 正式维护区。包括工程夹具、推导、历史变更和少量附带缓存。保留未提交开发成果，按文件审查 |
| 根目录两份 AEDT、`current.ngmesh`、两份 `*_S_parameters.csv` | 5 | 31.430 | 原始输入或参考。唯一的根网格与 IOStructure 配套。波导带通另取 `benchmark/wg_bp_filter/project/current.ngmesh` |
| `tmp/` | 88,978 | 51,218.011 | 混合研究工作区，含唯一日志、历史源码和构建。排除在常规 Git 暂存范围外，逐批归档 |
| `build/` | 297 | 198.866 | 构建树中混有 `benchmark_baseline/`、`baselines/`、`awe_order12_probe/`、`alps_*` 计时文件和用途未核实的预览。先保留，另开目录构建 |
| `build_pardiso/` | 268 | 832.547 | 旧配置、库、编译和测试产物。保留工具链及运行库版本证据。需确认可重建后再讨论整理 |
| `result/result_WCAWE/` | 8 | 37.864 | 旧 IOStructure 单列 Q12 输出，schema 1 未绑定输入、输出摘要。留作历史对照和旧制图依赖 |
| `.git/`、`.vs/`、`.vscode/` | 1,228 | 20.589 | 区分版本历史和本机编辑器状态。禁止当作算例或可散发运行包 |

### 历史工作区与重复件

`R/tmp/` 的 94 个顶层条目中可见 4,691 个 `run.json` 和 1,404 个 AEDT、NGMesh、S2P 或 S4P 文件，含不同实验的副本。下列为重点子集。

| 相对 `R/tmp/` | GB | 可追溯内容和建议 |
|---|---:|---|
| `review-1213/` | 8.581 | P1 复现、跨方法复核、旧后端与诊断脚本，保留失败和修复前后批次 |
| `alps17/` | 6.913 | Block ALPS 历史源码、工具及 `T/bench17/` 的生成/复核依赖，成对保留 |
| `perf16/`、`perf17/`、`sparse17/` | 4.328、2.665、1.353 | 不同版本性能、稀疏分解与峰值证据，保留配置、二进制身份和原始记录 |
| `arch16/`、`mgawe_wcawe_audit/` | 3.549、3.419 | 重构交叉验证与矩递推对照，保留历史输入、版本、诊断和复测 |
| `p1v-mwun1swq/`、`full-project-audit-72318cb-mwum34gv/` | 2.676、1.330 | 审查与构建混存，不凭名字判定可删除 |
| `hfss-modal-probe-20261127/`、`ios-hfss-port-review-2026-11-25/` | 1.677、1.045 | 模态参考提取、端口约定及原始证据。核对依赖后再考虑压缩缓存 |
| `wg-4198-diagnosis-20261130/`、`ios-406035-rerun-20261127/` | 1.178、0.428 | 波导带边核验与 RefinedB 历史对照，保留与上层图表相连的原始列及脚本 |

`tmp/` 内按原索引归入构建与缓存的部分约 9.845 GB。另有约 29.387 GB 的 DLL 被归为历史临时文件，4.308 GB 为 VTU。目录里还含随机后缀试验、预览和来源未清的文件。需先核实调用方、授权、版本和恢复方法，再判断单个文件的可再生性。

`inventory/duplicates.csv` 仅对指定工程、参考、论文、图件及算例类中同大小的非空候选做 SHA-256 分组。291 组共 1,893 件，合计 2.516 GB。每组留一份的算术差为 1.867 GB，其中按首件后缀归入 DLL 的差约 1.396 GB。未覆盖所有构建物、缓存和 AEDT 结果库。原生程序查找库、工程相对路径和独立存档都可能依赖本地副本，不能把差值视作可回收容量。明细见 `T/integrate20/assets/duplicate-groups.csv`。

## 算例库与工程配对

下表以 `benchmark/` 为起点。有效四面体扣除背景和明确不参与内部求解的 PEC 体。频率用 GHz。工程字段从字节中提取，原文件未重写。仅按第一处 `BasisOrder`、`RangeStart` 或旧工作簿标题选择设置会混用多个设计或扫频。

| 子目录 | 件数 | MB | 原工程与网格 | 物理与输出口径 |
|---|---:|---:|---|---|
| `IOStructure/` | 212 | 346.486 | `project/IOStructure.aedt`，`project/current.ngmesh`。有效 290,856，背景 50,626 | Setup2，0 阶，95 自适应，90–100 共 101 点。四端口，原始 Fast |
| `IOStructure_406035/` | 311 | 1,404.530 | 同名两文件，独立版本。有效 406,035，背景 59,641 | RefinedB，同频点与阶次。结果库含多档网格，按 `results/mesh-evidence.json` 的 `DV414_S978_V0.cmesh` 与摘要选档。内部 `mesh_name` 仍为 `defn_Setup2` |
| `wg_bp_filter/` | 34 | 7.618 | `project/wg_bp_filter.aedt`、`project/current.ngmesh`。有效 45,208，背景 24,398 | Setup1，0 阶，41.5 自适应，40–43 共 101 点，Discrete。真空体，端口 ID 6/7 关联面 9/11 |
| `pillbox_window/` | 27 | 1.951 | `project/Project4.aedt`、`project/current.ngmesh`。有效 8,092，背景 3,108 | Setup1，1 阶，5.712 自适应，原 1–10 对数插值。体 6/49 为真空，40 为氧化铝，εr=9.4、损耗角正切 0。显式 Perfect E，端口 ID 2/3 对应面 53/12 |
| `wr22_5pole/` | 27 | 9.875 | `project/WR22_5pole_filter.aedt`、`project/current.ngmesh`。有效 26,931，背景 17,955 | Setup_KaBand，1 阶，38.5 自适应，31–46 共 101 点，Discrete。真空通道和 5 根 `SolveInside=false` PEC 调谐杆。端口 ID 0/1 关联面 236/458 |
| `comparisons/` | 205 | 28.141 | 4 个历史批次，提供输入身份、脚本、曲线和统计 | 逐批选参考，见后表 |
| `README.md` | 1 | 0.006 | 历史导航 | 与同批运行记录、清单交叉核对 |

上述五组主工程均为 Driven Modal，每个波端口声明一个模式、无去嵌。源条目中首端口为 1 W、0°，其余为 0 W。完整矩阵逐列施加独立 1 W、0° 入射。IOStructure 的真空体为 6，端口 ID 0/1/2/3 依次指向片体 1058/1080/1069/1091，在两档数值单模运行中映射至面 30/9/163/166，使用有向积分线。S31 与 S21 为不同通道。WG、Pillbox 的配对清单含有向积分线。WR22 的 `UseIntLine=false`，归档标记为 `solver_native`，跨软件相位不能直接作已校准结论。AEDT 特性阻抗字段在 IO 为 Zpv、其余为 Zpi。应以具体导出和运行记录核对参考阻抗、极性和参考面，不能从材料库出现铜或任意终端字段推断实际有源体和 50 Ω 归一化。

### 对照档应如何取数

下列 `M/` 指 `benchmark/comparisons/2026-11-26-ios-hfss-parity-modal/`，`V/` 指 `benchmark/comparisons/2026-11-30-vf-hfss-adaptive/`。优先使用下表未经固定阻抗重归一化的 Modal RI 数值。摘要前 10 位仅用于识别，配对须比较完整 SHA-256。

| 算例 | 输入工程与网格 | `--input-pairing` | 原生模态数据来源 | 有效单元、阶次、工程/网格摘要前缀 |
|---|---|---|---|---|
| Setup2 | `benchmark/IOStructure/project/` 下两文件 | `M/pairing/setup2-input-pairing.txt` | `M/reference/setup2-hfss-modal-ri.s4p` | 290,856，0，`cff54f7519` / `1b129717da` |
| RefinedB | `benchmark/IOStructure_406035/project/` 下两文件 | `M/pairing/refinedb-input-pairing.txt` | `M/reference/refinedb-hfss-modal-ri.s4p` | 406,035，0，`1f59433414` / `13f3850106` |
| WG | `V/wg/hfss/wg_bp_filter.aedt` 和同目录 `current.ngmesh` | `V/wg/vf/pairing.txt` | `V/wg/hfss/VFInterp-modal.s2p` | 48,710，0，`6e65f72cf6` / `2d5bc8e179` |
| Pillbox | `V/pillbox/hfss/Project4.aedt` 和同目录 `current.ngmesh` | `V/pillbox/vf/pairing.txt` | `V/pillbox/hfss/VFWindow-modal.s2p` | 15,947，1，`6b9da08a7a` / `6f5ed115c5` |
| WR22 | `V/wr22/hfss/WR22_5pole_filter.aedt`、`V/wr22/vf-pec/hfss-mesh-active.ngmesh` | `V/wr22/vf-pec/pairing.txt` | `V/wr22/hfss/VFInterp-modal.s2p` | 26,931，1，`c80aa32efe` / `a819e88c38` |

这五行均有 101 个输出点。IO 用 4×4，其余用 2×2。`M/reference/modal_reference_summary.json` 记录 HFSS 保存解经 ReportSetup 提取并封装为 RI 的来源。`V/archive_paths.json` 保存四组 VF 的相对路径映射。记录的命令含旧机路径，不能原样迁移。外部幅值对照始终保留参考类型和收敛状态。

- **IO**。`2026-11-25-wcawe-hfss-fast-sweep/` 的旧 S4P 含 Terminal 标签，`2026-11-26-ios-four-port-fast-sweep/` 是早期全矩阵批次。需复核模态口径时选 `M/`。Setup2 的提取工程来自扩展了设置的 tier-a，整文件与求解器工程摘要不同，归档对 GeometryCore、BoundarySetup、Setup2 做了段级核对。RefinedB 工程摘要一致。历史末次 ΔS 分别为 0.163829 和 0.0795597，均高于 0.01。可比较与保存解的偏差，不能宣称 HFSS 已达到目标。
- **IO 加密与 Direct**。`IOStructure/mesh-refinement/tier-a`、`tier-b`、`tier-c` 分别为 345,998、406,035、430,379 个有效单元，tier-b 的输入与独立 RefinedB 档同摘要。三档 `results/hfss-fast-direct.s4p` 为 Terminal 标记。`results/2026-11-20-mgawe-wcawe-audit/` 的 Direct 仅含 S11/S21，默认网格覆盖 101 点，RefinedB 仅覆盖 90、90.2、95、100 四个唯一频点。90.2 采用 `refined_endpoint_verified/` 字节保护复跑，保留另一份曾重编码的工程副本用于追溯。任何一档都不能据此声称有 101 点全矩阵 Direct。
- **WG**。原 `results/hfss_s_parameters.csv` 为 101 点双通道幅值。原 45,208 与 `V/` 的 48,710 不同。`V/` 对照是额外插值扫频，归档标明末次 ΔS=0.21638，高于 0.02。`results/2026-11-30-vf-hfss-adaptive-direct-spot/` 配 `V/wg/spot-4198/`，仅 41.95、41.98、42.01 三点。
- **Pillbox**。原 `results/hfss_s_parameters.csv` 和 `hfss_last_adaptive.s2p` 仅 5.712 一点。`hfss_benchmark_101.s2p` 为 5.6–6.0 的 Terminal 导出，不能替代 `V/` 内的 VFWindow 参考。旧全带尝试在 1 GHz 缺少传播模功率归一化，见 `V/pillbox/vf-full/console.log`。历史全带插值也有未收敛记录。可复核的窄带为 5.6–6.0，不能外推为 1–10 全带有效。
- **WR22**。原 `project/hfss_export.ngmesh` 有 45,105 个单元，含 219 个调谐杆内单元。原 `project/current.ngmesh` 第 23 行仍写 45,105，实际体单元记录及按体合计为 44,886。与 `V/` 内的 44,886 网格按行比较，除计数外还见表面三角记录、面及包围盒差异。相同单元数不能证明输入相同，不能仅改表头拼接。原 `results/hfss_discrete_direct.s2p` 的选项为 `MA R 50`，标记 Terminal。`V/` 采用 31–46 的 VFInterp 插值，末次 ΔS=0.047917，高于 0.02。保留 `V/wr22/vf/console.log` 中因有源网格含 PEC 被拒的尝试，以及 `vf-pec/` 对应的计算网格。

### 示例与外层工程

| 路径 | 文件数 | MB | 处理建议 |
|---|---:|---:|---|
| `example/bp_filter/` | 1,169 | 3,926.814 | 历史工程快照。`wg_bp_filter.aedt`、`current.ngmesh` 和 `S Parameter Plot 1.csv` 与原 WG 基准相应三文件字节一致。保留旧源码、推导、取向试验和 TFE 结果。三个构建树约 3,854 MB，核对可重建性及授权后再处理 |
| `example/wg_bp_filter.aedt` 及同名 `.aedtresults/` | 164 | 67.556 | 外层 AEDT 摘要 `b7321ec06d`，1 阶。`HFSSDesign1.results/DV4443_S52_V4511.cmesh/current.ngmesh` 与 0 阶旧样例同摘要，工程设置不同 |
| `T/wg_bp_filter.aedt` 及同名 `.aedtresults/` | 164 | 67.556 | AEDT 与 `example/` 外层工程相同，保留原生目录关联。没有逐件证明两套结果库相同 |
| `T/IOStructure.aedt` 及同名 `.aedtresults/` | 76 | 280.985 | AEDT 与默认 IO 一致，保留原始设计、解索引和网格来源。多设置工程需按设置定位匹配网格 |

`R/IOStructure_S_parameters.csv` 与默认 IO 基准摘要一致。`R/wg_bp_filter_S_parameters.csv` 与原 WG 的表头和 101 行字段一致，但字节摘要不同。用于复算或归档时标识实际读取的文件，不能把内容相同当成摘要验证通过。

## 外层实验、论文及脚本

`T/` 下 14 个 `exp*` 共 12,432 件、19.314 GB。下表区分历史记录、可定位的复验材料、工具和待确认用途。可定位表示能追踪输入和输出，依赖库、授权和运行环境仍须按当前机器确认。

| `T/` 下路径 | 文件数 | MB | 证据、保留理由与复用边界 |
|---|---:|---:|---|
| `exp46/` | 1,095 | 2,068.250 | Stop、Ridge 原始工程、筛选过程与 HFSS 离散数据。`Full_inputs/` 和 `Full.s2p` 对应正式网格。旧三算法仅第一列，保留早期试算与加密采样 |
| `exp46-modal/` | 181 | 282.746 | `paired/` 和 `final/` 的 Direct、MGAWE 及保留模态数诊断。独立于原章计时 |
| `exp46-revision/` | 1,285 | 1,136.184 | `verification.json`、`rep1/` 至 `rep3/`、消融及拒绝表。按程序摘要辨别新旧路径 |
| `exp7Iris/` | 771 | 407.822 | `TwinIris.aedt`、同名结果库、`Band_inputs/`、`Band.s2p`、`config.json`。历史离散解与单列验证 |
| `exp7Fast19/` | 771 | 1,018.532 | 三例原级网格，`results/hfss_audit.csv` 与 `results/comparison.csv`。区分单进程矩阵和两次单列实算，均仅一轮 |
| `exp7Fast500k/` | 918 | 4,168.332 | 加密后的三例原始网格、Fast、过程采样和旧双入射。`results/mesh.csv` 及 `failures.csv` 一并保留。12 组中 11 组有完整结果，Stop 的两次 MUMPS 入射失败 |
| `exp7StopRefine/` | 645 | 648.166 | `diagnostic/` 复现与 `refined/` 的隔离校正。保留 `rhs.csv`、源码差异与基线。不得回填原失败运行 |
| `exp7TraceMemory/` | 2,437 | 6,382.987 | `results/grids.csv`、`stages.csv`、`memory.csv`、`residual.csv` 联合定位网格、阶段及原系统精度。保留 I40 反例和单列筛选。压缩包未含 NGMesh |
| `exp7FemPair/` | 3 | 0.013 | `inventory.csv`、`fem.py`、`validate.py` 为准备材料。此目录本身没有完整配对运行 |
| `exp7Selected36/` | 1,034 | 1,827.928 | `results/verification.json`、`runs_new.csv` 和 `hfss.csv` 区分 36 组当批和旧 WCAWE 来源。自研两进程各求一列，HFSS 三轮独立快扫 |
| `exp7Native/` | 1,474 | 726.698 | `series/` 含 45 份三轮单进程完整矩阵，`results/verified.json` 和 `manifest.csv` 给出证据。`tools/run_native_matrix.py` 是 `native-matrix-data.zip` 内路径，仓库入口为 `R/scripts/run_native_matrix.py` |
| `expAlpsAdaptive/` | 1,412 | 594.597 | `delivery.json`、`src/`、`verification/` 记录两项自适应实现、隔离版本和测试来源。保留与工作树的差异，不能用旧可执行文件验证新改动 |
| `expAlpsMedian3/` | 249 | 48.707 | 18 份 ALPS 固定/自适应配对运行，`results/paired.csv` 与 `series/` 原始记录。Ridge 保留完整基的状态须如实报告。其余方法来自历史批次 |
| `expIO19/` | 157 | 2.669 | RefinedB 4×4 后端对照。`historical/` 与 `latest/` 分开，检查 `inputs/`、`pair_savings.csv`、`replicate_checks.csv`，避免跨版本拼接 |
| `mesh100k/` | 516 | 757.798 | `meshes.json` 记录 WG、WR22、Pillbox 三个候选及源文件。连同尝试档和日志保存 |
| `bench17/` | 1,794 | 453.658 | 首轮 Block ALPS、三点 Direct、`modal-fixed/`、`triple/` 分批保留。五例索引与重试见下文 |
| `论文/` | 280 | 251.273 | 包含 24 份 DOCX、21 份 PDF、21 个 OPJU、75 份 CSV，另有工程、网格和源包。保留版本与图表来源，限制访问，不随代码发布 |
| `tmp_wcawe_ppt/` | 201 | 12.854 | 公式、文档和演示渲染的混合目录。输出和脚本可能含唯一中间证据，使用者与可再生性待确认 |
| `.vscode/` | 1 | 0.001 | 本机配置，保留原位。连同仓库编辑器文件及演示目录的 194 件，覆盖原索引 196 件未分类项 |

### 三例网格、参考与运行轮次

表中小档输入目录为 `T/exp7Fast19/<案例>/inputs/`，大档为 `T/exp7Fast500k/<案例>/inputs/`。每组使用最低阶棱元、真空体、PEC 外壁、每端一主模，配对清单含有向积分线。历史原生矩阵通道 1、2 对应面 8、7。单进程完整矩阵采用 `input1.aedt`、`pair1.txt`、`current.ngmesh`。旧逐列程序第二次另用 `input2.aedt` 和 `pair2.txt` 并按物理端口还原顺序。

| 案例 | 频带 GHz / 点数 | 原级有效单元、网格 SHA-256 前缀 | 大档有效单元、网格 SHA-256 前缀 | 中间级有效单元 |
|---|---|---|---|---|
| Stop | 9.35–9.65 / 61 | S11 · 111,814 · `2e71a19ec2` | S50 · 500,030 · `d9d592b54b` | S25 · 245,813 |
| Ridge | 9–11 / 21 | R33 · 334,681 · `cb17b330f3` | R50 · 506,870 · `4292a3017f` | R42 · 422,390 |
| TwinIris | 9–11.6 / 53 | I05 · 46,469 · `bce8f1b6ec` | I52 · 521,797 · `7626508e1b` | I10 · 98,977，I20 · 204,280，I30 · 304,288，I40 · 394,791 |

- S11 在网格表中是 Stop 档位。在通道表中是端口 1 的反射。大档 TwinIris 在整合索引 `inputs.json` 中记为 `I50`，`exp7TraceMemory/results/grids.csv` 记为 `I52`，以 521,797 和完整摘要定位。
- 两档分别取 `<案例>/r1/FastBand.s2p` 与 `<案例>/fast/FastBand.s2p`。后者与同批的 `inputs/HFSS_Fast.s2p` 字节相同。小档 `inputs/Discrete.s2p` 为同频点离散参考，不能换作大网格参考。三轮小档 HFSS 原始数据在 `T/exp7Selected36/<案例>/r1` 至 `r3` 的 `FastBand.s2p`、`measurement.json` 与 `profile.txt`。单个自适应点收敛不能推断整带网格收敛。
- `bench17/triple/results/reference-index.csv` 为另一组五例配对。Stop、Ridge 取 `exp46/<案例>/Full_inputs/`，Fast 参考在 `bench17/hfss/triple1/<案例>/reference.s2p`，输出均为 **101 点**。IO 用前述 RefinedB 档。五例共 17 次尝试，`attempts.csv` 中成功 13 次，WR22、Pillbox 的 MUMPS-WCAWE 各有一次初次失败和一次重试失败。日志和失败样本应保留，不能作为有效性能轮次。
- 该五例的 Pillbox 用 `mesh100k/pillbox-a/Project4.aedt` 和 `meshes.json` 所指网格（81,758 有效单元）、`bench17/inputs/Pillbox/pairing.txt`、`bench17/modal-fixed/reference/saved/reference.s2p`。WR22 用 `mesh100k/wr22-a/WR22_5pole_filter.aedt`、`bench17/inputs/WR22/active.ngmesh`、同目录 `pairing.txt` 和 `bench17/hfss/triple1/WR22/reference.s2p`。WR22 从 101,366 个原始单元扣除 22,497 个背景和 **224** 个调谐杆内单元后为 78,645。两者均为 1 阶、101 点插值参考。另有 `mesh100k/wg-final/` 的 103,699 有效单元档带自适应未收敛警告，不能代入这套五例结果。

## 复验与整理操作

1. **保全源文件**。AEDT 含内嵌二进制，默认 IO 与 RefinedB 各含 76,837 个 NUL 字节，原 Pillbox 含 14,752 个。按字节复制并核对摘要。原工程与 `.aedtresults`、`.asol`、最终网格、Profile 和参考表共同保留。变更扫频或设置时新建派生档，记录父文件摘要和实际差异。对无 NUL 的 AEDT 也不做文本重编码。
2. **分辨实测与历史**。先在隔离输出目录做单点和端点核对，再运行完整矩阵和全频带。比较前记录提交与工作树、源码与可执行摘要、构建与库版本、后端、线程、实际命令、端口和材料、收敛状态、原始频率列与容差。明确展开点、分解和 RHS、离线与在线耗时、是否含导入导出、采样对象和峰值单位。两进程双入射将求解时间相加，工作集峰值取两者较大值。单进程完整矩阵取单次实测。HFSS 快扫用 Profile 对应阶段，排除制网和自适应。
3. **核对证据链**。使用 `R/scripts/compare_s_matrix.py` 比较 HFSS 幅值，`--port-map` 按 HFSS 顺序列出对应的求解通道。旧 Terminal、固定参考阻抗或不明波类型仅可做明确标注的描述性比较。核对 `run.json`、`timing.json`、`diagnostics.json`、`s_matrix_ports.json`、`s_matrix.csv` 和兼容输出，保留逐频复数与失败记录。近零通道同时给出绝对差，原生模态标记不证明跨软件相位一致。详见 [S 参数验证](s-parameters.md)、[端口验证](port-validation.md)、[工程参考](../engineering-reference.md)。
4. **区分工具代际**。`R/scripts/archive_run.py` 用于按输入身份归档。`R/scripts/run_output_identity.py` 用于结果身份校验。基线的 `generate_hfss_fastsweep_plot.mjs` 默认查找五组旧 `result_*` 且图题预设 WG，而当时 `R/result/` 只有 IO 的 WCAWE。旧 `generate_wcawe_project_assets.mjs`、`embed_wcawe_project_images.mjs` 和 `convert_wcawe_svgs_to_png.ps1` 依赖 `R/tmp/wcawe_project_intro/`、模板或桌面程序。它们保留为历史制图入口，不能用其默认数据生成当前基准。`example/bp_filter/scripts/` 与各实验目录脚本按原版本留档。`T/integrate20/assets/script-index.csv` 为按后缀和分类筛出的候选，未批量执行，无法仅凭文件名判定失效。
5. **防止误暂存与误忽略**。Git 规则应将通用产物限定到实际生成位置，检查 `src/`、`tests/fixtures/`、`docs/` 下同名子目录及 `run.json`、`s_parameters.csv` 是否可见。`.aedt`、`.ngmesh` 保持二进制属性。原始 CSV、Touchstone、结果清单和固定字节夹具单独保护，普通源码沿用既有行尾约定。忽略规则只决定新文件发现范围，不能替代备份。变更前后用 `git check-ignore -v --no-index`、`git check-attr -a`、`git ls-files --eol` 对实际文件和代表性夹具核对，不做全仓行尾重写。
6. **整理先后**。先登记相对路径、字节数、摘要、来源、生成命令、依赖和引用者。对可再生候选先在新目录实际恢复并比对。对唯一结果、历史失败、授权库和来源不明项保留原位。在有独立副本和明确授权之前，不对原工程、论文、实验、重复组或旧构建树做清理或迁移。对外分发前单独检查授权、主机信息和旧绝对路径。理论资料与项目推导见[资料索引](../references/README.md)。
