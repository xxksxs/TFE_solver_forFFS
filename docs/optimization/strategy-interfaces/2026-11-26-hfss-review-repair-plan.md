# BP-FEM 的 HFSS 对照整改方案

以下为 2026-11-26 审阅阶段的决议、范围假设和验收设计。原表的“待实施”及复选框保留当时状态。逐项实测、未验证的集总与混合端口 HFSS 对照、损耗边界见[同日实施记录](../../changes/2026-11-26-hfss-review-repair.md)。当前运行请核对[端口与输出组合](../../cli-reference.md#如何选择矩阵与端口方程)和[参考数据身份](../../validation/asset-inventory.md)。

## 审阅决议

| 编号 | 审阅结论 | 验收目标 |
| --- | --- | --- |
| 1 | 待实施，场输出与 S 矩阵解耦 | 请求场文件或改变场输出阶数时，同一次运行仍发布完整复数矩阵。 |
| 2 | 待实施，修复 Direct 单端口假零 | 默认得到实际的 $1\times1$ 反射结果。 |
| 3 | 按项目口径关闭 | HFSS 提供网格及目标扫频的起止频率。BP-FEM 侧独立指定采样点数。 |
| 4 | 待实施，增加 Driven Modal 集总端口 | 支持集总端口与波端口混用，所有支持的通道进入完整矩阵。 |
| 5 | 待实施，增加 Perfect H（PMC） | 保留已支持的边界，识别并拒绝其他尚不支持的边界或组合。 |
| 6 | 待实施，修复损耗角被遗漏 | 按声明和支持的材料模型装配。遇到超出求解策略适用域的损耗给出明确错误。 |
| 7 | 待实施，支持均匀介质填充 | 均匀、无损、各向同性的单模波端口，主模全带传播，Direct 和 WCAWE 一起验收。 |
| 8 | 待实施，补齐波端口参考口径 | 去嵌、参考阻抗重归一化、按积分线定极性，并用同口径复数 S 参数验收。 |
| 9 | 待实施，校验工程、网格和材料配对 | 可追溯到同一设计、参数变体和求解设置。明确赋材发生无匹配或歧义时给出错误。 |

## 分批实施

### 第 0 批　冻结基线，核实 HFSS 参考身份

- [ ] 记录待实施时的分支、HEAD、工作树差异、实际编译器和后端，以及 AEDT、NGMesh、HFSS 参考文件及当前四组复数矩阵的 SHA-256。当前审阅见到的 HEAD 为 `72318cb`，完整矩阵实现位于其上的本地工作树，开工时以实际快照为准。
- [ ] 两份历史 S4P 都带 `Terminal data exported`。从原 Setup2 与 RefinedB 的**同一次已求解 Fast Sweep**核实并导出 Modal Data，记录导出视图、端口顺序、参考面、去嵌及重归一化。比较器增加模态／终端／未知标签识别及参考口径校验，终端或口径未知的参考只能作为有明确标记的描述性对照。比较同一解的两种导出并报告差值。在模态身份建立前，旧图所给数字继续说明为对历史 S4P 的幅值差。
- [ ] 两档正式对照继续为快扫对快扫。RefinedB 报告保留 HFSS 最后一次自适应 Max ΔS 为 0.07956、设置目标为 0.01 的事实。区分 HFSS 扫频耗时和 BP-FEM 全流程耗时。

验收需要可追溯的 Setup/Sweep、明确的数据类型、正确的 1–4 端口映射、101 个匹配频点和每点 16 个复数。参考准备可以与求解器整改并行。[HFSS 文件标记说明](https://ansyshelp.ansys.com/public/views/secured/electronics/v252/en/Subsystems/HFSS/Content/HFSS/RequirementsforFullWaveSPICE.htm) · [四端口归档](../../../../../benchmark/comparisons/2026-11-26-ios-four-port-fast-sweep/README.md)

### 第 1 批　矩阵发布、单端口和边界保护（问题 1、2、5）

- [ ] **问题 1**。让 `Application.cpp` 分别解析矩阵与场输出。支持的 WCAWE/MGAWE 完整矩阵路径可按指定入射列输出场，场文件及元数据绑定频点和入射列。WCAWE 复用同一次降阶解的场重构，MGAWE 复用各列最终求值采用的模型。建议场输出默认选首个入射列，调用者可显式指定其他列，频点范围遵循对应场选项。S 参数专用运行保持原有不重构场的执行路径。在矩阵与请求的场配置无法同时提供时，入口给出明确错误。
- [ ] **问题 2**。让单传播模的一端口 Direct 走现有的 $1\times1$ 矩阵提取。显式请求不适用于一端口的旧双通道格式时，给出明确错误。测试旧双端口调用以核对兼容性。
- [ ] **问题 5**。按所选 AEDT 设计枚举真实边界记录。保留已支持的 Perfect E、波端口和未赋值外表面的默认处理。首版将明确绑定的单侧外表面 Perfect H 作为自然边界，从默认 PEC 约束中排除。校验面绑定和赋值冲突。与波端口共边时二维端口周界也必须采用相应的 PMC 条件，首版对尚未接通的共边、内部双侧 PMC 和其他未支持边界在装配前报错，列出边界类型、名称和面／对象。已另行批准的集总端口随第 3 批接入。

验收夹具包括同一设置开启与关闭场输出、指定非首列、单端口已知非零复反射、普通 PEC、可解析的单侧 PMC，以及不支持边界、缺面和冲突的错误工况。矩阵有 $N^2$ 个唯一元素，场输出前后矩阵一致，错误工况无成功结果目录。单端口基于已有 `s_matrix_smoke.mjs` 的短路夹具并核对显式矩阵结果。PMC 用解析边界夹具及其可支持配置的 Direct/WCAWE 对照。

### 第 2 批　输入绑定、赋材与体损耗（问题 9、6）

- [ ] **问题 9**。从导出记录或受控输入清单绑定 AEDT/NGMesh 双哈希、设计、参数变体、网格所属 Setup 和目标扫频归属。配对校验发生在装配前，两档网格使用相同的 `mesh_name`，所以还需核对独立出处。装配与 VTU 共用已解析的有效体材料映射。可确认的默认真空作为显式口径，明确赋材无匹配、存在歧义或证据冲突时给出错误。
- [ ] **问题 6**。读取常数标量电损耗角和磁损耗角，核对 $e^{+j\omega t}$ 约定。首批以 Direct 的常数电、磁体损耗为实施范围，分别进入复介电常数和复磁导率，H 场重建使用相同材料。体电导率按既有频率项处理。超出当前降阶模型的损耗进入快扫前给出明确错误。若本轮还要求 WCAWE 计算有损器件，则另列算子、展开系数、投影和真实残差的一致性验收。问题 7 的端口截面按无损定义。
- [ ] **问题 3 的使用口径**。只从目标扫频读取起止频率，频点数由 BP-FEM 输入决定；既有上限参数若仍受 AEDT 的 `RangeCount` 限制，提供可明确指定点数的入口，并记录实际频率列表、点数和所选频段来源。核对现有单频运行的频率绑定，保留可复跑的既有入口。实施不涉及复刻 HFSS 的分布类型或子频段采样。

验收包括正确两档配对、交换网格、修改单个文件、错误的变体、有效体无法匹配赋材、显式真空，以及同一频段由 BP-FEM 指定不同点数。体损耗使用端口位于无损段且内部含有损材料的夹具，检查衰减趋势、复数值、损耗为零时的回归和超出适用域时的诊断。[HFSS 复介电常数](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v251/en/Subsystems/HFSS/Content/HFSS/RelativePermittivity.htm)

### 第 3 批　集总端口和均匀介质波端口（问题 4、7）

- [ ] **问题 4**。冻结通道身份、端口类型、几何、积分方向和阻抗元数据。以 Driven Modal 单模集总端口为首版，从 AEDT 解析端口面／片、积分线和端口阻抗。先在 Direct 验证集总载荷、每列独立的入射 RHS 和接收提取，再把频率项接至 WCAWE 的展开与投影。纯集总及波端口与集总端口混合场景均使用完整矩阵。同频或同展开点复用算子分解，逐列生成激励。优先验收 Direct/WCAWE，固定 MGAWE 的混合端口接入安排独立回归。未支持的端口类型和策略组合报出能力错误。
- [ ] **问题 7**。按端口三角形的相邻有效体单元确认一致的截面材料。统一传播常数、截止判定、端口载荷和功率归一化，再贯通 Direct、WCAWE 端口 Taylor 系数及真实残差。均匀无损、各向同性、单主模全带传播是批准的范围。端口截面混合介质、无可确认邻接、端口有损或 cutoff 跨分支时给出适用域诊断。

集总端口验收采用一端口可计算反射、双端口纯集总、混合端口和至少一项端口换序，并逐列对照独立 Direct 激励。均匀介质端口验收采用真空回归、已知截止与传播相位的介质填充矩形波导，以及同网格少量频点 Direct 复数矩阵。[HFSS 模态集总端口](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v251/en/Subsystems/HFSS/Content/HFSS/AssignLumpedPortsforModalSolutions.htm) · [HFSS 端口波动方程](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v251/en/Subsystems/HFSS/Content/HFSS/WaveEquation.htm)

### 第 4 批　波端口极性、参考面与参考阻抗（问题 8）

- [ ] 解析并应用有向积分线。现有 IOStructure 的端点通过 AEDT CAD 边 ID 及 `EdgeCenter` 引用，原坐标字段是占位值。从对应 design/variation 获取有方向和单位的端点，绑定到问题 9 的输入证据。用端口场积分确定极性，解析不到或退化时报告端口及原因。对反向积分线验收应变号的行和列。
- [ ] 对支持的波端口，使用实际传播常数和有符号的延伸距离做去嵌，采用已验证的波变量定义和目标参考阻抗做矩阵重归一化。原生矩阵和变换后矩阵都绑定参考面、参考阻抗及转换配置。集总端口的阻抗由其自身模型定义。
- [ ] 验收零距离、等阻抗、正负去嵌往返、解析失配反射和端口顺序，再对照同模态 HFSS Fast Sweep 的复数矩阵。已有参考面的误差数值按第 0 批先核实口径。

[HFSS 波端口后处理](https://ansyshelp.ansys.com/public/views/secured/electronics/v261/en/Subsystems/HFSS/Content/HFSS/PostProcessingWavePorts.htm) · [HFSS 积分线极性](https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v261/en/Subsystems/HFSS/Content/HFSS/SetModePolarityUsingIntegrationLine.htm)

## 执行分工与验收记录

- 工程导入、边界和材料负责人管理 AEDT/NGMesh、赋材和面映射。端口负责人管理端口物理、通道身份和参考变换。扫频负责人接入各策略及每列场输出。主审负责共享的 `Application.cpp`、发布协议和阶段集成，每个共享文件由一位负责人写入。基准文件身份和发布回归可独立并行复核。
- 新增场景先用 `test-driven-development` 让当前行为在测试中显现，再实现并复跑。数值或顺序有偏差时用 `systematic-debugging`，完成前由主审按 `verification-before-completion` 从实际构建及正式数据路径独立验证。每批留下变更、命令、退出码、复现夹具及剩余适用域。
- Windows native 和 oneMKL Release 运行三组 CTest，再用正常 CLI 做矩阵、IO 和真实残差烟测。按变更影响复验 MUMPS。下列为仓库根目录的既有基准入口，新增夹具并入对应烟测，各次使用新输出目录。

```powershell
.\scripts\run-local-regression.ps1 -Profile native,mkl -Configuration Release -BuildRoot $BuildRoot
node scripts/s_matrix_smoke.mjs --solver $Solver --out $MatrixSmoke
node scripts/true_residual_acceptance_smoke.mjs --solver $Solver --out $ResidualSmoke
python -B scripts/s_matrix_io_smoke.py -v
```

- 正式重复 IOStructure 时，BP-FEM 显式设 90–100 GHz 的 101 个配对点。Setup2 WCAWE Q12，RefinedB WCAWE Q16，MGAWE 每列三点各 12 阶。WCAWE 展开点是扫频首尾频率的算术平均，阶数按设定值运行，真残差超差照常发布并带诊断。报告列出全矩阵逐频误差、主通道、全阶分解、右端项数、离线和在线耗时。Direct 用作内部的小夹具和少量关键频点核对，正式报告使用 HFSS Fast Sweep 对比。
- 任一阶段出现矩阵缺列、静默替换边界／材料或已支持算例回归时，暂停该阶段的发布，保留原始产物和证据。修复并通过回归后单独交验。正式精度结论以已核实的 HFSS 参考口径为前提。正式结果由算例库对话写入新批次，原始批次留作可追溯历史。

## 待确认的边界

1. **问题 6 的 WCAWE 有损范围。** 建议首批让 Direct 正确计算常数标量体损耗，WCAWE 对超出当前模型的输入给出明确诊断。若当前主课题需要 WCAWE 直接计算有损器件，把对应展开和验证纳入本轮。
2. **问题 9 的旧输入兼容策略。** 有证据的错配一律报错。对只有 AEDT 与网格、尚无共同导出记录的旧输入，可在正式验收要求配对证据并为历史复现提供显式的未核验标记。

场输出默认选首列、Perfect H 首版支持单侧外表面、集总端口先验收 Direct/WCAWE，是本方案的范围假设。无源性诊断、VTU 磁场输出和自适应网格是原清单编号以外的事项，待单独审阅。问题 6、9 所需的共用材料查找和按同一物理模型重建 H 随相关批次验收。
