# 2026-12-20 文档入口与历史证据核验

## P0 入口、版本与证据

基线为 `main` 的 `7fb1e312d64d66f96c41b9d7d91f9a0fd6fd6de5`。从文档首页沿站内链接遍历，原有 165 页中可达 158 页。变更目录有 28 份记录，索引只列出 25 份。本批调整导航和查证说明，保留原页、历史数值和旧命令。求解器接口、默认值和数学约定不变。

- [维护入口](../../AGENTS.md)和[接手指南](../development-workflow/agent-handoff.md)区分正式仓库、旧副本和本机管理区。[文档首页](../README.md)分列现行规则、复核旧证据与操作流程。[文档地图](../overview/document-map.md)补齐兼容路径及两份旧计划，[变更索引](README.md)补录三份历史记录。
- [残差判读表](../validation/residual-expectations.md#版本与停止条件)对照[旧版记录](2026-11-24-p1-run-correctness.md)、现行报告、展开点线性求解与自适应停止条件。[WCAWE 递推入口](../optimization/awe-family/wcawe-implementation-skill.md#现行递推核对入口)区分式 (7)–(9) 与早期单列预算。
- [历史证据索引](../validation/historical-evidence.md)保留旧原路径与摘要。[检查说明](../development-workflow/after-editing.md#文字链接和参数)区分站内链接、历史原址和归档成员。[科研资产清单](../validation/asset-inventory.md)和[整合记录](../engineering/README.md#证据位置)标明快照日期与整理后的查找方式。

### 核验范围

在仓库根目录复查 P0 工作树。以下统计限于本阶段。

| 检查 | P0 结果 |
|---|---|
| `python -B -X utf8 scripts/check_doc_links.py` | 仓库内 2,525 条链接，0 错误。另跳过 130 条本机原址链接 |
| `python -B -X utf8 scripts/check_doc_links.py --with-archives` | 含仍保留的本机原址链接共 2,655 条，0 错误。已改用证据键的原件另查包内字节 |
| `python -B -X utf8 scripts/check_cli_reference.py` | 80 个选项名相符。另读配置、参数解析、求解调用与测试断言，核对残差报告与停止条件 |
| 用链接检查脚本的 `scan` 从 `docs/README.md` 逐页遍历，比较变更索引与目录 | 167 页全部可达，29 份变更各列一次。8 个兼容入口均可查到现行专题 |

在配套工作区按清单读取历史包中的实际成员。仓库内 6 篇历史文档对应的 12 份原件均与索引的原路径、字节数及 SHA-256 相符。另在 `TFE-Direct/` 下运行 `python -B -X utf8 项目管理/维护/lookup_evidence.py --ledger`，与逐项读取 `integrate20/ledger/index.csv` 的独立核对一致。6,978 项原位文件和 1,540 项归档成员的字节数、SHA-256 均与清单一致。归档成员没有恢复到原址。该项核验只确认历史文件身份。

本批未构建求解器、运行数值测试或重做历史实验。回退时按基线逐项撤销本批说明与索引增量，保留历史记录、原始数据和其他工作树改动。撤去新增页时一并检查指向该页的链接。

## P1 兼容入口与复核分工

沿用上述基线和 P0 增量。旧路径与标题继续保留，重复内容由对应专题维护。

- [八份兼容页](../overview/document-map.md#兼容入口)转向现行专题。[开发索引](../development-workflow/README.md)按任务选读，并列出可选工具与旧名称。文档复查和[参数行为抽查](../development-workflow/after-editing.md#参数行为抽查)集中到编辑后验证。
- [职责表](../task-splitting/README.md#按风险分配职责)按任务风险、文件和证据安排复核。[审查清单](../development-workflow/review-checklist.md)维护开始前和交付前的共性检查，[回归清单](../testing/regression-checklist.md#按风险选择对应回归)保留按改动选择的五类检查。
- [项目树](../project-tree.md)区分正式仓库与外部目录。[策略接口表](../overview/extension-points.md#现行策略接口)集中说明现行接口，[历史目录](../history/README.md)和[优化专题](../optimization/README.md)分列原稿及现行入口。[附件清单](../references/README.md#附件清单)列出随仓库保留的原件及已知版本差异。
- [工程手册](../engineering-reference.md#历史原件与回放)区分查档与回放，[性能测量](../testing/performance.md#与-hfss-对照时的计量边界)区分同后端配对与 HFSS 对照。[AWE 校验](../optimization/awe-family/validation.md#按检查目的选阈值)区分小矩阵断言、运行保护和旧预算。[技术债清单](../engineering/technical-debt.md)将待复验问题与适用限制分列。
- [仓库维护入口](../../AGENTS.md)可选读随仓的变更复核流程。本机证据查询流程保留在外层工作区。仅有仓库副本时，按文档检查并说明缺少的本机资料。

### P1 核验范围

复用 P0 的三条命令检查链接与参数名。编辑期间两条指向附件清单的链接曾缺少目标标题。补齐标题后复查，仓库内 2,719 条链接及 130 条本机原址链接均可达，80 个参数名相符。另从 `7fb1e312` 读取本阶段涉及的 42 份已跟踪 Markdown 文件，原有 241 个标题锚点均保留。八份兼容页直达对应专题，旧分工标题及回归清单的五类检查保留。

20 件附件均有直接链接，SHA-256 与整改前的工作树清单一致。用 `git cat-file blob 7fb1e312:<路径>` 对照提交对象，16 件逐字节相同。A10、A16、A18、A20 四份 TeX 在本机原有副本中使用 CRLF，提交对象使用 LF，按统一换行比较内容相同。原件保持不变。此次没有重新编译文稿或逐式核对译文。

主审在隔离配置下从实际目录查询 `skills/list`。本阶段两项中，外层工作区发现 `bpfem-evidence-lookup`，正式仓库根目录和 `docs/` 下只发现 `bpfem-change-review`。两项均通过 `quick_validate.py`，两份流程说明的 15 个相对链接可达。

独立复核者在新上下文中手动选用流程试问 10 题，覆盖变更复核 2 题、历史定位 2 题、不适用 4 题、资料不足 2 题。试问区分了 RefinedB 首列和四列的工作量，保留了 `--native` 报告的原件冲突及未绑定路径的缺口。此次仅核验发现范围和手动选用后的回答，未测自动调用率，也未复跑求解器。

## P2 历史来源、公式核查与扫频对照

- [历史档案](../history/README.md)按年代和用途列出 22 份旧文档，区分原稿署期、入库日期和实测范围。混有现行说明的材料另列分段阅读入口。
- 随仓的[公式核查](../../.agents/skills/bpfem-formula-audit/SKILL.md)沿实际调用分支核对数学约定、递推和输出，区分原文、源码、运行证据和待验证推断。
- 本机工作区增加 `bpfem-sweep-compare`，按网格、端口、激励列、误差定义与测量范围核对扫频结果。两层维护入口按流程所在目录提供选读路径。独立检出时仍可使用[验证流程](../validation/validation-workflow.md)。

### P2 核验范围

复用 P0 的三条命令，仓库内 2,763 条链接、另查的 130 条本机原址链接和 80 个参数名均通过检查。从文档首页可达全部 167 页，29 份变更各列一次。按整改前清单中的归档项核对，22 份旧文档均可从历史档案直达，原路径和 SHA-256 一致。这只确认原件身份和入口可用性。

四份流程均通过 `quick_validate.py`。另核对界面字段和流程中的 42 条相对链接，变更复核、证据查询、扫频对照和公式核查分别为 8、7、12、15 条。主审使用隔离配置查询实际目录下的 `skills/list`。外层发现 `bpfem-evidence-lookup` 和 `bpfem-sweep-compare`，正式仓库及其 `docs/` 下发现 `bpfem-change-review` 和 `bpfem-formula-audit`。这四项均为 `scope=repo`、`enabled=true`，查询未报告项目相关错误。此项只检查可发现性。

主审另将 528 份可随仓交付文件复制到临时目录，包含本批未跟踪文件，隔离本机算例与管理资料。默认检查的 2,763 条链接和 80 个参数名仍通过。仓库内 `doc_links_tests.py` 5 项、`cli_reference_tests.py` 4 项与本机 `test_lookup_evidence.py` 12 项、`test_manager.py` 11 项均通过。单元测试用夹具注入链接和重解析点标志，未创建真实连接。

主审另在系统临时目录单独验证 Windows 目录联接，用 `lstat` 确认 `FILE_ATTRIBUTE_REPARSE_POINT` 标志，测后清理了临时目录。同一缺失文件名在普通目录触发 `FileNotFoundError`，在真实联接下由 `checked_file` 先报 `UnsafePath`。

独立复核者手动选用两项新增流程试问 10 题。扫频两题复算 Stop 旧档，并判别 RefinedB 首列、四列及 Terminal 参考的可比范围。公式两题对照 Slone 等（2003）第 2443–2444 页区分 $V^H$ 正交化与 $V^T$ 投影，对照 Zhu 与 Cangellaris（2006）第 203 页及 Liu 等（2023）第 1 页区分端口外积与显式替换。查参数、翻译、概述、润色四题均未使用两项流程。另两题分别缺端口映射与频轴、缺原文版本依据，相关结论保留待核。此次抽查未测自动调用率。

Stop 从归档中按原路径 `TFE-Direct/exp7Native/series/S11/r1/MUMPS-WCAWE/result_WCAWE_MATRIX/s_matrix.csv` 读取矩阵，以该批绑定的 `TFE-Direct/exp7Selected36/Stop/r1/FastBand.s2p` 为参考。此处 `S11` 为网格档名。主审与复核代理分别复算的 61 个频点 × 4 个通道结果一致，全部参考幅值非零。幅值相对误差最大为 $6.03382519\times10^{-5}\%$，出现在 9.565 GHz 的 S12。全部 244 个样本的均方根为 $1.11232878\times10^{-5}\%$。本次沿用历史数据，未重新求解，不能据此评价当前版本性能。
