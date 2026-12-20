# 工作区初始化与迁移

**只需要开发求解器时，检出仓库就够了。** 从[首次运行](../../README.md#第一次运行)构建并核对随仓夹具。要在新电脑上继续原有实验，还需要与代码版本匹配的私有资料和本机依赖。

| 目的 | 所需内容 | 操作 |
|---|---|---|
| 看源码、查文档或运行随仓测试 | 可信的 Git 检出和对应[构建环境](../testing/build-checks.md) | 先核对 `git rev-parse --show-toplevel`、`git rev-parse HEAD` 与 `git status --short`。无需创建管理区 |
| 从零开始登记 | 仓库、Python 3.10+ 标准库，Windows 可用双击启动器 | [建立空工作区](#建立空工作区) |
| 保留原登记、输入和结果 | 可信代码、私有 ZIP、独立保存的摘要、Git 与 Python 3.10+ | [原机备份](#原机备份) → [新机恢复](#新机恢复) → [移机验收](#移机验收)。新根须不存在，恢复前不要初始化 |
| 只查旧证据 | 已有登记、清单和原件中可取得的部分 | 沿[历史证据索引](../validation/historical-evidence.md)只读核对。缺原件或版本依据时列出未核项，不为查询而刷新、解包或重算 |

## 哪些内容随仓库提供

- [维护入口](../../AGENTS.md)、文档、受控源码与夹具、[管理工具](../../scripts/workspace.py)、[迁移工具](../../scripts/workspace_transfer.py)及项目流程随 Git 检出。四项流程可直接阅读，按任务选[变更复核](../../.agents/skills/bpfem-change-review/SKILL.md)、[公式核查](../../.agents/skills/bpfem-formula-audit/SKILL.md)、[证据查询](../../.agents/skills/bpfem-evidence-lookup/SKILL.md)或[扫频对照](../../.agents/skills/bpfem-sweep-compare/SKILL.md)。使用时从实际仓库打开。外层同名入口仅供已有工作区兼容。
- 算例库、增量登记、实验、论文、图源、索引、归档原件与迁移包保存在仓外。新增这些资料时不要加入 Git。[忽略规则](../../.gitignore)减少误加，不改变已受控文件，也不阻止强制添加。提交前逐项查看 `git status --short --untracked-files=all` 和 `git diff --cached --name-status`。
- Git、Python、CMake、编译器、可选 SDK、HFSS、Origin、许可证和用户级工具按需在目标机另行准备。迁移工具不安装依赖。原生求解与可选后端的要求不同，需要 Windows 顺序 ZMUMPS 与 oneMKL 时见[可选依赖配置](../testing/build-checks.md#可选的-windows-顺序-zmumps-配置)。

以下命令在可信的 `bp_filter` 检出目录用 PowerShell 运行。`--root` 指含 `benchmark` 和 `TFE-Direct` 的**项目总根**。仅在标准布局下，管理命令才可省略 `--root`。迁移命令显式传入根目录。

```text
项目总根/
  benchmark/                私有算例库
  TFE-Direct/
    bp_filter/              正式 Git 仓库，通用管理也支持在项目树之外检出
    项目管理/               本机登记、实验、派生索引、离线总览与启动器
  example/                  历史项目可能包含的独立副本
```

## 建立空工作区

选一个没有旧管理资料的目录，位于求解器仓库外。也可先将仓库检出到上图的标准位置，再把该目录的上两级作为总根。传入真实路径，避免目录联接或符号链接。输入路径时无需加引号。

```powershell
$root = Read-Host '项目总根的绝对路径'
python -B -X utf8 scripts/workspace.py init --root "$root"
if ($LASTEXITCODE) { throw '初始化未完成' }
python -B -X utf8 scripts/workspace.py doctor --root "$root"
if ($LASTEXITCODE) { throw '按提示核查工作区' }
```

`init` 创建 `benchmark` 和管理区的空登记、实验目录、总览、索引、说明及三份启动器。打开 `TFE-Direct/项目管理/项目总览.html` 可离线查阅。空库没有历史算例。不要手改 `workspace.json` 或受管的总览、索引和启动器。检测到不明管理区、缺登记或受管内容冲突时，先保留现场并核对原件。

| 操作 | 命令 | 读写范围 |
|---|---|---|
| 检查当前工作区 | `python -B -X utf8 scripts/workspace.py doctor --root "$root"` | 只读。失败时查看提示，区分路径变化、缺项和摘要冲突 |
| 登记现有输入 | `python -B -X utf8 scripts/workspace.py register --root "$root" --preview` | 交互预览。核对后移除 `--preview` 才在登记区新增文件 |
| 用已登记输入建档 | `python -B -X utf8 scripts/workspace.py new --root "$root" --preview` | 交互选择已核对编号。移除 `--preview` 才新建批次和输入快照，不启动求解 |
| 更新通用总览 | `python -B -X utf8 scripts/workspace.py refresh --root "$root"` | 更新受管的派生页面、索引及其摘要。刷新后再做 `doctor`，生成页面不表示所有条目通过 |

发现上次快照的算例、实验或运行缺失或改名时，先查原件与备份。通用刷新会保留旧快照，只有明确核实是预期变更后才用 `refresh --accept-removed` 接受移除。不要用它跳过迁移缺项。

登记输入放在总根下的 `benchmark`，或 `TFE-Direct` 内的仓外目录。接受总根内的绝对路径或相对总根的路径。准备原始 AEDT、NGMesh、[输入配对表](../cli-reference.md#配对清单)及完整复数 Touchstone v1 模态参考。每个物理端口单模，基阶代码为 0 或 1。用 `register --help` 查看非交互参数，按实际设置给出 `Fast`、`Discrete` 或 `Interpolating`。同编号不同条件另用版本前缀。新建实验也可传 `--title` 和 `--cases` 后跟一个或多个编号。

初次登记保留摘要基线。程序核对输入摘要、有效四面体计数、参考矩阵结构和频带，物理端口、参考面、归一化和收敛仍需从工程与 Profile 确认。建档快照中的代码状态只代表建档时刻。实际运行保留命令、程序摘要、逐轮输出、失败记录与参考绑定。通用索引只列出输入及频点匹配的候选，未据此认定实际采用的参考。已发布的单次运行归档另见[工程手册](../engineering-reference.md#归档)。

## 原机备份

1. 关闭会改写工程、文档、索引和输出的任务。检查总根、待保留文件、依赖与可用空间。保留旧机原件。**代码与数据各备一份。** 确认正式仓库的已暂存、未暂存和普通未跟踪变更都已妥善保存，备份命令要求干净工作树。不要为了通过检查而丢弃改动或把私有文件提交入库。
2. 确认新机能取得同一提交。可用含该提交的可信完整克隆作为 `--repo` 来源，也可在正式仓库生成独立的离线 Git bundle。下例使用已存在的私有备份目录，放在总根、外部输入目录及所有 Git 工作树以外。离线包包含所有引用可达的历史，按私有资料保管。
3. 生成全新的私有 ZIP64，另存备份命令返回的 `head`、`sha256`、`files`、`bytes` 和 `skipped`。独立保存 ZIP 与 Git bundle 的可信摘要，传输后再核对。ZIP 未加密，工具不上传文件，也不替你判断材料可否分享。

```powershell
$root = Read-Host '原项目总根'
$backupDir = Read-Host '独立的私有备份目录'
$code = Join-Path $backupDir 'solver.bundle'
$zip = Join-Path $backupDir 'workspace.zip'
if ((Test-Path -LiteralPath $code) -or (Test-Path -LiteralPath $zip)) { throw '请选择新文件名' }
git bundle create "$code" --all
if ($LASTEXITCODE) { throw '代码备份失败' }
git bundle verify "$code"
if ($LASTEXITCODE) { throw '代码包核验失败' }
Get-FileHash -Algorithm SHA256 -LiteralPath $code
python -B -X utf8 scripts/workspace_transfer.py backup --root "$root" --bundle "$zip"
if ($LASTEXITCODE) { throw '资料备份失败' }
```

| 范围 | 私有 ZIP 的处理 |
|---|---|
| 项目树 | 扫描 `benchmark`、`TFE-Direct` 和存在的 `example`。遇到不识别且未排除的顶层项会拒绝，先另行清点。通用工作区在标准位置无仓库时使用运行脚本的检出。历史工作区还须有 `example` 和标准位置的正式仓库 |
| 登记与说明 | `项目管理/workspace.json` 和 `项目管理/维护/history.json` 应恰有一种。保留登记原表、索引、实验目录及标识内声明的文件。通用工作区还须有 `登记/新增算例` |
| 正式仓库 | 记录提交与受控路径，文件内容由 Git 提供。保留范围内的本地非受控资料，包括被 Git 忽略的历史输出。正式仓库的构建目录、缓存及常见设置另排除 |
| 其他副本 | 原型和历史副本以普通文件保存。`.git` 元数据、常见凭据名、缓存和临时锁文件排除。需要其他仓库历史时单独备份。按名称排除无法识别文件内的敏感内容 |
| 项目树外的材料 | 可在 `backup` 同时指定 `--external-name` 单段别名和 `--external` 独立目录。只传入已筛选、核实并允许迁移的专用目录。还原到 `TFE-Direct/项目管理/外部依赖/别名`。已有同名位置会拒绝。后续备份已覆盖此目录 |
| 内容校验 | `manifest.json`、`manifest.sha256` 和 `data/` 记录成员路径、大小、修改时间及逐文件 SHA-256。压缩级别 `--compression` 为 0 至 9，默认 1，0 表示存储。无论是否压缩，都为完整数据与新检出预留空间 |

工具拒绝源内备份、已占用目标、越界路径和包内重名冲突等情况。遇到链接或重解析点时先核实其真实来源和授权范围。未被纳入的材料单独保管，不要据成功退出推定全机均已备份。

## 新机恢复

先在**目标总根以外**准备可信的工具检出。使用离线包时，先核对代码包 SHA-256 和来源，再用 `git clone -- <本地代码包> <新工具目录>` 取得工具。进入含迁移脚本的提交。还原参数 `--repo` 接收可信的本地 Git 仓库或已核实的 `.bundle` 文件，须包含记录的提交。远端地址应先完整克隆到本机。不要使用浅克隆、部分克隆或依靠其他仓库对象的副本。

```powershell
$zip = Read-Host '新机上的私有 ZIP'
$sha = Read-Host '原机独立保存的 ZIP SHA-256'
$code = Read-Host '本机可信仓库或已核实的 Git bundle'
$newRoot = Read-Host '尚不存在的新项目总根，父目录须存在'
python -B -X utf8 scripts/workspace_transfer.py verify --bundle "$zip" --sha256 "$sha"
if ($LASTEXITCODE) { throw '私有包核验失败' }
python -B -X utf8 scripts/workspace_transfer.py restore --bundle "$zip" --sha256 "$sha" --root "$newRoot" --repo "$code"
if ($LASTEXITCODE) { throw '恢复未完成' }
git -C "$newRoot/TFE-Direct/bp_filter" rev-parse HEAD
git -C "$newRoot/TFE-Direct/bp_filter" status --short --branch
```

`verify` 只读核对清单与逐件内容。`--sha256` 另核整包，摘要一致不能证明来源可信。**不要运行来源不明的脚本、启动器、旧程序或宏。** `restore` 在同级临时目录核验，通过后才发布到新根。

带 `--repo` 时，若来源默认检出的 HEAD 与记录一致，保留其分支，否则分离检出记录的提交。复核 `cloned`、`branch`、`detached`、`origin` 与实际 HEAD。Git 的 `origin` 指向本地来源，继续协作前另行核对分支和远端。只要私有资料时可省略 `--repo`，此时可能已有历史资料占用仓库位置，后续整套恢复仍需另选新根。

## 移机验收

1. 比较新旧 `head`、`files`、`bytes` 和独立摘要，核查排除清单、配套原件以及项目外依赖。先留好原始迁移包。工具不会改写旧工程、论文或脚本里存留的绝对路径。
2. 从新检出目录操作。**通用管理区**先用 `init --root "$newRoot"` 重新绑定仍受管的启动器，再用 `refresh --root "$newRoot"` 更新派生索引和页面中的根路径，最后用 `doctor --root "$newRoot"` 检查。三项命令都以 `python -B -X utf8 scripts/workspace.py` 开头。
3. **历史专用管理区**保留随私有资料迁移的说明、启动器和批次核验规则。若有 `项目管理/维护/history.json`，先核实专用工具来源与文件摘要，按本机说明用专用入口刷新，再运行通用 `doctor`。通用 `init` 和 `refresh` 不接管历史管理区。旧库缺标识时保留原件与当前状态，按原版本核对，不自行伪造标识。
4. 独立核对原始输入、参考、端口映射、运行时版本和 S 表摘要。运行索引、历史原位、包内版本及数值结论分别确认。按[构建检查](../testing/build-checks.md)新建构建目录，验证实际后端与[最小运行](../validation/minimum-run.md)。还原完成本身不证明精度和耗时可复现。
5. 失败时保留旧机、备份包和诊断。区分缺提交、摘要不符、缺文件、旧路径及依赖差异，修正后换新目标复验。不要向原目录覆盖恢复。

需要验证通用工具时，从仓库根运行以下隔离测试。它们使用临时构造的输入，无需真实算例。

```powershell
python -B -X utf8 tools/workspace/test_manager.py
python -B -X utf8 tests/workspace_transfer_tests.py
```

[CTest 注册](../../cmake/Tests.cmake)中的 `workspace_manager` 与 `workspace_transfer` 依赖 Python 检查已启用。缺 Git 时迁移测试返回 77，按跳过记录。
