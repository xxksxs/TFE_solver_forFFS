# 2026-12-20 工作区工具与跨机迁移

## 版本和边界

迁移演练后，用户要求限制大规模磁盘读写。工作区与[仓库维护入口](../../AGENTS.md)已同步该规则。下文的迁移和验证命令仅供查阅，执行大规模操作前须说明预计读写量并取得本次确认。

正式仓库基线为 `58d6e2e1dc87e8b9e773439b1d527665c68383df`。本批增加通用工作区工具、可选的 Windows 预载配置、说明与检查。求解器源码、数值公式、CLI 及默认后端不变。既有受控文件和测试夹具保留，新增私有资料及第三方二进制文件留在仓外。

[此前的流程发现记录](2026-12-20-document-governance.md#p2-核验范围)对应当时的两层布局。本版将[证据查询](../../.agents/skills/bpfem-evidence-lookup/SKILL.md)和[扫频对照](../../.agents/skills/bpfem-sweep-compare/SKILL.md)与既有变更复核、公式核查统一由[正式仓库](../../AGENTS.md)维护。已有外层同名入口仅作转引。只检出代码时可使用全部流程，缺失的原件与实际运行证据仍标为未核。

## 接口与维护位置

- [工作区初始化与迁移](../development-workflow/workspace-migration.md)维护换机步骤、目录约定与证据边界。[管理入口](../../scripts/workspace.py)通过[通用实现](../../tools/workspace/manage.py)初始化空登记、检查、建档与刷新。通用页面不接管历史库的专用参考绑定和归档核验。
- [迁移工具](../../scripts/workspace_transfer.py)分开处理本地资料和 Git 跟踪内容。私有包按清单核对逐文件摘要，恢复到全新目录。整套还原需要能提供记录提交的独立可信代码来源。摘要不为未知来源提供信任。
- [忽略规则](../../.gitignore)降低误加新增工程、输出与包文件的风险。已跟踪文件仍受 Git 管理。实际提交内容需人工核对。
- [可选预载缓存](../../cmake/presets/WindowsSerialMumps.cmake)仅在显式指定时检查顺序 ZMUMPS、动态 oneMKL 和 Intel 编译器组件的安装布局。适用范围及调用见[构建说明](../testing/build-checks.md#可选的-windows-顺序-zmumps-配置)。

## 检查与回退

在基线加本批增量的工作树上执行以下检查。前两项检查仓内链接及求解器参数名，未报告错误。后两项检查对应的正常与拒绝行为，均通过。本机历史原址及归档字节另核。

```powershell
python -B -X utf8 scripts/check_doc_links.py
python -B -X utf8 scripts/check_cli_reference.py
python -B -X utf8 tests/doc_links_tests.py
python -B -X utf8 tests/cli_reference_tests.py
```

四项随仓流程和两个本机转引均通过 `quick_validate.py`。另检查界面字段、相对链接、文档可达性和 Git 忽略范围。主审在独立配置中从正式仓库及其文档目录均能发现四项流程。该检查未测自动调用率。

按构建说明设置环境变量后，用 `cmake -P cmake/presets/WindowsSerialMumps.cmake` 核对实际安装与既有配置，临时反例覆盖缺少变量、库文件和运行库、架构标记不符、整数宽度错误、头文件版本错误及缓存冲突。

主审在本批未提交工作树的隔离副本清除旧 `LIB`、`INCLUDE`、oneAPI 与 MUMPS 路径，用新预载文件配置 Windows x64、CMake 4.2.3、oneMKL 2025.3 和顺序 ZMUMPS 5.9.2。Release 下稀疏单元测试及三个命令行测试共 4 项通过。可用下列命令在新目录复查该子集，需预先设置三个安装根并提供 Python。

```powershell
$build = Join-Path 'build' ('sdk-' + [guid]::NewGuid().ToString('N'))
cmake -S . -B $build -G "Visual Studio 18 2026" -A x64 -C cmake/presets/WindowsSerialMumps.cmake `
    -DBPFEM_USE_MKL=ON -DBPFEM_REQUIRE_MKL=ON -DBPFEM_USE_MUMPS=ON -DBUILD_TESTING=ON -DBPFEM_PYTHON_TESTS=ON
if ($LASTEXITCODE) { throw 'Configuration failed' }
cmake --build $build --config Release --target bp_fem_solver sparse_solver_tests
if ($LASTEXITCODE) { throw 'Build failed' }
ctest --test-dir $build -C Release -R '^(sparse_solver_tests|cli_gmres|cli_direct|cli_mumps)$' --output-on-failure --no-tests=error
```

[管理测试](../../tools/workspace/test_manager.py)和[迁移测试](../../tests/workspace_transfer_tests.py)用临时输入检查管理区和还原过程，并纳入[可选 Python 回归](../../cmake/Tests.cmake)。复验入口为 `python -B -X utf8 tools/workspace/test_manager.py` 和 `python -B -X utf8 tests/workspace_transfer_tests.py`。正式构建的 CTest、数值验证与真实资料还原分别按交付时的版本和独立私有校验记录确认。

回退时，停用显式预载配置，换新构建目录。保留原机、私有包和原始登记，恢复时另选不存在的目标路径。按基线撤回本批代码和导航增量，保留其他工作树改动。旧版仓库没有通用迁移入口，需保留与资料格式匹配的可信工具副本及历史管理入口。
