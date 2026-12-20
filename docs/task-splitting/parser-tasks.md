# AEDT 与 NGMesh 解析任务

## 先定位输入

- [工程与网格配对](../cli-reference.md#配对清单)应能追溯设计、频段、单位和文件身份。AEDT 可能含二进制段，保留原字节。根目录的 `current.ngmesh` 要配 `IOStructure.aedt`。
- 先从[工程类型](../../include/bpfem/core/Types.hpp)和[网格约定](../primitives/mesh.md)确定字段含义，再按归属核对 [AEDT](../../src/io/AEDTParser.cpp)、[材料解析](../../src/io/AedtMaterials.cpp)和 [NGMesh](../../src/io/NGMeshParser.cpp)。端口面与体的关系还要看[面映射](../../src/io/PortFaceResolver.cpp)及[模型构建](../../src/app/ModelBuilder.cpp)。
- 对缺省、输入非法、当前不支持三种情况分别检查。留意重复面、孤立表面、未解析的激励、材料歧义和数量级错误。共享类型变动时核对端口、装配与场恢复的使用者。

## 核验

在已构建的 Release 目录 `$build` 上，从仓库根目录运行以下检查。

```powershell
ctest --test-dir $build -C Release -R '^(io_parser_tests|application_tests)$' --output-on-failure --no-tests=error
```

[解析夹具](../../tests/io_parser_tests.cpp)应覆盖正常输入与冲突反例。再从[最小配对工程](../validation/minimum-run.md)或本次工程核对有效四面体数、单位、端口及其朝向和赋材。文件都能打开仍需核实是否来自同一模型。
