# 网格原语与工程配对

从 [buildModel](../../src/app/ModelBuilder.cpp) 按以下顺序追踪正式入口。先按 AEDT 设计、Setup 和 Sweep 读取工程，解析 NGMesh，校验输入记录，再解析端口和保留面，检查有效体赋材。随后构造 [EdgeTopology](../../src/fem/EdgeTopology.cpp) 和[端口数据](../algorithms/ports.md)。同名文件或相同四面体数不足以证明工程和网格配对。

## 工程中的边界、材料与激励

[AEDTParser](../../src/io/AEDTParser.cpp) 按设计分区读取边界的直接字段。给波端口或集总端口提供单一面号或单一对象号，不能同时给出两种非空位置。重复且相互矛盾的类型、模数、编号和面列表会中止导入。原生工程应保留 `BoundType='Wave Port'` 的引号。遇到不支持的边界不要将其标签删去再求解，这会改变未指定外壁的物理含义。

**合成输入要核对区段层次。** 正式工程的命名边界写在 `BoundarySetup/Boundaries` 下，读取的是 `Boundaries` 的直接子段。精简夹具也可以把 `Boundaries` 放在顶层，或使用顶层纯数字名称的单个区段。孤立的顶层 `$begin 'magnetic'` 即使含有 `ID=9` 和 `BoundType='Perfect H'` 也不属于上述层次，可能按普通元数据跳过。若该外壁未被其他条件覆盖，实际将采用默认电壁。用 [forEachBoundary](../../src/io/AEDTParser.cpp) 和[边界约束](../../src/fem/PecConstraints.cpp)复核，切勿只根据输入里能找到类型文字判定已生效。对合成磁壁可先把面号故意换成不存在的值，确认入口确实拒绝，再查实际反射相位。详见[独立数学检查](../engineering/math-review.md)。

[AedtMaterials](../../src/io/AedtMaterials.cpp) 区分体对象的材料、空材料标记与备注中的文字。空标记可用于非体对象。已出现但格式非法的 `MaterialValue` 不能当成未赋材。[readSources](../../src/io/AEDTParser.cpp) 按字段名识别 `SourceEntry` 的端口 ID、模态索引、功率与相位。支持不同排列及换行，拒绝冲突赋值、无法解析的激励和非零高次入射。报告中的历史源定义不计作活动源。完整矩阵与单列运行的激励约定见[端口](../algorithms/ports.md)。

保留原始 AEDT 字节。只能在副本上构造最小反例，不要对混有二进制段的工程做整体文本转码。验证见 [io_parser_tests](../../tests/io_parser_tests.cpp)。

## 点、单元与单位

| NGMesh 记录 | 内部对象和使用方式 |
|---|---|
| `pid … coords` | `Mesh::pointsById` 以正整数 ID 查有限的三维坐标。允许不连续编号，禁止重复点号。`pointIds` 另作排序索引 |
| `veid … body_id … vert_ids` | `Tetrahedron` 保存四个顶点及体号，用于查材料和生成棱边拓扑。四个点须互异且可解析，体积须有限并超过 $10^{-24}\,\mathrm{m}^3$ |
| `facet_id … face_ids` 和 `seid` | `SurfaceTriangle::facetId` 先指向 `FacetInfo`，其主 `faceId` 再关联工程边界。同一面通常含多个三角形。附加面号在孤立面保护检查中也会使用 |
| `body_id`、`body_name`、`bbox_*` | 体名用于对象赋材。sheet 采用对象号及六向包围盒解析端口，不能把对象号、面号、三角片号、端口 ID 和输出通道号混用 |

[NGMeshParser](../../src/io/NGMeshParser.cpp)把 `coords` 与 `bbox_*` 数值直接作为米制几何读取，未按 `user_unit_name` 再缩放。[积分线解析](../../src/app/PortSetup.cpp)对无单位 AEDT 端点用 `1 / user_units_per_one_meter` 转为米，对带长度后缀的坐标按后缀解释。附着 CAD 边的配对证据已采用米。

例如[矩形波导网格](../../tests/fixtures/rectangular-waveguide/waveguide.ngmesh)声明 `mm` 和 `1000`，点坐标包围盒尺寸为 $0.020\times0.012\times0.020$ m。再除以 1000 会使真空 TE$_{10}$ 截止频率放大 1000 倍。

## 背景、外表面与孤立面

1. `removeBackgroundMesh` 识别不区分大小写的 `background`，记录片与背景四面体的关联，去掉背景体、相关面和未引用点。保留单元的顶点和体积由 [MeshValidation.hpp](../../include/bpfem/core/MeshValidation.hpp)检查。有效体材料另见[体材料](physical.md#体材料)。
2. [PortFaceResolver::resolve](../../src/io/PortFaceResolver.cpp)检查 `Faces(...)` 指定的面仍有三角片。`Objects(...)` 指定的 sheet 须提供完整包围盒。用六个极值的最大绝对差匹配，容差为 $\max(10^{-12}\ \mathrm m,10^{-8}L)$，$L$ 是全部候选面包围盒的总对角长度。只接受唯一匹配，两个物理端口不能解析成同一个面。包围盒通过不代表 CAD 轮廓、方向、材料均相同。
3. `retainVolumeSurfaces` 检查每个保留片的三个顶点是否共同构成一个有效四面体的面。三条边各自在不同四面体中出现并不充分。仅当孤立片曾邻接背景、关联明确关闭内部求解且无体单元的 PEC 对象，且所有相关面号均未指定端口、Perfect E 或 Perfect H 时，才可移除并记数。见[历史修复记录](../changes/2026-12-17-mumps-wcawe-stability.md)。
4. `PortFaceResolver::adjacentVolumeBodies` 使用排序后的三点键，拒绝同一端口重复片和跨端口共享片。每个波端口三角片恰邻接一个有效四面体，集总端口片可邻接一个或两个。程序按相邻体判断波端口填充材料。
5. [PEC 与 Perfect H](../../src/fem/PecConstraints.cpp)按实际保留表面和邻接数识别。端口轮廓与 PEC 可共边。两侧介质界面默认保持连续自由度。未列出的外表面不会自动生成壁面。局部检查未涵盖任意网格的全局闭合性、所有重叠体或非流形情形。

[体单元检重](../../src/io/NGMeshParser.cpp)在移除背景后执行。用排序后的四个顶点 ID 标识一个有效体单元，改变体号、单元号或顶点顺序都不能重复积分。临时键排序不改变网格的顺序与定向。共用三点的相邻单元合法。该检查不能发现顶点 ID 不同但空间中交叠的体。

[PEC 检查](../../src/fem/PecConstraints.cpp)同时考虑显式电壁与默认外壁。端口三角片的三点键若又作为单侧外壁接地，会丢失部分迹，因此拒绝。端口与外壁可以共边。内部双侧材料界面与集总片重合、且未指定电壁时，仍按内部面处理。

## 配对和复核

- 有配对清单时用 `--input-pairing`，核验文件 SHA-256、设计、设置、频带和附着积分线。无清单时保留 `run.json` 的实际配对状态。单独记录有效体数、材料表、网格点数、保留四面体数、基阶、实际系统维数及各端口 AEDT ID、面号和方向。
- 为区分导入故障和求解故障，先查 [io_parser_tests.cpp](../../tests/io_parser_tests.cpp) 和 [端口验证](../validation/port-validation.md)。对矩形夹具核对两个端面、一个真空体、216 个四面体。端口三角形改变绕序后，同一物理积分线的方向和主模电压应保持一致。
- 用 [Direct](../algorithms/direct.md) 再核对频率、残差、复数 S 和实际输出范围。导入成功只证明通过了当前输入检查。
