# 已处理问题与回归入口

**计数单位是可单独复现的一类失效行为。** 同一问题的多个输入、多个求解后端、多个文件、重复报告和衍生断言只计一项。代码拆分、注释、性能改进、测试本身的错误及原有物理适用域不计。P0 代表可能错误出解、无效访问、破坏已有结果或把无效结果当成有效结果。P1 代表特定输入、重用、极限或异常路径中的可靠性问题。P2 代表运维、证据解读及维护风险。按这个口径列出 48 类修复。编号供审查，不代表改动先后。

证据路径相对于本机 `TFE-Direct/integrate20`。小组材料中的 `src` 是当时的隔离副本，当前实现以仓库为准。前期验证程序的版本与后续完整构建分开，目录关系见[本轮索引](README.md)。

## 输入、建模和有限元

| 编号 | 级别 | 失效条件及处理 | 回归和证据 |
|---|---|---|---|
| 01 | P1 | 非正或非有限容差、不可表达的阶数或矛盾选项进入后续流程。解析及配置阶段明确拒绝 | `application_tests`，`dev/native/Release-024641-ctest.log` |
| 02 | P1 | Windows 中文路径写入报告后无法按 UTF-8 解码。统一路径和报告边界 | `dev/cli-red1.log` 与 `dev/cli-after1.log` |
| 03 | P0 | 工程内端口、材料、激励或模态声明冲突，解析顺序决定模型。限定区段和有效激励，拒绝歧义 | `io_parser_tests`，`contractfix/green2` |
| 04 | P0 | 校准开关或数值部分解析、错误区段和 CAD 边号截断。核验完整字段及归属 | `refcal/review.md`、`s_matrix_calibration_tests` |
| 05 | P0 | 有效体内重复四面体可重复装配。按无向顶点集合查重 | `meshfix/verified.json` |
| 06 | P0 | 一个端口三角片被重复计入或退化片进入边邻接。统一几何和面片校验 | `fem/review.md`、`fem/review2.md` |
| 07 | P0 | 隐式外 PEC 面实际覆盖端口。核对外壁和端口归属 | `meshfix/verified.json`、`fastsweep_tests` |
| 08 | P0 | 空模或全受约束的端口仍发布全零响应。核对实际有效迹和激励 | `dev/empty-before2`、`dev/cli-pec-propagating-red.log` |
| 09 | P0 | 波端口耦合索引越界在声明结构时被静默忽略。写 RHS 和非零图前拒绝 | `fem/review.md`、`fastsweep_tests` |
| 10 | P0 | 替换端口时沿用旧多模、激励编号或稀疏图。校验面与索引，按耦合版本失效 | `fem/review.md`、`fastsweep_tests` |
| 11 | P1 | 多模替换中途分配失败只改了半份缓存。先预备再提交两个映射及修订号 | `independent_cpp`、`input_allocation_tests` |
| 12 | P0 | 解析矩形方向受内部节点分布影响，造成截频错误。改由实际边界定位并验证形状 | `fem/review.md`、`fastsweep_tests` |
| 13 | P0 | 非法磁导率被静默改写。材料及单元计算检查物理有效性 | `fem/review.md` |
| 14 | P0 | 原生端口本征问题以绝对垫值改变质量矩阵或掩盖非正定。按矩阵本身检查主元 | `fem/review2.md`，独立端口参考 |
| 15 | P0 | 尚未实现的边界在仿射组装可能漏拒绝。与直接路径统一显式拒绝 | `affineguard`、`fastsweep_tests` |

## 线性代数与后端状态

| 编号 | 级别 | 失效条件及处理 | 回归和证据 |
|---|---|---|---|
| 16 | P0 | 固定 CSR 图的行偏移、列范围、顺序或累计容量不合法。入口校验和受检索引转换 | `lin/review.md`、`sparse_solver_tests` |
| 17 | P0 | 非零 Dirichlet、上三角反向耦合或别名导致约束修正不完整。保存规定值并校正两侧 | `lin`、`dynfix/densegreen` |
| 18 | P1 | 动态约束缺对角时分配失败已改变 RHS 或矩阵。先准备所有对角再改值 | `dynfix/verified.json` |
| 19 | P1 | 稀疏矩阵移动或复制失败后维数、行图和 CSR 状态不同步。明确移动源和强复制保证 | `iterlifetime/verified.json` |
| 20 | P0 | 迭代算子借到临时矩阵或尺寸已变的矩阵。拒绝临时量并检查维数 | `iterlifetime`、`sparse_solver_tests` |
| 21 | P0 | 没有参与乘积的空列可掩盖解中的 NaN 或 Inf。验算原系统时检查解分量 | `lin/review.md` |
| 22 | P0 | 预条件器或局部求解器返回错长向量、空对象或确定失败。统一迭代输入输出检查 | `dev/both/iter-red-test.log`、`lin/review.md` |
| 23 | P1 | PARDISO 分析失败后第三方资源可能残留。失败同样执行释放及状态复位 | `lin` 的故障注入、`sparse_solver_tests` |
| 24 | P0 | 替换为非法矩阵或统计阶段压缩失败时仍可调用旧因子。两条路径均令旧分解失效 | `dev/both/invalid-system-red-test.log`、`independent_cpp` |

## 降阶、拟合和数值诊断

| 编号 | 级别 | 失效条件及处理 | 回归和证据 |
|---|---|---|---|
| 25 | P1 | 极大、极小向量范数溢出或下溢，错长内积仍可计算。异常尺度走稳定路径，长度不符拒绝 | `rom/review.md`、`mgstudy` |
| 26 | P0 | 端口级数、场维数、矩阵或基不一致仍进入投影和矩递推。入口检查尺寸及有限性 | `rom/review.md`、`fastsweep_tests` |
| 27 | P0 | 离线对象重建失败后仍可读旧解，移动后仍标为就绪，副本引用原持有者。清理状态并保留对应代的仿射系统 | `dev/both/model-copy-red-test.log`、`modelguard` |
| 28 | P1 | AWE 双倍阶、WCAWE 三角块及双侧 Lanczos 列数等索引不可表示。计算和分配前检查 | `rom/review.md`、`romlife/review.md` |
| 29 | P0 | AWE 以非传播展开点的零激励外推传播响应。提前拒绝该无效展开 | `numerics/cross`、`dev/awe-cutoff-red.log` |
| 30 | P0 | Lanczos 把旧模型的基引用作为新起点，清空原对象后再使用。先保存起点 | `modelguard`、`fastsweep_tests` |
| 31 | P0 | 三对角消元遇小主元可给出有限但明显错误的坐标。用原方程检验，触发已有选主元路径并重新检查 | `modelguard/check` |
| 32 | P1 | 一维截断差在未构建、非有限参数或极点处仍为零。先验证完整响应可求 | `padeprobe/before`、`padeprobe/green1` |
| 33 | P0 | Lanczos 低维坐标有限，最终组合场却溢出。验算最终场和失败后恢复 | `padeprobe`、`fastsweep_tests` |
| 34 | P0 | ALPS 复用选模器时沿用上一轮已接受结果。重置状态并保留本轮回退证据 | `spectral/review.md`、`rom/review2.md` |
| 35 | P1 | 缺少完整频带的单点离线接口请求自适应时静默按固定模型运行。明确拒绝不支持的组合 | `spectral/review.md` |
| 36 | P0 | 不可映射的零频根或溢出的 Ritz 归一化分母造成假收敛。检查正频率、有限性与尺度 | `spectral/review.md` |
| 37 | P1 | 端口拟合失败留下局部可用的系数或半成品模型。失效后保留失败原因 | `romlife/review.md` |
| 38 | P0 | VF 将导数数值权重当成观测类型，可能混淆数据与斜率。独立记录类型和单位变换 | `rom/review3.md`、`vector_fitting_tests` |
| 39 | P1 | 非共轭极点或失效模型可进入 VF 增益及求值。检查极点配对、序列尺寸和状态 | `rom/review3.md` |

## 发布、对照与构建

| 编号 | 级别 | 失效条件及处理 | 回归和证据 |
|---|---|---|---|
| 40 | P0 | 结果读出跳过缺失自由度，或 VTU 在检查前截断文件。先核对场、网格和频率，失败保留原文件 | `vtu/review.md`、`application_tests` |
| 41 | P1 | 异常记录、析构输出或分配失败掩盖原始错误。修正失败传播和发布边界 | `oom/review.md`、`dev/both/console-red-test.log` |
| 42 | P0 | 真实残差缺测、非有限值和多入射的错误归并可导致错误状态。分开记录最坏列、频点和判据 | `dev/native`、`near_cutoff`、`run_profile` |
| 43 | P1 | 复用后端时按累计数报告本次回代，或分批调用重复计数。按本次工作区间归并 | `rom/review2.md`、`run_profile` |
| 44 | P0 | 同名 S、计时、诊断和逐列文件之间错配。发布与读取端校验身份，旧档明确列出缺证 | `evidence`、`review_tools/diagnostics_swap-green.log` |
| 45 | P1 | 声明的场文件缺失、空文件或低于 1 Hz 的文件重名。归档及实测校验清单，单独 S 对照限制比值 | `publication`、`dev/field-red.log`、`dev/field-green.log` |
| 46 | P0 | 跨软件比较误读单位、覆盖参考列、跨陷波合并带宽，或 Touchstone 头不匹配。校验列、物理量与采样区间 | `review_tools`、`assets`、`hfss_csv`、`touchstone_headers` |
| 47 | P1 | 运行环境、精度预算或验收结果不同仍产生自动性能比值。保留误差和原始观测，明确排除理由 | `reproenv`、`dev/tol-real`、`run_comparisons` |
| 48 | P1 | 重配后沿用旧测试、选错 MKL 或复制冲突 DLL。更新注册、尊重指定安装、复制前预检 | `buildguard`、`cmake-neg-del`、`runtime_staging` |

部分项目还修复了非数值性的提示、表头和文档问题，不再另行计数。需要人工判断的物理约定和未验证范围见[技术债与使用边界](technical-debt.md)。
