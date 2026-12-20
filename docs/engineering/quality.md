# 架构整合、C++ 质量与构建验证

本页比较 [工作树基线](README.md)和整合候选源码。物理定义和局限见[数学核验](math-review.md)，运行失败与精度失败的区别见[数值稳定性](../validation/numerical-stability.md)。证据目录名均相对于本机 `TFE-Direct/integrate20`。

## 规模与依赖

| 量 | 基线 | 交付构建源码 |
|---|---:|---:|
| 生产 C++ 实现及头文件 | 223 | 237 |
| 生产物理行 | 27,159 | 28,861 |
| 测试 C++ 实现及头文件 | 23 | 34 |
| 测试物理行 | 7,796 | 11,645 |
| 跨模块直接包含次数 | 283 | 307 |
| 不同跨模块方向 | 43 | 43 |
| 直接包含图查出的循环 | 0 | 0 |
| 重复文本窗口种类 | 89 | 12 |
| 超出首份的重复窗口数 | 94 | 13 |

统计命令为 `python -B integrate20/metrics.py <新的统计目录名>`，从 `TFE-Direct` 执行。历史结果在 `base`、`delSource` 的 `metrics.json`、`sources.csv`、`edges.csv`、`duplicates.csv`。物理行含空行和注释，扩展名为 `.cpp`、`.hpp`、`.h`，按 `src`、`include`、`tests` 分组。生产源去空行、整行 `//` 注释和预处理行，归一空白后取连续八行且至少 160 字符的相同窗口。滑窗可重叠，不能把窗口数当成重复行数或缺陷数。

新增检查和解耦增加了代码量。跨模块包含增加 24 处，其中 `app → core`、`post → core` 各增 4，`fem → core`、`io → core` 各增 3。没有引入新的模块方向。按[依赖规范](../architecture/dependency-direction.md)另检查公共头、兼容转发、方向与算法层文件操作。两项静态检查都不证明运行中所有权正确。

剩余 12 类重复窗口中，5 类位于两种装配的约束对角和图收尾，3 类是 GMRES/BiCGSTAB 的准备状态约束，4 类是 AWE、GAWE 和 MGAWE 的短输出循环。保留各自的离散对象、迭代工作区和计时边界。若下一次这些片段发生相同的缺陷，再按共同输入抽出函数。

## 复杂实现的处理

表中行数按同名主文件比较，新增文件另注。保留长文件的依据是算法的数据依赖和可单独测试的边界。拆分后的代码量不能算作删除。

| 实现 | 原行数 → 现行数 | 审查结论与复测 |
|---|---:|---|
| [LanczosPadeModel](../../src/sweep/alps/LanczosPadeModel.cpp) | 707 → 512 | 双侧递推、前瞻与投影检查留在构基文件。[响应、重构与极点](../../src/sweep/alps/LanczosPadeResponse.cpp) 独立 351 行。消除求留数时的一份特征向量矩阵副本。两种构建各 135 个模型、2,025 个参数点的正常浮点输出与拆分前一致，见 `padeprobe` |
| [VectorFitting](../../src/sweep/vf/VectorFitting.cpp) | 548 → 658 | 样本整理、频率缩放、通道及斜率排列、极点更新、固定极点求留数分开。保留列主序和共用极点。`vfwire` 对照乱序样本和 180 组拟合输出 |
| [AEDTParser](../../src/io/AEDTParser.cpp) | 464 → 532 | 按输入区段校验激励、模态和边界，材料转到 [AedtMaterials](../../src/io/AedtMaterials.cpp) 128 行。`contractfix/green2` 的 199 份去重输入中，183 份已接受输入签名一致，16 份原拒绝仍拒绝 |
| [ModelBuilder](../../src/app/ModelBuilder.cpp) | 403 → 207 | [PortSetup](../../src/app/PortSetup.cpp) 239 行集中实际模组、介质和几何检查。建模结束再确认是否具备激励和功率归一化，`dev/48integrated` 有正反输入对照 |
| [VfProbeSampling](../../src/sweep/vf/VfProbeSampling.cpp) | 469 → 472 | 分开看采样预算、拟合极点、校验点和覆盖条件。保留特定采样几何及保护条件，回归用 [VF 探针测试](../../tests/vf_probe_sampling_tests.cpp) |
| [GalerkinReducedModel](../../src/fastsweep/GalerkinReducedModel.cpp) | 479 → 511 | 稠密和稀疏端口共享建模入口，区分只含约化量的在线响应与需要整基的重构。拒绝未就绪、错维、过期数据，复验移动、复制与重建 |
| [ModalMgawe](../../src/sweep/mgawe/ModalMgawe.cpp) | 456 → 453 | 保留显式模态坐标、切比雪夫系数、残差矩和逐点投影。核对末次会话释放和多展开点符号分析，独立对照显式 Direct |
| [MgaweMatrix](../../src/sweep/mgawe/MgaweMatrix.cpp) | 377 → 378 | 保留外积端口的逐列秩与自适应扩基，复用矩阵读出、场坐标及回代计数窗口。列顺序与重构开关须单独验证 |
| [SweepDiagnosticsJson](../../src/post/SweepDiagnosticsJson.cpp) | 417 → 433 | 保留旧字段并核对非有限数、逐列最坏样本、有效解和目标超差的语义。计时和诊断绑定到本次运行，漏列或替换文件需拒绝 |
| [PolynomialPortMomentBuilder](../../src/fastsweep/PolynomialPortMomentBuilder.cpp) | 400 → 430 | 检查端口与级数项数、迹索引和场维数。保留高阶端口项在迹上组合，禁止跨模型重用槽号 |
| [VtuWriter](../../src/post/VtuWriter.cpp) | 458 → 264 | [VtuGrid](../../src/post/VtuGrid.hpp) 处理网格，场数组逐段写出。`vtu` 有 44 档 E/H 布局和字节对照。亚 Hz 同名输出有唯一文件名及频点清单 |
| [RunReportJson](../../src/core/RunReportJson.cpp) | 469 → 528 | 运行环境、选项、输入输出、计数与频点分别处理。`wire` 中 32 组状态的 64 个 JSON 在函数拆分前后字节相同。跨发布格式的新增字段不要求字节不变 |
| [NGMeshParser](../../src/io/NGMeshParser.cpp) | 360 → 458 | 延后到实际材料筛选后核对有效体组合，顶点次序不同的同一体仍报错。`meshfix` 对照 12 套实际输入和反例 |

## 生命周期和异常复验

[运行时数据流](../overview/runtime-flow.md)与[架构决策](../architecture/ADR-002-integration.md)描述具体持有者和复用界限。下列数据只说明可控故障点的行为。

- `iterlifetime` 的复制失败注入中，原先有 53 个位置会改变目标对象。修复后 Release 和 Debug 各 54 次均保持原值。移动源归空，迭代算子不再接受临时矩阵，尺寸变化后拒绝乘法。借用的同尺寸矩阵也不可原地换值。
- `dynfix` 覆盖单行与批量约束。修前有 6 个失败位置，修后已有对角无额外分配，缺对角的 3 个注入点均能保留右端与可见 CSR。另以密集参考核对 3,244 个小系统的 15,036 列。
- `independent_cpp` 在单模切多模时发现信号、完整模组和修订号可能分步更新。先复制信号、准备映射节点、再执行无异常移动。单独的 MSVC Debug 端口探针在 27 个注入点中由 5 个不一致变为 0 个。
- 同一复审还用 $\operatorname{diag}(2,4)$ 替换为 $\operatorname{diag}(3,6)$，右端为 $(6,12)^T$。统计触发 CSR 压缩失败时，旧直接因子可能给出 $(3,3)^T$。现在两后端拒绝旧因子，并允许重建成功后得到 $(2,2)^T$。分解前即可观测的失败系统仍计入尝试次数。详见 [分配回归](../../tests/input_allocation_tests.cpp)。
- 线程边界见[对象并发约束](../architecture/dependency-direction.md#并发边界)。单次装配中的任务分区、矩阵和日志不代表可从多个调用线程并行更换同一求解器、端口缓存或进程级外存前缀。

## 构建与测试证据

### 六个 Release 构建目录

在 Windows x64、MSVC 19.51.36248.0、Windows SDK 10.0.26100.0 的同一台机器上分别从新目录构建。使用 VS 生成器和 `cmake --build … --config Release --parallel 1`，编译器另设 `CL=/MP6`，项目调度与文件并行编译分别控制。表内时间仅为该次构建命令的墙钟秒数，不含配置和测试，不代表增量编译速度。基线从包含开发中 ALPS 的原工作树重建。交付版另加单后端两个配置，以区分可选后端的编译、链接及加载问题。

| 工作树及配置 | 编译时间 / s | CTest 通过／注册 | 编译警告行 | 配置警告块 |
|---|---:|---:|---:|---:|
| 基线原生 | 122.154 | 7 / 7 | 0 | 1 |
| 基线 oneMKL + MUMPS | 96.622 | 7 / 7 | 0 | 0 |
| 交付原生 | 83.385 | 25 / 25 | 0 | 0 |
| 交付 MUMPS | 106.931 | 26 / 26 | 0 | 0 |
| 交付 oneMKL，启用 ParaView 输出选项 | 107.678 | 34 / 34 | 0 | 0 |
| 交付 oneMKL + MUMPS | 93.745 | 35 / 35 | 0 | 0 |

原始文件见 `{base,delivery}/{native,mum,mkl,both}/Release-*-{summary.json,configure.log,build.log,ctest.log}`。独立脚本 `source_audit.py` 核对归档内逐文件字节、重新计算构建源码摘要并核对生成的头、程序摘要和 CTest 结果。警告按日志中的 `warning` 单词或“警告”逐行检索。基线原生的 1 处 CMake 警告来自给关闭的可选库仍传入路径，交付运行脚本按配置选择路径。因缓存、环境和测试目标已有变化，不从两次墙钟差宣称编译加速。注册条目可以含多轮计算或多种输入，且不同配置大量重叠，不能相加当成独立用例数。

| 身份 | 基线 | 交付 |
|---|---|---|
| 构建源码 SHA-256 | `74c50a5b2434b1cc8dd3bf990c2757994dbdc1dbd0056309b594623fd4349b84` | `e972e1fde56edc03906f7b062823fe2ecdfc65d6b17d967a34e8ef8fc8edf0bc` |
| 双库主程序 SHA-256 | `ac97058cb77ae2fba47f850ffb88ed11b8c82d2f572739d10b72127945202893` | `0c8d40b3b88cd715bd85fc1f53567d98723f5b8f5de92defc39f2c67b25482f4` |

构建源码只覆盖参与构建清单的 C++ 及 CMake 文件。原工作树及交付快照还含测试、脚本、文档等，两类摘要不能互换。单独重编可能出现新的程序摘要，重跑时记录真实值。

### 对运行环境和失败路径的检查

- `cmake-neg-del/summary.txt` 中的八条配置分支均符合预期。缺 ZMUMPS 头、库、指定 DLL，强制启用却禁用或找不到 oneMKL，强制原生使用不兼容的 Node 测试组合均拒绝。允许缺 oneMKL 及缺 Python 的配置分别按约定处理。测试缺项应对照 CTest 清单。
- `delivery/rt1.log` 对四个配置做 17 项实跑，12 个可用路径和 5 个缺后端的预期拒绝均吻合。包括 PARDISO 内／外存、MUMPS 内／外存和 BLR、GMRES、显式选择 SpMV 后端、场输出。当前测试能证实入口和实际后端，不能推导任意设备的外存性能或大矩阵压缩效果。
- `delivery/user_examples.log` 的 34 项含文档、命令行参考两项检查和 32 项程序运行，包含默认矩阵、默认自适应开关、旧参数别名及旧报告入口。`delivery/badInputs` 重放 5 组正常、20 组无效输入，12 组的处理与基线不同。
- `delivery/recoveries.log` 对结果文件、伴随元数据、计时、诊断和重命名逐处制造失败。写入失败返回非零，不能将残留的部分文件当成正式结果。两个并发写入和后续正常写入可分别完成，逐字节复核 18 个旧文件保持原样。
- `delivery/atomicity.log` 记录两后端及有无统计的四路拒绝旧因子，端口半更新 0 次。`delivery/invalid.log` 的 40 个谱参数探针中，25 个参数拒绝、12 个异常，余下 3 个为固定步数或未取得带外证据时返回完整基。返回完整基不能计作选模成功。

### Debug、地址消毒器和内存不足

由 `toolchain.py` 在 `delSource` 的独立解包副本上完成。`commands.jsonl` 有命令、日志、执行时间与退出码。以下验证与普通算例诊断并行，时间只用于看验证成本。

| 入口 | 观察 | 证据范围 |
|---|---|---|
| Ninja、MSVC Debug、原生后端 | 25 / 25，构建目录含中文与空格 | `checkDelninja/debug.log`。覆盖调试容器、接口断言、端到端与工具检查 |
| 无改动重建 | 0.859 s，仅执行身份检查，无翻译单元编译 | `checkDelninja/idle.log`。不据此保证不同生成器的耗时 |
| 只更新 `OutputWriter.hpp` 副本的文件时间 | 7 个翻译单元重编，含两个测试单元。构建用时 12.332 s | `checkDelninja/header.log`。源文件字节保持原样 |
| 原生 MSVC AddressSanitizer | 25 / 25，`/O1 /DNDEBUG /Zi /fsanitize=address` | `checkDelasan/suite.log`。不含外部数值库内部检测，无全覆盖泄漏保证 |
| 原生 `BUILD_TESTING=OFF` | 构建成功，未生成 `*_tests.exe`，程序帮助可执行 | `checkDelminimal`。检查最小构建对测试依赖的隔离 |

另以 Windows Job Object 限制新建求解子进程与其作业的提交内存。上限经回读确认后才启动计算。`oom/bounded_delivery.py` 与 `oom/delivery-cap` 的 13 个进程包括 3 个正常对照、7 个故障、3 个恢复。原生 GMRES 设 48 MiB，双库 PARDISO 和 MUMPS 设 96 MiB。频率数组和统计分配三路各两项，加 GMRES Hessenberg 工作区一项，全部在频域求解阶段以非零退出，留下失败诊断而未发布正常解。192 MiB 下重启的三路完整复数结果与各自故障前最大差均为零，原输入和既有目录未变。作业提交内存高水位中最大值为 89,268,224 字节。提交内存与进程工作集含义不同。禁止把大频点故障参数脱离内存限制直接运行。此处验证了当前受限进程可检测的分配失败，没有让整机耗尽内存。

## 头文件与静态分析

`quality/delNative` 和 `quality/delBoth` 从每个公共头单独建立空翻译单元。MSVC `/Zs /W4 /permissive- /std:c++17` 在原生和双库宏下分别通过 112 / 112，均未检出警告行。`quality/delTidy` 对 104 个生产翻译单元执行 clang-tidy，启用 `clang-analyzer-*` 和 `bugprone-*`。`quality/delOptional` 对含可选后端宏的 16 个单元在双库宏及 MKL ILP64 下复核。四个检查清单的项目源码和头文件摘要逐项匹配 `delSource`。

分析工具退出码均为零，仍有可供审查的诊断。`tidy_summary.py` 按路径、行、列、级别、检查名和消息去重。原生工程 62 项、双库复核 15 项，合并去重得到 70 项。第三方头与本项目分开记录。静态分析命令借用开发目录的生成头和已发现的库目录，不用于提交构建身份。

| 类别 | 去重项数 | 复核结果与边界 |
|---|---:|---|
| 相邻可互换参数 | 55 | 主要是频率、序号、尺寸、复数系数和回调参数。保持已有接口，检查参数传递、矩阵次序和[不对称波导](math-review.md)。后续新增接口优先使用已有配置类型，对同类型参数增加顺序敏感测试 |
| 可能逃逸的异常 | 7 | 5 个隐式构造、2 个捕获常量路径的闭包。`quality/move` 用相同项目头和常量路径闭包的最小复现，MSVC Release、Debug 均报告可移动和可复制，且两种构造均不具备 `nothrow` 保证。保留分配可能失败的语义，禁止武断添加 `noexcept`。该检查未逐一注入系统库分配失败 |
| 多级指针隐式转换 | 4 | [PARDISO](../../src/linalg/MklPardisoSolver.cpp) 的四个阶段都传入 `std::array<void*,64>` 的 `data()`。本机 `mkl_pardiso.h` 第 33 行要求 `_MKL_DSS_HANDLE_t`，在 `mkl_dss.h` 第 36 行定义为 `void*`。保留整个句柄数组的首地址，不传入第一个槽内保存的值 |
| 空异常捕获 | 3 | [日志析构](../../src/core/Logger.cpp)、[求解失败后的统计](../../src/app/SimulationRunner.cpp)、[分解失败后的清理](../../include/bpfem/linalg/FactorizedSolveSession.hpp) 都处于次级错误路径。保留原异常，正常写入和主求解失败仍须上报 |
| 结构体填充 | 1 | `SweepSettings` 的填充提示涉及字段顺序。它是每次运行的配置，未观察到按单元或频点大批复制，保持现有聚合顺序 |

本轮没有按全仓格式化或屏蔽审查规则来消除诊断。静态提示是后续复核入口，不能与[复现并整改的缺陷组](repairs.md)相加。Windows 下无完整线程消毒、外部 BLAS 与 Fortran 源码级检查，也未覆盖所有文件系统故障。
