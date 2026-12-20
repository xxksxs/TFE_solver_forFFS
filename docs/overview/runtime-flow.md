# 运行时数据流

以仓库中的 `IOStructure.aedt` 和 `current.ngmesh` 为例。它们对应同一工程。`wg_bp_filter.aedt` 需要另配滤波器网格。HFSS 的 CSV 或 Touchstone 文件只参与外部比较。配对清单、频率单位和默认值见 [CLI 参考](../cli-reference.md)。

## 一次求解经过哪些对象

```mermaid
flowchart TD
    Entry["main / wmain → runApplication"] --> Parse["parseOptions → Options"]
    Parse --> Begin["RunPublisher.begin 建立暂存目录"]
    Begin --> Read["runSimulation 记录运行环境和输入摘要"]
    Read --> Import["buildModel 解析 AEDT、NGMesh 和面映射"]
    Import --> Model["SimulationModel 构造拓扑、端口和有效频率表"]
    Model --> Factories["executeSweep 调用后端工厂与策略工厂"]
    Factories --> Context["strategy.run 取得频率表和 SweepContext"]
    Context --> Full["Direct 全阶求解"]
    Context --> Fitting["VF 全阶采样或拟合"]
    Context --> Reduced["AWE / GAWE / MGAWE / WCAWE / ALPS"]
    Full --> Data["SweepResult"]
    Fitting --> Data
    Reduced --> Data
    Context -.-> Live["运行中同步交付诊断、统计和可选场"]
    Data --> Write["writeResults 复核与写出"]
    Live -.-> Write
    Write --> Publish["complete 写时间、绑定摘要并发布目录"]
```

图中实线表示正常控制或结果交接，虚线表示策略运行期间的回调。帮助和错误可提前结束。策略分支只运行选中的一条。

### 1. 确定输入与有效配置

- [Windows 入口](../../src/main.cpp) 在 MSVC 构建中把 UTF-16 参数转换成 UTF-8。[runApplication](../../src/app/Application.cpp) 创建发布器并解析命令行。[组合校验](../../src/app/CommandLineValidation.cpp)先排除无法执行的选项。帮助路径在建目录前结束。
- [RunPublisher::begin](../../src/app/RunPublisher.cpp) 保存输出根目录，在其下创建独占的 `.bpfem-pending-*`，将 `Options::outDir` 改为本轮暂存目录并开日志。[runSimulation](../../src/app/SimulationRunner.cpp) 记录环境、命令、输入摘要和可选配对信息。
- [buildModel](../../src/app/ModelBuilder.cpp) 解析 AEDT 和 NGMesh，在导入后复查输入摘要，解析端口面、筛选有效表面并检查体材料。[preparePorts](../../src/app/PortSetup.cpp) 核实截面材料、积分线、模态和自由耦合的前置条件，注册波端口边界。PEC 消元后是否还存在有效耦合，留到[约束构建](../../src/fem/PecConstraints.cpp)时再检查。
- [prepareSweep](../../src/app/ModelBuilder.cpp) 利用 [buildFrequencies](../../src/core/Utilities.cpp) 得到实际输出网格。VF 诊断改用指定列表。`--sweep-points 1` 取频带中点，`--max-sweep-points 1` 优先取 Setup 频率。模型和频率已知后才能完成矩阵与通道校验，详见[策略与端口组合](../cli-reference.md#如何选择矩阵与端口方程)。

### 2. 选择方程与求解路径

[稀疏工厂](../../src/factory/SparseSolverFactory.cpp)选择后端和预条件，[扫频工厂](../../src/factory/SweepStrategyFactory.cpp)将配置转换为具体算法选项。`--sweep direct` 决定逐频全阶求解，`--linear-solver direct` 指定 PARDISO。看本次实际后端时读取 `linear_solver_backend`。模型引用、后端、迭代限制、日志和回调经 [SweepContext](../../include/bpfem/sweep/ISweepStrategy.hpp) 交给策略。

| 计算问题 | 源码入口 | 交接要点 |
|---|---|---|
| 普通全阶 | [DirectSweep](../../src/sweep/direct/DirectSweep.cpp)、[FullOrderPortSampler](../../src/sweep/FullOrderPortSampler.cpp) | 双通道使用工程激励。矩阵路径逐频组装一次，对每个物理通道施加独立单位入射。VF 也用全阶矩阵采样，训练、验证和输出频率各有用途 |
| 普通降阶 | [公共算子](../../src/fastsweep/)、[策略目录](../../src/sweep/) | 根据适用条件准备仿射分量、展开方程或端口观测，按策略构基或拟合，回到请求的输出频率。矩序、投影和判停规则见[算法映射](../architecture/algorithm-map.md) |
| 显式 TFE | [ModalSystem](../../src/tfe/ModalSystem.cpp)、[ModalDirect](../../src/sweep/direct/ModalDirect.cpp)、[ModalMgawe](../../src/sweep/mgawe/ModalMgawe.cpp)、[WcaweMatrix](../../src/sweep/wcawe/WcaweMatrix.cpp)、[ModalAlps](../../src/sweep/alps/ModalAlps.cpp) | 以模态坐标替换自由端口迹。WCAWE 用未缩放电场迹，其他分支按各自功率波坐标求值。显式 TFE 改变了全阶矩阵维数，降阶基又引入另一组坐标。写场前恢复原全局场编号 |

### 3. 从解向量到文件

1. 普通场通过 [ResultExtractor](../../src/post/ResultExtractor.cpp) 与模式耦合权重做投影。已有端口投影的策略可省去全场重构。单位入射矩阵的每个接收总波按本端归一化，仅在入射端扣一次单位波。显式模态分支也可以直接读出总波。传统双通道按工程首端口的非零复入射幅度归一化。
2. 对 $P$ 个物理信号端口，内部零基接收行 $i$、入射列 $j$ 对应 `values[j * P + i]`。[矩阵写出](../../src/post/OutputWriter.cpp) 列内按接收行递增，CSV 编号从 1 开始。二端口每频依次为 $S_{11}, S_{21}, S_{12}, S_{22}$。用 `s_matrix_ports.json` 对应 AEDT ID 与网格面，附加端接不占输出通道。
3. 诊断、基条件和 VF 数据经 [SweepOutputSink](../../include/bpfem/core/SweepOutputSink.hpp) 同步交付。注入的接收器优先，否则使用[目录适配器](../../src/post/SweepOutput.cpp)，空目录禁用文件交付。场用独立回调。矩阵默认不写场，选定一列写场不改变其他列的 S 输出。
4. 策略返回 `points` 或 `matrixPoints` 和统计。[writeResults](../../src/app/RunPublisher.cpp) 检查输出点数、频率顺序、必需诊断和请求的矩阵场。原生矩阵写入 `s_matrix.csv`，至少两通道时另写原生首列的 `s_parameters.csv`。参考面或阻抗变换另写 `s_matrix_calibrated.csv`。双通道只有返回末场向量时才写 `field_last.vtu`。字段含义见[输出约定](../primitives/output.md)。

## 成功与失败的边界

成功时 `complete` 关闭日志，写 `timing.json`，采集[输出及诊断摘要](../../src/core/RunReport.cpp)，先在暂存目录写 `run.json.pending`，再改目录名，最后改名为 `run.json`。目标已存在时尝试带唯一后缀的同级目录。按终端 `Output directory` 查本轮路径，核对 `result_directory`、`status=ok` 和文件摘要。**目录已出现仍可能处于发布中。**

捕获标准异常后，`fail` 尝试记录错误。尚未建目录时可能只有控制台消息。已有活动目录时尽力写 `run.crash.log`、失败计时和 `status=fatal` 的报告。写盘本身失败时可能缺文件。暂存目录、待发布报告、非零退出或不完整文件均不能当成成功结果。已发布结果还须独立检查真实残差、适用域和降阶误差。

## 时间和内存如何解释

| 观察量 | 取值边界 |
|---|---|
| `total_elapsed_s`、`peak_memory_mb` | [RunPublisher](../../src/app/RunPublisher.hpp) 在解析前开始计时，正常运行在结果写出与日志摘要后调用 `recordResources`。最终关闭日志、写时间和运行报告、目录改名在此后。内存字段按 $2^{20}$ 字节换算为 MiB |
| `phases` | `Frequency-domain solve` 从模型构造前开始，包含拓扑、端口准备、策略运行及期间的交付等。阶段末的峰值是进程截至该时刻的观测，无法单凭此值确定阶段内分配量 |
| `total_assemble_s`、`total_solve_s` | [报告写出](../../src/core/RunReportJson.cpp)累加逐频回调的时长。未提供分项时可能为零。降阶需同时看 `offline_build_s` 和 `online_sweep_s`，具体计时边界见[工程参考](../engineering-reference.md#结果目录与文件) |
| `problem`、`profile` | 记录全阶系统规模和分项墙钟时间。上三角槽位可能包含显式零。`null` 表示未观测。积分可能已计入装配，稀疏乘法可能已计入残差，不能重复相加 |
| `estimated_solver_peak_kib` | 后端可用时报告的估算。进程内存另由 [queryProcessMemory](../../src/core/Logger.cpp) 采集。Windows 读工作集及进程峰值，Linux 读 VmRSS/VmHWM，macOS 以采样时的驻留值填两项。均不含子进程树。进程内多次调用时历史高水位可能延续 |

核对释放点和并发要求见[生命周期](../architecture/dependency-direction.md)、[全阶数据与峰值](../architecture/ADR-001-solver-lifetime.md)。
