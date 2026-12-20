# 输出文件、单位与结果身份

从程序打印的 `Output directory` 进入本次结果。先查 `run.json`，再选数据。目录名、曲线形状和 CSV 修改时间均不足以确定输入身份。选项见[命令行参考](../cli-reference.md)，计算口径见[端口与归一化](../algorithms/ports.md)，波导参考见[验证索引](../validation/README.md)。

请求的矩阵场在 `options.matrixFieldsRequested` 和 `fieldIncidentChannel` 中记录，未请求时可省略。`vfDiagnosticFrequenciesHz` 是逗号分隔、按双精度回读的指定诊断频率列表。为兼容旧档，`wcaweExpansionFrequencyHz` 仍保存收到的请求值，实际单点取值查 `diagnostics.json` 的 `expansion_frequencies_hz`。

## 发布边界

[RunPublisher](../../src/app/RunPublisher.cpp) 在 `--out` 根目录中创建独立的 `.bpfem-pending-*`，导入、求解、写结果和核对身份都在这里完成。成功发布到 `result_*`，同名时生成新后缀。以目录中最后落盘的 `run.json` 和 `status=ok` 作为完整发布的必要条件。目录重命名与最终报告改名是两个操作，读者应等待最终文件出现。

失败时优先查看标准错误和 `[fatal]`。已进入暂存的运行尽量保留 `run.log`、`run.crash.log` 和 `status=fatal` 的运行与计时报告。失败前完成的直接分解与回代仍可能计数。参数解析阶段可能尚无目录。异常运行、缺少最终报告或校验失败的目录均不得用作成功样本。`status=ok` 只说明程序完成了配置的工作，真实残差的 `unmet`、降秩和自适应回退须另查。

成功发布前会确认 `run.log`、计时文件和必要诊断是常规非空文件。非 VF 完整矩阵逐入射要求 `diagnostics.json`，WCAWE 还要求相应的 `basis_condition.csv`。求解期间已写出但随后消失的声明场也会阻止发布。任务结束前不要从暂存目录移动文件。事后完整性检查还需使用归档清单。

若兼容输出已留下求解统计、尚未提取散射参数便失败，`s11_db`、`s21_db` 给出 `null`。历史失败报告中的零值不能解释成实际的 0 dB。字段 `has_linear_solve_statistics` 区分真实线性求解和仅有降阶采样的数据。

端口名与配对清单元数据使用 UTF-8。导入器只检查参与输出的端口标签和清单中的非注释字段，不会整体转码含二进制的 AEDT。编码错误时按报告给出的端口 ID 在上游重新导出。

列功率偏差 `max_power_deviation` 为 $\max_{f,j}|\sum_i |S_{ij}(f)|^2-1|$。正超量 `max_passivity_error` 为 $\max(0,\max_{f,j}(\sum_i |S_{ij}(f)|^2-1))$。Direct 矩阵的汇总取所有入射的最坏值，每列明细见 `incident_j`。有损介质出现非零偏差和零正超量可以与物理吸收一致。只有开放的传播通道都纳入、模型无损且归一化匹配时才将偏差作为守恒误差。未测量的字段保留 `null`，额外的叠加入射无源性检查见[复数比较](../validation/s-parameters.md)。

## 频率和通道

| 文件 | 适用条件 | 约定 |
|---|---|---|
| `s_parameters.csv` | 双通道或至少两端口的矩阵兼容输出 | 每频一行。`freq_Hz,S11_real,S11_imag,S11_dB,S21_real,S21_imag,S21_dB`。矩阵时取原始第一列的前两项 |
| `s_matrix.csv` | `run.json` 的 `schema=4` | `freq_Hz,receive_channel,incident_channel,S_real,S_imag`。逐频、逐入射列、列内按接收顺序，每频必须有 $N^2$ 项 |
| `s_matrix_ports.json` | 完整矩阵 | `channels` 中的一基通道号、AEDT 端口 ID、端口名、网格面、模序、截止 Hz、类型、极性、参考面及可用变换参数。AEDT ID 可从 0 开始，不能直接代入通道下标 |
| `s_matrix_calibrated.csv` | 启用了支持的参考变换 | 端口去嵌或参考阻抗变换后的独立表。原矩阵和兼容表保留原始参考面与归一化 |

`Sij` 表示入射 $j$、接收 $i$。内部列向量按零基索引 `j*N+i` 存储，公开通道从 1 起。两端口每频依次为 $S_{11},S_{21},S_{12},S_{22}$。原矩阵在网格端口面按 1 W、0 度分别入射，各列实际计算。兼容模式按工程首端口激励及其幅相归一化。真空兼容路径在无传播功率归一化的频点可能给零占位，不能据此推断吸收或隔离。跨软件先核对模态、极性、参考面和阻抗。幅值 dB 写作 $20\log_{10}\max(|S|,10^{-300})$，精确零显示为 −6000 dB。比较用复数实虚部，避免从显示值反推。

普通波端口接收用同一离散质量投影 $g=M_p e_p$ 和场自由度的双线性积，再除以该端口功率因子。全场向量含一阶面自由度，缺失所需分量或出现非有限投影时报错。显式 TFE 用紧凑解的端口系数或电迹系数的对应归一化。扣除入射项一次，只有对角元需要扣除。详见 [ResultExtractor](../../src/post/ResultExtractor.cpp) 和[显式 TFE 说明](../optimization/transfinite-element/README.md)。

## 报告字段

| 文件或字段 | 解释 |
|---|---|
| `run.json` | `schema=3` 是兼容双通道，`schema=4` 是完整矩阵。顶层还有 `s_output`、`sweep_strategy`、`linear_solver_backend`、`effective_preconditioner`。本轮以新增可选字段保持原版本。旧档缺失字段须记为未知 |
| `inputs`、`input_pairing` | 读取的 AEDT 与网格路径及 SHA-256。`matched_manifest` 说明与本次提供的配对清单一致，仍需核实清单来源。`unverified` 表示没有此项证据 |
| `provenance`、`build`、`runtime`、`threads` | 提交与工作树标志、编译时源摘要、程序摘要、编译器和选项、可用库版本、线程上限和环境。源码摘要覆盖[构建清单](../../cmake/BuildProvenance.cmake)中的源码、头文件和 CMake，不含外部工程、测试和论文。无 Git 元数据的副本可为 `unknown` |
| `argv`、`cmdline`、`cwd`、`options` | 优先用原始参数数组重建含空格命令，文本仅便于阅读。`options` 给展开后的设置。重放必须另设 `--out`，不要复用报告里暂存期间的输出地址 |
| `problem` | 有效四面体数、几何边数、原始棱元总自由度、局部宽度、物理端口数、有效输出阶数。`system_count` 与 `system_rows_min/max` 记录受监测全阶系统，`stored_upper_entries_min/max` 是复对称上三角结构槽数，可能含显式零。与全存储非零元、因子条目及 ROM 维数不同 |
| `sweep[]` | 按输出频率排列。`has_linear_solve_statistics` 区分有底层实解记录的频点与仅在线采样。不可把占位的 0 秒、0 次迭代视作零代价全阶求解 |
| `outputs` | 原始矩阵、端口表、兼容列、校准矩阵及适用的 VF 数据摘要。`sidecars_sha256` 绑定计时、根诊断、分列诊断及基条件表。不覆盖 VTU、日志或报告本身 |
| `diagnostics.json` | 降阶模型、展开点 Hz、局部阶数、实际维数、递推与正交化、停止原因和残差。`incident_i/` 为入射列 i 的单独记录，具体字段由算法决定。VF 的训练、检查、导数与模型文件见 [VF](../algorithms/vector-fitting.md) |
| `timing.json` | 独立计时摘要，和 `run.json` 共用一次运行的计数。`profile` 是已插桩操作的累计计数与时间，嵌套项可以重叠 |

### 线程与可重复性

`threads.environment` 保存 `MKL_NUM_THREADS`、`MKL_DYNAMIC`、`OMP_DYNAMIC`、`BPFEM_WCAWE_BATCH_WIDTH`，本轮再记录 `MKL_CBWR`、`MKL_DOMAIN_NUM_THREADS`、`OMP_THREAD_LIMIT`。空串表示未设置或值为空。OpenMP 线程预算另存为 `threads.omp_num_threads_env`。域上限、进程环境、库实际执行时可用线程和瞬时并行度要区分。原始环境值不能单独证明已启用条件数值可复现模式。

[配对程序](../../scripts/benchmark_pair.py)核对记录与启动计划。历史版本若完全缺少新增的三个字段，可继续对照复数数据，计时汇总保留原始观测和排除理由。只缺其中部分字段或值与启动设置不符视为证据不一致。不要将未记录的历史值当成默认值。

### 完整性检查

发布前复核已记录的 CSV 与 VF 诊断文件。读取路径见 [run_output_identity.py](../../scripts/run_output_identity.py) 和 [compare_runs.py](../../scripts/compare_runs.py)。新格式在 `run.json` 顶层给出 `sidecars_sha256`，与 `outputs` 同级。

- 非 VF 的完整矩阵每个入射都应有一份成功的 `incident_i/diagnostics.json`。WCAWE 还要求每列的 `basis_condition.csv`，兼容双通道路径则在根目录。不能同时删除文件和对应键规避检查。
- VF 发布一份矩阵模型。检查训练、校验和按需启用的探测数据及模型诊断的一致性。以实际取样为准。没有探测结果不应伪造空探测行，也不应把逐列算法的附属文件混进 VF 目录。
- 原始 S 与校准 S 分开核对。参考面平移、目标阻抗、通道和校准表的存在性应相互一致。对照时先确认使用的表与参考定义。原始矩阵匹配不代表校准矩阵也匹配。
- 旧格式兼容读取时须注明 `sidecars_bound=false`。缺少附属证据、`status` 不成功、残差精度未达到为三种不同情况。文件摘要有助于发现损坏和错配，不能独立证明工程配置或物理参考正确。

### 时间与内存

`total_elapsed_s` 取进程内运行起点到导出结束、资源采集处的单调时钟差，含导入与实际场输出，不含最后写计时、摘要及发布改名的全部成本。外层进程墙钟另外测量。`phases` 的 `Project import`、`Frequency-domain solve`、`Result export` 和 `Completed` 分段由日志设置。频域阶段包括算法内装配、降阶、求解及在该阶段触发的逐频场回调与诊断写盘。`offline_build_s`、`online_sweep_s`、投影和正交分项按各算法内部边界统计，不保证和等于总耗时。Direct 的逐频装配和求解见 `sweep`。HFSS 的剖分、自适应与其他软件的工程导出不属于这些计时。

`symbolic_analysis_count`、`numeric_factorization_count`、`factorized_rhs_solve_count`、`factorized_solve_call_count` 和 `batch_rhs_max` 分别是全局直接后端的分析、分解、右端向量、调用和最大批宽。一次调用可解多列，精化会追加右端项。局部预条件分解、在线稠密方程与共享基维数另计。参阅[线性后端](../architecture/solver-selection.md)。

历史字段 `peak_memory_mb`、`end_current_mb`、`end_peak_mb` 采用 MiB，即 $2^{20}$ 字节。十进制 GB 乘 $2^{20}/10^9$。Windows 读当前进程工作集及到采样时为止的累计峰值，不能把累计峰值当成该阶段独有的峰值。`estimated_solver_peak_kib` 为后端估算，单位 KiB。平台差异见 [Logger](../../src/core/Logger.cpp)，macOS 路径以当前驻留量填充峰值字段。

### 怎样判断误差

`residual_samples` 保存 Hz、真实绝对/相对残差、适用的 Taylor 相对残差、零右端与接近截止标记。根级逐频各指标独立取最坏列，两个最大值可能来自不同列。需要成对数据时查 `incident_i/diagnostics.json`。`maximum_sampled_true_relative_residual` 只反映已计算的真实残差样本。缺失指标或不可用值可能为 `null`。`true_residual_acceptance` 与 `unmet_frequencies_hz` 描述报告阈值的满足情况，不触发补阶、自动回退或删除结果。显式 TFE 的 MGAWE 与 ALPS 用紧凑方程无穷范数，Direct 线性验收用原系统二范数，跨口径不能直接排名。`near_cutoff` 以有效 $k_c^2$ 与 $k_0^2$ 的相对距离不超过 $10^{-8}$ 标记，独立于 VF 导数保护带和传播判别。

## 场文件与复核入口

`matrix_fields` 与 `legacy_fields` 记录适用场文件的相对路径和实际频率。矩阵场是选择的单个入射通道，`fields/incident_N/field_i.vtu` 使用输出序号；双通道逐频文件按整数 Hz 命名，碰撞时追加序号。兼容末频场为 `field_last.vtu`，须有算法返回的场向量。新运行在实际写出时另加 `legacy_last_field`，即便没有逐频场也必须保留这份文件。旧运行未声明时单列核查。场的数量和插值说明见[场可视化](../validation/field-visualization.md)。

使用 [compare_runs.py](../../scripts/compare_runs.py) 对比两次求解，使用 [compare_s_matrix.py](../../scripts/compare_s_matrix.py) 核对 HFSS，使用 [archive_run.py](../../scripts/archive_run.py) 归档。校验失败先回看发布目录、程序和输入摘要。不要手改 CSV、复制另一批的 JSON 或只用目录名作配对。哈希可发现文件错配，不能代替可信来源的签名。
