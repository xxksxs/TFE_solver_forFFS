# 两个版本的性能与内存对照

一次可比实验需要配对输入、相同工作量、相同误差要求和安静的运行时段。先用[精度验证流程](../validation/validation-workflow.md)确认物理与数值口径。实测数据从[工程记录](../engineering/README.md)进入。

## 最小配对

需要 Python 3.10+，以及相同后端的两个 Release 程序。在仓库根目录运行[单模夹具准备步骤](../algorithms/README.md#最小配对算例)以获得 `$aedt`、`$mesh`。下面用同一程序自对照检查流程。正式比较时将 `$ref`、`$test` 指向分别冻结的程序。小夹具只用于核验记录与身份，时间太短，无法据此估计大型工程提速。

```powershell
$ref = (Resolve-Path '.\build_pardiso\Release\bp_fem_solver.exe').Path
$test = $ref
$measure = Join-Path $PWD ('tmp\measure-' + [guid]::NewGuid().ToString('N'))
python -B scripts/benchmark_pair.py $ref $test --threads 4 --rounds 3 --out $measure --max-s-error 1e-10 -- `
    --aedt $aedt --mesh $mesh --basis-order 0 --sweep direct --sweep-points 5 `
    --port-method numerical --s-output matrix --no-write-all-fields --linear-solver direct
if ($LASTEXITCODE) { throw 'Paired benchmark failed' }
Get-Content "$measure/summary.json" -Raw -Encoding UTF8 | ConvertFrom-Json
```

- [配对入口](../../scripts/benchmark_pair.py)接管 `--out`，要求新目录，单轮顺序为参考、候选，下一轮反向。每次启动全新进程。首轮保留，不能推断操作系统缓存已清空。
- `plan.json` 写入参数、线程预算、程序摘要和轮数。每轮保留 `launch.json`、`process.json`、`console.log`、结果文件、`outputs.json` 与 `comparison/`。汇总见 `runs.csv` 和 `summary.json`。
- `--max-s-error` 是全带所有端口逐项复数差模的上限。示例值针对同一程序。正式门限由数值目标决定。可选 `--max-time-ratio` 和 `--max-peak-ratio` 限制两端中位数的比值。缺少可比证据时查看 `timing_exclusions`，不能把缺项填作零或算成达标。
- [CTest](../../tests/benchmark_pair_tests.py)只检查配对、顺序、单位、输出和越限行为。机器波动较大，自动化单元测试不强制执行固定速度目标。

### 如何读配对状态

`summary.json` 的 `status` 按下面表格从上到下取首个适用值。即使进程退出码为零，也要核对覆盖范围、排除原因以及是否设置了门槛。

| 值 | 含义 |
|---|---|
| `limits_failed` | 设定的误差或比值门槛超限，或要求了时间、峰值比却缺少可比证据。进程以失败退出 |
| `timing_excluded` | 未出现上述超限，但存在 `timing_exclusions`。保留原始观测和精度对照，`ratios` 留空 |
| `limits_met` | 已设置的至少一项门槛通过，且没有计时排除项。没设置的指标没有自动达标 |
| `observations_only` | 未设任何门槛，仅记录观测 |

独立比较还会核对线性容差、名称以 `Tolerance` 结尾的各项精度设置、最大迭代数和 VF 全阶求解预算。设置不同或只有一方记录时，保留 S 对照和原始观测，取消自动比值。算法阶次、实际残差和收敛目标须分别判读。两边设置相同本身不证明达到了相同的准确度。

VF 拟合运行要看 `fit_accuracy` 与非空校验频率。`adaptive-probe` 还需 `fit_assessment=met`，覆盖、秩和控制点三项均通过。极点迭代达到上限与响应不达标分别记录。未验收或明确超差时保留复数误差和原始记录，不发布等精度比值。单独用于全阶频率参考和导数核验的任务没有拟合步骤。全阶原系统的真实残差目标若未达到，其他快速扫频的时间和峰值比也按排除原因处理。

输入缺失、重复轮次、非法数值和不完整矩阵会使流程失败。如果没有最终汇总，检查最近的 `process.json` 和控制台记录，勿直接从已完成的半数轮次取中位数。旧版缺少发布时的附属文件绑定时，保留程序路径、原始观测和外部独立核验，避免拿今天计算的摘要回填旧报告。

### 同一程序重复仍有差异时

1. 先调出每轮的 `threads`。确认 OpenMP、oneMKL 及 PARDISO 线程上限，看 `thread_warnings`。`MKL_DOMAIN_NUM_THREADS` 可能覆盖全局域设置，`OMP_THREAD_LIMIT` 可能进一步限流。设置的线程上限与瞬时在用核心数是两种数据。
2. 检查两端的 `MKL_CBWR`。固定输入、编译配置和物理模型，先在同一版本重复，再做跨版本配对。数值验证可临时让两个程序均在单线程下运行，或者单列一批启用条件数值可复现模式的实验。两个程序必须使用相同的设置。不能拿单线程的基线与四线程的改版报告节时。
3. [Intel 对 PARDISO 的说明](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2025-2/pardiso-iparm-parameter.html)列有专门前提。以 C 下标计，`iparm[33]` 在分析阶段生效，要求内存内模式和非并行嵌套剖分，并注意随机数状态以及多个分析过程的并发限制。[MKL_CBWR=AUTO](https://www.intel.com/content/www/us/en/docs/onemkl/developer-reference-c/2026-0/setting-the-environment-variable-for-conditional.html) 请求按本机分派的条件可复现模式。环境原文仅能证明传入的值。它不能单独证明第三方库已满足所有条件，也不能保证多个平台间逐位一致。求解器不自动启用。
4. 排查时先区分全阶矩阵、右端、每步解向量、保留方向及最终投影。相同的非零元数和条件数不证明矩阵相同。若差异先在全阶解出现，又在接近相关的方向上放大，应补同网格 Direct，保留不利点及同一版本的重复范围。不要只按最接近参考的一轮判断。

## 计量边界

| 字段 | 含义 |
|---|---|
| `wall_s` | 外部从启动到子进程退出，含 DLL 加载和退出，文件散列复核在窗口外 |
| `total_elapsed_s` | 程序自身测得的总时间。以本次 `timing.json` 的阶段为准 |
| `frequency_domain_s` | 频域求解阶段，含该阶段内执行的装配、分解、回代和扫频。按开关还会执行场回调或残差诊断。不能再与阶段内分项相加 |
| `offline_build_s`、`online_sweep_s` | 各策略定义的离线建模与在线求值。对照[算法](../algorithms/README.md)与日志确认所含内容 |
| `peak_working_set_gb` | `peak_memory_mb` 是 MiB。按 $2^{20}/10^9$ 转为十进制 GB。Windows 记本进程工作集高水位，阶段结束时读到的累计峰值不能定位瞬时分配点 |

## 与 HFSS 对照时的计量边界

上面的脚本适用于同后端程序配对。[比较器](../../scripts/compare_runs.py)发现后端不同或未记录时会列出 `timing_exclusions`。跨软件请单列如下信息，先按[逐频散射参数验证](../validation/s-parameters.md#先确认可以比较的样本)核对参考面、归一化、频率、全部入射列与输出范围，再按[HFSS 比较](../engineering-reference.md#hfss-比较)选幅值或可校准的通道。精度对照与等工作量计时分别判定。

| 指标 | BP-FEM | HFSS |
|---|---|---|
| 扫频耗时（s） | 取 `Frequency-domain solve`，记录该阶段内的场回调和诊断。若分进程逐列求解，所有实际入射的时长相加 | 记录设计、Setup 和 Discrete、Fast 或 Interpolating 类型。若 Profile 单列 `Frequency Sweep`，只取该段，制网、自适应和数据导出另计。缺分段时标为未分离 |
| 全程耗时（s） | 分列程序内总时间和外部墙钟，见[时间与内存](../primitives/output.md#时间与内存) | 明确启动、读工程、求解、保存和退出哪些阶段在计时内。只取到扫频记录时不填全程耗时 |
| 峰值与进程范围 | Windows 取本求解进程采样时的累计工作集峰值。多次串行入射取各进程峰值中的较大者，保留每列原值 | `hf3d` 求解进程、整棵进程树和 Profile 报告值分别记录。注明监测起止、采样间隔、子进程范围与原单位。进程树取各采样时刻同时在用的工作集之和的峰值，不能相加各进程历次峰值 |

十进制 GB 按字节数除以 `10^9`。保留原始 MiB、KiB 或库内估算标签。若计时阶段、峰值定义、实际求解列数、网格或精度预算无法对齐，保留原始观测和差异说明，避免据此给出同条件加速比或节省率。

## 判读降阶和场输出

`compare_runs.py` 的每一方及 `benchmark_pair.py` 的每一轮均保留 `stopping_reason`。对 ALPS 同时检查 `alps_port_degree`、`lanczos_block_steps`、`alps_selection_status`、`alps_selection_accepted`、`alps_selected_count`、`alps_background_count` 和实际 `rom_dimension`。选模不通过的有效输出可以使用完整基。候选数和背景数描述选择过程，只有确认接受的情形才用于解释压缩结果。未记录字段保持为空。

独立比较仍可读取仅存 S 的副本。若报告声明的场文件不全、为空、频率或入射与列表不符，自动比值取消。配对实跑和归档直接拒绝此类交付。清单只能证明声明与输出路径一致，场内容还需用当轮 `outputs.json` 或归档摘要核验，不能凭非空推断场值正确。未声明场输出的历史目录不反推文件名。

## 工程复测

1. 附上程序与实际载入依赖、工程、网格、配对清单及参考的摘要。记录编译器、整数宽度、端口、基函数阶、输出频点、场输出和诊断开关。HFSS 网格生成和自适应耗时另列。
2. 完整矩阵须对每个端口实际施加入射。不得从首列推算全矩阵用时。展开次数、全阶频点、分解次数、回代列数、批量库调用数和输出频点分开记录。
3. 用相同线程上限和相同求解预算交替串行，至少三轮记录极值与中位数，保留失败、回退和不利点。线程上限不代表实际同时使用的核数。切换批宽、排序、外存或 BLR 时单开对照。
4. 对照全部复 S、列功率、互易性、真实残差、迭代精化和停止原因。场输出开关相同仍需检查实际文件。若跨版本缺少记录绑定，另列能直接读取的量和证据边界。
