# Direct 全阶扫频与对照口径

`--sweep direct` 在每个实际输出频点求解该端口方程的全阶离散系统。`--linear-solver direct` 单独指定稀疏后端为 PARDISO。选择 GMRES、BiCGSTAB 或 MUMPS 后，逐频全阶策略仍可称作 Direct。输入默认值见 [SimulationConfig.hpp](../../include/bpfem/core/SimulationConfig.hpp)，后端分流见[求解器选择](../architecture/solver-selection.md)。禁止用程序名或策略名代替运行报告中的实际后端。

## 方程与分支

使用相同网格、基阶、端口、参考面、归一化和输出频率的 Direct，可作为降阶误差基准。数值主模和同一数值主模的显式 TFE 具有不同离散空间。对普通外积模型应配普通 Direct，对显式 TFE 模型应配显式 TFE Direct。两者之间的差异包含端口离散效应。

| [DirectSweep::run](../../src/sweep/direct/DirectSweep.cpp) 的分支 | 右端与求解 | S 和场的恢复 |
|---|---|---|
| 普通 `legacy` | `FEMAssembler::assemble` 逐频形成普通场矩阵及工程激励。首端口正功率且相位有限，其余端口无正入射。每频点调用一次稀疏求解 | [ResultExtractor](../../src/post/ResultExtractor.cpp)按工程复入射归一，提取 S11、S21。Direct 单物理端口须用矩阵 |
| 普通 `matrix` | [solveDirectMatrixSample](../../src/sweep/FullOrderPortSampler.cpp)先装配第一个单位右端和全部端口载荷，后续列用 `buildUnitPortRhs`。各列共用同一频点的矩阵 | $S_{ik}=m_i^Tx_k/N_i-\delta_{ik}$，可选择一列写场 |
| 显式 TFE | [runModalDirect](../../src/sweep/direct/ModalDirect.cpp)先构造一次 [ModalSystem](../optimization/transfinite-element/README.md#显式替换)，逐频生成紧凑矩阵。完整矩阵逐列单位入射，兼容模式仅支持两个端口、首端口工程激励 | 从总波坐标读 $S_{ik}=y_{n_I+i}/a_k-\delta_{ik}$，$i,k$ 此处用 0 基。$n_I$ 是内部自由度数。按需用 `lift` 恢复原维峰值场 |

[prepareSweep](../../src/app/ModelBuilder.cpp)在普通配置支持单信号模全带传播时默认用完整矩阵。其他普通配置有可能选兼容模式。显式指定 `--s-output matrix` 时必须满足矩阵验证。集总端口、参考变换、单口 Direct 或指定矩阵场列不能通过省略参数退回单列。`--tfe-formulation legacy|modal` 选择端口方程，`--s-output legacy|matrix` 选择输出和激励范围，两项相互独立且受组合校验。详见[端口及校准](ports.md)。

## 计算顺序、工作量和验收

1. 按工程和点数选项生成频率，见[频率约定](../primitives/physical.md)。在每个频点形成复对称上三角稀疏矩阵 $A(f)$。普通方程复用单元积分和稀疏结构，显式 TFE 复用紧凑刚度、质量和迹映射。
2. 完整矩阵用 [FactorizedSolveSession](../../include/bpfem/linalg/FactorizedSolveSession.hpp) 管理固定矩阵。可分解后端先做数值分解，再按列或分批求解。迭代后端按矩阵生命周期准备并逐列求解。不得跨不同频点错误复用数值因子。
3. [solvePortColumns](../../src/sweep/PortBatch.hpp)仅当后端报告等价批求解能力时按批处理。按每列四份复向量、128 MiB 预算、批宽 1 至 4 估算。单列可超预算，该估计不包括因子、体系矩阵和后处理内存。VF 采样共用部分全阶代码，调用时保持逐列。
4. [SolveResidual.hpp](../../include/bpfem/linalg/SolveResidual.hpp)按相应原线性系统计算 $\rho_{\rm abs}=\|Ax-b\|_2$ 与 $\rho=\rho_{\rm abs}/\|b\|_2$。零右端取绝对值。解和范数须有限，$\rho$ 不超过 `--tolerance`，默认 $10^{-7}$。只有 `Converged` 状态可交付。显式 TFE 的残差在紧凑坐标中计算，不能把它与全场外积系统、矩递推残差或降阶真实残差混为同一量。
5. 保留每列所有接收通道，不能靠互易性补列。在 $F$ 个不同频点和 $P$ 个物理信号端口上，完整输出有 $FP^2$ 个复数，实际独立激励有 $FP$ 列。正常可复用直接后端预计每频点一次数值分解。校正、批回代、符号分析和调用次数要分别读取，不根据结果行数倒推。

设全阶维数为 $n$、实际存储上三角项为 $z$。每频点矩阵值和单列场至少分别占 $O(z)$、$O(n)$ 存储。普通体装配需逐单元汇入，端口成本见[普通场方程](ports.md#普通场方程)。显式 TFE 的逐频矩阵更新遍历紧凑上三角。数值分解的时间和存储依赖重排序、填充及主元，不能只按四面体数外推。

## 文件和计时

- [RunPublisher](../../src/app/RunPublisher.cpp)发布到 `result_DIRECT` 或 `result_DIRECT_MATRIX`，已有目录时以本次实际路径为准。核对 `run.json` 状态、输入摘要、频率、端口表、真实后端和各输出哈希。矩阵为 `s_matrix.csv` 和 `s_matrix_ports.json`。双端口顺序是 S11、S21、S12、S22。至少两个端口时，兼容文件 `s_parameters.csv` 只列原生第一列的前两个通道。校准结果另存。
- 普通兼容输出的末频点场另写 `field_last.vtu`。兼容路径请求全部场时，按整数 Hz 命名，重名时追加采样序号。实际频率与相对路径查 `run.json` 的 `legacy_fields`，不要由舍入后的文件名反推频点。完整矩阵默认不写场。`--field-incident 2 --no-write-all-fields` 选择第二列末频点，`--field-incident 2 --write-all-fields` 选择第二列全部频点。见 [SimulationRunner.cpp](../../src/app/SimulationRunner.cpp)。输出采样阶次不改变装配基阶。
- `run.json` 的 `sweep` 记录逐频装配与求解秒数、残差和线性状态。完整矩阵中每个频点取各列残差最大值，绝对值最大列与相对值最大列可能不同。各列残差在 `incident_k/diagnostics.json` 的 `residual_samples` 中。普通单列应查运行报告，不能由一个降阶诊断字段推断已做全带验证。
- 普通矩阵 `assemble_s` 包含首个单位右端，`solve_s` 包含后续右端、求解、检查和提取，扣除字段回调时间。普通单列的提取在求解计时之后。显式 TFE 首点装配还覆盖前置检查与紧凑系统构造，场提升在调用回调前，仍占用求解时间。独立比较时统一场请求、线程和输出范围，保留 `timing.json`、频域总时长及进程峰值。`profile` 的嵌套项不能重复相加。

## 最小复核

在仓库根目录使用已有 oneMKL Release 构建，按本地实际路径设置程序变量。原始[文本夹具](../../tests/fixtures/rectangular-waveguide/waveguide.aedt)两端均声明 `NumModes=2`，所以第一组命令明确选择普通兼容输出，不能把它当作完整矩阵。

```powershell
$exe = '.\build\Release\bp_fem_solver.exe'
$stem = 'tests/fixtures/rectangular-waveguide/waveguide'
$root = 'result/direct-check-' + [guid]::NewGuid().ToString('N')
$env:OMP_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
foreach ($order in 0,1) {
    & $exe --aedt "$stem.aedt" --mesh "$stem.ngmesh" --out "$root/apm-$order" `
        --basis-order $order --sweep direct --sweep-points 3 --port-method analytic `
        --s-output legacy --linear-solver direct
    if ($LASTEXITCODE) { throw "Direct order $order failed" }
}
python -B tests/cli_smoke.py $exe --backend direct
if ($LASTEXITCODE) { throw 'CLI regression failed' }
ctest --test-dir build -C Release -R '^(fastsweep_tests|io_parser_tests|s_matrix_calibration_tests)$' --output-on-failure --no-tests=error
```

[cli_smoke.py](../../tests/cli_smoke.py)在临时目录中给小型文本夹具生成单模副本，检查完整双入射、空模、PEC 完全消除入射、亚 Hz 采样场和失败发布。不可将这种替换用于含二进制的实际 AEDT。无 MKL 时可在对应构建上使用脚本 `--backend gmres`。显式 TFE、非单位工程激励与启用 MUMPS 时的逐列交叉检查见 [ModalDirect.cpp](../../tests/fastsweep/ModalDirect.cpp)。

### 真空直波导的解析对照

夹具有 80 点、216 个四面体，截面 $a=20$ mm、$b=12$ mm，长度 $L=20$ mm，两端按同一横向极性、原参考面比较。端面 1、2 各 18 片，面积各 $2.4\times10^{-4}$ m²，侧壁 3 共 96 片。132 片逐一对应四面体外表面，体积按绝对雅可比求和为 $4.8\times10^{-6}$ m³。理想 PEC 均匀直段的连续 TE$_{10}$ 解为

$$
S_{11}=0,\qquad S_{21}=\exp\!\left(-jL\sqrt{(2\pi f/c_0)^2-(\pi/a)^2}\right).
$$

下表由 2026-12-20 整合期间的既有单列 CSV 独立复算。仅针对上述普通 APM、PARDISO、单线程、9、9.5、10 GHz 三点。程序 SHA-256 前缀为 `1de073d85376`，网格为 `e70ad8659591`。夹具未提供额外配对清单，运行报告的配对状态为 `unverified`。复核时直接核对输入哈希和几何，按记录的原生极性比较，未拟合传播常数、翻转相位或挑选频点。复数差取绝对值，角度取 $|\arg(S_{21}^{\rm FE}/S_{21}^{\rm exact})|$。

| 基阶 | 最大反射幅值 | 最大复数传输差 | 最大相位差 | 最大列功率偏差 |
|---|---:|---:|---:|---:|
| 0 | 0.0195079 | 0.0546801 | 3.13334° | $1.11\times10^{-15}$ |
| 1 | 0.000113697 | 0.00477274 | 0.273458° | $8.88\times10^{-16}$ |

两档最大复数传输差均在 10 GHz。功率偏差按 $\big||S_{11}|^2+|S_{21}|^2-1\big|$ 计算。能量平衡可以与明显相位误差同时出现。反射解析值为零，故仅报绝对量。这是指定构建和粗网格的复核记录，不能作后续版本的通用通过阈值，也不能与[显式 TFE 历史单点](../changes/2026-12-16-modal-tfe.md)混为同一离散解。
