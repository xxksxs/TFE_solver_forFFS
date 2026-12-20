# 快速扫频算法与同网格复核

先确定[端口方程](../optimization/transfinite-element/README.md)、接收行和激励列，再选近似方法和[稀疏后端](../architecture/solver-selection.md)。[迭代求解与右预条件](iterative.md)单列原方程判停、重启与子域约束。`--sweep direct` 是默认全阶策略。`--linear-solver direct` 选择 PARDISO，`--linear-solver mumps` 选择 MUMPS。这两个开关控制不同层次。各分支的具体前提见专题，入口与调用关系见[算法映射](../architecture/algorithm-map.md)。

| 专题与实际选择 | 离线工作 | 在线近似 | 输出 |
|---|---|---|---|
| [AWE / Padé](../optimization/awe-family/awe-skill.md) | 单点 $2q$ 个场矩 | 拟合两路未归一化端口投影，或逐场分量拟合 | 双通道 |
| [GAWE](gawe.md) | 归一化波数平方下单点原始矩，正交化 | 实频外积方程投影 | 双通道 |
| [MGAWE](../optimization/awe-family/mgawe-skill.md) | 多点原始矩或局部残差矩，每一入射列汇入一个全带空间 | 局部 Taylor、全带 Chebyshev 或真实频率律，取决于分支 | 双通道或矩阵，显式 TFE 限固定 `paper` |
| [WCAWE](../optimization/awe-family/wcawe-skill.md) | 单点逐列上三角校正，递推中更新基 | 同一 Taylor 多项式的转置投影 | 双通道或矩阵，显式 TFE 限单模矩阵 |
| [Block ALPS](../optimization/alps-sweep/README.md) | 冻结中心端口形成近似特征问题，块递推、可选[端口拟合与选模](alps-adaptive.md) | 在当前端口模型下逐频投影完整方程，矩阵模式共享基 | 默认矩阵，特定配置可走双通道 |
| [Lanczos–Padé](lanczos.md) | `--sweep alps --alps-model pade`，一阶线性化并增广 | 分通道求值。`projected` 改用右基投影完整方程 | 双通道 |
| [Vector Fitting 与采样](vector-fitting.md) | 全阶采样完整复数 S，共享极点 | 直接返回拟合的 S | 矩阵 |

`legacy` 只给第一入射的两路报告，须核对源幅相。`matrix` 用各端口单位入射，比较 `s_matrix.csv` 的全部复数。即便目录中还有兼容用的 `s_parameters.csv`，也不能据此断定所有列都已输出。`--s-output` 省略时的选择与回退受端口、方法和校验影响，复核时建议显式指定。详见 [CLI 校验](../../src/app/CommandLineValidation.cpp)、[模型约束](../../src/app/ModelBuilder.cpp)、[策略工厂](../../src/factory/SweepStrategyFactory.cpp)。

## 符号和比较口径

$n$ 为当前方程的全阶维数，$p$ 为传播信号端口数，$r$ 为单个投影空间最终维数，$F$ 为输出频点数。$T$ 是普通转置，$H$ 是共轭转置。复对称 $A^T=A$ 允许 $A^H\ne A$。MGS 正交化可用 $V^HV=I$，同时在降阶系统使用 $V^TAV$。应分别核对两条关系。只有适当的双线性型非退化时才能直接归一化，例如 $v=(1,\mathrm{i})^T$ 满足 $v^Tv=0$ 而 $v^Hv=2$。

配对键为 $(f_\mathrm{Hz},i,j)$，接收端 $i$ 在前。先验唯一性、通道顺序、单位、参考面、归一化、入射列和网格，再计算

$$
E_\infty=\max_{f,i,j}|S_{ij}-S^\text{Direct}_{ij}|,\qquad
E_2=\sqrt{\frac{\sum_{f,i,j}|S_{ij}-S^\text{Direct}_{ij}|^2}
{\sum_{f,i,j}|S^\text{Direct}_{ij}|^2}}.
$$

$E_2$ 是同一行所列全部频点和通道的相对二范数。分母为零则不报告。近零点优先报告 $E_\infty$、频率和参考幅值，避免逐点相对值放大。求解器残差、ROM 对原方程的残差和 S 误差分别保留。外部 HFSS 幅值对照另列。性能对照还须匹配有效列数、输出内容、精度目标、线程数和计时范围，分列装配、离线、在线、发布及进程峰值。

## 最小配对算例

从仓库根目录运行 PowerShell，`$exe` 指向已构建的 oneMKL Release 程序。波导夹具是 292 字节的纯文本测试输入，包含两个 `NumModes=2`。下面仅在独立目录复制为两个单模端口，网格保持原样。真实 AEDT 工程可能含二进制数据，不得套用这种文本替换。各专题命令复用本节变量。

```powershell
$exe = (Resolve-Path '.\build_pardiso\Release\bp_fem_solver.exe').Path
$fixture = (Resolve-Path '.\tests\fixtures\rectangular-waveguide').Path
$out = Join-Path $PWD ('tmp\rom-' + [guid]::NewGuid().ToString('N'))
New-Item -ItemType Directory -Path $out | Out-Null
$aedt = Join-Path $out 'single.aedt'
$mesh = Join-Path $fixture 'waveguide.ngmesh'
$inputText = [IO.File]::ReadAllText((Join-Path $fixture 'waveguide.aedt'))
if ([regex]::Matches($inputText, 'NumModes=2').Count -ne 2) { throw 'Check test fixture' }
[IO.File]::WriteAllText($aedt, $inputText.Replace('NumModes=2','NumModes=1'), [Text.UTF8Encoding]::new($false))
Get-FileHash -Algorithm SHA256 -LiteralPath $aedt,$mesh
$env:MKL_NUM_THREADS='4'
$env:OMP_NUM_THREADS='4'
$env:MKL_DYNAMIC='FALSE'
$env:OMP_DYNAMIC='FALSE'
$io = @('--aedt',$aedt,'--mesh',$mesh,'--basis-order','0','--no-write-all-fields','--out',$out)
$pd = @('--linear-solver','direct','--pardiso-mode','incore')
$outer = @('--port-method','numerical')
$modal = @('--port-method','tfe','--tfe-formulation','modal','--tfe-modes-per-port','1')
& $exe @io @pd @outer --sweep direct --s-output matrix --sweep-points 5
& $exe @io @pd @modal --sweep direct --s-output matrix --sweep-points 5
```

同名策略可能发布到带后缀的新目录。按运行日志的 `Output directory` 归档，并核对 [run.json 和诊断](../engineering-reference.md#结果目录与文件)。测试入口为 `ctest --test-dir build_pardiso -C Release --output-on-failure --no-tests=error -R 'fastsweep|vector_fitting|vf_probe_sampling|application'`。

## 整合前基线复算

以下是 `integrate20/base/small` 基线输出的独立复算。基线含当时工作树的未提交功能，程序 SHA-256 为 `ac97058cb77ae2fba47f850ffb88ed11b8c82d2f572739d10b72127945202893`。来源是上述单模工程（SHA-256 `300376a9b228c421c43b78a089e833dc4950d170014dd3965c2a23d22945fd04`）和 216 四面体网格（`e70ad8659591d942f1be668922b1d17dd51687005382fae017789f651031efed`）。9–10 GHz 等距采样，默认 5 点，最低阶。VF 用 41 点并与对应 41 点 Direct 配对。各组采用 PARDISO，Z 组使用内存内 MUMPS。D 指数值外积 Direct，T 指显式 TFE Direct。双通道只取 D 的第一列。没有跨端口形式拼接数据。

| 运行目录 `GS_` 后缀 | 实际分支 | 参考 | 复数个数 | 报告维数 | $E_\infty$ | $E_2$ |
|---|---|---|---:|---:|---:|---:|
| A_5_0 | 端口 Padé，q=8 | D | 10 | — | 2.19e-15 | 1.99e-15 |
| GA_5_0 | GAWE，q=12 | D | 10 | 12 | 2.79e-15 | 1.91e-15 |
| LT_5_0 | Taylor MGAWE，3×12 | D | 10 | 19 | 2.17e-12 | 1.00e-12 |
| F_5_0 | 外积 paper MGAWE，3×12 | D | 20 | 54 | 2.46e-10 | 1.25e-10 |
| M_5_0 | 显式 paper MGAWE，3×12 | T | 20 | 62 | 6.09e-9 | 4.93e-9 |
| LW_5_0 | 外积 WCAWE，q=16 | D | 10 | 16 | 1.45e-12 | 6.93e-13 |
| W_5_0 | 显式 WCAWE，q=16 | T | 20 | 32 | 1.45e-12 | 6.93e-13 |
| Z_5_0 | 同上，MUMPS | T | 20 | 32 | 1.45e-12 | 6.93e-13 |
| W_5_1 | 显式 WCAWE，q=16，`--basis-order 1` | T 同阶 | 20 | 32 | 1.57e-12 | 7.48e-13 |
| LP_5_0 | P1 双边 Padé，q=12 | D | 10 | 12 | 7.38e-3 | 4.32e-3 |
| L_5_0 | 显式固定 Block ALPS，12 步 | T | 20 | 24 | 5.02e-15 | 3.91e-15 |
| B_5_0 | 显式双自适应，12 步，未截断 | T | 20 | 24 | 8.71e-7 | 6.94e-7 |
| VF_41_0 | 自适应 VF，6 极点、训练上限 13、检查 6 | D | 164 | — | 8.75e-6 | 4.28e-6 |

矩阵输出中 MGAWE、WCAWE 的根级维数是各列之和。Block ALPS 的 24 是共享维数。端口 Padé 与 VF 不以场基维数度量。B 组的 `no_in_band_root` 使选模保留完整空间，5 阶端口拟合仍然生效。该表只能检验这组离散频点、夹具、版本与参数，不给出宽带精度保证、性能排序或整合后回归结论。
