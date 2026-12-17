# 固定 Block ALPS 完整散射矩阵

## 接口迁移

`--sweep alps` 默认使用 `--alps-model block --alps-order 12 --s-output matrix`，依赖 oneMKL。只有固定 `block` 支持完整矩阵。实际展开点默认取输出频率上下限的算术平均，允许用 `--alps-expansion <Hz>` 指定。原 `--alps-krylov-order` 为 `--alps-order` 的互斥别名。入口见[默认值](../../include/bpfem/core/SimulationConfig.hpp)、[组合校验](../../src/app/CommandLineValidation.cpp)和[策略工厂](../../src/factory/SweepStrategyFactory.cpp)。

- 原默认双边 Padé 复现须传 `--alps-model pade --s-output legacy`，沿用原标量阶数、展开点及输入。仅指定 `--s-output legacy` 选中的是块投影的双通道接口。
- `projected`、`ritz` 和自适应模式均保留旧双通道范围。`--alps-adaptive` 限 `block`、`ritz`。历史[第 4.6 节结果](2026-12-16-sweep46.md)仅对应当时的算法与输出范围，不能当作此次完整矩阵的测量值。
- 矩阵结果目录为 `result_ALPS_MATRIX` 或带运行标识的目录。`s_matrix.csv` 按频率、入射列、接收行保存复数值。用 `s_matrix_ports.json` 核对端口映射。至少两个端口时附带的 `s_parameters.csv` 仅含第一列 S11、S21。

## 实现范围

1. [共享块递推](../../src/sweep/alps/BlockLanczos.cpp)沿用前述第 4.6 节的近似特征问题与完整投影约定。[矩阵调度](../../src/sweep/alps/AlpsMatrix.cpp)改用所有单位入射右端建立同一个空间。每步最多增加 $N$ 个方向。固定块步允许消去相关方向，空间耗尽时停止。Ritz 诊断不触发增阶或换算法。
2. [外积路径](../../src/fastsweep/GalerkinReducedModel.cpp)和[显式模态路径](../../src/sweep/alps/ModalAlps.cpp)分别预投影。每个频率进行一次稠密分解与 $N$ 列求解。信号端口总波扣除入射项一次。首轮两条路径均直接以 $V$ 作普通转置投影。显式路径后续按[端口尺度修正](#显式-tfe-端口尺度修正)调整投影基。
3. 仅需 S 参数时，投影后释放全阶基与相应全阶矩阵。请求场或真实残差时保留。在线时间含每频点降阶求解与全矩阵形成，排除场重构、诊断与文件写出。释放后工作集不代表进程峰值。计时与后端计数见[工程参考](../engineering-reference.md#结果目录与文件)和[求解器选择](../architecture/solver-selection.md)。
4. [诊断](../../src/post/SweepDiagnosticsJson.cpp)区分 QR 前各步块宽、QR 后共享维数、稀疏后端计数与逐频稠密计数。列功率、互易性、酉性和最大奇异值按原生矩阵计算。`--report-true-residual` 仅报告误差。字段定义和适用范围见 [ALPS 专题](../optimization/alps-sweep/README.md)与[方程映射](../architecture/algorithm-map.md#alps)。

## 回归与限制

P1 集成后在 Windows x64、Visual Studio 18 2026、Release、oneMKL 与 MUMPS 构建下使用下列命令，已配置的本地独立构建目录为 `tmp/alps17/c`。

```powershell
$env:CL = '/MP3'
$env:MKL_NUM_THREADS = '2'
$env:OMP_NUM_THREADS = '2'
cmake --build tmp/alps17/c --config Release --parallel 1 -- /nr:false /verbosity:quiet
ctest --test-dir tmp/alps17/c -C Release --output-on-failure
```

该阶段 7 个 CTest 目标全部通过。此记录只覆盖当时的工作树。后续新增诊断需使用更新后的构建单独复核。

- [CLI 回归](../../tests/application_tests.cpp)核对默认值、模型与矩阵输出的互斥条件，以及无 oneMKL 配置应拒绝的模型。
- [分块与多端口回归](../../tests/fastsweep/Lanczos.cpp)使用 1、2、3、4 路合成端口，按同频全阶解逐元素核对复数矩阵，检查场输出和残差。此处的 4 路是测试覆盖范围。
- [模态回归](../../tests/fastsweep/ModalDirect.cpp)用两个物理端口核对展开点与 Modal Direct 的复数 S 参数、场归一化、零阶与一阶棱元的非中心频率投影、倏逝端接及释放前后的一致性。

范围限无损波端口问题，每个物理端口保留一个全带传播信号模。显式 TFE 可带全带倏逝的附加 TE 模，要求原始模态参考面及阻抗。未以本记录推断工程模型的精度、运行时间或峰值内存排名。

## P2 独立复核

本次复核对应源码 SHA-256 `37a2c8d40ef5480c14f078dfad766c2b0e4ed853c054ab4ccaf3b4ac3a2eecb4`，本地清单为 `tmp/alps17/accepted-src/snapshot.json`。

[固定块矩阵路径](../../src/sweep/alps/AlpsMatrix.cpp)在块递推结束、固定矩阵会话退出后立即释放 PARDISO 或 MUMPS 的稀疏分解因子，随后进行最终 QR 与投影。日志用 `block_factors_released` 标记这一阶段。场重构和真实残差使用保留的基与全阶算子，无需保留分解因子。仅需 S 参数时仍在投影后另行释放全阶基及相应矩阵，见 `full_order_released`。

复核使用已配置的两个 Release 构建目录。`tmp/alps17/build` 启用 oneMKL 与 MUMPS，`tmp/alps17/native` 关闭两者。编译选项为 `CL=/MP4`。两个构建的 CTest 各通过 7/7，启用两种后端的构建另通过运行记录测试 3/3。Native 回归覆盖对不支持配置的拒绝行为，Block ALPS 数值验证使用启用 oneMKL 的构建。

```powershell
ctest --test-dir tmp/alps17/build -C Release --output-on-failure
ctest --test-dir tmp/alps17/native -C Release --output-on-failure
python -B tests/run_profile_tests.py tmp/alps17/build/Release/bp_fem_solver.exe
```

本地小波导另用以下命令复核。脚本及两批输出位于 `tmp/alps17`，需保留 `audit-probe0` 和 `audit-probep2b` 才能重查。

```powershell
python -B tmp/alps17/verify17.py compare probep2b
python -B tmp/alps17/physics17.py probep2b
```

- 逐工况对照 P0 与 P2 的 29 份 `s_matrix.csv`，含 Direct 参照，均与各自的 P0 文件逐字节一致。另对 20 份 ALPS 输出独立核对块宽、求解计数、互易性、酉性、最大奇异值及相应频率，并检查有残差样本时的最大值。
- **带边后端差异仍需观察。** 三端口显式模态波导在 9 GHz 的 $S_{22}$ 出现 PARDISO 与 MUMPS 间最大复数绝对差 $2.53\times10^{-9}$，超过临时排查线 $10^{-9}$。可查 `audit-probep2b/3Tnew` 与 `audit-probep2b/3Tmumps`。跨版本文件一致性与同版跨后端的数值差异是两项独立检查。

## 显式 TFE 端口尺度修正

此项修正在上述 P2 基线之后。原实现对全部频率固定紧凑模态基 $V$，对应的物理场基含有随频率变化的 $D(f)V$。本地隔离试验在同一组离线方向上比较三种端口尺度，保留了对原方程的独立残差检查。证据位于仓库同级的 `bench17/isolation17/`。其中的诊断二进制和三组对照只用于定位原因，不能作为合入后求解器的回归结果或性能数据。

[ModalAlps](../../src/sweep/alps/ModalAlps.cpp) 使用 $W(f)=D(f)^{-1}D(f_*)V$，内部行不变，传播和倏逝端口行按各自的[模态尺度](../../src/tfe/ModalSystem.cpp)换算。该适配只涉及显式模态 Block ALPS。矩阵和右端分别按 $W^T A(f)W$ 与 $W^T B(f)$ 投影，采用普通转置。S 参数、场重构和真实残差共用 $W(f)Z(f)$ 所表示的紧凑解。详见[端口坐标推导](../optimization/alps-sweep/README.md#显式-tfe-的端口坐标)。命令行、输出格式、块步数、稀疏求解策略和其他算法保持原约定。

复核时用[模态回归](../../tests/fastsweep/ModalDirect.cpp)独立计算非展开点的全阶投影，检查传播和倏逝端口、场与真实残差，并对比保留及释放全阶基时的 S 参数。正式算例另按相同网格、端口、频点与 Modal Direct 逐元素比较复数 S 参数。P2 基线的通过记录仅适用于修正前版本。

### 端口尺度修正后的正式验证

源码 SHA-256 为 `e5c14ac3ca7eeaac514be262850ff4d94e8737da6653b5e0041c01d3d19f8f1b`。模态回归在旧实现上复现了物理端口迹的转置投影错误，修正后通过。两次日志分别为 `tmp/alps17/tfetest/initial-ctest.log`、`tmp/alps17/tfetest/green-ctest.log`。Release 构建中，启用 oneMKL 和 MUMPS 的 `build` 与关闭两者的 `native` 分别通过 7/7 CTest。启用后端的构建另通过 3/3 运行记录测试。小波导复核覆盖 1 到 4 端口，共检查 29 份矩阵，含 Direct 参照。此前三端口显式模态波导的 PARDISO 与 MUMPS 最大复数绝对差在此次复测中为 $9.08\times10^{-15}$。

以下为仓库根目录下的实际验证命令。`tmp/alps17` 下的本地脚本依赖对应的构建、历史矩阵与输入清单。原输出保留，重跑须另选空目录。

```powershell
ctest --test-dir tmp/alps17/build -C Release --output-on-failure
ctest --test-dir tmp/alps17/native -C Release --output-on-failure
python -B tests/run_profile_tests.py tmp/alps17/build/Release/bp_fem_solver.exe
python -B tmp/alps17/audit.py build probephys
python -B tmp/alps17/retest/verify.py probephys
python -B tmp/alps17/retest/experiment.py res IO Stop Ridge WR22 Pillbox
python -B tmp/alps17/retest/verify.py IO Stop Ridge WR22 Pillbox
```

五例均使用 PARDISO、固定 12 个块步、一个展开点、101 个输出频点及全部入射列。各例只做一次全阶数值分解。正式求解器与隔离试验中完整尺度变换组的逐频复数 S 参数最大绝对差为 $1.23\times10^{-12}$，该项核对实现一致性。各次命令、环境和二进制标识见 `../bench17/modal-fixed/first/<算例>/launch.json`，汇总见 `../bench17/modal-fixed/verified-five.csv`。

与同网格 Modal Direct 的对照只抽查各频带的起点、算术中点和终点。表中幅值偏差为幅值矩阵之差的 Frobenius 范数除以 Direct 幅值矩阵的 Frobenius 范数，再乘 100。两列分别取三个抽查频点的最大值，不能据此判定全带上界。

| 算例 | 幅值相对偏差（%） | 单通道复数绝对差 |
|---|---:|---:|
| Stop | $3.38\times10^{-12}$ | $4.41\times10^{-14}$ |
| Ridge | $8.46\times10^{-12}$ | $1.27\times10^{-13}$ |
| IOstructure RefinedB | $2.56\times10^{-5}$ | $3.65\times10^{-7}$ |
| WR22 | $7.24\times10^{-12}$ | $1.12\times10^{-13}$ |
| Pillbox | 29.41 | 0.2920 |

- IOstructure RefinedB 的 101 点、16 通道相对 HFSS 保存的 Modal Fast Sweep 全矩阵幅值相对 $L_2$ 偏差为 0.09267%。参考解末次自适应最大 $\Delta S=0.0795597$，未达到 0.01，因此只报告两套结果的幅值偏差。
- IOstructure 单独在 90、95、100 GHz 开启真实残差报告，核对了四个入射列的 12 个样本。90 GHz 的最大真实相对残差为 0.001070，超过 0.001 报告线，`diagnostics.json` 标记 `unmet`，S 参数仍输出。运行记录在 `../bench17/modal-fixed/residual/IO/`。

### Pillbox 单展开点覆盖检查

在独立 HFSS 工程副本中启用原 `Setup1 : VFWindow` 插值扫频，5.6–6.0 GHz 共输出 101 点。求解前后网格 SHA-256 与输入清单一致。`../bench17/modal-fixed/reference/saved/solve.log` 记录了插值收敛、满足无源性容差，且 6 GHz 是实际求解的第一个基频点。该频点的显式 Modal Direct 与 HFSS 幅值矩阵相对偏差为 $4.86\times10^{-9}\%$。

固定网格、端口、求解器版本和 12 个块步，只在诊断组用 `--alps-expansion 5960000000` 移动展开点。下表各项均以副本中的 `reference.s2p` 为幅值参照。全带相对偏差在全部 101 个频点和四个通道上分别累加差值平方与参考幅值平方，取其比值的平方根并乘 100。

| 展开点 | 6 GHz 偏差（%） | 逐频最大偏差（%）及频率 | 全带相对偏差（%） |
|---|---:|---|---:|
| 5.8 GHz，默认 | 29.4133 | 29.41，6 GHz | 2.927 |
| 5.96 GHz，诊断 | $3.29\times10^{-8}$ | 79.18，5.604 GHz | 11.5575 |

移动展开点改善了上带边，但最大偏差移至下带边附近，全带偏差增大。这支持固定 12 步的单展开点降阶空间对该频带覆盖不足。保留 Pillbox 作为压力测试，保持默认展开点规则。两组输出见 `../bench17/modal-fixed/first/Pillbox/` 与 `../bench17/modal-fixed/upper/Pillbox/`。以上数据不用于性能排名。
