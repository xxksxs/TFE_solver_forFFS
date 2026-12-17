# 孤立表面检查与 MUMPS-WCAWE 自适应回代精化

2026-12-17，BP-FEM 主工作树。复测使用 MSVC Release、oneMKL 和顺序 MUMPS。下文的本地证据目录以仓库根目录为起点，输入工程、网格和配对文件均沿用原件。运行目录内的 `launch.json`、`exit.json` 和 `console.log` 分别记录命令与环境、退出结果和日志。P0、P1 定向检查另存 `verified.json`。五例正式运行由汇总程序核验原始数据，校验值见 `../bench17/mw17/results/summary.csv`。

## P0　表面迹和有效体单元

WR22 计算网格已经排除了五根调谐杆内部的 224 个四面体。原网格上另有 70 个三角形仅与背景和调谐杆相邻，每根 14 个。删除背景后，这些面曾额外引入 65 条棱边，一阶时产生 $2\times65+2\times70=270$ 个没有装配贡献的自由度。原始 MUMPS 在数值分解时返回 `INFOG(1)=-10`。零阶也能复现。原始面号、顶点和体邻接证据见 `../bench17/mwdiag/wr22-topology.json`。

1. [网格解析](../../src/io/NGMeshParser.cpp)保留背景邻接证据和同一 facet 的附加面号。[前处理](../../src/app/ModelBuilder.cpp)完成端口面映射后检查有效四面体的整面邻接。
2. 孤立三角形须同时具备背景邻接、无体单元的 PEC 对象及 [AEDT](../../src/io/AEDTParser.cpp) 明确关闭内部求解的证据，且无关联端口、显式 Perfect E 或 Perfect H，才允许移除。程序记录移除数量，无法解释的孤立面报错。仍与有效体相邻的界面保留。
3. [拓扑编号](../../src/fem/EdgeTopology.cpp)只在遍历体单元时分配自由度，表面迹只引用已有编号。[回归](../../tests/io_parser_tests.cpp)覆盖零阶、一阶、三条棱边分别存在却无完整相邻面的情况，以及显式边界保护。

`p0b` 快照的源码 SHA-256 为 `b6a17c238d32cae7ace74c034235129b571939efbdb599b5e49b3f58a15f090d`。本地目录 `../bench17/mw17/p0b/WR22/mid0` 和 `mid1` 以数值单模端口、内存内 MUMPS、Direct 在 38.5 GHz 抽查。两次均保留 78,645 个四面体，移除 70 个孤立三角形。零阶自由度为 101,164，一阶为 528,726。各做一次分解、两个右端项，均输出完整 2×2 复数矩阵。

## P1　按需精化

Pillbox 没有发现空行。一阶 Q16 在 5.8 GHz 的第一个入射列、第 3 个右端项初次回代的相对残差约为 $2.99\times10^{-9}$，超过 [WCAWE 线性求解上限](../../src/sweep/wcawe/WcaweExpansion.hpp) $10^{-10}$。用户设置更严时沿用更严的容差。

[离线建基与独立矩检查](../../src/sweep/wcawe/WcaweOffline.cpp)调用[固定矩阵会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)。当前只有 MUMPS 声明支持此修正。初始回代已检查 $A_0x$，若合格则直接使用该乘积，不增加稀疏矩阵向量乘。若状态为 `ResidualTooLarge`，对该右端项重复以下步骤，最多两次。

$$
r=b-A_0x,\qquad A_0\delta=r,\qquad x\leftarrow x+\delta .
$$

修正使用同一稀疏分解，每次按原始 $A_0,b$ 重新验收。非有限结果、分解失败和精化后仍超差均沿用失败路径。精化不增加展开点、WCAWE 阶数或模型维数，也不切换后端。展开点线性回代验收与在线逐频真实残差报告分开处理，详见[求解器选择](../architecture/solver-selection.md)和[残差定义](../optimization/awe-family/paper-reproduction.md#论文模式的真实残差报告)。

`p1` 快照的源码 SHA-256 为 `101938ec3de33cb187719b894fbb31053015ef2e9105da2a1284f80994a1eb48`。在 `../bench17/mw17/p1/Pillbox/q16-1` 与 `../bench17/mw17/p0b/Pillbox/paired-pardiso` 对照。两次使用同一份 81,758 个四面体的一阶网格，532,762 个未知量，数值波端口，5.6–6 GHz 共 101 个输出点，中心展开，两列各 Q16。MKL、OMP 各限 4 线程，批宽 1，不写场，不做独立矩检查。

| 后端 | 数值分解次数 | 递推右端项 | 追加修正右端项 | 总回代右端项 |
|---|---:|---:|---:|---:|
| MUMPS 内存内 | 1 | 32 | 29 | 61 |
| PARDISO | 1 | 32 | 0 | 32 |

P1 的修正次数由后端总回代量减去两列的递推右端项数得到。两次均达到指定阶数，端口映射一致。在 404 个同频同通道复数 S 参数上，最大绝对差为 $5.001\times10^{-11}$。该结果验证两条线性求解路径的一致性，不能代替对降阶近似误差的检验。

## P2　诊断与统一复测

前两阶段在 `tmp/alps17/mwbuild` 的 Release 目标已通过以下定向 CTest，分别为 1/1 和 2/2。最终源码 SHA-256 为 `307785e696675f3258c1d55e57950d79d14caf17725a845afade7eb01b154981`。最终 CTest 通过 7/7，模块依赖检查覆盖 178 个文件，违规 0 项。

```powershell
ctest --test-dir tmp/alps17/mwbuild -C Release -R '^io_parser_tests$' --output-on-failure
ctest --test-dir tmp/alps17/mwbuild -C Release -R '^(sparse_solver_tests|fastsweep_tests)$' --output-on-failure
ctest --test-dir tmp/alps17/mwbuild -C Release --output-on-failure
python -B scripts/check_module_dependencies.py
```

以下证据均在 `../bench17/mw17/` 下。`ctest.log` 保存完整 CTest 结果，`evidence/final-snapshot.json` 和 `evidence/versions.json` 记录源码与版本。Stop 单独回归见 `p2/Stop/`。MUMPS-WCAWE 取 Q4、批宽 2、3 个输出频点，内存内和外存两种模式均完成 8 个原始右端项，无额外回代。BLR 完成 8 个原始右端项和 8 次修正。三者实际后端调用次数分别为 4、4、12。另用 PARDISO 执行 VF，13 个训练点和 6 个独立验证点，输出 21 点完整矩阵。

### 五例统一对照

`runs/<算例>/<方法>/` 保存 15 组正式结果，全部成功。各例共用网格、频段和端口参考面，输出 101 点完整复数矩阵，IOstructure 为 4×4，其余为 2×2，共 9,696 个复数。TFE-MGAWE 使用两端与中心各 12 阶，TFE-ALPS 使用中心 12 个块步，两者均用 PARDISO。MUMPS-WCAWE 使用数值波端口、内存内分解、中心 Q16、批宽 1。各组限制 MKL、OMP 各 4 线程，不输出场。

下表为相对 HFSS 保存的模态快速扫频或插值扫频的全带幅值偏差（%）。逐通道、逐频点先计算线性幅值之差，求所有差值的二范数，再除以 HFSS 全部幅值的二范数并乘 100。数据来自 `results/summary.csv`。

| 算例 | TFE-MGAWE | MUMPS-WCAWE | TFE-ALPS |
|---|---:|---:|---:|
| Stop | 0.00000810925 | 0.00116259 | 0.00000810925 |
| Ridge | 0.00541960 | 0.00542306 | 0.00541951 |
| IOstructure | 0.0926686 | 0.0924854 | 0.0926716 |
| WR22 | 0.00443160 | 1.68169 | 0.00151256 |
| Pillbox | 0.00731846 | 0.968809 | 2.92677 |

### 回代与降阶误差的区分

[逐项诊断](../engineering-reference.md)由[诊断输出模块](../../src/post/SweepDiagnosticsJson.cpp)写入。每列从 1 开始编号，`wcawe_linear_solves` 逐项记录初始、最终相对残差及修正步数。`results/rhs-detail.csv` 共 192 条记录，`results/refinement.csv` 汇总原始右端项数 `wcawe_logical_rhs_count` 与追加修正数 `wcawe_refinement_rhs_count`。最后一列按相同数值波端口及 Q16 的 `p0b/<算例>/paired-pardiso/` 逐频逐通道核对复数 S 参数。

| 算例 | 原始 + 追加右端项 | 最大初始相对残差 | 最大最终相对残差 | 与 PARDISO 最大复数绝对差 |
|---|---:|---:|---:|---:|
| Stop | 32 + 0 | 4.223e−11 | 4.223e−11 | 2.328e−13 |
| Ridge | 32 + 0 | 7.701e−12 | 7.701e−12 | 5.870e−14 |
| IOstructure | 64 + 0 | 4.385e−11 | 4.385e−11 | 2.225e−13 |
| WR22 | 32 + 0 | 1.225e−11 | 1.225e−11 | 1.129e−13 |
| Pillbox | 32 + 29 | 4.183e−9 | 6.625e−11 | 5.001e−11 |

五例均满足后端间最大复数差低于 1e−8 的目标。只有 Pillbox 触发精化，29 个右端项各修正一次。线性回代通过后，WR22 的 WCAWE 单频幅值偏差在 37.9 GHz 仍达 5.047%，Pillbox 在 6 GHz 的 WCAWE、ALPS 偏差分别达 6.847% 和 29.413%。IOstructure 的 HFSS 参考解末次 ΔS 约 0.07956，高于 0.01，跨软件偏差仅度量与该保存解的距离。

`results/prior-comparison.csv` 只收录上一轮也成功的 13 组，前后最大复数差为 Pillbox 的 TFE-MGAWE，约 1.529e−4。WR22 和 Pillbox 旧版 MUMPS-WCAWE 未输出矩阵，无法做新旧差值比较。正式结果每组单次计时，离线、在线、总时间和进程峰值工作集见 `results/summary.csv`。各算法的端口实现与线性后端不同，单次耗时不足以判断修改导致的速度变化。
