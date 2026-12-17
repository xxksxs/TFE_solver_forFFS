# ALPS 快速扫频

## 命令行选择

`--sweep alps` 默认在频带中心用固定 12 步 Block Lanczos 构造共享基，逐频投影完整方程，计算全部 $N\times N$ 复数 S 参数。求解器整体仍默认 Direct。下列两种写法在 ALPS 下等价。

```powershell
.\build_pardiso\Release\bp_fem_solver.exe --aedt model.aedt --mesh current.ngmesh --sweep alps --out result
.\build_pardiso\Release\bp_fem_solver.exe --aedt model.aedt --mesh current.ngmesh --sweep alps --alps-model block --alps-order 12 --s-output matrix --out result
```

[选项验证](../../../src/app/CommandLineValidation.cpp)与[策略工厂](../../../src/factory/SweepStrategyFactory.cpp)共同决定路径。`block` 和 `ritz` 依赖 oneMKL 的小型特征求解，稀疏后端可以另选。固定 `block` 默认严格校验矩阵条件，条件不满足时报告错误。旧脚本如果依赖原默认模型，须补齐 `--alps-model pade --s-output legacy`。

| 模型选项 | 离线空间 | 在线求解及输出 |
|---|---|---|
| 固定 `block`，省略 `--s-output` 或指定 `matrix` | 所有端口单位激励产生的独立分块方向 | 逐频求解完整投影方程的全部入射列 |
| `block --s-output legacy` | 两个端口耦合向量产生的有效分块方向 | 原方程投影，首端口入射的 S11、S21 |
| `pade` | 每个输出通道分别构造 P1 双边 Lanczos 模型 | 线性化传递函数，S11、S21 |
| `projected` | 去掉输入 Padé 右基的增广标量并正交化 | 原方程投影，S11、S21 |
| `ritz` | 只保留收敛且映射到带内的 Ritz 方向，限诊断 | 原方程投影，S11、S21，空间可能不完整 |

`--alps-adaptive` 只适用于 `block` 或 `ritz`，使用双通道接口。显式 `--s-output matrix` 与自适应及非 `block` 模型互斥。双通道投影要求两个单模波端口，仅第一端口有正入射功率。`--alps-order` 至少为 1，在 `block` 和 `ritz` 中计块步，在 `pade` 和 `projected` 中计标量 Padé 阶数。弃用别名 `--alps-krylov-order` 与其互斥。

## 固定 Block ALPS 的矩阵路径

[AlpsSweep::runMatrix](../../../src/sweep/alps/AlpsMatrix.cpp) 使用实际输出频率最小值与最大值的算术平均作为展开点 $f_*$，可用 `--alps-expansion <Hz>` 指定正频率。单点输出默认在该点展开。`--sweep-points` 指定输出采样数，独立于块步数与展开点数。

### 端口与方程

要求无损体、不同端口面、每个物理波端口一个在展开点与全部输出频率传播的信号模。无集总端口。各入射列独立施加 1 W、0° 的入射并保留所有端接，工程中的激励幅相不改变矩阵列。接收端为行，入射端为列，反射项仅扣除一次入射波。

- 外积装配支持数值单模、可识别矩形截面的解析 TE10、单模 `--port-method tfe --tfe-formulation legacy`。这些 ALPS 路径要求端口截面相对介电常数和相对磁导率均为 1。`--wave-port-extra-modes` 只供数值 Direct 或 VF 使用。
- `--port-method tfe --tfe-formulation modal` 使用[显式模态系统](../../../src/tfe/ModalSystem.cpp)，允许均匀无损介质截面。`--tfe-modes-per-port` 指每端口保留的 TE 模总数，默认 1。其他保留模在展开点与输出频带内须全部倏逝，只参与方程。截止点不可用。此路径只支持原始模态参考面与阻抗。详见[输入与材料校验](../../../src/app/ModelBuilder.cpp)。

### 从起始块到 S 矩阵

1. [展开点求解](../../../src/sweep/alps/AlpsProjection.cpp)使用 $A_0=A(f_*)$，一次创建固定矩阵会话。首块求 $A_0 X_1=B(f_*)$，其中 $B$ 含 $N$ 个单位入射右端。后续用 $A_0^{-1}A_1$ 推进上一个保留块。外积取 $A_1=2k_*^2M$，显式 TFE 取 $A_1=2k_*^2D_* M D_*$。$k_*=2\pi f_*/c_0$，$D_*$ 包含展开点的模态尺度。
2. [块递推](../../../src/sweep/alps/BlockLanczos.cpp)使用复对称双线性型 $x^T A_0 y$，对已有方向再正交化。每步最多增加 $N$ 列，相关方向消去，固定步数不按误差自动调整。若本步无新方向，将已有空间标记为 `invariant_subspace` 并结束。起始块为空或遇到无法归一化的非零各向同性方向时报错。欧氏正交化得到最终基 $V$。
3. [外积](../../../src/fastsweep/GalerkinReducedModel.cpp)和[显式模态](../../../src/sweep/alps/ModalAlps.cpp)分别预投影。在线恢复实际频率的端口项和激励，按普通转置解 $W(f)^T A(f)W(f)Z(f)=W(f)^T B(f)$。外积路径用 $W(f)=V$。显式 TFE 按下节调整端口行。每频点一次稠密分解同时求所有入射列，无需逐点重装全阶矩阵。详见[方程映射](../../architecture/algorithm-map.md#alps)。
4. [发布](../../../src/app/RunPublisher.cpp)在 `result_ALPS_MATRIX` 或实际带运行标识的目录写 `s_matrix.csv` 和 `s_matrix_ports.json`。至少两个端口时，另写第一列的 `s_parameters.csv`。需要场时可用 `--field-incident` 指定从 1 开始的入射列。`--report-true-residual <容差>` 对所有列、所有输出点报告实际方程残差，超差会告警并发布已算出的 S 参数。

### 显式 TFE 的端口坐标

求解器用[紧凑模态方程](../transfinite-element/README.md#显式替换)描述波端口。设 $D(f)$ 是将紧凑坐标换算成场系数的对角矩阵，内部行取 1，端口行取 [PortScaling::scales](../../../src/tfe/ModalSystem.cpp) 给出的正实尺度 $s_p(f)$。在紧凑坐标中始终使用同一个 $V$，对应的物理场基就会随 $D(f)$ 改变。本项目在 Block ALPS 的完整方程投影中加入以下坐标变换，以保持每个基向量代表的物理场。该变换是对显式 TFE 的项目适配，区别于原 ALPS 论文的构基过程。

$$
D_*=D(f_*),\qquad W(f)=D(f)^{-1}D_* V,\qquad D(f)W(f)=D_* V.
$$

内部行保持不变。每个传播模和倏逝模的端口行都乘 $s_p(f_*)/s_p(f)$。在展开点 $W(f_*)=V$，其他频点仍沿用同一组离线方向。降阶系数 $Z(f)$ 随频率求解，因此物理场解仍可随频率变化。

沿用 TFE 专题的记号，$K_c,M_c$ 为紧凑刚度和质量矩阵，$E,F$ 分别选取信号模和倏逝模，$T_0$ 将紧凑场系数映射到原棱元。令 $U=D_* V$，$P=E^T W(f)$，$Q=F^T W(f)$。对所有单位入射列，降阶矩阵与右端为

$$
\begin{aligned}
A_r(f)&=U^T(K_c-k_0^2 M_c)U
      +\mathrm{i}\omega\mu_0 P^T P+\omega\mu_0 Q^T Q,\\
B_r(f)&=2\mathrm{i}\omega\mu_0 P^T,\qquad A_r(f)Z(f)=B_r(f).
\end{aligned}
$$

这里 $k_0=\omega/c_0$，$\omega=2\pi f$。所有投影采用普通转置。仅体积分两侧的尺度与基相乘后化为 $U$，传播和倏逝端接、右端以及信号读出都使用当前频率的端口行。附加倏逝模不产生新的激励或输出通道。

每列紧凑解 $y_j=W(f)z_j$ 同时决定三类输出。

- 全部信号模的散射矩阵为 $S=PZ-I_N$，只扣除一次单位入射。
- 峰值场由 [ModalSystem::lift](../../../src/tfe/ModalSystem.cpp) 重构为 $\sqrt{2}\,T_0D(f)y_j$。
- 真实相对残差按 $\lVert A(f)y_j-b_j(f)\rVert_\infty/\lVert b_j(f)\rVert_\infty$ 计算。这里使用原紧凑方程。即使降阶线性求解精确，仍须独立核对全阶残差和同网格 [Modal Direct](../../../src/sweep/direct/ModalDirect.cpp) 的复数 S 参数。

### Ritz 诊断与自适应的界限

构基时冻结端口系数。对 $A_1u=\lambda A_0u$，小型特征问题所得 Ritz 向量回到原稀疏矩阵检验，取 $f_*\operatorname{Re}\sqrt{1+2/\lambda}$ 定位频率。固定 `block` 在完成块步或空间耗尽时检查，保留全部独立方向。Ritz 残差只检验这个近似特征问题，无法代替完整方程残差。

双通道 `--alps-adaptive` 在每步检查。频带两侧各有一个映射到正频率且满足 $\|A_1u-\lambda A_0u\|_2/(\|A_1u\|_2+|\lambda|\|A_0u\|_2)\le 10^{-8}$ 的方向，并且带内没有未收敛值时，可以提前停止。此条件仅检查当前 Ritz 集。达到步数上限时 `block` 保留结果和停止原因，`ritz` 缺少覆盖或带内收敛方向时拒绝生成筛选模型。

### 读懂诊断与计时

根目录 `diagnostics.json` 记录共享工作，`incident_<编号>/diagnostics.json` 记录各入射列。全矩阵指标按参考面和参考阻抗变换前的原生矩阵统计。三项全矩阵极值的同名 `_hz` 字段记录首次达到该极值的频率。

| 汇总字段 | 含义 |
|---|---|
| `initial_block_width`、`retained_block_widths` | 起始右端数和每次块尝试在最终 QR 前保留的列数。最后一次可能为 0，QR 后共享维数可能小于各步之和 |
| `requested_order`、`lanczos_block_steps`、`rom_dimension` | 请求块步数、实际产生方向的块步数、最终正交化后的共享维数 |
| `factorized_rhs_solve_count`、`factorized_solve_call_count`、`batch_rhs_max` | 可复用分解后端的全阶回代向量数、调用次数和最大批宽。分解次数见 `run.json` |
| `reduced_factorization_count`、`reduced_rhs_solve_count` | 成功完成 $F$ 个输出点时为 $F$ 与 $FN$，仅统计在线稠密求解 |
| `max_reciprocity_error` | 所有频点和通道中 $\lvert S_{ij}-S_{ji}\rvert$ 的最大值 |
| `max_unitarity_error` | 所有频点和元素中 $\lvert(S^HS-I)_{ij}\rvert$ 的最大值 |
| `max_singular_value` | 各频点最大奇异值中的最大值，无法评估时为 `null` |

`max_power_deviation` 记录单列输出功率和偏离 1 的最大绝对值，`max_passivity_error` 只取正向超量。单列功率和接近 1 仍需检查不同列之间的正交性。最大奇异值检验任意组合入射下的幅度增益。互易性、酉性和最大奇异值都是诊断量，不据此修改结果或保证频响精度。见[计算](../../../src/post/FastSweepDiagnostics.cpp)与[写出](../../../src/post/SweepDiagnosticsJson.cpp)。

`offline_build_s` 包括矩阵路径的校验与装配、构基、特征检查、正交化和投影。单独报告的分项已包含在内。`online_sweep_s` 只累计逐频降阶求解及形成完整复数 S 矩阵的时间。场重构、诊断、写出和发布须另看[运行时间边界](../../engineering-reference.md#结果目录与文件)。仅需 S 参数时，投影后释放全阶基及相应全阶矩阵，日志标记 `full_order_released`。请求场或真实残差时保留这些数据。阶段工作集与整个进程峰值需分别记录。

## 旧版双边 Padé 路径

`--sweep alps --alps-model pade --s-output legacy` 使用中心单展开点的非对称双边 Lanczos–Padé。[AlpsPade](../../../src/sweep/alps/AlpsPade.cpp) 负责增广与双边递推适配，[AlpsDiagnostics](../../../src/sweep/alps/AlpsDiagnostics.cpp) 汇总矩匹配、正交、递推和极点诊断。

- `PolynomialPortMomentBuilder` 构造 P1 系统 `A(t)=A0+t*A1`、`b(t)=b0+t*b1`。
- 增广状态保留端口激励的一阶导数，不把 `b1` 当成常量丢弃。
- 固定符号约定 `G=-L0^{-1}L1`、`W^T V=I`、`T=W^T G V`，在线系统为 `(I-tT)y=W^T r0`。
- `LanczosPadeModel` 按 `alpha/beta/gamma` 标准三项递推直接生成三对角 `T`。仅在正交性越界时选择性再双正交化。
- 普通耦合击穿但残差未耗尽时尝试最小 look-ahead。找不到可用候选时保留原有有效前缀。接受新候选后，会在极点分解前复核整个 `T = W^T G V`，包括三对角线外的元素。
- oneMKL 构建调用极点分解，通过校验时在线按极点-留数求和。非 MKL 构建以及常规校验否决路径使用三对角求解。固定校验点恰在极点或在线求值恰在极点是已复现的边界，见[全项目审查](../../changes/2026-11-24-bpfem-project-audit.md#需决策的范围)。
- PARDISO 每个展开点只分解一次，Lanczos 非末步将 `Gv` 与 `G^T w` 两个 RHS 合并到一次 `phase=33`。
- S11 和 S21 顺序构造。只有 S11 保留场重构所需右基，S21 只保留降阶数据。

look-ahead 接受候选后的投影核对逐列复用右算子。每项绝对差按 `||w_i||₂ ||Gv_j||₂` 和 `|T_ij|` 中的较大值归一化，使用 `1e-8` 相对容差。超差或非有限差值会在构建时报告失败，原因进入 CLI 运行日志及失败记录。本保护的验收范围是投影一致性。

该分支限无损、P1 端口线性化、单展开点和两个独立 SISO 模型。极点只做诊断标记。作者同题[会议摘要](https://sites.nationalacademies.org/cs/groups/pgasite/documents/webpage/pga_183591.pdf)和[期刊论文](https://doi.org/10.1109/22.903107)是背景资料。当前各分支范围以代码为准。历史数据见[第 4.6 节原双通道对照](../../changes/2026-12-16-sweep46.md)，新接口见[矩阵迁移记录](../../changes/2026-12-17-block-alps-matrix.md)。
