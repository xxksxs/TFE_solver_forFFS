# Block ALPS 的端口自适应与带内选模

这两个开关在[显式 TFE 的 Block ALPS 矩阵路径](../optimization/alps-sweep/README.md)独立工作。要求 oneMKL、无损体、每端口一个传播 TE 模、原生模态参考面和正带宽。展开频率为输出区间中点 $f_0$，与指定值之差至多为 $10^{-14}f_0$。旧 `--alps-adaptive` 使用双通道和另一种边界判据，不能同时启用。

C++ 调用者通过 [AlpsSweep::run](../../src/sweep/alps/AlpsSweep.cpp) 传入完整频率表和矩阵上下文。单点接口 `buildOffline` 没有矩阵上下文，启用任一自适应开关时会在装配前拒绝。直接调用 [buildBlockLanczos](../../src/sweep/alps/BlockLanczos.cpp) 时，每次构建都会清空选模器上一轮的谱、响应、备份基、预检和判停记录。若自行逐步调用 `AlpsBandSelector::inspect`，请在每个独立问题的首步前调用一次 `beginBuild()`。同一问题的连续块步需要保留比较记录。

## 依据与范围

- 本地《ALPS说明书v1》具体实施方式步骤 2 给出端口场矩阵展开与条件数规则，步骤 4–6 给出近似广义特征问题、频带选模和完整方程投影。说明书还讨论二阶基函数、有限导体和表面阻抗。程序沿用所选的现有空间离散，本路径拒绝有损材料，不包含说明书的全部损耗模型。
- [Sun 等的同题会议摘要](https://sites.nationalacademies.org/cs/groups/pgasite/documents/webpage/pga_183591.pdf#page=17) 描述频变矩阵、Block Lanczos、带外收敛极点与多项式投影。期刊条目为 [ALPS—A New Fast Frequency-Sweep Procedure for Microwave Devices](https://doi.org/10.1109/22.903107)。这里未依据期刊全文逐式认证。当前实现按指定输出网格检验，不按极点重新分配输出频点。
- 说明书步骤 5 的简述在第 $n$ 个频率带外时取 $n-1$。有限精度下 Ritz 值会乱序、重复、成复数或尚未收敛。程序按整个当前谱分类并加上响应检查与背景方向。下述阈值和回退为工程选择，仅保证相应的局部判据。

[默认参数](../../include/bpfem/core/AlpsAdaptivity.hpp) 和 [CLI 组合](../../src/app/CommandLineValidation.cpp) 如下。

| 参数 | 默认值 | 含义 |
|---|---:|---|
| `--alps-port-adaptive` | 关闭 | 只开此项时拟合端口，仍保留完整固定步空间 |
| `--alps-port-cond-max` | $10^{12}$ | 须大于 1，需启用拟合 |
| `--alps-port-max-order` | 21 | 拟合上限，CLI 接受 3 至 63 的奇数 |
| `--alps-eigen-adaptive` | 关闭 | 只开此项时按精确端口尺度选择子空间 |
| `--alps-order` | 12 | Lanczos 块步数上限 |
| `--alps-s-tol` | $10^{-7}$ | 严格正数，约束选模过程中的复数 S 最大绝对差 |
| `--alps-response-guard` | 关闭 | 仅配合选模。允许有限但未达严格 Ritz 残差的方向，仍须通过谱与响应检查 |

## 步骤 2 的条件数与拟合

本地说明书的 `word/media/image32.wmf` 把场级数终项写到 $d$，`image34.wmf` 的节点、幂次写到 $d+1$，右下角节点下标却写成 $d$，与最后一行首个非恒定项的 $d+1$ 不同。程序采用标准 Vandermonde 定义，同一行只用同一个节点。`image36.wmf` 至 `image40.wmf` 给出初始 3、增量 2、严格小于阈值才继续的规则。以下 $d$ 为端口阶数，避免与全阶维数混淆。

令 $h=(f_{\max}-f_{\min})/2$，$L=d+1$。对 $j,k=0,\ldots,L$，

$$
x_j=\cos(j\pi/L),\qquad
\delta_j=\frac{h}{f_0}x_j,\qquad
V_{jk}=\delta_j^k,\qquad
\kappa_2(V)=\frac{\sigma_{\max}(V)}{\sigma_{\min}(V)}.
$$

[PortFit::condition 和 build](../../src/sweep/alps/PortFit.cpp) 用 `LAPACKE_dgesvd` 计算 $d+2$ 阶**幂基矩阵**的奇异值比。最小奇异值为零时视作无穷。若用 $x_j$ 直接做条件数，便会抹去相对带宽的影响。首次 $\kappa_2\ge\kappa_{\max}$ 取前一阶。首个 3 阶不合格则抛 `first_degree_rejected`，不会静默改用低阶或精确端口。直到上限仍合格则取上限，`stop=degree_cap`。

在当前均匀波导截面，横向向量固定，端口模态场矩阵的变化可分离为对角尺度 $D(f)$。程序在 $d+2$ 个节点取每列尺度 $s_p(f)$，做端点半权的 DCT-I，保留 $k=0,\ldots,d$，丢弃 $d+1$ 次项，再在 $x=(f-f_0)/h$ 上用 Clenshaw 递推求值。这避免显式求解病态幂基系统。另在 $\cos((j+1/2)\pi/L)$ 对应的 $L$ 个点记录最大相对误差，**该误差不参与选阶**。非正或非有限拟合尺度会报错。

[ModalAlps::fitPorts、expansionMatrix、applyA1](../../src/sweep/alps/ModalAlps.cpp) 将 $\widehat D$ 用于中心体项和构基质量项，功率波对角负载与单位入射 RHS 保留原定义。在线 $W(f)=\widehat D(f)^{-1}\widehat D(f_0)V_r$。`liftField` 在调用精确提升前补乘拟合尺度与精确尺度之比。`residual` 则用原精确紧凑算子直接核对报告的模态坐标。即使最终没有压缩，端口拟合仍可能带来误差。

## 步骤 5 的候选、响应和回退

[BlockLanczos.cpp](../../src/sweep/alps/BlockLanczos.cpp) 当前前缀为 $Q\in\mathbb C^{n\times m}$，满足 $Q^TA_0Q\approx I$，$H=Q^TA_1Q$。若 $p$ 列起始块经 $b$ 步递推，则 $m\le pb$。$b$、$m$、带内数、严格收敛数、所选带内方向数和最终投影维数分开报告。

[AlpsBandSelector::inspect](../../src/sweep/alps/AlpsBandSelector.cpp) 用 `zgeev` 求右特征对 $Hz=\lambda z$。令 $\eta(f)=((f/f_0)^2-1)/2$。近似方程 $(A_0-\eta A_1)u=0$ 且 $A_1u=\lambda A_0u$，故非零根满足 $\eta=1/\lambda$。对应说明书步骤 5 的 `image69.wmf`，实际选取

$$
f=f_0\sqrt{1+2/\lambda}
$$

的主平方根分支。保留复频率并按实部、再按虚部排序，保留重数。只对实部为正的有效频率检查带内闭区间，两端留 $64\epsilon_\text{mach} f_{\max}$ 裕量。即使裕量超过频带下限，零特征值、映射溢出、零频率与纯虚频率都不计带内证据。不能按模长筛选或遇到首个带外根就停。

1. 至少有一个带内根，且至少一侧有明确带外证据。即存在正实部根，其 $\operatorname{Re}f\pm|\operatorname{Im}f|$ 区间与请求频带分离。其余带外宽极点写入 `edge_overlap_count`，交由背景与响应检查约束。该证据不要求两侧均有严格收敛根。
2. 连续两次扩展都要求带内数相同、排序后复频率最大变化不大于 $10^{-5}f_0$，且完整前缀相邻两步在所有频点和 $p^2$ 个通道的 $\max|\Delta S|$ 不超过 `--alps-s-tol`。空谱、缺少前步比较量或奇异响应不计稳定。重复根的排序仍不等同于按特征向量追踪物理模态。
3. 满足候选条件后，或达到步数上限时，才把带内方向提升为 $u=Qz$ 并核对
   $$
   \rho_\lambda=\frac{\|A_1u-\lambda A_0u\|_2}{\|A_1u\|_2+|\lambda|\|A_0u\|_2}\le10^{-8}.
   $$
   若各范数和特征值模都有限，只有分母计算溢出，[公共残差计算](../../src/sweep/alps/AlpsSupport.hpp)对分子和分母等比缩放，避免把未收敛方向判成零残差。默认每个带内方向都要通过。响应保护只接受残差有限的近似方向，严格收敛计数不变。到达上限本身不构成压缩许可。
4. 取全部合格带内方向，按原顺序逐个增加完整背景块，从初始端口块开始。要求方向独立、维数严格小于 $m$，且候选和同一步完整前缀的全网格复数最大差在容限内。成功标记 `selected` 或 `response_only`。未满足条件的非空前缀到上限保留，记 `band_limit_full_basis`，提前耗尽独立方向记 `invariant_subspace`。起始块为空则报错。
5. [AlpsMatrix.cpp](../../src/sweep/alps/AlpsMatrix.cpp) 释放稀疏因子，备份已接受步骤的完整前缀。对候选做欧氏重正交后，用实际体矩阵独立投影，在写结果前逐频核对。秩损失或首个响应超差分别触发 `qr_rank_loss_full_prefix`、`online_mismatch_full_prefix`。恢复的是**同一步未压缩空间**，不会自动继续到最大步、切换 Direct 或撤销端口拟合。此时 `accepted=false`，清空已选标记。已通过预检的模型若在正式求值再超差则直接报错。

### 小矩阵筛选如何恢复端口项

设 $C$ 为前缀内的候选列坐标，完整前缀取 $C=I$。程序中空 `c` 表示单位变换。$t_p$ 为 $QC$ 的第 $p$ 个端口行，$r_p=s_p(f_0)/s_p(f)$ 使用本次端口模型，$\ell=\mathrm i2\pi\mu_0$。将[端口坐标变换](../optimization/alps-sweep/README.md#显式-tfe-的端口坐标)代入得

$$
A_c=C^T(I-\eta H)C+\ell\sum_p(f r_p^2-f_0)t_p^Tt_p,\quad
B_{c,p}=2\ell f r_p t_p^T,\quad S_{ij}=r_i t_i z_j-\delta_{ij}.
$$

第一项已含中心负载，故修正中必须减 $f_0$。见 `AlpsBandSelector::response`。此式避免每步对所有 Ritz 向量做全阶稀疏乘法。最终预检仍用独立体矩阵投影，能够发现 $Q^TA_0Q$ 偏差或坐标处理差异。

```text
若拟合开启，按幂基条件数选阶，用 Chebyshev 系数表示端口
建立中心近似特征问题和单位入射块
每个有效块步更新 Q、H
    若选模开启，检查完整谱、相邻响应及带内 Ritz 残差
    逐块尝试背景，保留满足响应要求且确实缩小的空间
释放稀疏因子，欧氏正交，独立体矩阵预检，必要时恢复前缀
正式逐频求全部入射列，按需计算精确方程残差
```

条件数试探每阶 $O((d+2)^3)$，端口拟合 $O(pd^2)$。当前前缀特征分解约 $O(m^3)$，一次全带小矩阵响应约 $O(F(m^3+pm^2+p^2m))$。多步和背景试探会重复这项工作。除 $O(nm)$ 的基外还保留前缀响应 $O(Fp^2)$，接受时需临时保存未截断基。压缩有额外开销，不能仅依维数推断总耗时与峰值。

## 诊断与独立核验

以[诊断序列化](../../src/post/SweepDiagnosticsJson.cpp)和根级 `diagnostics.json` 为准。

| 字段 | 说明 |
|---|---|
| `alps_port_fit` | `trials[].cond2`、`degree`、`stop`、`coefficients_by_port`、`max_offgrid_relative_error` |
| `alps_eigen_selection.history`、`pairs` | 每步有效候选数、带内数、稳定性和 `s_change`，末次复根和实际核验的残差。未计算值为 `null` |
| `accepted`、`status`、`selected_count`、`background_count` | 是否实际压缩、原因、最终带内和背景数。接受时二者之和等于 `rom_dimension` |
| `selection_error` | 小矩阵候选与该步完整前缀的最大复数差 |
| `preflight_vs_prefix_max_abs`、`preflight_factorization_count`、`preflight_rhs_solve_count` | 独立重投影的预检误差与已检查工作量。提前超差时只覆盖已检查前段 |
| `first_mismatch_frequency_hz`、`first_mismatch_response`、`first_mismatch_incident` | 首次超差频率和从 1 起算的接收行、入射列。未触发时为 `null` |
| `online_vs_prefix_max_abs` | 正式输出和前缀的差。回退后可能很小，不能用来覆盖候选预检误差 |

预检计入离线投影。正式 `reduced_factorization_count`、`reduced_rhs_solve_count` 只计 $F$、$Fp$。全阶回代按实际后端调用区间统计，另看 `factorized_rhs_solve_count`。旧归档没有预检专用字段时不得填零代替缺失。

沿用[公共变量](README.md#最小配对算例)做四组隔离对照。下列设置中端口拟合开启时默认阈值 $10^{12}$，选模开启时默认 $10^{-7}$，均关闭响应保护。

```powershell
$block = @('--sweep','alps','--alps-model','block','--alps-order','12','--s-output','matrix','--sweep-points','5')
& $exe @io @pd @modal @block
& $exe @io @pd @modal @block --alps-port-adaptive
& $exe @io @pd @modal @block --alps-eigen-adaptive
& $exe @io @pd @modal @block --alps-port-adaptive --alps-eigen-adaptive
```

独立 SVD 复算 9–10 GHz 的 $d=3,5,7$，$\kappa_2$ 约为 $1.09035\times10^6$、$1.55688\times10^9$、$2.23259\times10^{12}$，故取 5。基线 B_5_0 半节点最大相对误差 1.16434e-7，`status=no_in_band_root`，12 步 24 维未压缩。相对显式 Direct，双开组最大复数差 8.70610e-7，固定组 5.02127e-15。选模容差不能限制相对 Direct 的总差。原双开案例只验证回退；成功压缩的独立历史对照见[变更记录](../changes/2026-12-19-alps-adaptive.md)，对应回归入口为 [testAdaptiveAlps](../../tests/fastsweep/Lanczos.cpp)。
