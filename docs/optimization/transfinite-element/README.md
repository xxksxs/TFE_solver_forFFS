# 超限元（Transfinite Element, TFE）专题

两条路径使用相同的数值截面本征模。仅指定 `--port-method tfe` 会继续使用旧的秩一外积加载。增加 `--tfe-formulation modal` 启用显式模态自由度替换。两者在截断模态后一般不等价，详见[核验与反例](../tfe-modal-equivalence-46.md)。

## 显式替换

在原有输入、网格、配对与输出目录参数之外，按需求选用下列一组参数。

```text
--port-method tfe --tfe-formulation modal --sweep direct --s-output matrix
--port-method tfe --tfe-formulation modal --sweep mgawe --mgawe-model paper --mgawe-points 3 --mgawe-order 12 --s-output matrix
--port-method tfe --tfe-formulation modal --sweep wcawe --wcawe-order 16 --tfe-modes-per-port 1 --s-output matrix
--port-method tfe --tfe-formulation modal --sweep alps --alps-model block --alps-order 12 --s-output matrix
```

适用范围为无损、均匀填充的波端口，PEC 壁、原模态阻抗与参考面。支持零阶和一阶棱元。每个 AEDT 端口声明一个主模。主模须全带传播。`--tfe-modes-per-port N` 保留前 N 个数值 TE 模（默认 1），额外 N−1 个须全带倏逝。程序检查保留模的截止条件，未保留的模式仍需使用者核实。模态不足、保留模在带内跨截止、集总端口、有损材料或参考面变换均拒绝。MGAWE 需要非零频宽。WCAWE 必须显式指定 `--s-output matrix`，且只支持每端口一个保留模。其他上述路径默认输出每个端口分别单位入射的完整复数 S 矩阵。Direct 和固定 MGAWE paper 在双端口时可用 `--s-output legacy` 取第一列，激励取自工程。显式 TFE 的 ALPS 仅支持固定块步和完整矩阵，依赖 oneMKL。

依据 Zhu 与 Cangellaris (2006) 第 6.3.2 节式 (6.111)、(6.120)–(6.121)、(6.129)、(6.132)–(6.139)。施加 PEC 后，假设尚有 $n$ 个自由度，其中 $n_P$ 个端口迹，保留 $m$ 个模式。系统维数为 $n-n_P+m$。截面模态 $U$ 满足 $U^T M_\Gamma U=I$，包含所有端口迹编号，即使某系数为零也从内部空间排除。用 $T_0=\operatorname{diag}(I,U)$ 在[单元层](../../../src/tfe/ModalElementAssembly.cpp)构造 $K_c=T_0^T K T_0$、$M_c=T_0^T M T_0$。[参考路径](../../../src/tfe/ModalSystem.cpp)在全空间矩阵上作相同的合同变换。两条路径均不重复加载原端口外积。

对传播模，令 $s_i=N_i/\sqrt2$，$N_i$ 为代码的 1 W 峰值场系数。取 $D=\operatorname{diag}(I,s_1,\ldots,s_m)$。以 $E$、$F$ 分别表示传播、倏逝坐标的选择矩阵（列为单位向量），显式系统写成

$$
\left[D^T(K_c-k_0^2 M_c)D+j\omega\mu_0 EE^T+\omega\mu_0 FF^T\right]y
=2j\omega\mu_0 Ea.
$$

倏逝模项是对式 (6.139) 的实坐标扩展。在 $\exp(+j\omega t)$ 约定下，外向衰减 TE 的边界系数为正实 $|Y|=\sqrt{k_c^2-\epsilon_r\mu_r k_0^2}/\mu_r$。取 $s=\sqrt{\omega\mu_0/|Y|}$ 后得到上式最后一项。附加模既不接受激励，也不计入功率波通道。单位入射第 $k$ 列直接读 $E^T y-e_k$。峰值场重构为 $\sqrt2 T_0 D y$。

[Direct](../../../src/sweep/direct/ModalDirect.cpp) 逐频分解并在后端支持时复用于全部激励。[MGAWE](../../../src/sweep/mgawe/ModalMgawe.cpp) 在公共 Chebyshev–Lobatto 网格上插值全部频变端口矩阵元，内部二次项、辐射和激励的一次项精确表示。局部残差矩逐阶回代，各列独立构基，同一展开点共享分解。按 $V^H A V$ 投影。线性相关方向会被剔除，保留维数可小于请求阶数之和。指定 `--report-true-residual 1e-3` 时逐频重构并计算原紧凑方程的无穷范数相对残差，超标仍保留结果。残差的坐标和旧外积系统不同，不能跨方程直接比较其大小。

[WCAWE](../../../src/sweep/wcawe/WcaweMatrix.cpp) 用未缩放的电场迹坐标建立波数 Taylor 级数。以列 $p$ 为单位功率入射，$e_p$ 选择对应紧凑迹自由度，$Y_p=\omega\mu_0/s_p^2$。将上式变换到电场坐标 $x=\sqrt{2}Dy$，得到

$$
A_e=K_c-k_0^2 M_c+j\sum_q Y_q e_qe_q^T,\qquad
b_p=2jY_p\sqrt{2}s_p e_p,\qquad
S_{qp}=\frac{e_q^Tx_p}{\sqrt{2}s_q}-\delta_{qp}.
$$

所有列在同一中心共享全阶分解，各列独立递推与投影。逐右端检查展开中心原线性系统，和扫频输出点的近似残差是不同指标。请求场时才保留紧凑自由度到全局棱元的提升映射。因频变尺度与有限阶截断的次序可影响结果，不能只依据全阶方程的等价性断言两个降阶模型逐点相同。

[固定 Block ALPS](../alps-sweep/README.md#显式-tfe-的端口坐标) 在展开点 $f_*$ 用所有单位入射列建立共享基 $V$。本项目在上述显式系统上按 $W(f)=D(f)^{-1}D(f_*)V$ 投影，采用普通转置。内部自由度的基向量分量保持不变，所有保留端口模都按尺度比调整。第 $k$ 列的紧凑解 $y=W(f)z_k$ 用于读出总波、重构场及计算原方程残差。传播与倏逝端接仍取实际频率。

[ModalSystem](../../../src/tfe/ModalSystem.cpp) 中 `matrix(f)` 与 `apply(f,x,out)` 共用上三角条目计算。前者交给求解器分解，后者在真实残差复算时直接作用于紧凑解。`rhs(f,incident,drive,out)` 每次清空旧激励，`lift` 仅在需要原场时使用。参见[矩阵作用与场提升的交叉检查](../../../tests/fastsweep/TfeEquivalence.cpp)。

> 注：本目录早期版本（理论文档与 README）描述的实际是"解析端口模"（APM）。该内容已迁出到 `../analytic-port/` 子目录，并对应模块 `bpfem::apm`、CLI `--port-method analytic`。

## 文档列表

- **`tfe-theory-cn.tex`** / **`tfe-theory-cn.pdf`**：理论文档（中文）。包含连续问题、解析模张量积基、增广系统矩阵、Schur 消元、与现有 NPM/APM 的关系、与 ALPS 协同。第 6.1 节"Schur 消元"开头有一个 remark 说明早期推导的因子约定问题与现行实现的对应关系。
- **`tfe-plan.md`**：开发计划与落地记录。包含已合入改动、CLI、性能、不变量、待办、限制。
- **`README.md`**：当前文件。

## 历史外积路径（legacy）

第一迭代已合入主干。CLI 入口：

```powershell
.\build\Release\bp_fem_solver.exe --basis-order 1 --port-method tfe --tfe-modes-per-port 5
```

每个端口面同时纳入 `--tfe-modes-per-port` 个数值本征模（按截止波数排序，最低保留模式 index 0），每个模贡献一个秩-1 端口算子并入全局 H(curl) 矩阵。激励仅施加在主模上；其它模式作为吸收。

## 旧外积路径与 APM 的关系

| 维度 | APM (`--port-method analytic`) | TFE (`--port-method tfe`) |
|---|---|---|
| 模式数 | 仅 TE10 | 数值多模 |
| 端口算子 | 单秩-1 | $\sum_{(m,n)} \mathrm{rank-1}$ |
| 与 ALPS 兼容 | ✓ | ✓（自动展开为虚拟端口） |
| 物理来源 | 解析模 + FE L2 投影 | 端口网格本征解 + 多模波端口项 |
| 实现复杂度 | 端口面 mass + Cholesky | 数值本征解 + 多模 RHS/LHS 分支 |

详见 `tfe-plan.md` 与 `tfe-theory-cn.tex`。
