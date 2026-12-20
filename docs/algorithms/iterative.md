# 复数迭代求解与右预条件

本页说明 GMRES、BiCGSTAB、原生与 oneMKL 稀疏乘法，以及三种右预条件器。两种方法均可在无稀疏直解库的构建中使用。Schwarz 的局部求解另需直接后端。选项默认值来自 [SimulationConfig.hpp](../../include/bpfem/core/SimulationConfig.hpp)，组合限制由[命令行](../../src/app/CommandLine.cpp)和[求解器工厂](../../src/factory/SparseSolverFactory.cpp)执行。全阶存储及验收标准见[线性代数原语](../primitives/linear-algebra.md)。

## 求解问题和选项

给定 $Ax=b$，从 $x_0=0$ 开始，以 $P$ 表示右预条件器的作用 $M^{-1}$。在算子 $AP$ 上递推，最后检查 $Ax=b$。内积为 $\langle u,v\rangle=u^Hv$。$A$ 的复对称存储不改变这个内积。预条件器只作用于迭代方向，几何、端口法、材料、约束和原始 $A,b$ 保持不变。

| 开关 | 默认值及范围 | 使用位置 |
|---|---|---|
| `--linear-solver gmres` 或 `bicgstab` | 默认 `auto`。有 oneMKL 时自动选 PARDISO，否则选 BiCGSTAB | 显式指定迭代法可跨构建比较 |
| `--max-iterations` | 400，正整数 | 每个右端的总步数上限。GMRES 包含所有重启 |
| `--tolerance` | $10^{-7}$，有限正数 | 原方程相对残差，零右端用绝对值。WCAWE 展开点另取与 $10^{-10}$ 的较小者 |
| `--gmres-restart` | 30，正整数 | 实际上限 $m=\min(\text{restart},\text{maxIterations})$ |
| `--iterative-spmv` | `native`，可选 `mkl` | 仅迭代内核的矩阵向量乘。启用 `mkl` 要有 oneMKL |
| `--precon` | `none`，可选 `jacobi`、`ilu0`、`schwarz` | 全局直接后端会告警并忽略。核对 `effective_preconditioner` |
| `--schwarz-subdomains`、`--schwarz-overlap` | 8 个子域、1 层重叠。分别要求至少 1、至少 0 | 子域数不超过方程维数，重叠按代数图的邻接层数计 |
| `--schwarz-local-solver` | `pardiso`，可选 `mumps` | PARDISO 局部使用内存内方式。MUMPS 沿用 `--mumps-mode incore` 或 `blr`，局部不支持 `ooc` |

两种方法先验证 RHS 长度、有限性和求解配置。若 $\lVert b\rVert_2=0$，先用零解检查真实残差，正常有限系统为 0 步。右端非零时，内部残差用于决定何时更新或结束递推。最终均由 [checkResidual](../../include/bpfem/linalg/SolveResidual.hpp) 重新计算 $\lVert Ax-b\rVert_2/\lVert b\rVert_2$，避免把递推漂移当作收敛。迭代达到上限或发生 breakdown 时也检查最后得到的场。

## GMRES

[Saad 与 Schultz 的 GMRES](https://doi.org/10.1137/0907058)在 Krylov 子空间上最小化残差。项目的[重启实现](../../src/linalg/GmresSolver.cpp)使用两遍改进 Gram–Schmidt 和复 Givens 旋转。一个周期的初始量为 $r=b-Ax,\ \beta=\lVert r\rVert_2,\ v_1=r/\beta$。若此时相对残差已达标，直接结束。迭代到第 $k$ 步时

$$
 APV_k=V_{k+1}\bar H_k,\qquad
 y=\arg\min_{u\in\mathbb C^k}\lVert\beta e_1-\bar H_k u\rVert_2,\qquad
 x\leftarrow x+P(V_k y).
$$

1. 令 $w=APv_j$。对 $i=1,\ldots,j$ 求 $h=v_i^Hw$ 并执行 $w\leftarrow w-hv_i$。再做一遍，两次系数相加写入同一 $H_{ij}$。次对角为 $\lVert w\rVert_2$。
2. 依次应用已有旋转，再用 $G=\begin{bmatrix}c&s\\-\bar s&c\end{bmatrix}$ 消去次对角。$c$ 为实数，常规情形用 `hypot` 计算尺度。同步旋转右端得到 $g$。
3. $|g_{j+1}|/\lVert b\rVert_2$ 达标、次对角等于零、达到本周期长度或总步数上限时，解上三角系统并更新 $x$。零次对角阻止继续归一化。上三角零主元可能导致 `breakdown`，非有限主元可能导致 `non_finite`。检查新残差后才决定是否需要重启。

求解器只保存 $V$，周期末对 $V_k y$ 再施加一次 $P$。这一步利用固定线性映射的分配律。引入随步改变的近似逆、按内层迭代误差改变的预条件器时，须先验证该假设，现实现没有存储 Flexible GMRES 的逐步预条件方向。局部库内精化也可能带来舍入或随 RHS 变化的差别，应保留原系统残差检查。

设 $z$ 为上三角存储槽数、$C_P$ 为一次预条件应用的代价。完整周期需要约 $m$ 次 $AP$、一次更新预条件及额外残差乘法，时间量级 $O(m(n+z+C_P)+nm^2+m^2)$，辅助空间 $O(nm+m^2)$，不含 $A,P$。`V` 按实际到达的列分配，Hessenberg 工作区按重启上限分配。增大重启长度会同时增加正交成本和内存。

## BiCGSTAB

[van der Vorst 的 BiCGSTAB](https://doi.org/10.1137/0913035)用短递推生成方向。[项目实现](../../src/linalg/BiCGStabSolver.cpp)先求 $u=x/\lVert b\rVert_2$，降低不同量级矩右端对内积的影响。设初始 $r=\hat r=b/\lVert b\rVert_2$，影子残差 $\hat r$ 固定。令 $p=v=u=0$，$\rho_{\rm old}=\alpha=\omega=1$。每一轮计算

$$
\begin{aligned}
 \rho&=\hat r^Hr,\quad \beta=(\rho/\rho_{\rm old})(\alpha/\omega),\\
 p&=r+\beta(p-\omega v),\quad \hat p=Pp,\quad v=A\hat p,\\
 \alpha&=\rho/(\hat r^Hv),\quad s=r-\alpha v,\\
 \hat s&=Ps,\quad t=A\hat s,\quad \omega=(t^Hs)/(t^Ht),\\
 u&\leftarrow u+\alpha\hat p+\omega\hat s,\quad r\leftarrow s-\omega t .
\end{aligned}
$$

若 $\lVert s\rVert_2\le\tau$，仅累加 $\alpha\hat p$，省去后半步。否则用 $\lVert r\rVert_2$ 判断是否停止，继续时保存 $\rho_{\rm old}\leftarrow\rho$。零 $\rho$、零 $\hat r^Hv$、零 $t^Ht$ 或尚未收敛时的零 $\omega$ 都可能使递推中断。实现检查确切零和非有限值，极小非零分母仍可能放大误差。退出时取 $x=\lVert b\rVert_2u$ 复核。若内部估计已达标而原残差超差，记录 `residual_too_large`。

完整一步做两次预条件和两次稀疏乘法，时间量级 $O(n+z+C_P)$，额外向量存储 $O(n)$。与 GMRES 相比，内存不随重启长度增长。两者的步数对应不同工作量，比较时同步记录时间和原方程误差。

## 预条件器

[IPreconditioner](../../include/bpfem/linalg/IPreconditioner.hpp) 约定 `setup(A)`、`apply(x,y)`、`clear()`。本项目三种实现均允许 `apply(x,x)`。外层通过 [rightPrecondition](../../src/linalg/RightPrecondition.hpp) 检查返回长度，恒等映射直接借用输入。原矩阵始终用于外层验收。预条件基础见 [Saad，Iterative Methods for Sparse Linear Systems](https://doi.org/10.1137/1.9780898718003)。

### Jacobi

[PreconJacobi](../../src/linalg/PreconJacobi.cpp)读每行首槽，仅在存在对角且 $|A_{ii}|>10^{-30}$ 时存储 $1/A_{ii}$。缺少对角、显式零或恰好等于阈值时该分量取零。此时 $P$ 可能丢失方向。预处理和应用均为 $O(n)$，额外保存 $n$ 个复数。

### ILU(0)

[PreconIlu0](../../src/linalg/PreconIlu0.cpp)把复对称上三角展开为完整 CSR。先按源行升序写入镜像的严格下三角，再写该行自己的上三角。这样无需再排序。对每个已有 $i>k$ 的槽，在第 $k$ 行有对角时计算 $L_{ik}=a_{ik}/U_{kk}$，仅在两行都有列 $j>k$ 的槽时更新 $a_{ij}\leftarrow a_{ij}-L_{ik}U_{kj}$。禁止在原图外填充。固定图的显式零仍可接收消元更新，动态图中已丢弃的零没有这个槽位。

- [默认参数](../../include/bpfem/linalg/PreconIlu0.hpp)为 `diagonalShift=0`、`pivotEpsilon=1e-30`，只有 C++ 设置入口。已有主元模小于阈值时尽量保留相位并抬至阈值，原值为零时取正实阈值。若启用正移位 $\alpha$，先将非零对角乘 $1+\alpha$，已存零对角改为 $\alpha$。
- 缺失对角与已存零对角有不同效果。缺槽时跳过相应消元步，回代该行不除主元。此退化路径不补齐图。定位异常时先核对对角和孤立自由度。
- 前代解单位下三角，回代逆序解上三角，共用输出向量。记完整行长为 $d_i$，结构槽集合为 $\mathcal S$。准备代价上界为 $O(n+z+\sum_{(i,k)\in\mathcal S,\,k<i}(d_i+d_k))$，应用 $O(n+z)$。完整图需 $2z-d$ 个槽，$d$ 为已存对角数。

### 限制加性 Schwarz

[PreconSchwarz](../../src/linalg/PreconSchwarz.cpp)使用[限制加性 Schwarz（RAS）](https://doi.org/10.1137/S106482759732678X)形式。按非零非对角值建立无向图，忽略显式零。按度数和编号排序，用 Cuthill–McKee 风格的广度优先顺序均分互不相交的核心，再各自向外扩展邻接层。若 $R_s$ 取重叠子域、$E_s$ 仅将解的核心部分写回全局，则

$$
 P x=\sum_s E_s(R_s A R_s^T)^{-1}R_s x .
$$

`setup` 串行抽取各子域主子矩阵并分别保留直接分解，`apply` 从同一输入取所有局部 RHS，仅写回各自核心。没有按前一子域更新残差的乘性步骤，也没有按基阶分层、粗空间或 pMUS。子域求解失败、空求解器、结果维数不符都会报错。允许局部直接回代返回 `unchecked`，最终由全局原方程判定收敛。

图和子域索引之外，内存主要取决于各子域同时保有的数值因子。准备时间含图排序、重叠扩展与各域分解，应用时间含各域收集、回代与核心回写。增加重叠可能改善方向，也会增加重复自由度、局部填充和求解工作。`run.json` 的全局直接分解计数不含这些局部调用。

## 会话和乘法工作区

[固定矩阵会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)只在同一不可变矩阵上做一次 `beginMatrix`，其中建立迭代乘法器和预条件器。多个右端分别从零开始，不共享 Krylov 向量。换矩阵必须结束会话，再做 `setup`。`endMatrix` 销毁乘法器并调用 `clear`。Schwarz 释放局部求解器，Jacobi 和 ILU(0) 沿用默认空 `clear`，各自的数组可保留到下次准备或析构。没有会话的单次非零 RHS 求解会另行准备。不得在已准备的会话中替换预条件器或原地更改矩阵。

[IterativeOperator](../../src/linalg/IterativeOperator.cpp) 的 oneMKL 分支持有 CSR 索引、数值和输入输出缓冲副本。描述符取 `SYMMETRIC / UPPER / NON_UNIT`，执行非转置乘法。空矩阵或无存储项时使用原生乘法。准备好的算子含可变工作区，不适合并发共享。GMRES 重启和最终验收仍走原生乘法。`profile.sparse_multiply` 只计 `SparseMatrix::multiply`，不能据此估算 MKL 内核调用次数。

## 复核与实测边界

从仓库根目录运行，调整 `build` 为已有 Release 构建目录。以下单频算例保留[文本夹具](../../tests/fixtures/rectangular-waveguide/waveguide.aedt)中两端的双模声明，明确走兼容单列。完整矩阵测试用 [CLI 夹具副本](../../tests/cli_smoke.py) 在临时目录仅将 `NumModes=2` 改为 1。不要用该操作重编码真实 AEDT 工程。

```powershell
ctest --test-dir build -C Release -R '^(sparse_solver_tests|cli_gmres)$' --output-on-failure --no-tests=error
$exe = '.\build\Release\bp_fem_solver.exe'
$stem = 'tests/fixtures/rectangular-waveguide/waveguide'
$root = 'result/iterative-' + [guid]::NewGuid().ToString('N')
foreach ($method in 'gmres','bicgstab') {
    & $exe --aedt "$stem.aedt" --mesh "$stem.ngmesh" --sweep direct --s-output legacy `
        --basis-order 0 --sweep-points 1 --no-write-all-fields --linear-solver $method `
        --precon ilu0 --gmres-restart 120 --max-iterations 800 --tolerance 1e-10 --out "$root/$method"
    if ($LASTEXITCODE -ne 0) { throw "$method failed" }
}
```

**历史对照。** 工程整合稀疏模块第二批双后端 Release 记录见本地 `../integrate20/lin/both/cli-matrix-phase2/manifest.csv`。该批在上述单模副本、9.5 GHz、最低阶、完整两列、线程上限各 1、重启 120、最多 800 步、$\tau=10^{-10}$ 条件下得到下表。每行按两列分别取迭代步数和线性相对残差最大值，最后一列按四个复数通道取最大绝对差。这里只支持同一频点的解与统计核验。

| 迭代法与预条件器 | 最大步数 | 最大相对残差 | 相对同批 PARDISO 的最大复数 S 差 |
|---|---:|---:|---:|
| GMRES + Jacobi | 342 | 9.79335e-11 | 1.77114e-11 |
| GMRES + ILU(0) | 60 | 6.81969e-11 | 1.15045e-11 |
| GMRES + Schwarz 局部 PARDISO | 49 | 3.16454e-11 | 1.22834e-11 |
| GMRES + Schwarz 局部 MUMPS | 49 | 3.13598e-11 | 1.21025e-11 |
| BiCGSTAB + ILU(0) | 125 | 9.08643e-11 | 2.67916e-11 |

**分配探针。** `../integrate20/micro/iter-before2` 与 `iter-after` 用相同 `probe.cpp`，构造 256 和 4,096 维复对称三对角矩阵。每组先 `beginMatrix` 并预热，再只对一次原生 `solve` 的当前线程 C++ 分配计数。重启 7，最多 320 步，$\tau=10^{-10}$。4,096 维时，无预条件 GMRES 分配 102→17 次，BiCGSTAB 70→8 次。Jacobi 下分别为 102→18 和 73→10。两种维数、两个算法、两种预条件共 8 对，迭代步数、残差记录和解向量字节均对应一致。计数未包含准备阶段、供应商库和操作系统驻留内存，不能从中推断整机提速或峰值变化。

排查不收敛时，先在 `run.json` 核对 `linear_solver_backend`、`effective_preconditioner`、`options` 和每点状态，再按相同矩阵及 RHS 与直接法比较。若出现 `breakdown`，检查零行、对角、尺度与子域奇异性。若递推提前停止而真残差偏大，保留该列和实际步数，单独对照原生乘法、预条件器和重启参数。临近谐振时还应比较同网格复数 S，不能用增加上限替代误差验证。
