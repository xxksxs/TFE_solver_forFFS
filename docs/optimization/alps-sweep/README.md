# ALPS 快速扫频专题

本目录维护 Adaptive Lanczos-Padé Sweep（ALPS）的理论、实现约定和验证方法。

## 当前实现

2026-12-16 增加双端口无损模型的三条显式对照路径。原模型仍为默认，见[第 4.6 节代码、验证条件和局限](../../changes/2026-12-16-sweep46.md)。

[AlpsSweep](../../../src/sweep/alps/AlpsSweep.cpp) 负责重置、调度与在线求值。离线重建先使旧模型失效。默认模型的双边递推适配见 [AlpsPade](../../../src/sweep/alps/AlpsPade.cpp)，共用投影见 [AlpsProjection](../../../src/sweep/alps/AlpsProjection.cpp)，分块选基见 [BlockLanczos](../../../src/sweep/alps/BlockLanczos.cpp)，记录见 [AlpsDiagnostics](../../../src/sweep/alps/AlpsDiagnostics.cpp)。

| 参数 | 离线空间 | 在线方程 |
|---|---|---|
| `--alps-model pade` | 每个通道单独的 P1 双边 Lanczos | 线性化传递函数 |
| `--alps-model projected` | 去掉输入端 Padé 右基的增广标量并正交化 | 两通道共用原频变方程的投影 |
| `--alps-model block` | 端口耦合的全部有效分块 Krylov 方向 | 两通道共用原频变方程的投影 |
| `--alps-model ritz` | 只保留收敛且映射到带内的 Ritz 方向，限诊断 | 同上，空间可能不完整 |

分块实现使用展开点的真实矩阵作为 A₀，以 A₁=2k₀²M 形成近似广义特征问题，冻结端口导纳只用于构基。每次分块前进一组右端向量，在复对称双线性型下做三项递推和全前缀再正交。求解低阶特征问题并回到原稀疏矩阵检验残差。复特征频率取正平方根分支的实部用于频带定位。共用投影恢复各频率下的准确导纳和激励，使用 Qᵀ 检验。

`block` 和 `ritz` 依赖 oneMKL。`--alps-order` 在这两种模式中是块步数，双端口每步最多增加两列。`--alps-adaptive` 将其视为上限。特征残差 ‖A₁u−λA₀u‖/(‖A₁u‖+|λ|‖A₀u‖) 不超过 10⁻⁸ 的映射频率分别位于频带两边，且带内没有未收敛值时，可提前停止。该条件只判定当前 Ritz 集，不保证不遗漏极点。达到上限时 `block` 输出结果和停止原因，`ritz` 在缺少覆盖或带内方向时拒绝生成筛选模型。不得用 `ritz` 的特征收敛替代真实方程残差验收。

### 默认单点路径

`--sweep alps` 使用中心单展开点的标准非对称双边 Lanczos-Padé：

- `PolynomialPortMomentBuilder` 构造 P1 系统 `A(t)=A0+t*A1`、`b(t)=b0+t*b1`。
- 增广状态保留端口激励的一阶导数，不把 `b1` 当成常量丢弃。
- 固定符号约定 `G=-L0^{-1}L1`、`W^T V=I`、`T=W^T G V`，在线系统为 `(I-tT)y=W^T r0`。
- `LanczosPadeModel` 按 `alpha/beta/gamma` 标准三项递推直接生成三对角 `T`；仅在正交性越界时选择性再双正交化。
- 普通耦合击穿但残差未耗尽时尝试最小 look-ahead。找不到可用候选时保留原有有效前缀。接受新候选后，会在极点分解前复核整个 `T = W^T G V`，包括三对角线外的元素。
- oneMKL 构建调用极点分解，通过校验时在线按极点-留数求和。非 MKL 构建以及常规校验否决路径使用三对角求解。固定校验点恰在极点或在线求值恰在极点是已复现的边界，见[全项目审查](../../changes/2026-11-24-bpfem-project-audit.md#需决策的范围)。
- PARDISO 每个展开点只分解一次，Lanczos 非末步将 `Gv` 与 `G^T w` 两个 RHS 合并到一次 `phase=33`。
- S11 和 S21 顺序构造；只有 S11 保留场重构所需右基，S21 只保留降阶数据。

## 运行

```powershell
.\build_pardiso\Release\bp_fem_solver.exe --basis-order 0 --max-sweep-points 101 --sweep alps --alps-order 12 --linear-solver direct --no-write-all-fields --out result
```

`--alps-order q` 直接表示每个标量 `[q-1/q]` Padé 模型的阶数。`--alps-krylov-order q` 是弃用别名，也直接映射到同一个 `q`；两个参数不能同时指定。省略 `--alps-expansion` 时使用频带中心。

## 诊断

`diagnostics.json` 记录矩匹配、双正交误差、三项递推残差、look-ahead、选择性再正交、极点-留数重构误差和疑似伪极点。`timing.json` / `run.json` 区分 RHS 向量数、`phase=33` 调用数和最大批大小，并拆分端口线性化、Lanczos 算子、正交化、极点分解和在线评估时间。

look-ahead 接受候选后的投影核对逐列复用右算子。每项绝对差按 `||w_i||₂ ||Gv_j||₂` 和 `|T_ij|` 中的较大值归一化，使用 `1e-8` 相对容差。超差或非有限差值会在构建时报告失败，原因进入 CLI 运行日志及失败记录。本保护的验收范围是投影一致性。完整块递推及其矩匹配验证留待后续。

## 边界

当前只支持无损材料、P1 端口线性化、单展开点和两个独立 SISO 模型。本轮不包含 SyMPVL、block Lanczos、P2、有损材料和自动残差驱动多展开点。极点只做诊断标记，不会被静默删除。

作者的同题[会议摘要](https://sites.nationalacademies.org/cs/groups/pgasite/documents/webpage/pga_183591.pdf)采用自适应端口频率近似、block Lanczos 和按极点选择输出频点，随后发表[期刊论文](https://doi.org/10.1109/22.903107)。本目录的实现和验证按上述单点 P1 工程模型解释。
