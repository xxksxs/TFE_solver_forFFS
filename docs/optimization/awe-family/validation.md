# AWE / GAWE / MGAWE / WCAWE 统一校验方法

[配对命令和基线复算](../../algorithms/README.md)适用于当前 CLI。[公共展开与报告](paper-reproduction.md)说明不同误差量。[WCAWE 专题](wcawe-skill.md)给出实际保护阈值。以下数学单测中的精度目标面向可控小矩阵，与大网格上的运行时保护分开。历史 HFSS 测量和当时目标保留在原算例下。

## 按检查目的选阈值

以下三表区分测试源码中的具体断言、运行时生效的判据与原项目预算。下文保留完整的数学用例、原命令和历史条件。测试源码只表明覆盖意图，执行结果要看相应构建与运行记录。

### 小矩阵断言

| 检查 | 具体测试与判读 |
|---|---|
| 矩、Padé 与投影 | [矩及 Padé 测试](../../../tests/fastsweep/MomentsAndPade.cpp)对指定标量矩和若干系数、函数值用 `1e-14` 检查。[复基投影测试](../../../tests/fastsweep/GalerkinProjection.cpp)分别检验普通与共轭转置。[第 1 节](#1-数学单测)列的是构造用例与目标，逐项覆盖须回查具体断言 |
| WCAWE 校正递推 | [testPolynomialWcaweRecurrence](../../../tests/fastsweep/WcaweRecurrence.cpp)要求式 (7) 残差与正交误差各小于 `1e-11`，式 (8) 基关系及单位 U 恢复误差各小于 `1e-12`，传统矩的子空间投影误差小于 `1e-10`。另有非交换三角块反例，见[校正次序](wcawe-implementation-skill.md#现行递推核对入口) |

### 现行运行保护和诊断

| 阶段 | 生效范围与后果 |
|---|---|
| WCAWE 展开点与递推 | [展开点回代](../../../src/sweep/wcawe/WcaweExpansion.hpp#L36-L42)取用户线性容差与 `1e-10` 中较严者。[递推](../../../src/sweep/wcawe/PolynomialWcaweRecurrence.cpp)的相对残差和正交误差上限均为 `1e-10`。启用 `--wcawe-check-moments` 后[独立矩投影](../../../src/sweep/wcawe/WcaweOffline.cpp)上限为 `1e-8`。这些超限会导致求解失败。相关列停止另看[实际保留维数](wcawe-skill.md#端口坐标与求解统计) |
| 重构场与选点 | 在支持的分支中，`--report-true-residual` 超差可发布并记 `unmet`。MGAWE 的 `--mgawe-adaptive-true-residual` 使用独立选点阈值。按[版本与停止条件](../../validation/residual-expectations.md#版本与停止条件)和[逐频样本](../../validation/residual-expectations.md#从报告追到具体频点)区分模型误差和原系统残差 |

### 历史精度预算

| 原算例 | 原目标和对应条件 |
|---|---|
| BP filter | [第 0 节](#0-bp-filter-外部基准)列出 Direct 与 HFSS 幅值差 `2e-2`、通带 `0.2 dB` 的目标。[第 3 节](#3-原算例的历史验收要求)的 `0.01 dB` 和 `0.05 dB` 分别限于 AWE 窄带与 GAWE/MGAWE 原宽带用例 |
| IOStructure | 第 3.3 节为 290,856 个四面体、首列 Q12 的历史预算。S11、S21 幅值相对 L2 分别不高于 1.0%、1.2%，95 GHz 对 Direct 的复数误差另验。四端口矩阵按[实际通道和配对键](../../validation/s-parameters.md#先确认可以比较的样本)复核 |

## 0. BP Filter 外部基准

历史 BP filter 的 `wg_bp_filter_S_parameters.csv` 是 HFSS 幅值参考。当前项目总目录下见 `benchmark/wg_bp_filter/results/hfss_s_parameters.csv`。与其配套的 `project`、网格和实际来源须另行核对。列名如下。

- 频率列：`Freq [GHz]`。
- 反射幅度列：`mag(S(1,1)) []`。
- 传输幅度列：`mag(S(2,1)) []`。

旧双通道对照只使用 `s_parameters.csv`，先做以下换算。完整矩阵须另外逐列核对 `s_matrix.csv`。

- `|S11| = sqrt(S11_real^2 + S11_imag^2)`。
- `|S21| = sqrt(S21_real^2 + S21_imag^2)`。
- `Sij_dB = 20 log10(|Sij|)`。精确零点单列，近零点优先比较线性绝对差。

降阶误差使用同网格、同频点、同端口形式的 Direct 复数 S。外部物理对照按实际 HFSS 文件所含通道与单位进行。只给幅值的表不支持复差或相位判断。接近零点时保留幅值绝对差，参考或被测幅值为零时 dB 差不作为有限误差。两组结果均注明数据来源和有效频点。

外部对照可输出 `hfss_comparison.csv`，至少包含：

- `freq_GHz`。
- `hfss_abs_s11`、`solver_abs_s11`、`abs_err_s11`、`db_err_s11`。
- `hfss_abs_s21`、`solver_abs_s21`、`abs_err_s21`、`db_err_s21`。

历史项目目标如下。它们不是所有模型的统一门槛。

- direct FEM 对 HFSS：全频带 `max |abs_err| <= 2e-2`，且通带附近 `max |db_err| <= 0.2 dB`。
- AWE 单展开点：展开点必须与 HFSS/direct 同阶吻合；窄带内按 3.1 验收。
- GAWE/MGAWE 或自适应多点 AWE：旧 BP filter 的 40--43 GHz 全带按 3.2 验收。
- WCAWE：历史 IOStructure 的 90--100 GHz、`IOStructure_S_parameters.csv` 按 3.3 验收。

## 1. 数学单测

### 1.1 AWE 矩递推

构造小型多项式矩阵系统：

`A(t) = A0 + t A1 + t^2 A2`，
`b(t) = b0 + t b1`。

要求：

- `PolynomialMomentRecurrence` 生成的 `{x0, x1, ...}` 满足系数比较得到的递推式。
- `x_j` 与有限差分得到的 `d^j x/dt^j / j!` 一致。
- 二阶矩阵项和 RHS 导数项必须进入递推。

### 1.2 Padé 矩匹配

构造已知有理函数：

`H(t) = (1 + 0.2 t) / (1 - 0.3 t + 0.05 t^2)`。

要求：

- AWE 生成的 `[L/M]` Padé 与 Taylor 矩匹配到 `L+M` 阶。
- 误差阈值：`max |m_ref - m_fit| <= 1e-10`。
- 独立验算分母根与频带的距离。AWE 默认输出的主元比无法替代该检查。

### 1.3 Galerkin 投影一致性

对随机复对称小矩阵测试：

- `K_r = V^T K V`、`M_r = V^T M V`、`m_{p,r}=V^T m_p` 维度正确。
- 普通转置检验保持复对称性。另用复基检查 $V^H A V$ 和 $V^H b$，该约化矩阵一般不保持复对称。
- reduced residual 在 `span(V)` 内正交：`V^T(A V x_r - b) ≈ 0`。

### 1.4 WCAWE 论文递推

构造 dA=2、db=2 的小型复多项式系统，直接验证论文式 (7)–(9)：

- 强制 U=I 时逐列恢复传统 AWE 矩，相对误差不高于 1e-12。
- 候选与基满足 Vtilde_n≈V_n*U_n，相对 Frobenius 误差不高于 1e-12。
- 论文式 (7) 的逐阶递推残差不高于 1e-11。
- Hermitian MGS 正交误差不高于 1e-11。
- reduced model 至少匹配前 q 个系统矩，相对误差不高于 1e-10。
- 必须包含一个能区分真正 WCAWE 与论文错误式 (6) 的反例。
- U 接近奇异时必须终止单点递推；不得跳过失败列继续生成下一阶。
- 基向量长度保持为原 FEM DOF，不允许通过线性化扩维。

X≈VR 只能作为普通 QR 诊断，不能替代式 (7)、式 (8) 和矩匹配验收。

## 2. 工程烟测

按[最小配对算例](../../algorithms/README.md#最小配对算例)准备 `$exe`、`$io`、`$outer` 和 `$pd`。不同运行使用独立输出目录。下列入口的脚本参数和算例生成规则见[真实残差脚本](../../../scripts/true_residual_acceptance_smoke.mjs)及[全矩阵脚本](../../../scripts/s_matrix_smoke.mjs)。

```powershell
ctest --test-dir build_pardiso -C Release --output-on-failure --no-tests=error -R 'fastsweep|application'
if ($LASTEXITCODE) { throw 'CTest failed' }
node scripts/true_residual_acceptance_smoke.mjs --solver $exe --out (Join-Path $out 'residual')
if ($LASTEXITCODE) { throw 'Residual check failed' }
node scripts/s_matrix_smoke.mjs --solver $exe --out (Join-Path $out 'matrix')
if ($LASTEXITCODE) { throw 'Matrix check failed' }
```

## 3. 原算例的历史验收要求

### 3.1 AWE 窄带

- 频带：围绕中心频率的小范围，例如 41.0--42.0 GHz。
- 展开点：频带中心。
- 阈值：相对 HFSS CSV 的 `max delta |S11|, |S21| <= 0.01 dB`；同时抽检 direct FEM，确认误差不是由 FEM/HFSS 基准差异引入。
- 若扫到 40--43 GHz 全带，允许失败，但必须通过极点位置、残差或 direct 抽检说明超出单点有效带宽。

### 3.2 GAWE / MGAWE 宽带

- 频带：40--43 GHz。
- GAWE 初始展开点：中心点；MGAWE 初始展开点：左端、中心、右端。
- 阈值：相对 HFSS CSV 的 `max delta |S11|, |S21| <= 0.05 dB`。
- 记录展开点相对 Direct 的复数差。原计划考察加阶或加点后误差是否下降，实际不保证单调性。
- 必须记录每个展开点贡献的保留列数和 deflation 列数。

### 3.3 WCAWE 良条件宽带

以下为早期 [P1 工程设计](wcawe-implementation-skill.md) 的单列测量口径，当前对照见 [WCAWE 专题](wcawe-skill.md#代价与复核)。

- 零阶 current.ngmesh，290856 个四面体、364932 个边未知量。
- 90–100 GHz，101 点，中心展开点 95 GHz。
- PARDISO Release，wcawe-order=12。
- HFSS 外部参考为 `IOStructure_S_parameters.csv`，只比较 S11/S21。
- 主指标使用幅值相对 L2；深零点额外报告绝对幅值误差。

最低门槛：

- 95 GHz 展开点相对 direct 的复数 S11/S21 误差不高于 1e-10。
- HFSS S11 幅值相对 L2 不高于 1.0%。
- HFSS S21 幅值相对 L2 不高于 1.2%。
- q=12 时 1 次数值分解、12 个 RHS、12 次依赖串行回代。
- 峰值内存不超过当前 GAWE/WCAWE 基线的 105%。

另做 q={12,20,30,40} 高阶压力测试。只有在更晚停滞、更低高阶误差或以更少有效列达到同精度至少一项成立时，才宣称 WCAWE 相对 GAWE/AWE 有优势。

2026-07-28 实测：q=12、numerical port 的 HFSS S11/S21 幅值相对 L2 为 0.774%/0.990%，95 GHz 复数 direct 相对误差为 7.9e-13/9.2e-14，峰值内存 2900.7 MB，1 次数值分解和 12 次回代。q=20/30/40 均达到目标阶数且正交误差小于 5e-14，但宽带误差未单调改善，因此当前算例只证明高阶递推稳定，不声明相对 GAWE/MGAWE 的精度优势。

## 4. 残差和物理检查

按实际可用信息独立检查以下量。若方法只提供投影响应，不能声称已复核全阶场残差。

- 代数残差：
  `rho(omega) = ||A(omega) x_hat(omega) - b(omega)|| / ||b(omega)||`。
- S 参数 HFSS 基准误差。
- S 参数 direct 抽检误差。
- 无源/无损双端口的被动性检查：`|S11|^2 + |S21|^2 <= 1 + 1e-3`。
- 端口传播常数检查：若目标频率靠近截止，提示拆分频带或回退 direct。
- reduced system 条件数或 LDL 主元诊断。

## 5. 失效诊断

以下是排查项目。条件数、极点、误差需要独立计算时，在验证记录注明来源。

- AWE 的 Padé Hankel 条件数过高，例如 `cond > 1e12`。
- Padé 极点落在目标频带内或离采样点过近。
- GAWE/MGAWE 全局基正交性恶化或 deflation 过多。
- WCAWE 上三角系数矩阵 `U` 接近奇异。
- WCAWE 未能改善传统 AWE 矩基条件数。
- ROM 小系统奇异或条件数异常。
- residual 高但 S 参数表面上正常。
- lossless 以外的材料进入尚未支持的快速扫频路径。

## 6. 回归记录

保存适用的求解器产物。HFSS、Direct 对照表与基准汇总由评测流程生成，不是每次 CLI 自动生成的文件。

- `run.json`、`run.log`、`s_parameters.csv`。全矩阵还需 `s_matrix.csv` 与 `s_matrix_ports.json`，逐列诊断保留在 `incident_*`。
- `hfss_comparison.csv`：与 `wg_bp_filter_S_parameters.csv` 对齐后的外部基准误差。
- `diagnostics.json`：算法参数、展开点、阶数、ROM 维度、retained/deflated 列数、Padé pivot ratio、WCAWE 式 (7) 递推残差、式 (8) 关系残差、U 对角、正交性、矩匹配、无源性和 reduced solve 状态。
- `timing.json`：offline、basis、projection、online 的耗时。
- `basis_condition.csv` 逐阶报告 WCAWE 的 U 对角元模及其最大/最小比、递推残差、基关系残差、正交性误差和三角回代次数。传统 AWE 矩阵的条件数需要从独立传统矩计算。
- `benchmark_summary.csv`：`scripts/compare_with_hfss.py --batch-root` 生成的 direct/ALPS/AWE/GAWE/MGAWE/WCAWE 批量 HFSS 对比汇总。
- `direct_comparison.csv`：direct 抽检频点上的幅度误差、相位误差和残差。

这些文件让 AWE、GAWE、MGAWE、WCAWE 即使将来抽离成独立库，也能继续复用本工程的 BP filter 基准。
