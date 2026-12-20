# 从单点到工程复验

在启动前写清要验证的结论、对照组、唯一改变的因素、误差门限及依据。保留不利点与失败日志。回归程序正确性、比较降阶近似、判断网格收敛和衡量性能是四项独立工作。

## 分级扩大范围

| 阶段 | 做法 | 继续前应有的证据 |
|---|---|---|
| 1. 输入与离散 | 由[资产清单](asset-inventory.md)选择同批工程、网格、配对清单和参考数据。做[轻量解析与装配检查](../testing/port-assembly-smoke.md) | 设计、Setup、扫频、材料分区、有效四面体、基阶、边界、端口表及哈希。未配对项明确标注 |
| 2. 最小系统 | 跑[单频波导](minimum-run.md)，相关变更再用[独立稠密参考](numerical-stability.md#6-可复验的小型独立对照) | 线性状态、有效入射、截止、矩阵规模和复数 S。分别判断实现是否符合离散方程、离散近似与解析解是否相符 |
| 3. 典型频率 | 在实际工程比较带端、中点、谐振区、截止附近和展开点之间的频率 | 同一离散下的 Direct 复数参考、真实残差与近似残差、未评估点。预先选定频率，记录网格上实际命中的点 |
| 4. 完整频带 | 按[矩阵配对示例](../algorithms/README.md#最小配对算例)分别建立普通或显式 TFE Direct，再跑相同端口方程的候选 | 全部要求的频率与入射列，逐频误差、极值位置、近零标记、功率与互易性、适用的停止或回退原因。VF 加留出和盲检结果 |
| 5. 规模及性能 | 在同一算力与误差目标下串行、交替重复。独立留存每轮命令、输入及完整报告 | 分解、回代向量及调用数，实际秩、频域阶段、离线、在线、全程和进程峰值。报告中位数及范围，单轮只报告观测 |

`--sweep-points 3` 在正带宽普通扫频中给出带端与中点。若原参考网格不含中点，须以实际 Hz 交集和新增点分别记账。只有三点的 Direct 对照不能支持全频带精度结论。布局和时间边界见[工程参考](../engineering-reference.md#结果目录与文件)。

## 可执行的配对示例

先执行[最小配对算例](../algorithms/README.md#最小配对算例)以生成纯文本单模副本，并在同一个 PowerShell 会话使用其中的 `$exe`、`$aedt`、`$mesh`、`$modal`、`$pd` 和 `$out`。下面另开根目录，避免同名策略的历史结果干扰。两组均用显式 TFE、PARDISO、最低阶、五个输出点和两个单位入射列。`1e-3` 仅作本例的报告阈值。

```powershell
$pair = Join-Path $out ('pair-' + [guid]::NewGuid().ToString('N'))
$common = @('--aedt',$aedt,'--mesh',$mesh,'--basis-order','0','--s-output','matrix',
            '--sweep-points','5','--no-write-all-fields')
& $exe @common @modal @pd --sweep direct --out "$pair/reference"
if ($LASTEXITCODE -ne 0) { throw 'Direct reference failed' }
& $exe @common @modal @pd --sweep wcawe --wcawe-order 16 --report-true-residual 1e-3 --out "$pair/candidate"
if ($LASTEXITCODE -ne 0) { throw 'WCAWE solve failed' }
$direct = Join-Path $pair 'reference/result_DIRECT_MATRIX'
$candidate = Join-Path $pair 'candidate/result_WCAWE_MATRIX'
python -B -X utf8 scripts/compare_runs.py $direct $candidate --out "$pair/check"
if ($LASTEXITCODE -ne 0) { throw 'Cannot compare these runs' }
$d = Get-Content -LiteralPath "$candidate/diagnostics.json" -Raw -Encoding UTF8 | ConvertFrom-Json
$r = Get-Content -LiteralPath "$pair/check/summary.json" -Raw -Encoding UTF8 | ConvertFrom-Json
$d | Select-Object model,local_orders,true_residual_acceptance,maximum_sampled_true_relative_residual
$r.overall | Select-Object samples,complex_rel_l2,magnitude_rel_l2
$r.overall.maxima.complex_abs
if ($r.overall.samples -ne 20 -or $d.true_residual_acceptance -ne 'met') {
    throw "Inspect sample coverage and residuals under $pair"
}
```

以上检查输出完整性和报告判定。继续根据[逐频指标](s-parameters.md)检查 `errors.csv`，单独判断复数误差目标。报告阈值会产生额外场重构和算子计算。此例用于诊断，正式性能对照需固定两边的诊断与场输出，并说明额外工作。

## 工程与历史资料的适用边界

- [IOStructure 旧复核](../changes/2026-11-20-mgawe-wcawe-audit.md)中的 406,035 档只在四个指定频率做了该轮 Direct 复核。不得同另一档网格或仅有 $S_{11},S_{21}$ 的幅值表拼成全矩阵参考。当前候选按[对应配对清单](asset-inventory.md#对照档应如何取数)选择。
- WG、Pillbox、WR22 的主工程及后续 VF 对照档可能采用不同网格、基阶、材料处理与 HFSS 求解类型。按同一行取工程、网格、清单及参考。Pillbox 的端口烟测另用了限定频段，不能直接据其结果解释全带曲线。
- [历史全矩阵记录](../changes/2026-12-19-native-matrix.md)和 [ALPS 双自适应记录](../changes/2026-12-19-alps-adaptive.md)须保留各自的程序、激励列、阶次和计时口径。`run_native_matrix.py` 的固定阶验收不涵盖新自适应选模。两次独立入射的总时长可相加，进程峰值取大。原生完整矩阵的共享工作只计一次。不同执行方式分栏。
- 比较 HFSS 求解阶段时单列其实际扫频类型、参考网格、求解进程及计时窗。剖分与自适应耗时另列。跨软件幅值对照不能取代同网格 Direct 复数核验。

若发现输入错配、无有效激励、非有限值、线性失败、缺失通道或哈希不符，保留现场并按[失败特征](failure-signatures.md)定位。有效发布但误差超限时，报告偏差和适用范围，分别保留达标与未达标组的记录。交付参照[回归清单](../testing/regression-checklist.md)。
