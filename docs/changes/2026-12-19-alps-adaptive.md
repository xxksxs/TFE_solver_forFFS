# 显式 TFE Block ALPS 的端口拟合和带内选模

基线为 `14e8a4ec4b0d07477659760f98dc491ce0c8c85b`。实现对应《ALPS说明书v1》步骤 2 和 5。下文把说明书规则、实现中的下标解释和额外数值保护分开记录。

## 使用条件和参数

要求 oneMKL、均匀波导、每端口一个传播 TE 模、显式 TFE、完整散射矩阵和非零带宽。展开频率取输出频带算术中点。不要同时使用原单列路径的 `--alps-adaptive`。两项新开关均默认关闭。不加开关时继续用精确端口缩放和固定步数的完整投影。

下列 PowerShell 命令中的四个变量分别指向程序、工程、配对网格和新的输出目录。频点数按算例给定。

```powershell
$env:MKL_NUM_THREADS = '4'
$env:OMP_NUM_THREADS = '4'
& $exe --aedt $project --mesh $mesh --out $out --sweep-points 61 --basis-order 0 --linear-solver direct --sweep alps --alps-model block --alps-order 12 --s-output matrix --port-method tfe --tfe-formulation modal --tfe-modes-per-port 1 --no-write-all-fields --alps-port-adaptive --alps-eigen-adaptive --alps-s-tol 1e-7
```

| 参数 | 默认值 | 含义 |
|---|---|---|
| `--alps-port-adaptive` | 关闭 | 启用步骤 2，单独使用时仍按固定块步数求解 |
| `--alps-port-cond-max` | 1e12 | 步骤 2 专用，必须大于 1。阈值越高越可能保留更高阶 |
| `--alps-port-max-order` | 21 | 步骤 2 专用，3 至 63 的奇数 |
| `--alps-eigen-adaptive` | 关闭 | 启用步骤 5，单独使用时使用精确端口缩放 |
| `--alps-order` | 12 | 步骤 5 的 Lanczos 块步数上限，和模态个数分开统计 |
| `--alps-s-tol` | 1e-7 | 步骤 5 专用，全频、全矩阵的复数最大绝对差限值，必须为正 |
| `--alps-response-guard` | 关闭 | 仅随步骤 5 使用。允许在谱与响应稳定时保留未达到严格残差的近似方向，另记为 response_only |

## 步骤 2

`src/sweep/alps/PortFit.cpp` 以 n=3,5,7,… 依次试探。说明书的模态场级数终项是 n，条件数矩阵的节点和幂下标为 0 到 n+1。这里取 n+2 个 Chebyshev–Lobatto 节点，令 x=cos(jπ/(n+1))，δ=(f−f₀)/f₀=x(f上−f下)/(f上+f下)，在幂基矩阵 V[j,k]=δⱼᵏ 上用奇异值比计算 κ₂。首个 κ₂ 大于或等于阈值时取前一阶。首个 3 阶即失败时显式拒绝并报告 first_degree_rejected。全部通过时取上限。阈值和上限是工程配置。

当前模态场矩阵可写成固定横向形状 U 乘频率相关的对角缩放 D(f)。逐列对 D 进行离散余弦变换，保留 0 到 n 项，在 x 坐标用 Clenshaw 递推求值。额外半节点检查只报告拟合误差。`ModalAlps.cpp` 更新中心矩阵的体积分项、质量算子、在线迹变换及场恢复。功率波对角载荷和单位入射项保持原定义。可选的真实残差仍在原始精确方程中对输出模态幅值检查。

## 步骤 5

`BlockLanczos.cpp` 按块扩展。`AlpsBandSelector.cpp` 求解小矩阵 H=QᵀA₁Q，利用 QᵀA₀Q=I。对每个非零 λ 取 f=f₀√(1+2/λ) 的正支，按实部排序并保留重数。用实部判断闭区间归属，保存完整虚部。既不按模长筛选，也不在遇到第一个带外根时截断。

下列保护是为开放波导和乱序谱添加的实现策略。

1. 带内至少一根。至少一侧存在清晰带外证据，即正实频率中心加减虚部绝对值后的区间与频带分离。其他带外宽极点计数留档，其响应由背景方向与全频比较检验。
2. 连续两次扩展时，带内根数须保持且排序后复频率最大变化不超过 1e-5 f₀，同时每次所有频点和通道的最大 |ΔS| 不超过指定容限。没有有效对照时不计稳定。小矩阵响应包含真实频变端口比值和载荷，使用当前端口模型。
3. 通过筛选后只还原带内向量 u，检查 ‖A₁u−λA₀u‖₂/(‖A₁u‖₂+|λ|‖A₀u‖₂) ≤ 1e-8。到上限也检查带内根。默认要求全部通过。可选响应模式允许保留具有有限残差的近似方向，严格收敛计数始终使用 1e-8。
4. 全部带内方向加初始端口块，逐块增加背景至满足全频 S 对照。要求维数确实减少。最终通过独立体矩阵投影再次和同一步未截断的响应比较。在写出场量与结果前复核。最终 QR 失秩或实际投影复核超限时，恢复当前迭代步的完整 Lanczos 基并重新投影，分别记为 qr_rank_loss_full_prefix 和 online_mismatch_full_prefix。恢复后 accepted=false，清除已选方向标记。达上限仍不能选模则保留完整非空空间，记录 band_limit_full_basis，提前遇到不变子空间另记 invariant_subspace。

## 复核

总文件 `result_ALPS_MATRIX/diagnostics.json` 记录共享计算。按入射列的文件单独保留该列诊断。

- `alps_port_fit` 提供 degree、trials[].cond2、stop、coefficients_by_port、max_offgrid_relative_error。
- `alps_eigen_selection` 提供 history、pairs、edge_overlap_count、selected_count、background_count、selection_error、online_vs_prefix_max_abs 和 status。未计算的残差为 null。selected 表示严格通过，response_only 仅说明响应检查通过。accepted=false 时查看 status 与 stopping_reason。压缩成功时 rom_dimension 等于 selected_count 加 background_count。根级别的 selected 只表示该方向被使用。
- `lanczos_block_steps` 是实际步数。新选模路径的顶层 ritz_residuals 只含经原系统核查的带内根。小系统筛选开销计入离线阶段，不计入最终在线求解次数。
- 从 `s_matrix.csv` 按频率、响应端、入射端匹配全部复数。分别运行固定、仅拟合、仅选模、二者同时开启四组，使用不同输出目录。需要分离误差时先用仅拟合组对照固定组，再用双开组对照仅拟合组。更严格的敏感性测试可使用 `--alps-port-cond-max 1e13 --alps-s-tol 1e-9`。选模容限仅约束给定频率网格下的响应变化和截断偏差，不能保证相对固定高阶、全阶或 HFSS 的总误差。

## 回归记录

VS 2026 x64 Release + oneMKL。构建后运行 `ctest --test-dir <build> -C Release --output-on-failure -j 1`。7 项均通过。入口为 `tests/application_tests.cpp` 及 `tests/fastsweep/Lanczos.cpp::testAdaptiveAlps`。覆盖参数组合、条件数等号、首阶失败、上限、三组频带阶数、三次多项式恢复、重根、端点、单侧证据、带外宽极点、空带、严格残差和可选响应压缩。

矩形波导测试取 tests/fixtures/rectangular-waveguide 的网格，工程副本将两个 NumModes 改为 1。9–10 GHz 五点固定 12 步与旧版 20 个复数输出完全相同。无带内根时保留 24 维。8–12 GHz 21 点固定 16 步 32 维，关闭端口拟合，严格选模第 9 步得到 2 个带内方向及 8 个背景方向，84 个复数相对固定组的最大绝对差为 9.4142e-9。允许响应压缩后第 7 步得到同样维数，差为 9.4148e-9。再打开端口拟合，总差达到 4.1929e-5，选模自身在线复核差为 9.4142e-9。该例说明有必要单独评估端口拟合。以上是程序回归，不作为三例正式计时或 HFSS 精度结论。
