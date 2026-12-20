# WCAWE 和 MGAWE 完整端口矩阵

按 [N 端口实施计划](../optimization/strategy-interfaces/n-port-s-matrix-plan.md) 接入通用复数矩阵。对受支持的单模传播波端口，WCAWE 和 MGAWE 默认输出完整矩阵。Direct 使用 `--s-output matrix` 接入内部验证。已有双通道和场文件流程使用 `--s-output legacy`。

所有端口的边界项都参与装配。每个入射列独立施加 1 W、0°，同一频率的算子及因子可共享。WCAWE 逐列保留原标量校正递推。固定 MGAWE 按展开点共用因子，每列独立构基，默认每列完成 3×12 个局部矩。自适应 MGAWE 按列决定扩展，按轮合并同时请求相同频率的列。残差超差写入诊断。完整矩阵及端口表在成功发布前与 schema 4 的哈希绑定。参见[工程参考](../engineering-reference.md#结果目录与文件)。

## 回归与运行

Windows MSVC Release 的 native 与 oneMKL 构建均通过 fastsweep、io parser、sparse solver 三组 CTest。另执行下列命令。

```powershell
node scripts/s_matrix_smoke.mjs --solver $solver --out $matrixSmoke
node scripts/true_residual_acceptance_smoke.mjs --solver $solver --out $residualSmoke
python -B scripts/s_matrix_io_smoke.py -v
```

CLI 烟测覆盖一端口反射、双端口各列和 Direct 的复数核对、WCAWE 与 MGAWE 的默认矩阵及显式矩阵输出、双通道兼容与错误配置。既有残差烟测 26 项通过。IO 测试 5 项通过，覆盖两端口和三端口 Touchstone 排列、端口换序、篡改和缺项拒绝以及完整矩阵无源性。三端口数值单测验证共享矩阵及每列零阶、高阶右端项、真实残差和接收归一化。小波导两种自适应 MGAWE 均以 2 次分解、4 次回代完成；严格真实残差报告标为 `unmet` 且发布矩阵，另一次构基失败未发布成功结果。四端口 schema 4 在本地归档夹具核对了矩阵、端口表和全部入射列的诊断文件。

## IOStructure 快扫

两档分别使用原档网格，数值单模波端口、零阶棱元、4 线程 PARDISO。每个运行均完整发布 90–100 GHz 的 101 点、每点 16 个复数。用 HFSS 的原生 `.s4p` 按端口 1–4 和同频点比较幅值。阶段计时与原历史 HFSS 日志分别保存。各次运行命令写入相应的 `run.json`。

```powershell
& $solver --aedt $aedt --mesh $mesh --basis-order 0 --port-method numerical `
  --linear-solver direct --sweep wcawe --wcawe-order $order --max-sweep-points 101 `
  --s-output matrix --no-write-all-fields --out $wcaweOutput
& $solver --aedt $aedt --mesh $mesh --basis-order 0 --port-method numerical `
  --linear-solver direct --sweep mgawe --max-sweep-points 101 `
  --s-output matrix --no-write-all-fields --out $mgaweOutput
python -B scripts/compare_s_matrix.py --solver-run $run --hfss $reference `
  --port-map 1,2,3,4 --out $comparison
```

| 网格 | 方法 | 数值分解 / 全阶 RHS | 全流程（s） | 主通道幅值相对 L2 | 主通道最大幅值绝对差 | 最大奇异值 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Setup2 | WCAWE Q12 | 1 / 48 | 42.96 | 0.920423% | 0.0450955 | 1.000013605 |
| Setup2 | MGAWE 每列 3×12 | 3 / 144 | 93.48 | 0.006616% | 0.0003244 | 1.000000001 |
| RefinedB | WCAWE Q16 | 1 / 64 | 82.47 | 0.008701% | 0.0004114 | 1.000001843 |
| RefinedB | MGAWE 每列 3×12 | 3 / 144 | 140.96 | 0.011273% | 0.0004889 | 1.000000003 |

主通道是 $S_{31}$。Setup2 上 WCAWE 最大幅值偏差发生在 100 GHz，完整矩阵的最大奇异值也略高于 1。比较器保留这些观测。HFSS 两档扫频日志分别为 57 s 与 77 s，和 BP-FEM 全流程的计时边界各自保留。复数相位的跨软件判定仍需独立对齐端口模极性、参考面和参考阻抗。 [Setup2 WCAWE](../../tmp/nport-20261125/ios-matrix/setup2-wcawe-metrics/s_matrix_comparison.json) · [Setup2 MGAWE](../../tmp/nport-20261125/ios-matrix/setup2-mgawe-metrics/s_matrix_comparison.json) · [RefinedB WCAWE](../../tmp/nport-20261125/ios-matrix/refinedb-wcawe-metrics/s_matrix_comparison.json) · [RefinedB MGAWE](../../tmp/nport-20261125/ios-matrix/refinedb-mgawe-metrics/s_matrix_comparison.json)

内部核对在 Setup2 网格上另取 100 GHz 单点。该点 $|S_{31}|$ 为 WCAWE 0.938525、MGAWE 0.983642、同网格 Direct 0.983642、HFSS 快扫 0.983620。该观测把 Setup2 频带边缘的主要幅值差定位到 WCAWE 快扫路径。分离 Taylor 近似和降阶基带来的误差需再做针对性验证。 [内部单点结果](../validation/historical-evidence.md#setup2-direct-20261125)

原生复数数据使用 CSV 加端口和归一化元数据。标准 Touchstone 结果导出、多模或倏逝通道、场文件入射列选择，以及 AWE、GAWE、ALPS 的矩阵迁移属于后续批次。完整矩阵对比和回归产物保存在本次本地工作目录。

## 2026-11-26 正式算例库归档

完整矩阵、端口映射、逐频比较、校验清单和重绘说明见[四端口快扫对照](../../../../benchmark/comparisons/2026-11-26-ios-four-port-fast-sweep/README.md)。

本页记录 2026 年 11 月的实现范围。后续的矩阵路径和输出限制见[原生全矩阵快速扫频与三例复测](2026-12-19-native-matrix.md)。
