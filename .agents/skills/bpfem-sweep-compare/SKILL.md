---
name: bpfem-sweep-compare
description: 对照 BP-FEM 快速扫频与同网格 Direct 或 HFSS 的散射参数，复核逐频误差、完整矩阵、配对计时和峰值内存。用于请求数据比较或设计配对复测，单纯讲解阶数或查找旧曲线时无需启动本流程。
---

# BP-FEM 扫频对照

本文件所在目录的 `../../..` 为仓库根。按[验证流程](../../../docs/validation/validation-workflow.md)固定参考、范围、误差目标、允许改变的因素和预算。只要方案就止于方案。只读复核用现有文件或内存计算，不自动初始化工作区、刷新、恢复、求解或外发。仅有仓库时，按[工程手册](../../../docs/engineering-reference.md)给出可执行的配对条件。缺运行、参考、依赖或端口映射时标明缺口，不用示例替代。

## 确认配对

- 核对[来源批次](../bpfem-evidence-lookup/SKILL.md)、工程和网格 SHA-256、有效单元、材料、边界和基阶。按[端口定义](../../../docs/algorithms/ports.md)与[验证表](../../../docs/validation/port-validation.md)核对端口方程、面与模序、极性、激励幅相、参考面、阻抗及归一化。记录 HFSS 设计、Setup、收敛证据及实际 Fast、Discrete 或 Interpolating 类型，分别取数。
- 核查[发布状态与输出摘要](../../../docs/primitives/output.md)，按 `(Hz, 接收 i, 入射 j)` 匹配，保留复数原值、端口映射和频率单位。完整矩阵每频须有 N 路真实入射、N² 个有限值，不用互易补列。只有 S11、S21 时结论限于这两通道。说明频点交集和插值，子集不代表全带。
- 同一离散的 Direct 复数 S 用于衡量降阶误差。跨软件 HFSS 幅值偏差单列，不能证明相位或极性一致。核查[原系统残差](../../../docs/validation/residual-expectations.md)、停止、回退及失败记录，分别判定发布和精度。

## 按输入选工具

以下脚本在仓库根调用时都会写输出。获准生成结果时使用独立目录，最后一项还需获准实际求解。

- [compare_runs.py](../../../scripts/compare_runs.py) 接收两个已发布的 schema 3 或 4 运行目录，参考在前。`errors.csv` 保留逐频复数，`summary.json` 含最大值、RMS 和相对 L2。`--first-column` 只取 S11、S21，`--shared-only` 只取相同 Hz 点，计时仍涵盖原始运行。
- [compare_s_matrix.py](../../../scripts/compare_s_matrix.py) 用 schema 4 目录与 Touchstone 1.x `.sNp` 对照幅值。`--port-map` 按 HFSS 文件顺序列 BP-FEM 通道号。默认要求明确的 Modal、未重归一化且无固定阻抗头。Terminal 或不明参考仅作注明限制的描述性对照。`s_matrix_comparison.json` 给出各通道最大绝对幅值差和相对 L2，`s_matrix_comparison.csv` 的 `relative_mag_error` 为比值。
- [compare_with_hfss.py](../../../scripts/compare_with_hfss.py) 用显式标注 Hz、kHz、MHz 或 GHz 的 HFSS 线性幅值 CSV 与 `s_parameters.csv`（Hz）比较 S11、S21。需 NumPy、pandas、Matplotlib。查 `comparison_inputs.json` 的 `grid` 及实际重叠范围。`tfe_compare.csv` 用 GHz，`benchmark_summary.csv` 汇总线性幅值和 dB 差，相对百分比按原始列另算。
- [benchmark_pair.py](../../../scripts/benchmark_pair.py) 用同一组参数、同后端串行交替运行两个程序版本，要求 `--s-output matrix`。读取 `runs.csv` 和 `summary.json` 的 `timing_exclusions`、`failed_limits` 及实际工作量。未设门限时只报告观测。

## 汇报依据

按[逐频定义](../../../docs/validation/s-parameters.md)保留通道与样本数。幅值相对误差为 100 × 两幅值之差的绝对值 / 参考幅值，单位 %。`magnitude_rel_percent` 已是百分数，`relative_mag_error` 需乘 100。零分母留空并列绝对差，正的近零点标记后保留。报告极值位置、RMS 和实际定义域，另列相对 L2。用户另定指标时按约定复算。

按[性能口径](../../../docs/testing/performance.md)记录版本、后端、机器、线程、阶次、全阶点或展开点、分解及回代、输出点和场设置。分列读入、装配、离线、在线、频域、导出和全程，重叠项不重复相加。HFSS 取 Profile 的 Frequency Sweep，制网与自适应另列。`peak_memory_mb` 为 MiB，乘 `2^20/10^9` 转十进制 GB。注明进程和时间窗，区分 hf3d、进程树与库内估算。分进程串行逐列时求解时间相加、峰值取大，单进程共享工作只计一次。

交付配对依据、逐频数据、日志及逐轮观测，按实际轮数列中位数与范围，注明单轮或失败。精度、网格、入射列、时间窗或内存范围不匹配时列出差异，避免同条件排名。用户指定 Origin 时保留列数据、可编辑工程与原生导出。
