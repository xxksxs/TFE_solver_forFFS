# 端口与出参校验整改

> **版本提示**。下文显式指定 `--require-true-residual` 后超差退出的记录对应 2026-11-24 审查版。自 2026-11-25 起，该参数是 `--report-true-residual` 的兼容别名，超差本身只标记 `unmet`，仍发布已算出的结果。见[现行 CLI 的两个报告选项](../cli-reference.md#wcawe-与真实残差报告)与[残差判读表](../validation/residual-expectations.md#版本与停止条件)。

基线为 `72318cb139f9d27e96d135f485a1092709ae8fde`。整改在 `agent/human-readable-readme` 的 BP-FEM 工作树中集成。数值对照使用现有小波导与 IOStructure 夹具。运行产物写入独立临时目录。

## 端口和激励

`PortFaceResolver` 在直接面编号和 sheet 解析都完成后检查最终 NGMesh 面是否重复。求解器入口调用 `ResultExtractor::validatePortExcitation`，要求 S11/S21 单列散射响应由第一物理端口的有限正功率入射产生。约束基于已解析的端口和激励，逐频率的截止状态仍由扫频模型处理。同一 AEDT 物理端口多条模态激励的解析属于另一项工作。

入口见 `src/io/PortFaceResolver.cpp:158`、`src/post/ResultExtractor.cpp:14` 和 `src/app/Application.cpp:558`。

## S 参数输出身份

求解器完成并关闭 `s_parameters.csv` 后计算字节 SHA-256，记录到同一运行 schema 3 的 `run.json`。Direct 比较、两种 HFSS 比较及归档先检查实际解析的 CSV 字节。显式 `--allow-legacy` 支持历史 schema 1/2 比较，输出身份标记为 `legacy-unverified`。schema 3 的缺失或错误哈希会拒绝，归档要求 schema 3。详细入口见[工程参考](../engineering-reference.md#hfss-比较)。

写出和指纹分别见 `src/app/Application.cpp:812` 和 `src/core/RunReport.cpp:348`。四种入口的 32 项身份检查中，10 项生成可验证的产物，22 项按预期拒绝。

## 第一组回归

| 工况 | 基线 | 整改后 |
| --- | --- | --- |
| 小波导重复面、缺激励、零功率、仅后端口激励、多个物理端口同时激励 | 退出 0 并发布 | 五种输入各退出 1，保留失败诊断 |
| 小波导正常 Direct、MGAWE、WCAWE | 成功 | 三条路径成功，CSV 指纹与独立 SHA-256 一致 |
| 用同网格、同频点的 MGAWE CSV 替换一份 WCAWE CSV | 比较和归档可接受 | 比较和归档均拒绝，显式历史兼容也不能跳过 schema 3 校验 |
| 合法历史 schema 2 比较 | 默认可读取 | 默认拒绝，显式 `--allow-legacy` 后可读取 |
| IOStructure Direct 90、95、100 GHz | 101 点基线的三个对应样点 | 输入 SHA-256 一致，两个通道的复数 S 参数逐值相同 |

Windows Release 的 `native`、`mkl` 和 `mkl-mumps` 各通过三项 CTest。MKL 的波导与 Pillbox 四组端口烟测全部通过。测试使用 `scripts/run-local-regression.ps1 -Profile <配置> -Configuration Release` 和 `scripts/port_assembly_smoke.mjs`。身份实验在正常发布后运行 `node scripts/compare_ios_fastsweeps.mjs --direct --results-root <结果根目录>`，再用 `--run WCAWE=<替换 CSV 的副本目录>` 复测。归档使用 `python scripts/archive_run.py <运行目录> <临时算例> --label <批次> --aedt waveguide.aedt --mesh waveguide.ngmesh`。

## 论文扫频的显式真实残差验收

本节记录原审查批次。2026-11-25 确定最终扫频的真实残差只报告，超差的结果继续发布。当前接口为 `--report-true-residual <容差>`，旧参数映射到同一报告行为。MGAWE 在每个已选展开点计算完设定数量的矩。

相同网格、相同 5 个频点的波导复测表明，WCAWE 六阶在 9.5 GHz 展开时最大真实相对残差为 `3.18e-6`。在 7.55 GHz 展开后求值于 9–10 GHz，最大 Taylor 相对残差仍为 `8.42e-8`，最大真实相对残差为 `5.66`，S11 和 S21 对 Direct 的最大复数绝对差为 `3.626` 和 `0.99998`。MGAWE 2001 的对应远展开算例也出现约 `3.626` 的 S11 最大绝对差。差异来自近截止展开多项式在同一截止分支内的远距离外推。

这段 WCAWE 远展开数据来自仍支持手动覆盖的审查版本。后续版本固定使用实际扫频首末的算术平均，当前 `true_residual_acceptance_smoke.mjs` 用同一截止分支内的宽频带和近截止端点复测验收。

新增 `--require-true-residual <容差>`，在调用者显式指定时，使用最终 ROM 重构场验收真实残差。正常结果以 `met` 发布。远展开和近截止失准的计算在暂存诊断中标记 `unmet`，退出非零。论文模式的求解公式和默认策略沿用基线。工程 MGAWE 继续通过自己的自适应参数选点，两个验收入口互斥。

MGAWE 与 WCAWE 分别从 `src/sweep/MgaweSweep.cpp:265`、`src/sweep/WcaweSweep.cpp:155` 提供重构场和原算子所需参数，公共验收函数见 `src/fastsweep/FastSweepDiagnostics.cpp:48`。

`node scripts/true_residual_acceptance_smoke.mjs --solver <求解器> --out <新目录>` 的最终 21 项检查通过。包括同网格 Direct 复数对照、MGAWE 与 WCAWE 中心点达标、远展开和近截止拒绝、WCAWE 跨截止拒绝、无验收选项对照及非法参数验证。四个 Windows 配置的 12 项 CTest 以及端口和 CSV 身份回归在最终工作树再次通过。

同一入口后续加入三项 CLI 数字语法回归。`--max-sweep-points 2junk`、`--basis-order 0.5` 和 `--tolerance 1e-10Hz` 修复前均退出 0，统一按完整数值解析后均退出非零并指明错误参数。
