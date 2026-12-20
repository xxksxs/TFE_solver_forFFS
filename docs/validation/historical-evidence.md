# 历史证据索引

本页索引六篇历史文档引用的 12 份原件。每个三级标题是一个固定检索键，原路径相对项目总目录 `TFE-FEM-solver/`，大小按解压后的原始字节计。各批次的网格、端口、参考解、计时和未验证项以对应原文为准。检索键中的日期标识原记录批次，12 份原件均归入 2026-12-20 的历史包。

## 如何核对原件

1. 在项目总目录下找到 `TFE-Direct/项目管理/归档/20261220-old-runs/manifest.csv`，用下列原路径精确匹配 `path`，保留大小写和斜杠。该路径应当只有一行。核对同一行的 `zip`、`bytes`、`sha256`。
2. 从清单同目录的指定 ZIP 只读打开 `member`。成员名应为 `data/` 加该条完整的小写 SHA-256。读取成员内容，独立计算字节数和 SHA-256，再与清单和本页逐项核对。
3. 克隆源码不会同时取得这些原件。缺清单、缺包或缺成员时标为“未核”，键不唯一或字节不符时记录冲突。核对通过只说明历史文件身份一致，不能据此判定当前版本精度或性能。

本机配有项目管理工具时，可在 `TFE-Direct/` 下按原路径和摘要查询。以下命令核对 Setup2 的 Direct 单点结果。

```powershell
python -B -X utf8 项目管理/维护/lookup_evidence.py "TFE-Direct/bp_filter/tmp/nport-20261125/setup2-direct-single/result_DIRECT_MATRIX/s_matrix.csv" --sha256 74cc8dbf04b019177accc94515f6af1afb6f685d6d2ab8931049b0b66300ca11
```

## 2026-11-25 四端口单点核对

见[完整端口矩阵](../changes/2026-11-25-n-port-s-matrix.md)。

### setup2-direct-20261125

Setup2 的 Direct 单点全矩阵，100 GHz，4 个入射列共 16 个复数元素。

- 原路径 `TFE-Direct/bp_filter/tmp/nport-20261125/setup2-direct-single/result_DIRECT_MATRIX/s_matrix.csv`
- 归档包 `01-tmp.zip`，原件大小 1041 字节
- SHA-256 `74cc8dbf04b019177accc94515f6af1afb6f685d6d2ab8931049b0b66300ca11`

## 2026-11-25 双通道快扫

见[WCAWE 对照汇总](../changes/2026-11-25-wcawe-project-summary.md)。

### setup2-wcawe-20261125

Setup2 单线程 WCAWE Q12，首列 S11、S21 与 HFSS Fast Sweep 对照。

- 原路径 `benchmark/IOStructure/results/2026-11-25-wcawe-hfss-fast-sweep/run.json`
- 归档包 `04-benchmark.zip`，原件大小 26600 字节
- SHA-256 `57de999a3c5e1f602b423223614993cd6f89d988f0beaf27b1e07060768f6e2e`

### refinedb-wcawe-20261125

RefinedB 单线程 WCAWE Q16，首列 S11、S21 与 HFSS Fast Sweep 对照。

- 原路径 `benchmark/IOStructure_406035/results/2026-11-25-wcawe-hfss-fast-sweep/run.json`
- 归档包 `04-benchmark.zip`，原件大小 26584 字节
- SHA-256 `6caacd93d9b03dd81924db278ba843ab110ffb821627b3927f4a1833c28a55bd`

## 2026-11-27 四端口快扫

见[求解器整改与重构实施计划](../superpowers/plans/2026-12-13-bpfem-refactoring.md)。

### refinedb-wcawe-timing-20261127

RefinedB 四端口 WCAWE 的阶段计时，1 次分解、64 个右端。

- 原路径 `TFE-Direct/bp_filter/tmp/ios-406035-rerun-20261127/runs/wcawe/result_WCAWE_MATRIX/timing.json`
- 归档包 `01-tmp.zip`，原件大小 1777 字节
- SHA-256 `4b295a563d2cb1e4f55535db74c447c650b6c669a3779b95d6b758033d5eaadf`

### refinedb-wcawe-diagnostics-20261127

同批 WCAWE 的递推诊断，展开点为 95 GHz，四个入射列各 16 阶。

- 原路径 `TFE-Direct/bp_filter/tmp/ios-406035-rerun-20261127/runs/wcawe/result_WCAWE_MATRIX/diagnostics.json`
- 归档包 `01-tmp.zip`，原件大小 1776 字节
- SHA-256 `f8109ed278cf84953dd287f1890ccd0772f9c39b5578cf035deb9a3cbc43e439`

### refinedb-mgawe-20261127

同批 RefinedB 四端口 MGAWE 运行配置，3 次分解、144 个右端。

- 原路径 `TFE-Direct/bp_filter/tmp/ios-406035-rerun-20261127/runs/mgawe/result_MGAWE_MATRIX/run.json`
- 归档包 `01-tmp.zip`，原件大小 17500 字节
- SHA-256 `68e10e4bd848be335577fc6592cf4d581341560435487cf3c3546191d53f5982`

## 2026-11-29 VF 探点基线

见[VF 频率导数与自适应采样实施方案](../optimization/strategy-interfaces/2026-11-30-vf-derivative-sampling-plan.md)。

### refinedb-vf-20261129

RefinedB 的 VF 均匀种子探点基线，26 次分解、104 个右端，供后续斜率试验定位。

- 原路径 `TFE-Direct/bp_filter/tmp/vf-adaptive-probe-20261129/refinedb/uniform/solver/result_VF_MATRIX/run.json`
- 归档包 `01-tmp.zip`，原件大小 18405 字节
- SHA-256 `6eedfe2d3164bb210f2b29e6f622e0779ae57062d60c79be2eabb6e8a3fb7210`

## 2026-11-30 高阶 TE 端接

见[数值波端口高阶 TE 端接](../changes/2026-11-30-wave-port-termination.md)。

### wg-vf-diagnostics-20261130

波导带通滤波器附加两个 TE 端接模，41.979–41.982 GHz 的 VF 诊断。

- 原路径 `TFE-Direct/bp_filter/tmp/wg-4198-diagnosis-20261130/production-vf-two/solver/result_VF_MATRIX/diagnostics.json`
- 归档包 `01-tmp.zip`，原件大小 3046 字节
- SHA-256 `df6b01ef6a5202e232d2049877cd653fc392c553f4c5600c47f3cd2424a3da88`

### wg-direct-local-20261130

波导带通滤波器附加两个 TE 端接模，41.940–42.020 GHz 的 41 点 Direct 双通道输出。

- 原路径 `TFE-Direct/bp_filter/tmp/wg-4198-diagnosis-20261130/production-local-two/solver/result_DIRECT_MATRIX/s_parameters.csv`
- 归档包 `01-tmp.zip`，原件大小 5737 字节
- SHA-256 `5e30644677dad4a1ab4e39bf41e5a4237a0c81ff007cfa60dad3eff03b00e1b5`

## 2026-12-13 分批复核

见[分批整改与验证](../changes/2026-12-13-bpfem-review.md)。

### refinedb-wcawe-20261213

RefinedB 最终版单次对照的 WCAWE Q16，1 次分解、64 个右端。

- 原路径 `TFE-Direct/bp_filter/tmp/review-1213/refFinal-wcawe/result_WCAWE_MATRIX/run.json`
- 归档包 `01-tmp.zip`，原件大小 17479 字节
- SHA-256 `fb1a40bd0891f5e00ff4b7b3c356ce35fb05ca5025fd726a835a24b0fe0c668c`

### refinedb-mgawe-20261213

RefinedB 最终版单次对照的固定 MGAWE 3×12，3 次分解、144 个右端。

- 原路径 `TFE-Direct/bp_filter/tmp/review-1213/refFinal-mgawe/result_MGAWE_MATRIX/run.json`
- 归档包 `01-tmp.zip`，原件大小 17467 字节
- SHA-256 `b12a13798fc914cd58d5f4127aa23562a07f9f12ab5ad64b6c0fdc34b083d5b8`

### refinedb-vf-20261213

RefinedB 最终版单次对照的自适应 VF，26 次分解、104 个右端。

- 原路径 `TFE-Direct/bp_filter/tmp/review-1213/refFinal-vf/result_VF_MATRIX/run.json`
- 归档包 `01-tmp.zip`，原件大小 18391 字节
- SHA-256 `47be108ef9e4d1744602a270c9eadd8d84bef9bd8e47e8fa95aaa2c59e2a2417`
