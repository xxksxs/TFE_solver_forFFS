# 编辑前准备

## 确认工作树与范围

在实际仓库根目录查看当前状态。已暂存、未暂存和未跟踪的有效开发成果都可能参与本轮构建。

```powershell
git rev-parse --show-toplevel
git rev-parse HEAD
git status --short --branch --untracked-files=all
git diff --stat
git diff --cached --stat
```

若副本没有 Git 元数据，核对来源清单、文件摘要与实际差异。修改前区分已有工作与本次增量。并行协作时标出文件归属。公共头、构建清单和索引等共享文件各由一人合并，交叉复核调用方与测试。

## 确认验证对象

- 从[运行流程](../overview/runtime-flow.md)和[扩展点](../overview/extension-points.md)定位生产路径、消费者与已有验证。列出受影响的输入、输出、可选后端和关键不变量。建立基线时从这份源码构建，记录工具链、配置、依赖、线程和程序摘要。
- 从[科研资产清单](../validation/asset-inventory.md)选配套工程、网格和参考数据。核对设计、Setup、扫频、材料、端口面与方向、模态、频率单位及字节摘要。已有证据可用[配对清单](../cli-reference.md#配对清单)随运行校验。根目录的 `current.ngmesh` 配套 `IOStructure.aedt`，波导滤波器另取配套网格。
- 把验收目标落实到具体输入和观测量。离散误差用解析解或网格收敛，降阶误差用[同网格 Direct](../engineering-reference.md#同网格复核)，[跨软件对照](../engineering-reference.md#hfss-比较)单列参考定义。对性能改动先固定精度、输出负载、测量边界和需要改变的一项。

## 安排文件

按任务选独立的 `build_*/`、`tmp/<实验标识>/` 或 `result_*/`。把派生输入、命令、原始输出和汇总分开保存。工程可能内嵌二进制数据，保留原始字节，派生工程单列来源与摘要。忽略目录可能含人工核验资料，整理前确认来源、可再生性和归档位置。
