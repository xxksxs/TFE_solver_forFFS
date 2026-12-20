# BP-FEM 维护入口

先确认任务范围和实际仓库。按[接手指南](docs/development-workflow/agent-handoff.md)选读相关专题，复核旧结论时查[历史证据索引](docs/validation/historical-evidence.md)。涉及改动时，按[修改规范](docs/development-workflow/change-policy.md)同步实现、受影响测试、权威说明和[变更记录](docs/changes/README.md)。

- 先核对当前工作树，包括未跟踪源码、测试和构建清单。已有程序可能来自另一份源码。
- 保留 AEDT 的原始字节。显式指定配套工程和网格，根目录 `current.ngmesh` 对应 `IOStructure.aedt`。新实验单独指定 `--out`。
- 修改物理或降阶算法先查[不变量](docs/primitives/invariants.md)和[公式映射](docs/architecture/algorithm-map.md)。区分端口外积与显式替换、普通转置与共轭转置、首列与全矩阵。
- 按[检查入口](docs/development-workflow/after-editing.md)复核受影响分支。发布成功只说明已产生结果，精度还要核对原系统残差、停止原因和独立参照。

四项流程随仓库检出，可直接按需打开，无需安装个人工具。

- [变更复核](.agents/skills/bpfem-change-review/SKILL.md)和[论文公式与实现核查](.agents/skills/bpfem-formula-audit/SKILL.md)用于源码与验证审查。
- [算例与证据查询](.agents/skills/bpfem-evidence-lookup/SKILL.md)和[扫频结果对照](.agents/skills/bpfem-sweep-compare/SKILL.md)用于追溯和比较。只读工作不建档、刷新、还原或重算。缺外部原件时列明未核项。

换机、建空工作区或转移资料先读[工作区迁移](docs/development-workflow/workspace-migration.md)。通用工具随仓维护。新增算例、参考解、登记、实验、论文、图源和私有包留在仓外，不随代码上传。
