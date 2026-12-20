# BP-FEM 维护入口

先确认任务范围和实际仓库。按[接手指南](docs/development-workflow/agent-handoff.md)选读相关专题，复核旧结论时查[历史证据索引](docs/validation/historical-evidence.md)。涉及改动时，按[修改规范](docs/development-workflow/change-policy.md)同步实现、受影响测试、权威说明和[变更记录](docs/changes/README.md)。

- 先核对当前工作树，包括未跟踪源码、测试和构建清单。已有程序可能来自另一份源码。
- 保留 AEDT 的原始字节。显式指定配套工程和网格，根目录 `current.ngmesh` 对应 `IOStructure.aedt`。新实验单独指定 `--out`。
- 修改物理或降阶算法先查[不变量](docs/primitives/invariants.md)和[公式映射](docs/architecture/algorithm-map.md)。区分端口外积与显式替换、普通转置与共轭转置、首列与全矩阵。
- 按[检查入口](docs/development-workflow/after-editing.md)复核受影响分支。发布成功只说明已产生结果，精度还要核对原系统残差、停止原因和独立参照。

按任务选读随仓的[变更复核](.agents/skills/bpfem-change-review/SKILL.md)或[论文公式与实现核查](.agents/skills/bpfem-formula-audit/SKILL.md)。仅检出仓库时可直接按[开发与维护](docs/development-workflow/README.md)查证，无需额外安装。

若仓库同级有配套管理区，查旧资料可另读 `../.agents/skills/bpfem-evidence-lookup/SKILL.md`，比较扫频数据可另读 `../.agents/skills/bpfem-sweep-compare/SKILL.md`。
