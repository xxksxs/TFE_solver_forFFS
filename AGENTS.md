# BP-FEM 维护入口

从[接手指南](docs/development-workflow/agent-handoff.md)定位任务，按[修改规范](docs/development-workflow/change-policy.md)同步实现、受影响测试、权威说明和[变更记录](docs/changes/README.md)。

- 先核对当前工作树，包括未跟踪源码、测试和构建清单。已有程序可能来自另一份源码。
- 保留 AEDT 的原始字节。显式指定配套工程和网格，根目录 `current.ngmesh` 对应 `IOStructure.aedt`。新实验单独指定 `--out`。
- 修改物理或降阶算法先查[不变量](docs/primitives/invariants.md)和[公式映射](docs/architecture/algorithm-map.md)。区分端口外积与显式替换、普通转置与共轭转置、首列与全矩阵。
- 按[检查入口](docs/development-workflow/after-editing.md)复核受影响分支。发布成功只说明已产生结果，精度还要核对原系统残差、停止原因和独立参照。
