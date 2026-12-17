# BP-FEM 微波频域有限元求解器

[进入项目文档](docs/README.md)，查看构建、运行、算法和验证说明。新 Agent 从[快速接手指南](docs/development-workflow/agent-handoff.md)开始。

选择 `--sweep alps` 时，默认用固定 12 步的 [Block ALPS](docs/optimization/alps-sweep/README.md) 计算完整的 $N\times N$ 复数散射矩阵，需要启用 oneMKL。复现旧版双边 Padé 双通道结果时，显式传入 `--alps-model pade --s-output legacy`，并沿用原阶数与展开点。见[迁移与验证记录](docs/changes/2026-12-17-block-alps-matrix.md)。

修改项目请遵循[代码与文档修改规范](docs/development-workflow/change-policy.md)，并在[变更记录](docs/changes/README.md)留痕。

[模块与依赖](docs/architecture/README.md) · [算法与源码](docs/architecture/algorithm-map.md) · [构建和测试](docs/testing/README.md) · [2026-12-16 架构调整与复验](docs/changes/2026-12-16-architecture.md)
