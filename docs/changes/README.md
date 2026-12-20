# 项目变更记录

每条记录对应一项可独立审查的变更。文件名为 `YYYY-MM-DD-主题.md`，同一任务的复测直接更新原记录。旧记录中的命令、测试数和结果对应当时的版本。当前可用测试见[测试入口](../testing/README.md)和[构建注册](../../cmake/Tests.cmake)，查旧文件见[历史证据索引](../validation/historical-evidence.md)。

- [2026-12-20 工作区工具与跨机迁移](2026-12-20-workspace-migration.md)
- [2026-12-20 文档入口与历史证据核验](2026-12-20-document-governance.md)
- [2026-12-20 工程整合、数值复验与质量提升](2026-12-20-engineering-integration.md)
- [2026-12-19 显式 TFE Block ALPS 端口拟合与带内选模](2026-12-19-alps-adaptive.md)
- [2026-12-19 单次全矩阵快速扫频与三例复测](2026-12-19-native-matrix.md)
- [2026-12-17 孤立表面检查与 MUMPS-WCAWE 自适应回代精化](2026-12-17-mumps-wcawe-stability.md)
- [2026-12-17 固定 Block ALPS 完整散射矩阵](2026-12-17-block-alps-matrix.md)
- [2026-12-17 稀疏分解、回代与峰值内存优化](2026-12-17-sparse-performance.md)
- [2026-12-17 跨算法 C++ 实现优化与配对复核](2026-12-17-shared-performance.md)
- [2026-12-16 WCAWE 分项计时、性能优化与配对验证](2026-12-16-wcawe-performance.md)
- [2026-12-16 架构调整与配对回归](2026-12-16-architecture.md)
- [2026-12-16 显式 TFE 模态替换与配对复核](2026-12-16-modal-tfe.md)
- [2026-12-16 第 4.6 节无损双端口扫频对照](2026-12-16-sweep46.md)
- [2026-12-13 BP-FEM 分批整改与验证](2026-12-13-bpfem-review.md)
- [2026-11-30 数值波端口高阶 TE 端接](2026-11-30-wave-port-termination.md)
- [2026-11-28 VF 插值扫频](2026-11-28-vector-fitting-sweep.md)
- [2026-11-26 HFSS 对照整改](2026-11-26-hfss-review-repair.md)
- [2026-11-25 BP-FEM 项目审查与 WCAWE 对照汇总](2026-11-25-wcawe-project-summary.md)
- [2026-11-25 通用 N 端口 S 矩阵](2026-11-25-n-port-s-matrix.md)
- [2026-11-25 MGAWE 默认 3 点 × 12 阶](2026-11-25-mgawe-default-order.md)
- [2026-11-24 端口与出参校验整改](2026-11-24-p1-run-correctness.md)
- [2026-11-24 BP-FEM 全项目审查](2026-11-24-bpfem-project-audit.md)
- [2026-11-20 可复现的运行记录与归档](2026-11-20-run-publication.md)
- [2026-11-20 端口与装配物理基线](2026-11-20-port-assembly-smoke.md)
- [2026-11-20 本地构建与回归入口](2026-11-20-local-build-regression.md)
- [2026-11-20 展开点求解会话与迭代残差](2026-11-20-expansion-solver-isolation.md)
- [2026-11-20 真实残差自适应扫频原型](2026-11-20-adaptive-true-residual.md)
- [2026-11-20 MGAWE 与 WCAWE 审查及验证](2026-11-20-mgawe-wcawe-audit.md)
- [2026-11-18 新增 Agent 快速接手指南](2026-11-18-agent-handoff.md)
- [2026-11-18 文档体系重构](2026-11-18-documentation-restructure.md)

## 模板

```markdown
# 变更主题

- 目标与范围：
- 基线版本、工作树与实测程序来源：
- 影响文件与权威页：
- 接口、默认值和数值约定：
- 复测范围、命令、配置与实际结果：
- 证据位置与状态（原位、归档、版本不符或未核）：
- 已知限制、失败或待核实：
- 与旧版本的关系及回退方法：
```

规范见[代码与文档修改规范](../development-workflow/change-policy.md)。
