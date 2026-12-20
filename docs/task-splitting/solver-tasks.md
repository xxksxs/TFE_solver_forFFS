# 稀疏线性求解任务

先从[求解器选择](../architecture/solver-selection.md)和[线性代数约定](../primitives/linear-algebra.md)确定要改的是矩阵、后端、预条件器还是分解复用。`--sweep direct` 逐频求解，`--linear-solver direct` 选择 PARDISO。是否编入依赖须核对配置与运行报告。

- [SparseMatrix](../../src/linalg/SparseMatrix.cpp)用复对称上三角，复核固定图、索引范围和乘法中的普通转置镜像。
- [稀疏工厂](../../src/factory/SparseSolverFactory.cpp)决定实际后端和预条件。[扩展点](../overview/extension-points.md#新增线性后端或预条件器)列出接口、构建和运行库入口。保持线性代数代码与 CLI 隔离。
- [固定矩阵会话](../../include/bpfem/linalg/FactorizedSolveSession.hpp)借用矩阵和后端。同图异值时复核数值因子重建。按[分解能力](../../include/bpfem/linalg/IFactorizedSparseSolver.hpp)分开检查普通批量、逐列受检批量和外部修正。
- 以[原系统残差](../../include/bpfem/linalg/SolveResidual.hpp)和 `SolveStatus` 判定结果。检查迭代耗尽、非有限值、直接分解失败、修正后残差与下一次会话恢复。区分回代向量数和库调用次数。

按[构建检查](../testing/build-checks.md)选择受影响的 Native、oneMKL、MUMPS 或组合配置。对每个已构建目录 `$build` 在仓库根目录运行以下检查。

```powershell
ctest --test-dir $build -C Release -R '^(sparse_solver_tests|fastsweep_tests|cli_(direct|gmres|mumps))$' --output-on-failure --no-tests=error
```

CLI 测试按依赖注册。核对实际执行的后端，再对照[残差判读](../validation/residual-expectations.md)与同条件复数 S。历史单算例的收敛或失败不能推及所有预条件配置。
