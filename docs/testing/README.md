# 测试索引

从仓库根目录运行，替换构建目录与配置名。先列出已注册项目，再检查实际通过数量。未构建、禁用或仅验证能力拒绝的后端均应单独记录。

```powershell
ctest --test-dir build -C Release -N
ctest --test-dir build -C Release --output-on-failure --no-tests=error
```

## 七个 CTest 入口

| 入口 | 复核内容 |
|---|---|
| [application_tests](../../tests/application_tests.cpp) | 应用层选项、运行与模型传入。CTest 传入矩形波导夹具路径。 |
| [fastsweep_tests](../../tests/fastsweep_tests.cpp) | 下表十一组实现由同一可执行程序调度。 |
| [vector_fitting_tests](../../tests/vector_fitting_tests.cpp) | VF 拟合、模型评估与留出样本的通道数及有限性，结合构建特性解释可运行范围。 |
| [vf_probe_sampling_tests](../../tests/vf_probe_sampling_tests.cpp) | 自适应探点、预算和保留点。 |
| [io_parser_tests](../../tests/io_parser_tests.cpp) | 工程、网格、边界、材料、激励与四面体梯度。 |
| [s_matrix_calibration_tests](../../tests/s_matrix_calibration_tests.cpp) | 完整散射矩阵的参考面校准。 |
| [sparse_solver_tests](../../tests/sparse_solver_tests.cpp) | 稀疏后端、预条件、分解会话与收敛状态。 |

## 快速扫频测试定位

[Cases.hpp](../../tests/fastsweep/Cases.hpp) 声明测试函数，[Checks.hpp](../../tests/fastsweep/Checks.hpp) 与 [WaveguideFixture.hpp](../../tests/fastsweep/WaveguideFixture.hpp) 提供公共检查和夹具。加回归时同步检查入口的调用列表及 [CMake 注册](../../CMakeLists.txt)。

| 实现 | 检查项 |
|---|---|
| [MomentsAndPade](../../tests/fastsweep/MomentsAndPade.cpp) | 普通矩递推、P1 有限差分、Padé |
| [GalerkinProjection](../../tests/fastsweep/GalerkinProjection.cpp) | Galerkin 模型、MGAWE 相对删列条件、WCAWE 低阶投影 |
| [Lanczos](../../tests/fastsweep/Lanczos.cpp) | ALPS 的双边 Lanczos、Padé、分块递推、退化处理及重建失败后的状态 |
| [TfeEquivalence](../../tests/fastsweep/TfeEquivalence.cpp) | 两种基阶、倏逝模、单元变换与全空间参照、紧凑矩阵作用、缓存释放和重建、分块积分 |
| [ModalDirect](../../tests/fastsweep/ModalDirect.cpp) | 非单位入射、完整复数 S、场回调顺序，启用 MUMPS 时检查普通与显式两条 Direct 路径 |
| [MgawePaper](../../tests/fastsweep/MgawePaper.cpp) | 插值和残差矩、显式 TFE、全矩阵与分解复用 |
| [WcaweRecurrence](../../tests/fastsweep/WcaweRecurrence.cpp) | 增量 Gram、上三角子块、端口组合、校正递推、错误归一化反例 |
| [WavePorts](../../tests/fastsweep/WavePorts.cpp) | 积分线、极性、高次模出射项、均匀介质与截止 |
| [ScatteringMatrix](../../tests/fastsweep/ScatteringMatrix.cpp) | 单位入射、主模投影、截止与矩阵频率导数 |
| [SolverLifecycle](../../tests/fastsweep/SolverLifecycle.cpp) | 已验算矩阵乘、分解会话计数、分批能力与尾列、oneMKL 专用生命周期测试 |
| [Diagnostics](../../tests/fastsweep/Diagnostics.cpp) | 诊断状态、输出隔离、逐列统计、选定场与对应 S 列 |

## 进一步检查

[依赖扫描及正反例](../architecture/dependency-direction.md#依赖检查)单独运行。检验并行单元积分时，在同一 Release 构建下分别设置 `OMP_NUM_THREADS=1` 和 `OMP_NUM_THREADS=4`，运行 `ctest --test-dir build -C Release -R '^fastsweep_tests$' --output-on-failure --no-tests=error`。8193 个重复四面体只用于核对分块覆盖、末单元损耗和首个非法单元的报告顺序。

- [构建与后端](build-checks.md)和[CLI 验证](cli-smoke-tests.md)涵盖构建组合、默认行为和脚本入口。
- [端口与装配](port-assembly-smoke.md)覆盖矩形波导和外部 Pillbox。单独调用 `io_parser_tests.exe <工程.aedt> <网格.ngmesh>` 只验证导入、材料和面映射。
- [输出检查](output-file-checks.md)、[回归清单](regression-checklist.md)和[仍可扩展的测试](future-unit-tests.md)用于交接。数值解释见[验证索引](../validation/README.md)。
