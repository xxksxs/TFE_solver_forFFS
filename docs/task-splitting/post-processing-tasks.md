# 后处理与结果发布任务

从[输出约定](../primitives/output.md)选择待修改的结果类型，再追踪其来源、写出和复核。

- [接收投影](../../src/post/ResultExtractor.cpp)与装配保持同一模式、极性和功率尺度。完整矩阵按单位入射计算，仅对角项扣 1。旧首列路径还须核对工程激励幅相。
- [矩阵写出](../../src/post/OutputWriter.cpp)按频率、入射列、接收行排列。原生矩阵与[参考面和阻抗变换](../../src/post/SMatrixCalibration.cpp)分开核对。兼容 CSV 只能说明首列两通道。
- [场恢复](../../src/post/FieldReconstruction.cpp)使用原全局编号的自由度重构，按单元材料计算磁场，再对共享点平均。核对 [VTU 网格](../../src/post/VtuWriter.cpp)的点序、单元类型和输出阶次。
- [结果发布](../../src/app/RunPublisher.cpp)涉及文件完整性、摘要绑定和最终目录。改字段时同步检查[比较与归档工具](../overview/extension-points.md#修改结果诊断与归档)，确认替换或缺失文件会被拒绝。

在仓库根目录对已构建的 `$build` 检查以下项目，Python 项需已注册。

```powershell
ctest --test-dir $build -C Release -R '^(application_tests|fastsweep_tests|s_matrix_calibration_tests|s_matrix_io|run_comparisons)$' --output-on-failure --no-tests=error
```

按[输出检查](../testing/output-file-checks.md)和[场可视化](../validation/field-visualization.md)读回结果，核对入射列、频点和原始残差。场开关前后相同配置的复数矩阵应一致。
