# 端口模式与 TFE 任务

先按[端口与功率波](../algorithms/ports.md)确定模式来源、体材料、端口方程及输出通道。普通外积保留原场自由度，显式 TFE 用模态坐标替换自由端口迹。两者的离散误差应分别验证。

## 从输入追到接收端

1. [端口准备](../../src/app/PortSetup.cpp)核对网格面、截面介质、激励与[有向积分线](../../src/fem/PortIntegrationLine.cpp)。解析 TE10、数值本征模和集总端口有不同适用域。
2. 数值波端口按[截面本征问题](../../src/fem/PortEigenproblem.cpp)求质量归一的形状和耦合向量。保持[三角形基](../../src/fem/PortBasis.hpp)与[四面体基](../../include/bpfem/fem/TetraBasis.hpp)方向一致。一阶两个面基须线性独立，质量项需覆盖四次多项式。检查求积缓存与模态形状一致。
3. [功率归一化](../../src/fem/PortNormalization.cpp)对传播 TE 模用坡印廷面积分，对集总电阻用单位功率峰值电压。核对[波端口装配](../../src/bc/WavePortBC.cpp)与[接收投影](../../src/post/ResultExtractor.cpp)使用同一约定。不同截面的收发端各用自身归一化。
4. [显式 TFE](../optimization/transfinite-element/README.md)核对完整自由迹、保留模数、倏逝附加模及总波读出。矩阵模式各物理通道逐列单位入射，额外端接不增加输出列。

## 核验

在仓库根目录对已构建的 `$build` 运行相关回归。

```powershell
ctest --test-dir $build -C Release -R '^(io_parser_tests|fastsweep_tests|s_matrix_calibration_tests)$' --output-on-failure --no-tests=error
```

按[端口验证](../validation/port-validation.md)增加主模截止两侧、积分线反转、端口换序、不等截面及错误面映射的检查。用同网格同端口方程的 Direct 核对逐列复数 S，并分别记录基阶、实际频点和参考面。
