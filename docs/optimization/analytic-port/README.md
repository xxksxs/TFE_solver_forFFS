# 解析端口模（APM）

`--port-method analytic` 使用矩形波导 TE$_{10}$ 闭式形状和截止值。程序把形状投影到三角面有限元空间，归一后在普通场方程上加单模外积。默认 `--port-method numerical` 则解截面本征问题。两者的离散截止值与模态形状可以不同。

- [几何判定、投影和历史对照](theory-cn.md)给出适用范围和已知限制。
- [端口与散射参数](../../algorithms/ports.md)规定统一的材料、极性、功率归一化和 S 参数读出。
- [Direct 复核](../../algorithms/direct.md)提供小波导的可执行命令与三频点复数相位对照。原始夹具声明双模，示例采用 `--s-output legacy`。
- [显式 TFE](../transfinite-element/README.md)采用数值本征模和自由度替换。只指定 `--port-method tfe` 仍是旧外积。旧单模 TFE 与数值端口在小波导五点上的一致性不适用于显式替换的一般情形。

早期 APM 曾放在 `transfinite-element` 目录。当前实现位于 [fem::apm::AnalyticPortBuilder](../../../src/apm/AnalyticPortBuilder.cpp)，[应用层](../../../src/app/PortSetup.cpp)负责注册和积分线定向。
