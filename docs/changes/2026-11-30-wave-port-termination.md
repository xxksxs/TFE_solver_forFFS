# 数值波端口高阶 TE 端接

启用 `--wave-port-extra-modes N` 后，Direct 与 VF 数值端口沿用一个有功率归一化的主模。其后的 \(N\) 个 TE 模只参与边界矩阵。端口模式一次求解，列激励和 S 参数提取继续按主模处理。因此带有附加端接的双端口和四端口仍分别输出 \(2\times2\) 和 \(4\times4\) 复数矩阵。

按 \(\exp(+j\omega t)\) 约定，无激励模在截止以下使用 \(+\sqrt{k_c^2-k^2}/\mu_r\) 的实数矩阵系数，截止点处为零，截止以上为 \(+j\sqrt{k^2-k_c^2}/\mu_r\)。这里 \(k^2=\epsilon_r\mu_r k_0^2\)，\(k_c^2\) 是几何端口本征值。Direct 的显式多模 TFE 也采用这条高阶出射分支。AWE 族与 ALPS 继续使用既有端口系数和仿射构建约定。正的附加模数只适用于数值端口的 Direct 和 VF。

## 验证

- `fastsweep_tests` 新增截止以下、截止点及截止以上的矩阵系数核对，并检查附加耦合的稀疏结构、零附加激励和主模通道。首版运行在截止以下的系数断言失败，修复后运行 `ctest --test-dir tmp/wg-4198-diagnosis-20261130/production-build --output-on-failure` 验证六项测试全部通过。
- 在同一份 48,710 四面体 HFSS 网格上，波导带通的 41.98000 和 41.98025 GHz 单点对照均复跑。附加两个 TE 模后，\(|S_{21}|\) 由 0.860237 和 0.013680 变为 0.992063 和 0.992016，相对 HFSS 同网格离散值的幅值误差为 0.02495% 和 0.02527%。 [逐通道对照](../../tmp/wg-4198-diagnosis-20261130/production-comparison.csv)
- 41.979–41.982 GHz 的 61 点对照中，VF 的 13 个训练频点全部与 Direct 复数矩阵逐值一致。在全部输出点上，VF 与 Direct 的最大复数差为 \(6.06\times10^{-10}\)，六个独立校验频点达到 VF 容差。 [VF 诊断](../../tmp/wg-4198-diagnosis-20261130/production-vf-two/solver/result_VF_MATRIX/diagnostics.json)
- IOStructure Setup2 在 95 GHz 启用两个附加模，仍输出完整的 16 个复数条目。PARDISO 执行一次数值分解并求解四路右端。接口也已验证能拒绝 WCAWE 或解析端口搭配正的附加模数，以及负的模数。

## 当前应用范围

附加模数默认 0。开启后，40–43 GHz 的 Direct 验证输出 101 个频点，跨过了部分附加模的截止频率。局部密集检查在 42.012 GHz 仍记录到 \(|S_{21}|\approx0.92968\) 的凹口。本轮补算时，HFSS 启动失败，该频点的同网格离散解仍待核对，因此保留显式启用的方式。 [局部 Direct 输出](../../tmp/wg-4198-diagnosis-20261130/production-local-two/solver/result_DIRECT_MATRIX/s_parameters.csv)

接口说明见[工程参考](../engineering-reference.md#端口方法)。
