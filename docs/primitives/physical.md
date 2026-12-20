# 物理量与材料约定

本文规定频率、相位、材料和功率单位。[有限元装配](fem.md)给出弱式，[端口与散射参数](../algorithms/ports.md)区分端口方程、极性与参考变换，[Direct](../algorithms/direct.md)说明逐频求解和基准核验。

## 相量与单位

采用峰值相量 $\operatorname{Re}\{\mathbf E e^{+j\omega t}\}$。沿正向传播的波取 $e^{-j\beta z}$，外向衰减时 $\beta=-j\alpha$，$\alpha>0$。法拉第定律给出

$$
\nabla\times\mathbf E=-j\omega\mu_0\mu_c\mathbf H,\qquad
\mathbf H=\frac{j}{\omega\mu_0\mu_c}\nabla\times\mathbf E .
$$

[磁场重构](../../src/post/FieldReconstruction.cpp)按所在四面体的复磁导率恢复 $\mathbf H$。电场切向连续不要求整个场矢量在材料界面连续。

| 量 | 口径与入口 |
|---|---|
| $f,\omega,k_0$ | 输入和 CSV 的 `freq_Hz` 用 Hz。$\omega=2\pi f$ 用 rad/s，$k_0=\omega/c_0$ 用 rad/m。日志可能换算 GHz。常量见 [Constants.hpp](../../include/bpfem/core/Constants.hpp) |
| 坐标、参考面距离 | 进入计算后按 m 解释。NGMesh 数值坐标和无单位 AEDT 积分线的处理不同，见[网格原语](mesh.md) |
| $\varepsilon_r,\mu_r,\tan\delta_e,\tan\delta_m$ | 相对量及损耗角正切均无量纲。$\sigma$ 按 S/m。端口电阻与参考阻抗用 $\Omega$ |
| 波幅 $a,b$ | 传播功率波的单位为 $\sqrt{\mathrm W}$，工程功率 $P$ 与相位 $\phi$（度）给出 $a=\sqrt P\exp(j\phi\pi/180)$。完整矩阵逐列用 1 W、0° |
| $S_{ij}$ | 无量纲复数，接收端 $i$、入射端 $j$。线性幅值 $\lvert S_{ij}\rvert$，dB 列为 $20\log_{10}\max(\lvert S_{ij}\rvert,10^{-300})$，零值应从原始复数列判别 |

[buildFrequencies](../../src/core/Utilities.cpp)用工程上下限生成均匀采样。`--sweep-points 1` 取算术中点。未指定它而由 `--max-sweep-points 1` 限成单点时，优先取正的 Setup 频率，否则取起点。前者和后者不保证是同一频率。默认点数上限为 101，实际比较应核对 Hz 列和数据行数。

## 体材料

[AedtMaterials.cpp](../../src/io/AedtMaterials.cpp)读取常数标量。相对介电常数、相对磁导率、体电导率、电损耗和磁损耗分别对应 `permittivity`、`permeability`、`conductivity`、`dielectric_loss_tangent`、`magnetic_loss_tangent`。已识别的材料定义中，省略的五项依次用 1、1、0、0、0。显式不合法的属性、同名重复定义、所识别的张量子节会报错。损耗角正切须非负。

[resolveBodyMaterial](../../src/fem/MaterialAssignment.cpp)以有效四面体的 `bodyId` 查网格体名，再查所选设计的对象赋材和材料定义。具有显式作用域的设计缺少有效体赋材、有效体重名或引用未定义材料均需排查。紧凑旧输入可按同名材料、背景材料顺序解析。真空有内建常数。网格中名为 `background` 的导出体与背景材料是两个不同概念。

按上述相量约定定义

$$
\mu_c=\mu_r(1-j\tan\delta_m),\qquad
\varepsilon_c(f)=\varepsilon_r(1-j\tan\delta_e)-j\frac{\sigma}{\omega\varepsilon_0}.
$$

- [ElementData](../../src/fem/ElementIntegration.cpp)缓存 $1/\mu_c$、介质损耗项和 $\sigma$。[逐频装配](../../src/fem/FEMAssembler.cpp)在质量项中用 $-k_0^2\varepsilon_c(f)$。正电导的贡献具有正虚部。分母保护为 $\max(\omega\varepsilon_0,10^{-300})$，输入频率仍须为正。
- 有效体的 $\mu_r$ 须为有限正数，磁损耗乘积及倒数须可表示。体材料的 $\varepsilon_r$ 与 $\sigma$ 允许有符号标量。接受输入不保证材料无源。程序没有实现一般张量、色散曲线或磁导率为负的体模型。
- 普通 Direct 逐频保留上述损耗。无损[仿射分解](../../src/fem/AffineAssembly.cpp)仅取实部，另传递 `lossless`。$\sigma$ 或任一损耗角正切非零时，不能把这对实矩阵当作完整有损算子。显式 TFE 要求体材料无损。

## 端口材料、功率和截止

[configurePortMaterials](../../src/app/PortSetup.cpp)检查每个波端口邻接的有效体，要求截面填充均匀、无损、各向同性，且 $\varepsilon_r,\mu_r>0$。不同端口可有不同填充。非真空填充受策略和主模数限制，见[端口适用范围](../algorithms/ports.md)。体内有损和端口截面有损须分别判断。

对实传播 TE 主模，几何本征值 $k_c^2$ 不含填充因子。为便于用自由空间波数判定截止，程序另存或计算有效值

$$
k_{c,0}^2=\frac{k_c^2}{\varepsilon_r\mu_r},\quad
f_c=\frac{c_0 k_{c,0}}{2\pi},\quad
\beta=\sqrt{\varepsilon_r\mu_r k_0^2-k_c^2},\quad
Y=\frac{\beta}{\mu_r}=\sqrt{\frac{\varepsilon_r}{\mu_r}}\sqrt{k_0^2-k_{c,0}^2}.
$$

$Y$ 是弱式中的系数，单位为 $\mathrm{m}^{-1}$。TE 波导纳为 $Y/(\omega\mu_0)$。截面形状 $\mathbf e_t$ 经有限元质量归一后，单位形状对应的时均功率和 1 W 入射所需峰值电场尺度为

$$
P_u=\tfrac12\operatorname{Re}\int_\Gamma(\mathbf e_t\times\mathbf h_t^*)\cdot\hat{\mathbf n}\,dS
=\frac{Y}{2\omega\mu_0},\qquad N=P_u^{-1/2}.
$$

[PortNormalization.cpp](../../src/fem/PortNormalization.cpp)逐求积点计算功率。这里的星号表示共轭。式中 $1/2$ 来自峰值相量，不能在功率波端再乘一次。显式 TFE 使用 $N/\sqrt2$ 作配对尺度，恢复峰值场时有对应的 $\sqrt2$，见[模态替换](../optimization/transfinite-element/README.md#显式替换)。

波端口在截止及以下或缺少求积点时，功率积分返回 0。完整矩阵要求每个信号通道在全部输出频点均有有限正归一化。旧外积兼容路径和无激励高阶端接的处理另见[端口分支](../algorithms/ports.md)。倏逝模不定义为 1 W 入射。集总端口以线电压和正实电阻换算功率。

## 核验入口

- [WavePorts.cpp](../../tests/fastsweep/WavePorts.cpp)检查介质填充后的几何截止值、实际截止频率、归一化及附加 TE 模的三段系数。
- [io_parser_tests.cpp](../../tests/io_parser_tests.cpp)与 [FemPortChecks.hpp](../../tests/fastsweep/FemPortChecks.hpp)覆盖赋材、输入拒绝和体装配。有效材料仍需结合工程体名、单位和实际工作频段核验。
- 无损闭合、所有传播通道均计入且归一化一致时，功率波矩阵应满足 $S^H S=I$。有损器件或有未输出的传播通道时，列功率可以小于 1。近零通道同时检查复数绝对差，功率和接近 1 不能单独证明相位正确。
