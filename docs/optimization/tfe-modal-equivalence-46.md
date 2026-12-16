# 第 4.6 节的 TFE 端口方程核验

下文“当前”指显式替换合入前的外积装配，即 `--tfe-formulation legacy`。新增 `modal` 的实施边界和复核入口见 [TFE 专题](transfinite-element/README.md)。

2026-12-16。范围限于无损、均匀、传播 TE 模、相同极性与参考面。下面把当前代码的端口耦合、引入辅助量的增广方程和论文中的模态自由度替换分别写出。三者都可计算 S 参数，但前两种保留了全部自由端口迹，第三种把端口迹限制在保留模态的张成空间中。**截断模态后，这三种方程一般不等价。**

## 核对依据

- 《许珂-硕士学位论文_v11》式（2-18）、（2-27）至（2-30）、（2-32）、（2-34）及（7-3）。式（2-27）明确给出 $x_P=B_pa$，式（2-30）的未知量只有内部自由度和总模态系数。
- 《TFE快速扫频专利说明书》权利要求 3 中步骤 2 的初始方程以 $x_E,x_\alpha$ 为未知量，模态块为 $R+j\omega\mu_0 I$。
- 《ALPS说明书v1》具体实施方式步骤 1 使用 $Z_{12}M$ 和 $M^TZ_{22}M+\gamma sW$，并在步骤 2 处理 $M$ 的频率依赖。本次核对该结构，未将文中二阶矢量基函数、归一化矩阵 $W$ 或有损模型作为已复现项。
- 当前 [TFE 专题](transfinite-element/README.md)与 [C++ 核验](../../tests/fastsweep/TfeEquivalence.cpp)。以下用相同的指数与激励约定比较两种离散空间，不对其他版本的软件作推断。

## 当前全维场方程

施加理想导体约束后，令 $G=K-k_0^2M_v$ 表示不含波端口的体矩阵。把场系数按内部 $x_I$ 和端口切向迹 $x_P$ 排列。$U$ 的列是数值截面本征模的端口自由度，$M_\Gamma$ 是截面质量矩阵，$U^T M_\Gamma U=I$。令 $P$ 为 $M_\Gamma U$ 向全局的零延拓，$D=j\,\mathrm{diag}(Y_m)$，$N=\mathrm{diag}(n_m)$。$Y_m$ 是装配使用的实传播系数，$n_m$ 是单位功率电场幅度。对这里的传播模有 $n_m^2Y_m=2\omega\mu_0$。

- [TransfiniteElementBuilder::build](../../src/tfe/TransfiniteElementBuilder.cpp) 计算保留数值模，[PortEigenproblem.cpp](../../src/fem/PortEigenproblem.cpp) 用截面质量归一化并分别保存 `edgeDofs` 和 `couplingWeights`。前者对应 $U$，后者对应 $P$ 的端口部分，使用时不能互换。
- [WavePortBC::apply](../../src/bc/WavePortBC.cpp) 加入端口外积和入射源。[AffineAssembly.cpp](../../src/fem/AffineAssembly.cpp) 传递相同的耦合、截止值和激励标记。[PortNormalization.cpp](../../src/fem/PortNormalization.cpp) 用含 $1/2$ 的时均功率积分确定 $N$。
- [ResultExtractor.cpp](../../src/post/ResultExtractor.cpp) 对端口场求重叠，除以功率归一化因子，再扣除入射项。单位入射列 $a=e_k$ 时有

$$
(G+PDP^T)x=2PDNa,\qquad
z=N^{-1}P^Tx,\qquad S_{:k}=z-e_k .
$$

这里 $z$ 表示总模态功率波幅。非单位单路输入需再按入射复幅度作比。第 4.6 节的两条曲线对应第一入射列。

## 能证明的消元与投影等价性

引入独立的重叠量 $z$，并继续保留 $x_I,x_P$。下面的增广方程逐频严格等价于当前实现：

$$
\begin{bmatrix}G&PDN\\P^T&-N\end{bmatrix}
\begin{bmatrix}x\\z\end{bmatrix}
=\begin{bmatrix}2PDNa\\0\end{bmatrix}.
$$

第二行给出 $z=N^{-1}P^Tx$，代回第一行即恢复端口外积。这一证明只需该频率下的 $N$ 可逆。若使用 $x=Vg$、左检验矩阵 $L=V^T$ 或 $V^H$，同时完整保留全部 $z$ 与第二行，消元后为

$$
\left(LGV+LPDP^TV\right)g=2LPDNa .
$$

这与先消元再用相同 $V,L$ 投影的结果一致。检验矩阵为 $V^H$ 时，右端重叠仍用 $P^TV$。该结论依赖于同频、相同基与检验空间，以及未截断的辅助块。若对混合场和模态量共同降阶、以不同方程构基，或者先插值再消元，不能从这一恒等式推出相同结果。

## 论文中的模态替换

按 v11 式（2-18）的配对归一化写 $B_p=UN/\sqrt{2}$，令 $T=\mathrm{diag}(I,B_p)$。在此归一化下，单位入射和对应全场相较于程序的 1 W 峰值约定均缩放 $1/\sqrt{2}$，散射比不变。将 $x=T[x_I;\alpha]$ 代入同样缩放的场方程并左乘 $T^T$，得到

$$
\begin{bmatrix}
G_{II}&G_{IP}B_p\\
B_p^TG_{PI}&B_p^TG_{PP}B_p+j\omega\mu_0 I
\end{bmatrix}
\begin{bmatrix}x_I\\\alpha\end{bmatrix}
=\begin{bmatrix}0\\2j\omega\mu_0 a\end{bmatrix},
\qquad S_{:k}=\alpha-e_k .
$$

其中 $B_p^TM_\Gamma U=N/\sqrt{2}$。归一化、激励和读出因子必须成套变换。该式是原场方程在受限迹空间上的检验。若 $B_p$ 可逆，变换不损失任何自由度。若只保留部分模态，当全维解的迹已在 $\mathrm{range}(B_p)$ 内且受限系统非奇异时，两种解也相符。一般情形仍存在满足 $U^TM_\Gamma w=0$ 的未保留分量 $w$。当前的端口项对它作用为零，体矩阵仍可把它耦合进内部场和已保留的端口响应。显式替换直接排除了它。

若同一频率下把受限空间的基 $Q$ 提升为 $V=TQ$，则转置投影满足 $Q^TT^TATQ=V^TAV$，实 $T$ 下也有相应的共轭投影关系。独立在完整场空间上生成的基未必具有该形式。$B_p$ 随频率改变时，还须检验全频带的基变换及其导数。这解释了为什么辅助变量的消元证明不足以确认论文版的降阶流程。

## 反例和回归

最小代数反例的场方程取

$$
A=\begin{bmatrix}4&1&1\\1&2+j&0\\1&0&3\end{bmatrix},
\quad b=(0,2j,0)^T .
$$

第一个未知量为内部场，第二个为保留模态，第三个为其正交补。先消元第三个未知量会将 $A_{11}$ 改为 $4-1/3$，直接限制其为零则仍为 $4$，两种情况下保留模态的解不同。

实际有限元核验采用 23 mm × 10 mm 的真空矩形波导，长 8 mm，宽度在 9 mm 处分块，共 12 个四面体，零阶 Nédélec 基，侧壁 PEC，10 GHz，两端各三个自由端口迹、各保留一个数值模，第一端口 1 W 入射。测试直接调用本征模、稀疏装配、降阶与读出接口，用小型稠密求解器交叉计算。2026-12-16 本地 MSVC Release、oneMKL 实测如下。

| 检查 | 结果 |
|---|---:|
| 全部矩阵元素与 $G+PDP^T$ 的最大绝对差 | $8.88\times10^{-16}$ |
| 激励与 $2PDNa$ 的最大绝对差 | 0 |
| 辅助增广与当前场解及复数散射读出 | 各绝对差 $<10^{-9}$ |
| 两种复投影下先消元和后消元的坐标 | 各绝对差 $<10^{-9}$ |
| 论文块方程与在 $T$ 空间检验的散射读出 | 各绝对差 $<10^{-9}$ |
| 两种迹空间各自的功率和偏离 1 | 均 $<10^{-9}$ |
| 全部自由迹与论文限制迹所得 S11、S21 的最大复数绝对差 | 0.00342175 |

这是一个区分不同离散空间的小网格反例，未判定哪一种离连续解更近。不能把差值作为 Stop 或 Ridge 的误差，也不能据此解释旧 ALPS 的能量亏损。本轮保留原生产实现。若后续采用显式替换，需单独验证各端口的自由迹映射、模态扩充收敛、频变归一化以及新空间的矩递推和投影。截止点、倏逝模、非实场形、有损或非均匀端口均不在这里的证明范围内。

在 `bp_filter` 目录复核：

~~~powershell
cmake -S . -B tmp/alg46-t -DBPFEM_USE_MKL=ON
$env:CL='/MP3'
cmake --build tmp/alg46-t --config Release --target fastsweep_tests --parallel 1 -- /nr:false
$env:MKL_NUM_THREADS='2'
$env:OMP_NUM_THREADS='2'
ctest --test-dir tmp/alg46-t -C Release -R '^fastsweep_tests$' --output-on-failure -V
~~~
