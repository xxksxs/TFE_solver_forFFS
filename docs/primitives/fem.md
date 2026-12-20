# FEM 原语与装配

本页是体有限元、棱元方向和边界约束的实现说明。适用于仿射四面体、分片常数标量材料、`--basis-order 0|1`。默认零阶。[物理量](physical.md)定义相量、频率和复材料，[网格](mesh.md)说明单元来源，[端口](../algorithms/ports.md)与[显式 TFE](../optimization/transfinite-element/README.md)分别说明边界外积与迹替换。

## 频域弱式

取 $e^{+j\omega t}$，无体外加源，$\mathbf F=\mu_c^{-1}\nabla\times\mathbf E=-j\omega\mu_0\mathbf H$。将 $\nabla\times\mathbf F-k_0^2\varepsilon_c\mathbf E=0$ 乘实棱元测试函数 $\mathbf W_i$ 并分部积分，外法向为 $\hat{\mathbf n}$，得到

$$
\int_\Omega\frac{(\nabla\times\mathbf W_i)\cdot(\nabla\times\mathbf E)}{\mu_c}\,dV
-k_0^2\int_\Omega \varepsilon_c\mathbf W_i\cdot\mathbf E\,dV
-j\omega\mu_0\int_{\partial\Omega}\mathbf W_i\cdot(\hat{\mathbf n}\times\mathbf H)\,dS=0.
$$

PEC 上测试函数的切向迹为零。Perfect H 上 $\hat{\mathbf n}\times\mathbf H=0$。波端口处出射 TE 模满足 $\mathbf h_t=(Y/\omega\mu_0)\hat{\mathbf n}\times\mathbf e_t$，入射磁场的符号相反。写成总电场减两倍入射电场后，左端出现 $+jY$，右端出现 $+2jY$。符号可对照 Zhu 与 Cangellaris，*Multigrid Finite Element Methods for Electromagnetic Field Modeling*，2006，第 6.3 节式（6.107）、（6.120）至（6.129）。本项目普通波端口采用截断模态外积，式（6.107）中对完整切向迹施加的阻抗算子与它有不同的作用空间。

## 几何和全局编号

[MeshValidation.hpp](../../include/bpfem/core/MeshValidation.hpp)检查四个不同的有效顶点及有限体积 $V>10^{-24}\,\mathrm{m}^3$。[tetraGradients](../../src/core/Math.cpp)取 $J=[x_1-x_0,x_2-x_0,x_3-x_0]$，$V=|\det J|/6$。$\nabla\lambda_i=J^{-T}\hat e_i$（$i=1,2,3$），$\nabla\lambda_0=-\sum_{i=1}^3\nabla\lambda_i$。梯度保留 $\det J$ 的符号，积分体积取绝对值。体积阈值是绝对门限，无法排除所有细长、病态单元。

[EdgeTopology](../../src/fem/EdgeTopology.cpp)以全局点号小到大排列局部边端点，按全局点号排序面顶点。`LocalDofRef::localNodes` 存定向后的局部点号，边的 `sign` 取 $+1$，不能再按原始绕序乘第二次符号。设唯一几何边、三角面的数量为 $E_g,F_g$，包含体内部的面。

| 基阶 | 四面体局部宽度 | 三角形局部宽度，约束前 | 全局原场维数 `edgeCount()` |
|---|---:|---:|---|
| 0 | 6 | 3 | $E_g$ |
| 1 | 20 | 8 | $2E_g+2F_g$ |

`geometricEdgeCount()` 只计几何边。编号按拓扑构造顺序分配，不能由几何边序号推断高阶编号。普通装配保留 PEC 对应的矩阵行。显式 TFE 删除 PEC、替换自由端口迹，求解坐标维数另算。

## 棱元基与旋度

设 $a<b<c$ 表示全局点号顺序，$W_{ab}=\lambda_a\nabla\lambda_b-\lambda_b\nabla\lambda_a$。零阶定义 $W_{ab}$ 在 $a\to b$ 上的线积分为 $+1$。一阶保留全部零阶基，并增加下列函数。

| 类型 | 函数 | 约束 |
|---|---|---|
| `EdgeFirst` | $(\lambda_a-\lambda_b)W_{ab}$ | 交换端点时两个因子同时变号，整体不变 |
| `FaceFirst0` | $\lambda_c W_{ab}$ | 与下一行共用面顶点次序 |
| `FaceFirst1` | $\lambda_a W_{bc}$ | 每个三角面保留两条独立方向 |

$\lambda_c W_{ab}+\lambda_a W_{bc}+\lambda_b W_{ca}=0$。旧写法 $\lambda_a W_{bc}-\lambda_b W_{ac}=-\lambda_c W_{ab}$ 会产生秩亏。旋度按 $\nabla\times W_{ab}=2\nabla\lambda_a\times\nabla\lambda_b$ 和 $\nabla\times(gW)=\nabla g\times W+g\nabla\times W$ 计算。端口三角形用切平面梯度及旋度的法向分量。

体单元 [ElementIntegration.cpp](../../src/fem/ElementIntegration.cpp)、数值端口和积分线 [PortBasis.hpp](../../src/fem/PortBasis.hpp)、解析投影 [AnalyticPortBuilder.cpp](../../src/apm/AnalyticPortBuilder.cpp)、场恢复 [FieldReconstruction.cpp](../../src/post/FieldReconstruction.cpp)分别求值。更改基函数要同时核对四处。切向连续不等于节点上的三个笛卡尔分量连续。

## 从单元积分到全局矩阵

$$
(K_e)_{ab}=\int_e(\nabla\times W_a)\cdot(\nabla\times W_b)\,dV,\qquad
(M_e)_{ab}=\int_e W_a\cdot W_b\,dV,\qquad
A_e(f)=\mu_c^{-1}K_e-k_0^2\varepsilon_c(f)M_e .
$$

1. `ElementData` 使用四面体 11 点四次规则，权重和为 1，乘物理体积。零阶质量项至二次，一阶质量项至四次，旋度项分别至零次和二次。端口三角形采用 7 点五次规则。一阶端口质量项至四次，旧三点规则会使其欠积分。解析正弦模的投影右端不属于多项式精确性保证。
2. 每单元缓存两个实对称几何矩阵的上三角，分别有 21 或 210 个双精度数。令单元数为 $T$、局部宽度为 $d$、求积点数为 $q$，积分工作量为 $O(Tqd^2)$，两份几何数组共 $8Td(d+1)$ 字节，不含材料、拓扑、稀疏矩阵和工作区。`integrationWorkers` 结合 `OMP_NUM_THREADS`、硬件并发数和每 2048 个单元的预算，最多用 4 个工作线程，CSR 汇入单独进行。
3. [FEMAssembler::assembleFrequency](../../src/fem/FEMAssembler.cpp)按原局部槽位读缓存，跳过受约束的行列。每个非对角局部项向对称上三角 CSR 加一次。波端口外积按同样规则装配。复对称矩阵满足 $A^T=A$，有损或有辐射载荷时通常 $A^H\ne A$。不能在镜像乘加中擅自取共轭。
4. 普通 Direct 跨频复用几何缓存和稀疏结构。`assembleAndReleaseElements` 可在完成装配后解除当前缓存引用。显式 TFE 由 `takeModalElements` 交付快照，按单元形成 $T_0^T K T_0,T_0^T M T_0$。若原非对角对折叠成同一紧凑对角，两个对称贡献都要计入，详见 [ModalElementAssembly.cpp](../../src/tfe/ModalElementAssembly.cpp)。
5. [AffineAssembly.cpp](../../src/fem/AffineAssembly.cpp)的 `buildAffineSystem` 交付实材料缩放后的体 $K,M$、PEC 集合和端口数据，`buildMassAndPorts` 不生成刚度。体稀疏结构不含端口外积。使用者须检查 `lossless`，并按各自方程处理约束行、频率因子和端口载荷。

## 电壁、磁壁与介质界面

[PecConstraints.cpp](../../src/fem/PecConstraints.cpp)从**网格列出的表面三角片**出发，用无序三节点键统计邻接四面体。未列出的外表面不会自动补成 PEC。应在导入前核对表面是否完整。

| 表面 | 当前处理 |
|---|---|
| 单侧外表面，未分配其他条件 | 默认 PEC。零阶和一阶边迹、面迹均受约束。法向电场仍可非零 |
| 两侧有效体的界面 | 默认保留自由度。显式 Perfect E 可施加在有一个或两个相邻体单元的三角面上 |
| 波端口与 PEC | 可共边，轮廓边受金属壁约束。显式 Perfect E 和端口不得覆盖同一三角面 |
| Perfect H | 单侧外表面上的自然边界，不增加矩阵项。不可与端口共边、与 Perfect E 重叠或重复分配 |
| Radiation、表面阻抗、有限导电壁 | 不属于当前生产边界。`src/bc` 中对应类的占位接口不能作为可用物理模型 |

普通路径最后由 `SparseMatrix::imposeZeroDirichlet` 将 PEC 行置单位对角、右端置零。边界类声明结构和装配时也须跳过约束项。重新注入端口后，`couplingRevision` 触发稀疏结构更新及激励与 PEC 交集复核。生产路径拒绝电压迹或原本非空的波端口主模权重被 PEC 全部消去。更换网格、基阶、材料或边界面定义须重新建模。

## 独立核验

参考单元 $(0,e_x,e_y,e_z)$ 有 $\int \lambda^\alpha\,dV=\prod_i\alpha_i!/(3+\sum_i\alpha_i)!$。例如 $K_{01,01}=4/3$、$M_{01,01}=1/12$，同一 $012$ 面上两条面基的刚度、质量交项分别为 $-1/24,-1/1260$。按上述单项式精确积分，在无约束参考四面体上，零阶局部 $K,M$ 的秩分别为 3 和 6，一阶为 11 和 20。梯度场在旋度核中，刚度矩阵本身有零特征值。整体放大 $h$ 倍时，几何刚度缩放 $1/h$、质量缩放 $h$。

- [ReferenceTetrahedron.hpp](../../tests/fastsweep/ReferenceTetrahedron.hpp)用精确分数检查两个尺寸、24 种点序和两档基阶。它检查代表矩阵元，不保证任意畸变单元的条件数。
- [TfeEquivalence.cpp](../../tests/fastsweep/TfeEquivalence.cpp)比较按单元和全空间变换，另查缓存释放、重建和分块。边界及材料检查见 [WavePorts.cpp](../../tests/fastsweep/WavePorts.cpp) 和 [io_parser_tests.cpp](../../tests/io_parser_tests.cpp)。
- 在已构建的仓库根目录执行 `ctest --test-dir build -C Release -R '^(fastsweep_tests|io_parser_tests)$' --output-on-failure --no-tests=error`。比较多线程时固定同一输入并分别设置 `OMP_NUM_THREADS=1` 和 `4`。端到端传播相位见 [Direct 解析对照](../algorithms/direct.md)。
