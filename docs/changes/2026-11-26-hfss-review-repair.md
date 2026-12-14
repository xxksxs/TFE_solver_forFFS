# 2026-11-26 HFSS 对照整改

基线提交为 `72318cb`。本轮在已有改动的工作树上集成，保留其他任务的改动。执行口径见[审定方案](../optimization/strategy-interfaces/2026-11-26-hfss-review-repair-plan.md)。

## 实现及适用域

| 问题 | 实现与回归 |
| --- | --- |
| 1 场和矩阵发布 | Direct、WCAWE、固定及受支持的自适应 MGAWE 在矩阵模式按请求恢复指定入射列的场。完整矩阵不随场输出而改变。矩阵和场的入射列、频率、路径写入运行记录。 |
| 2 Direct 单端口 | 默认计算真实复数 S11。单端口封闭波导的反射幅值与 1 相差小于 1e−8。旧双通道模式拒绝单端口。 |
| 3 扫频采样 | `--sweep-points N` 在选定频段均匀取指定点数，单点取两端频率的算术平均。验证从工程原计数 5 改为请求的 7 点。 |
| 4 集总端口 | Driven Modal 正实常数阻抗，Direct、WCAWE、固定 MGAWE 支持纯集总和波端口混合矩阵。端口表记录原生参考电阻。集总面每个三角形须有一或两个体四面体邻接。积分线完全受 PEC 约束时拒绝。波导纯集总与混合矩阵逐项和 Direct 相差小于 1e−8。50 Ω 单四面体经独立精确积分验证，三种算法在三频点的最大复数差小于 7e−16。 |
| 5 边界 | Perfect H 作为单侧外表面的自然边界。缺面、与端口同面或共边、Radiation、Impedance 均退出 1。9.5 GHz 合法 PMC 的原生 Direct／WCAWE 完整矩阵相对 L2 差为 6.73e−13。 |
| 6 体损耗 | Direct 装配常数各向同性电／磁损耗角正切和体导电率。9.5 GHz 无损、仅电损耗、仅磁损耗及双损耗的 Direct 传输幅值分别为 0.999987、0.969059、0.968735、0.938874。无损仿射扫频拒绝输入损耗，已复验 WCAWE 和 MGAWE。 |
| 7 均匀介质波端口 | Direct 和 WCAWE 支持均匀无损各向同性单模，并要求保留主模全带传播。从端口三角形相邻体单元核实材料。填充 εᵣ=1.21、μᵣ=1.1 时，实测截止频率比例与 1/√1.331 相差小于 1e−12。两算法复数矩阵逐项相差小于 1e−8。 |
| 8 端口参考 | 按核实的有向几何积分线定极性。正实标量 Zpv 可重归一化，传播波可作轴向去嵌。原生与变换后的矩阵分别存储并绑定 SHA-256。测试覆盖线翻转、正负位移往返、不同阻抗的功率波变换、电压电流守恒、归档拒绝替换后的矩阵。 |
| 9 输入配对 | `--input-pairing` 检查文件身份、选中设计和频段，关联 CAD 积分线。严格检查明确赋材的缺失与歧义。无配对证据的旧输入标记 `unverified`。两档输入分别有 290,856 与 406,035 个有效四面体，均通过四端口及材料检查。互换网格以哈希冲突拒绝。 |

集总端口使用 $V=\ell^T E$。对阻抗 $R>0$，1 W 入射的峰值电压为 $\sqrt{2R}$。系统增加 $j\omega\mu_0\ell\ell^T/R$，右端项增加 $2j\omega\mu_0\sqrt{2R}\ell/R$，输出按 $b=V/\sqrt{2R}-a$ 提取。波端口平移使用 $S'_{ij}=e^{j(\beta_i d_i+\beta_j d_j)} S_{ij}$，$d>0$ 指向器件。

## 复现命令

在 `bp_filter` 内执行。Windows 使用 Visual Studio 18 x64 Release。正式快速扫频用 PARDISO 四线程。常规烟测用单线程。

```powershell
$Mkl = 'C:/Program Files (x86)/Intel/oneAPI/mkl/2025.3'
$env:PATH = "$Mkl/bin;$env:PATH"
cmake -S . -B $Build -G 'Visual Studio 18 2026' -A x64 -DBPFEM_USE_MKL=ON -DBPFEM_REQUIRE_MKL=ON -DBPFEM_USE_MUMPS=OFF "-DMKL_DIR:PATH=$Mkl/lib/cmake/mkl"
cmake --build $Build --config Release -- /m:1 /verbosity:minimal /nodeReuse:false
ctest --test-dir $Build -C Release --output-on-failure
node scripts/s_matrix_smoke.mjs --solver "$Build/Release/bp_fem_solver.exe" --out $MatrixSmoke
node scripts/true_residual_acceptance_smoke.mjs --solver "$Build/Release/bp_fem_solver.exe" --out $ResidualSmoke
python -B scripts/s_matrix_io_smoke.py -v
```

同一工具链的原生构建使用 `-DBPFEM_USE_MKL=OFF -DBPFEM_REQUIRE_MKL=OFF -DBPFEM_USE_MUMPS=OFF`。正式运行显式给定 `--sweep-points 101 --linear-solver direct --basis-order 0 --port-method numerical --s-output matrix --no-write-all-fields`。每档配自己的 AEDT、NGMesh 和 `--input-pairing`。Setup2 用 WCAWE 12 阶，RefinedB 用 WCAWE 16 阶，两档 MGAWE 用默认三点各 12 阶。比较调用 `python -B scripts/compare_s_matrix.py --solver-run <目录> --hfss <Modal RI> --port-map 1,2,3,4 --out <新目录>`。

最终 Windows Native、oneMKL 及 oneMKL+ZMUMPS 构建各通过 4 项 CTest。常规矩阵烟测通过 23 次正例，另覆盖单端口旧模式、网格错配、集总零激励和脱离体网格等拒绝路径。真实残差烟测通过 26 项，包括跨截止与远离展开点、算术中点、请求阶数和超差后仍发布。矩阵身份与归档 Python 测试 8 项全通过。

ZMUMPS 构建以 `-DBPFEM_USE_MUMPS=ON` 启用，沿用已安装的 ZMUMPS 头、静态库和运行库，并显式提供 `BPFEM_MUMPS_LINK_DIRECTORIES` 指向 oneAPI Fortran 和 MKL 库目录。均匀介质波导在 6、6.5、7 GHz 的 Direct InCore 烟测中，MUMPS 与 PARDISO 的原生及去嵌矩阵最大复数差为 3.23e−15。由 4 mm 去嵌恢复的传播常数与解析 TE10 一致，三个频点分别为 104.430726、130.701274、154.123435 rad/m。

## 正式快扫口径

HFSS 2020.1 从既有快扫解提取 `Modal Solution Data`，每档 101 个频率、16 个复数元素。旧文件标记 Terminal，逐元素与本次提取的最大复数差低于 1e−14。正式对照使用新提取的 Modal 数据。Setup2 提取工程与正式 AEDT 的整文件 SHA 不同，两者的 `GeometryCore`、`BoundarySetup`、`Setup2` 三段逐字节相同。RefinedB 的提取工程与输入工程 SHA 一致。

以相同网格档标称的 90–100 GHz 频带比较，共用 101 个完全相同的输出频点。按四端口一一映射，复数全带误差为全部频点的 $\|S_\mathrm{BP-FEM}-S_\mathrm{HFSS}\|_F / \|S_\mathrm{HFSS}\|_F$，幅值误差用各矩阵元素模值计算。频点峰值按同一公式逐频归一化。相位仅使用两侧幅值均不小于 0.001 的样本。

HFSS 两档快扫专属耗时分别为 57 s 和 77 s，自适应分别为 159 s 和 90 s。终次自适应 Max ΔS 为 0.163829 和 0.0795597，目标 0.01。比较结果的精度含义限于该保存解。101 点是输出采样点，现有 HFSS 记录未提供内部数值分解次数。BP-FEM 的离线、在线和总耗时分别记录，涉及不同实现与计时边界，不能据此概括 ALPS 和 AWE 算法族的性能顺序。

| 网格 | BP-FEM 方法 | 全带幅值误差 | 全带复数误差 | 逐频最大复数误差 | S31 最大相差 | 离线 / 在线 / 总计 (s) |
| --- | --- | ---: | ---: | --- | ---: | --- |
| Setup2 | WCAWE 12 | 0.638834% | 0.886740% | 4.002305% @ 100.0 GHz | 2.3616° | 39.543 / 0.080 / 41.431 |
| Setup2 | MGAWE 3×12 | 0.058328% | 0.073595% | 0.259208% @ 99.8 GHz | 0.0741° | 109.765 / 0.095 / 114.272 |
| RefinedB | WCAWE 16 | 0.092485% | 0.110901% | 0.476243% @ 90.1 GHz | 0.2708° | 92.526 / 0.089 / 95.842 |
| RefinedB | MGAWE 3×12 | 0.092618% | 0.110068% | 0.469122% @ 90.1 GHz | 0.2560° | 138.304 / 0.091 / 144.592 |

WCAWE 两档分别做一次数值分解、48 与 64 次全阶右端回代，四列基维数均达到 12 或 16。MGAWE 两档各做三次数值分解、144 次全阶右端回代，四列每列生成三个展开点各 12 阶的候选。相关向量压缩后各列基维数为 30、31、30、31。四组峰值内存依次为 2703.30、3384.21、4036.71、4948.51 MiB。

Setup2 旧结果按端口 2 的行和列翻转后，与新 WCAWE 矩阵的最大复数差约 5.74e−13。新矩阵的四条积分线均与 HFSS CAD 方向对齐。RefinedB 的两算法在该参考上的误差接近，Setup2 带边误差则明显分开。

两算法的矩阵文件哈希逐档不同。直接逐元素比较 WCAWE 与 MGAWE，以 MGAWE 矩阵归一化，Setup2 的全带相对差为 0.878755%，RefinedB 为 0.005385%。两档的最大逐频差均在 100 GHz，分别为 4.029163% 和 0.031888%。

算例库发布批次 `2026-11-26-ios-hfss-parity-modal`。在算例库对照目录运行 `python -B verify_archive.py`，四组数据和五份散列清单验证通过。主审另将四个正式运行目录逐文件与最终运行目录比较，全部字节一致，对照目录共核验 54 个文件。

## 尚未验证的适用域

- Driven Terminal、复数或随频集总阻抗、集总去嵌、其他波端口阻抗定义和越截止多模模型超出本轮范围。集总端口仍缺少独立 HFSS 集总及混合标准算例。
- 正式两档使用原生参考面与模态功率波。波端口去嵌与正实重归一化已有独立解析测试，仍缺启用这些设置的 HFSS 复数复验。项目尚未定义相位验收阈值。
- WCAWE 有损展开及是否对所有旧输入强制要求配对证据留待单独决定。变体名称来自导出证据，现有裸 NGMesh 无法独立证明参数变体。真实残差阈值继续只作诊断，按入射列记录请求阶数和实际基维数。
