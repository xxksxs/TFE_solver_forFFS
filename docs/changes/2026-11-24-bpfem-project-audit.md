# BP-FEM 全项目审查

审查从 `agent/human-readable-readme` 的 `72318cb139f9d27e96d135f485a1092709ae8fde` 开始，整改保留在同一个本地工作树。每项验证按运行记录中的源码状态、输入指纹、后端和实际频点定位。用户 Zotero 导出中的 MGAWE 2001／2002、WCAWE 2003、Liu 2023 是首批原文，其中 MGAWE 2001 的两个附件正文一致。

范围为求解器的生产调用链、回归入口和现有工程文档。端口与装配、扫频与降阶、稀疏后端、发布与归档分别交叉复核。主审整合共享入口并使用同一最终工作树复跑。审查变更未提交，HEAD 仍为基线提交。实验数据放在 `tmp/`，正式算例库沿用另行归档流程。

## 模块覆盖

| 模块 | 源码与验证 | 范围边界 |
| --- | --- | --- |
| CLI、输入和工厂 | 核对 CLI 选项、策略及实际后端，AEDT 源记录、直接面及 sheet 映射、NGMesh 输入的主要路径。重复面与无效激励由 CLI 红绿复测。 | 同一 AEDT 物理端口的多条模态源记录属于后续接口问题。 |
| FEM、端口、TFE 及边界 | 核对 Maxwell 弱式装配、PEC、端口边界向量约束、Taylor 零阶，以及 APM 几何识别。波导单／双模各五点、Pillbox 各九点测试 (A_0x,b_0)、功率及残差。Absorbing、Impedance、FiniteConductor 类的占位实现抛错，正常 CLI 注册 WavePortBC。 | 现有 TFE 是数值模态边界加载。Liu 原文的模态替换、一般 TE/TM/TEM 集及广义 S 矩阵单列范围。完整多模或有损导数尚未验证。 |
| Direct 与 AWE/GAWE | 核对正常入口、局部矩递推、端口输出 Padé、逐场 Padé 和 GAWE 的投影。216 四面体波导的 9–10 GHz 五点同网格复数对照中，AWE 两路径和 GAWE 最大复数绝对差均小于 `3.6e-15`。 | 小夹具的高吻合只支持这些配置。AWE 原论文辐射算例仍待独立复现。 |
| MGAWE/WCAWE | 核对局部矩、投影、WCAWE 正交化与校正递推、选点及真实残差。基线 IOStructure 有单线程 101 点 Direct 复算。当前整改版本复跑三个 Direct 校验点和小波导的中心、远展开及跨截止工况。 | 论文模式与工程真残差选点口径保持分开。加密网格的四个历史 Direct 点只支持对应频点。 |
| ALPS | 核对 P1 端口线性化、双边 Lanczos、Padé／极点求值与字段诊断。波导五点最大复数绝对差为 S11 `7.38e-3`、S21 `4.29e-3`。对独立全阶 P1 系统的差小于 `3.6e-15`，因此该工况的主要差异来自端口 P1 截断。双模 TFE 工况在展开点有保留模低于截止时明确拒绝。 | 独立合成探针另复现 look-ahead 的投影不变量失效以及极点边界。 |
| 稀疏解法和预条件 | 核对 PARDISO、ZMUMPS、GMRES、BiCGSTAB、会话／分解计数、Jacobi、ILU(0) 和 Schwarz。同网格五点共 40 个配置，21 个成功且真残差和哈希有效，19 个受控失败。五种直接求解模式复数 S 参数最大绝对差为 `7.15e-15`，迭代成功工况为 `8.34e-8`。 | 小波导的 BLR、OOC 和 Schwarz 结果只证明功能。大规模内存、吞吐与子域扩展尚无本批数据。 |
| 结果发布、比较和归档 | 校验同名并发、故障留档、输入指纹、schema 3 CSV 字节指纹、旧 schema 显式兼容。四个身份校验入口共 32 项，10 项允许并生成产物，22 项按预期拒绝。三份同名运行各自发布，原目录内容及三份 CSV 指纹正确。 | 旧的独立绘图工具读取用户直接提供的 CSV。Windows 长输出路径曾在创建暂存目录时失败并报告路径过长，同一输入在短目录通过。日志在 `tmp/full-project-audit-72318cb-mwum34gv/edge-cases/`。 |
| 构建、CTest 及文档 | 核对中文 MSVC/Ninja 原始 include 前缀、依赖矩阵、源码指纹和三组 CTest 注册。修正工程参考中的输出及历史归档约定，校正工作流当前分支和同名输出说明。 | Linux、macOS 和非 MSVC 编译器本轮没有执行。 |

## MGAWE 与 WCAWE 的相对误差

两条策略共用网格、场离散、端口与 PEC 物理定义，以及结果提取接口。各自的策略持有展开点矩阵会话、构基、投影与在线降阶方程。MGAWE 把各展开点的局部矩并入统一基，WCAWE 在单点使用带校正的递推。公式编号和源码路径见[MGAWE 与 WCAWE 审查及验证](2026-11-20-mgawe-wcawe-audit.md#公式与代码)。同展开点、同维数且投影约定相同时，两种构基可能产生同一子空间。此时曲线接近是可预期的数学结果。

基线 `72318cb` 的 IOStructure 对照使用零阶棱元、数值单模端口及单线程 PARDISO，三条路径均输出 90–100 GHz 的 101 个频点。相对 L2 定义为 `||S_ROM - S_Direct||₂ / ||S_Direct||₂`，保留复数相位。下表的时间是一次实测。

| 配置 | 全阶数值分解数 | ROM 维数 | S11 相对 L2 | S21 相对 L2 | 离线／在线 | 总耗时 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Direct 逐频 | 101 | — | — | — | — | 578.11 s |
| WCAWE 95 GHz 12 阶 | 1 | 12 | 0.51464% | 1.17386% | 29.835 s／0.00948 s | 34.25 s |
| MGAWE 90、95、100 GHz 各 4 阶 | 3 | 12 | 0.08568% | 0.44081% | 37.928 s／0.01223 s | 42.03 s |

曲线、逐频复数误差和汇总在 `tmp/full-project-audit-72318cb-mwum34gv/ios-101/result_COMPARE_DIRECT/`。最终工作树复跑 WCAWE 和 MGAWE 各 101 点，两个 CSV 分别与基线对应输出逐字节一致，且各自的 schema 3 指纹通过校验。最终版 Direct 独立复算了 90、95、100 GHz 三点，两个复数通道均与基线对应样点逐值相同。

旧的 406035 四面体 HFSS 图采用 S 参数幅值误差，且两个 ROM 后端和维数不同。该网格已有四个历史 Direct 校验点，支持对应频点处的误差比较。当前批次的大网格全带误差仍待实测。

## 复验入口与记录

以下命令从仓库根目录执行。Windows 需使用 x64 MSVC 开发环境，`-MklDir`、`-DependencyCache` 和 `-NinjaPath` 按本机依赖配置传入。每项烟测使用全新的短输出目录。

```powershell
.\scripts\run-local-regression.ps1 -Profile native -Configuration Debug,Release -BuildRoot $BuildRoot
.\scripts\run-local-regression.ps1 -Profile mkl,mkl-mumps -Configuration Release -BuildRoot $BuildRoot
node scripts/port_assembly_smoke.mjs --solver $MklSolver --probe $IoParserTests --benchmark ../../benchmark --out $PortOut --threads 1
node scripts/apm_winding_smoke.mjs --solver $MklSolver --out $ApmOut
node scripts/true_residual_acceptance_smoke.mjs --solver $MklSolver --out $ResidualOut
node scripts/compare_ios_fastsweeps.mjs --direct --results-root $ResultRoot
python scripts/archive_run.py $PublishedRun $TemporaryCase --label verify --aedt waveguide.aedt --mesh waveguide.ngmesh
```

以下是该审查批次 IOStructure 两种 ROM 的原始复跑命令。后续版本的 WCAWE 直接取扫频首末的算术平均，本工况仍为 95 GHz。`$IosAedt` 和 `$IosMesh` 指向 `../../benchmark/IOStructure/project/` 的 `IOStructure.aedt` 和 `current.ngmesh`。

```powershell
$env:MKL_NUM_THREADS = '1'
$env:OMP_NUM_THREADS = '1'
$iosArgs = @('--aedt', $IosAedt, '--mesh', $IosMesh, '--out', $IosOut, '--max-sweep-points', '101', '--basis-order', '0', '--port-method', 'numerical', '--linear-solver', 'direct')
& $MklSolver @iosArgs --sweep wcawe --wcawe-order 12 --wcawe-expansion 95000000000
& $MklSolver @iosArgs --sweep mgawe --mgawe-expansion 90000000000 4 --mgawe-expansion 95000000000 4 --mgawe-expansion 100000000000 4
```

最终工作树通过 `native Debug`、`native Release`、`mkl Release` 和 `mkl-mumps Release` 共 12 项 CTest。波导和 Pillbox 四组装配烟测共 28 个频点通过，APM 混合绕序烟测五个频点通过，论文残差与 CLI 烟测 21 项通过。最终版同一 IOStructure 的 90、95、100 GHz Direct 重算与基线对应点的两个复数通道逐值相同。

原始执行参数、退出值和结果见本机 `tmp/p1v-mwun1swq` 下列文件。阶段结果及变更契约见[端口与出参校验整改](2026-11-24-p1-run-correctness.md)。

| 检查 | 日志或回归报告 |
| --- | --- |
| 四组 Windows 构建与 CTest | `final-debug-rerun.log`、`final-native.log`、`final-mkl.log`、`final-mkl-mumps.log` |
| 端口装配、APM 绕序、真实残差及 CLI | `f-port/port-assembly-smoke.json`、`f-apm/`、`f-res/true-residual-acceptance-smoke.json`、`taylor-debug/` |
| 端口拒绝、CSV 校验、并发发布及 IOStructure Direct 三点 | `p1_identity_check.py` 和 `f-ids/`、`check_output_binding.py` 和 `f-output/status.json`、`f-publish/` |
| IOStructure 两条 ROM 的各 101 点复跑 | `f-ios-rerom/summary.json` |
| 小波导 AWE、GAWE、ALPS、后端对照及 ALPS 全阶 P1 | `more/results.json`，ALPS 探针另见 `tmp/legacy-sweeps-r1` |
| 40 个线性后端配置 | `tmp/linalg-mwun1swq/cases-vhb1aj/summary.json` |

## 扩展审查中的局部修复

- CLI 的整数与实数转换统一检查完整输入，非有限实数及多余字符会被拒绝。三个典型错误输入已补到烟测。`src/app/Application.cpp:165`。
- APM 对同一平面相反绕向的网格三角形累计同向法向。原混绕夹具由失败转为五点通过，对一致绕向的复数输出各分量差小于 `8e-16`。同一一致绕向网格修复前后 CSV 相同。`src/apm/AnalyticPortBuilder.cpp:173`。
- 无损仿射装配对元素非零电导率的正负两种情形统一标记不适用。`+0.1` 和 `-0.1 S/m` 的波导 Direct 各五点成功，五种快扫均按损耗限制明确拒绝，Direct 修复前后 CSV 相同。`src/fem/FEMAssembler.cpp:233`。
- ILU(0) 对已准备矩阵的输入尺寸做边界检查。原有同尺寸复向量求解和原地调用通过，错误长度明确拒绝。可配对的 19 份成功算例 CSV 在该小修前后逐字节一致。`src/linalg/PreconIlu0.cpp:212`。
- ALPS 的 3×3 循环置换最小例曾在 look-ahead 后得到 `max|W^TGV-T|=1`。旧模型在 `t=0.2` 输出 `1.041667`，全阶值为 `1.008065`。后续采用失效保护，接受 look-ahead 候选后校验全投影矩阵，检查失败时终止构建。最小复现见 `tmp/legacy-sweeps-r1/check.cpp` 和 `check.log`。
- AEDT 波导外壁标为 `Radiation` 时，旧版输出与默认 PEC 逐字节相同。后续在 AEDT 导入时明确拒绝 `Radiation` 边界，并报告名称或记录标签及 AEDT ID。原复现日志见 `tmp/p2apm/radiation.log`。

## 需决策的范围

- ALPS 的完整 block look-ahead 及其矩匹配验证留待后续。固定探针命中极点时当前会抛错，改成求值回退前需定义回退和报告契约。在线直接命中极点时底层可返回非有限值，CSV 写出会拒绝。探针和结果在 `tmp/legacy-sweeps-r1/check.cpp`、`check.log`。
- AWE 和 ALPS 的极弱入射缩放、低于截止到传播的跨带行为需单独决定。选择归一化或默认验收会改变已有近似与停止条件。
- APM 对剪切平行四边形仍可按包围盒识别为矩形，几何容差需先确定。复现日志见 `tmp/p2apm/shear.log`。
- 扩展到原生 TFE 时，需统一模态自由度替换、倏逝支路、输入模以及广义散射矩阵的输出协议。现有波导与 Pillbox 烟测可作为兼容校验。
- Direct 对负电导率的行为沿用现有实现。是否需要拒绝主动材料，取决于 Direct 的材料适用范围。现有验证只确认这类材料不会进入声明为无损的快扫。
- 以全带结果比较加密网格，或测量 OOC、BLR 及多子域在大型模型上的收益，需要提前冻结资源预算、输出网格及误差目标。
