# 并行化与性能

本文给出从单线程原型走向多核 / 多节点 / GPU 的并行化与性能优化路线。

## 1. 现状

- **单元积分**由 [ElementData](../../src/fem/ElementIntegration.cpp) 完成。默认一个执行线程。仅在 `OMP_NUM_THREADS` 是可解析的单个无符号十进制数且至少为 2 时，线程预算取该值、硬件并发数、4 和 `floor(四面体数 / 2048)` 中的最小值，下限 1。未设置、零值、非法值或嵌套列表按单线程处理。MSVC 构建也对长度达到 32 字节的值使用单线程。该设置只说明 FEM 的预算，求解器线程还要核对 `MKL_NUM_THREADS`、运行库和 `run.json`。
- **装配**按连续单元区间分配积分工作，各区间独占临时基与目标切片。主线程处理首段并按区间顺序收取其余结果，保留求积顺序和首个错误位置。所有任务在全局散射和求解前结束。CSR 散射及端口装配仍串行，避免同槽并发累加。早期记录的一阶 48k 四面体约 12 s 降至 1.5 s 来自几何缓存，不用于评价新增并行代码。
- **求解**要分别记录全局[稀疏后端](../architecture/solver-selection.md)、[迭代矩阵乘](../../src/linalg/IterativeOperator.cpp)与局部预条件。BiCGSTAB 或 GMRES 可选 oneMKL 稀疏乘，Schwarz 可调用局部直接法。仅凭迭代算法名称无法确认线程数。
- **I/O** 由 [VTU 写出](../../src/post/VtuWriter.cpp)顺序输出 ASCII。基准需固定场开关、频率数、入射列和采样阶次。
- **内存**按每元两个实对称上三角数组计算，零阶 336 字节，一阶 3360 字节，另计材料、拓扑、约束与全局矩阵。固定图使用[有序 CSR](../primitives/linear-algebra.md)，局部 K/M 共享一次查槽。积分复测与整机结果分列于[架构调整记录](../changes/2026-12-16-architecture.md)。

运行记录 `run.json` 与 `timing.json` 中的 `profile` 按调用及入射列累计经过时间。嵌套调用的用时有重叠，未观测阶段记为 `null`。例如 WCAWE 校正右端计入了小型上三角运算，线性残差计入了稀疏矩阵乘。字段定义、计时边界与配对数据见 [WCAWE 分项计时和验证](../changes/2026-12-16-wcawe-performance.md)。

核对[计时与内存定义](../primitives/output.md#时间与内存)后，再按[配对流程](solvers-and-sweeps.md#8-如何判断改进有效)记录复数误差、逐轮用时和进程峰值。阶段末的累计峰值无法直接定位分解阶段的内存开销。

## 2. 节点内并行（早期方案）

以下各节为早期路线和备选方案。当前实现没有 `--threads` 求解器选项，也没有对 CSR 槽使用原子累加。下文的 `entryIndexByRow` 指已替换的历史固定图结构。

### 2.1 OpenMP 装配

- 体装配：每个四面体的局部矩阵相互独立；将 `for tet in tetrahedra` 并行化。
- 临界区策略：
  - 选项 A：每线程持有局部行 buffer (`std::vector<std::map>`)，最后归并；适合稀疏图未构建时。
  - 选项 B：稀疏图固定后，按 `pattern_->entryIndexByRow` 直接到全局 `values_[idx]` 上做 *atomic* 累加；推荐。
- 端口装配：端口面三角形数量远小于体单元，可保持串行或单层并行。

### 2.2 多线程 PARDISO

- `mkl_set_num_threads(N)` + `iparm[2] = N`。
- 当矩阵规模 < 100 万自由度时，超线程会得不偿失，建议提供 `--threads N`。

### 2.3 TBB / Task-based

- 大型扫频任务：每个频点是独立任务，`oneapi::tbb::parallel_for` 跨频点并行（前提是每个 task 各自一份 `MklPardisoSolver` 实例，避免共享 `pt`）。
- 适用场景：直接求解 + 大量频点 + 内存允许；与 AWE/MOR 互斥。

### 2.4 SIMD 友好的局部装配

- 把局部矩阵改为 `std::array<std::complex<double>, 6×6>` 或 `12×12` 静态尺寸。
- 局部基函数求积循环用 `#pragma omp simd`。

### 2.5 内存与缓存

- `SparsePattern::entryIndexByRow`：用排序后的 `std::vector<std::pair<int,int>>` 替换 `unordered_map`，缩小内存占用并友好 cache。
- 端口模式的 `quadrature` 缓存按端口 face 局部排布，避免跨多个 face 跳读。

## 3. 多节点并行（Phase 3）

- **MPI 抽象层**：新增 `parallel/Mpi.hpp`，仅在编译期开启。
- **域分解**的适用范围见[区域分解](solvers-and-sweeps.md#4-区域分解)，需区分重叠 Schwarz 预条件和分布式求解。
- **频点并行**：把频点分批分给多个 MPI rank，各自调用 PARDISO；最简单也最有效。
- **集合通信**：S 参数与远场量在 root 汇总。

## 4. GPU 加速（Phase 3 ~ 4）

- **稀疏求解**：使用 NVIDIA cuSOLVER / AMD rocSOLVER 的 sparse direct，或 cuDSS，PARDISO-GPU。
- **稀疏 SpMV**：iterative solver 内的 SpMV 卸载到 cuSPARSE / hipSPARSE。
- **装配**：GPU 装配难度高（原子写突冲 + 不规则数据流），通常仍在 CPU 完成后只把矩阵迁移到 GPU。
- **混合精度**：复对称用 FP64，预处理可用 FP32。
- 验收：≥ 5×（中等规模 1 ~ 10 M DOF）GPU/CPU 加速比。

## 5. 性能基线与剖析

- 引入 `core/Profiler.{hpp,cpp}`：作用域计时器、阶段累积、JSON 报告。
- 验证 baseline：1M DOF 单频点装配 + 求解 < 60 s（16 核），扫频 21 点 < 20 min；超过则视为退化。
- 集成 *Tracy* 或 *Chrome trace* 输出，便于 GUI 调试。

## 6. I/O 优化

- VTU 切换到二进制（`format="appended"` + `header_type="UInt64"`），并使用 zlib / LZ4 压缩。
- 大场可选 *XDMF + HDF5* 输出，便于 ParaView / VisIt 加载。
- 扫频时支持 `--write-fields-stride N`，避免每点都写。

## 7. 任务清单

| 任务 | 优先级 | 阶段 | 估算 |
|------|--------|------|------|
| OpenMP 体装配 + atomic | 高 | P2 | M |
| 多线程 PARDISO 调优 | 高 | P2 | S |
| 跨频点 TBB 并行 | 中 | P2 | M |
| SparsePattern 内存重排 | 中 | P2 | S |
| Profiler + Chrome trace | 高 | P1 末 | S |
| MPI 频点并行 | 中 | P3 | M |
| MPI + DDM/FETI-DP | 中 | P3 | XL |
| GPU 直接求解（cuDSS） | 低 | P4 | L |
| GPU 迭代 (SpMV) | 低 | P4 | L |
| VTU 二进制 + 压缩 + XDMF/HDF5 | 中 | P2 | M |
