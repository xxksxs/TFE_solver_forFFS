# 本地构建与回归

在仓库根目录运行 PowerShell。需要 CMake 3.20 以上、C++17 和 Windows x64 C++ 桌面工具。只编译求解器可用 `-DBUILD_TESTING=OFF`。内置构建依赖见 [CMake 入口](../../CMakeLists.txt)与[模块布局](../architecture/module-layout.md)。不需要外部算例即可运行[首个波导](../../README.md#第一次运行)。

## 统一入口

[回归脚本](../../scripts/run-local-regression.ps1)默认使用 Ninja。在已初始化 x64 编译器的 Developer PowerShell 中运行。若 Ninja 不在 PATH，可加 `-NinjaPath`。也可在普通 PowerShell 选择已安装的 Visual Studio 生成器。

```powershell
.\scripts\run-local-regression.ps1 -Generator 'Visual Studio 18 2026' -Profile native -Suite quick
.\scripts\run-local-regression.ps1 -Profile native -Configuration Debug,Release
```

`-Suite quick` 选择 `quick` 标签，`all` 是默认的本地 CTest，`full` 在启用 oneMKL 时额外要求 Node.js 并注册端到端用例。`-PythonExecutable` 可指定已有 Python 3.10+ 解释器。没有解释器时不会注册 Python 检查，缺 NumPy 时独立稠密验证会标为跳过。构建前后都应核对期望后端。查看 [CTest 标签和实际覆盖](README.md)。

| `-Profile` | 稀疏后端 | 构建条件 |
|---|---|---|
| `native` | GMRES、BiCGSTAB | 不启用 PARDISO 或 MUMPS |
| `mkl` | 原生及 PARDISO | 要求找到 oneMKL |
| `mumps` | 原生及顺序 ZMUMPS | 不开启 PARDISO。需独立提供 MUMPS 的 BLAS/LAPACK 依赖 |
| `mkl-mumps` | 四类 | 两个外部后端均须可用，确认整型宽度与运行库相容 |

以下路径按本机安装填写，`$native` 要与本轮源代码匹配。`-BenchmarkRoot` 和 `-NativeSolver` 为 `full` 的可选输入，分别控制端口和 VF 跨构建检查。

```powershell
$cache = 'D:\bpfem\solver-dependencies.cmake'
.\scripts\run-local-regression.ps1 -Profile mkl -MklDir 'D:/oneAPI/mkl/latest/lib/cmake/mkl'
.\scripts\run-local-regression.ps1 -Profile mumps -DependencyCache $cache
$native = (Resolve-Path 'build/local-regression/native-Release/bp_fem_solver.exe').Path
.\scripts\run-local-regression.ps1 -Profile mkl-mumps -DependencyCache $cache -Suite full `
    -BenchmarkRoot '..\..\benchmark' -NativeSolver $native
```

默认构建根为 `build/local-regression`，子目录按后端和配置命名，Visual Studio 额外加生成器后缀，程序位于其 `Release` 或 `Debug` 下。可用 `-BuildRoot` 单独保存每次验证。相同目录复用缓存。切换生成器、依赖或编译器时换新目录。手动配置时，`BPFEM_USE_MKL=ON` 且 `BPFEM_REQUIRE_MKL=OFF` 允许发现失败后退到原生后端。要求 PARDISO 的实验应同时打开这两个开关，显式传 `--linear-solver direct`，读回实际后端。

## 外部依赖

C++17 单元积分使用 `Threads::Threads`，由 `bpfem_fem` 和 `bp_fem_core` 声明。FEM 不要求额外的 OpenMP 运行库。求解器自身的线程依赖按各自构建配置提供。[线程预算与验证](../optimization/parallelism-and-performance.md)记录单元数、环境值和实际并行范围。

oneMKL 可以由已初始化的 oneAPI 环境、`-MklDir` 或传给 `-DependencyCache` 的本机 CMake 初始缓存定位。 回归脚本以显式 `-MklDir` 为先，再使用缓存 `MKL_DIR`。显式指向失效安装时终止。没有指定目录时按 CMake 的标准搜索顺序查找，`CMAKE_PREFIX_PATH` 优先于 `MKLROOT` 提示。复测以生成的 `CMakeCache.txt` 为准。MUMPS 使用预先编译好的顺序版复数双精度 `ZMUMPS`。例如，本机初始缓存可以按以下形式编写，路径和库名以实际安装为准。

```cmake
set(MKL_DIR "D:/oneAPI/mkl/lib/cmake/mkl" CACHE PATH "")
set(BPFEM_MUMPS_INCLUDE_DIR "D:/mumps/include" CACHE PATH "")
set(BPFEM_MUMPS_LIBRARIES
    "D:/mumps/lib/zmumps.lib;D:/mumps/lib/mumps_common.lib;D:/mumps/lib/pord.lib;D:/mumps/lib/mpiseq.lib"
    CACHE STRING "")
set(BPFEM_MUMPS_LINK_DIRECTORIES "D:/oneAPI/compiler/lib;D:/oneAPI/mkl/lib" CACHE STRING "")
set(BPFEM_MUMPS_RUNTIME_DLLS "D:/oneAPI/compiler/bin/libifcoremd.dll;D:/oneAPI/compiler/bin/libifportmd.dll"
    CACHE STRING "")
```

链接库列表需包含该 ZMUMPS 构建所需的排序、顺序 MPI、BLAS/LAPACK 等依赖，或从链接目录解析相应库。Windows 的运行库列表需按实际 ZMUMPS 构建补齐，CMake 会将这些 DLL 复制到可执行文件目录。更换依赖安装、工具链或链接选项时使用新的 `-BuildRoot`，以便保留每组配置的独立缓存。

[后端配置](../../cmake/Backends.cmake)检查头文件、绝对路径库和显式列出的 DLL。裸库名在链接时解析。[运行库复制](../../cmake/Runtime.cmake)也处理 oneMKL 动态选取的内核。缺少必需 DLL 可能让 Windows 在进入主程序前失败。除 `--help` 外至少执行一次实求解。将运行库版本与 SHA-256 随基准归档，仅凭头文件版本无法确定当前加载的运行库。

Windows 构建时由[运行库预检](../../cmake/StageRuntime.cmake)先解析当前配置的实际文件。缺失、同名不同内容、切换来源时与现有文件冲突、停用后仍有先前暂存的库，都会中止并保留原文件。已管理的同一路径可正常更新。记录放在构建目录 `generated/bpfem-runtime`。早期构建未生成此清单，无法确认全部既有 DLL 的来源，首次迁移宜选用新目录。该检查不追踪 Windows 搜索路径中的所有间接依赖。

## 检查头文件增量依赖

此前受影响的中文 MSVC＋Ninja 构建曾生成乱码的 `msvc_deps_prefix`，导致 Ninja 漏记头文件，混用新旧对象。项目配置现在按编译器输出的原始字节识别前缀。如果旧目录已经丢失依赖记录，首次切换到修复后的配置时用新目录完成一次基线构建，此后可增量复用。

在隔离的源码副本完成一次基线构建，记录 `GmresBackend.cpp.obj` 和 `SparseSolverFactory.cpp.obj` 的更新时间，再给 `include/bpfem/linalg/ISparseSolver.hpp` 增加一行注释。用同一个 `-BuildRoot` 重跑上面的回归命令。确认两个对象都重新编译且已注册测试均通过。Windows Ninja 可以用以下命令核对对象的头文件依赖。

```powershell
& ninja -C build/local-regression/native-Release -t deps 'CMakeFiles/bpfem_linalg.dir/src/linalg/GmresBackend.cpp.obj'
```

## CLI 烟测接入

使用 `-SmokeScript <脚本路径>`，入口会在每组 CTest 通过后调用该 PowerShell 脚本。脚本接收 `-SolverPath`（当前构建的可执行文件）、`-OutputDir`（当前构建下的 `smoke` 目录）和 `-BackendProfile`（`native`、`mkl`、`mumps` 或 `mkl-mumps`）。脚本应将所有产物放入给定目录，失败时抛出异常或返回非零退出码。
