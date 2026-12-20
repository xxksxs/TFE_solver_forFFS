#include "bpfem/linalg/MklPardisoSolver.hpp"
#include "bpfem/linalg/SolveResidual.hpp"

#ifdef BPFEM_USE_MKL
#include <mkl.h>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace fem {
// 初始化 PARDISO 控制参数；矩阵类型为复对称矩阵。
MklPardisoSolver::MklPardisoSolver(bool outOfCore) : outOfCore_(outOfCore) {
#ifdef BPFEM_USE_MKL
    initializeParameters();
#endif
}

// 释放 PARDISO 内部保存的符号分析和数值分解状态。
MklPardisoSolver::~MklPardisoSolver() {
#ifdef BPFEM_USE_MKL
    release();
#endif
}

#ifdef BPFEM_USE_MKL
namespace {
constexpr MKL_INT tinySystemLimit = 8;

// PARDISO accepts void* arrays. oneMKL supports the interleaved real/imaginary
// representation of std::complex<double>; require the matching native layout.
static_assert(sizeof(std::complex<double>) == sizeof(MKL_Complex16));
static_assert(alignof(std::complex<double>) >= alignof(MKL_Complex16));
static_assert(std::is_trivially_copyable_v<std::complex<double>>);
static_assert(offsetof(MKL_Complex16, real) == 0 && offsetof(MKL_Complex16, imag) == sizeof(double));

// Threaded oneMKL 2025.3 can corrupt the heap during analysis/factorization
// of tiny complex symmetric systems, even without a subsequent solve.
// Keep the same thread policy through release; never change process defaults.
class TinySystemThreads {
public:
    explicit TinySystemThreads(MKL_INT n) : local_(n <= tinySystemLimit) {
        if (local_) previous_ = mkl_set_num_threads_local(1);
    }
    ~TinySystemThreads() {
        if (local_) mkl_set_num_threads_local(previous_);
    }
    TinySystemThreads(const TinySystemThreads&) = delete;
    TinySystemThreads& operator=(const TinySystemThreads&) = delete;
private:
    bool local_;
    int previous_ = 0;
};
}  // namespace

// 设置 PARDISO 的零基 CSR、重排序和迭代改进参数。
void MklPardisoSolver::initializeParameters() {
    pt_.fill(nullptr);
    iparm_.fill(0);
    iparm_[0] = 1;
    iparm_[1] = 2;
    iparm_[7] = 2;
    iparm_[9] = 13;
    iparm_[10] = 1;
    iparm_[12] = 1;
    iparm_[17] = -1;
    iparm_[18] = -1;
    iparm_[26] = 1;
    iparm_[34] = 1;
    if (outOfCore_) {
        iparm_[23] = 1;
        iparm_[59] = 2;
    }
}

// 判断新的矩阵是否可以复用当前符号分析结果。
bool MklPardisoSolver::hasSamePattern(
    MKL_INT n,
    const std::vector<int>& rowOffsets,
    const std::vector<int>& columnIndices) const {
    if (!analyzed_ || n != n_ || rowOffsets.size() != ia_.size()
        || columnIndices.size() != ja_.size()) {
        return false;
    }
    return std::equal(rowOffsets.begin(), rowOffsets.end(), ia_.begin())
        && std::equal(columnIndices.begin(), columnIndices.end(), ja_.begin());
}

// 执行 PARDISO phase=11，仅分析并缓存稀疏模式。
void MklPardisoSolver::analyzePattern(
    MKL_INT n,
    const std::vector<int>& rowOffsets,
    const std::vector<int>& columnIndices) {
    n_ = n;
    ia_.assign(rowOffsets.begin(), rowOffsets.end());
    ja_.assign(columnIndices.begin(), columnIndices.end());

    MKL_INT maxfct = 1;
    MKL_INT mnum = 1;
    MKL_INT mtype = 6;
    MKL_INT phase = 11;
    MKL_INT nrhs = 1;
    MKL_INT msglvl = 0;
    MKL_INT error = 0;
    MKL_INT idum = 0;
    MKL_Complex16 ddum{0.0, 0.0};

    const auto started = std::chrono::steady_clock::now();
    pardiso(pt_.data(), &maxfct, &mnum, &mtype, &phase, &n_, factorValues_.data(),
            ia_.data(), ja_.data(), &idum, &nrhs, iparm_.data(), &msglvl,
            &ddum, &ddum, &error);
    const double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - started).count();
    statistics_.symbolicAnalysisSec += elapsed;
    if (error != 0) {
        release();
        throw std::runtime_error(
            "MKL PARDISO analysis failed with error " + std::to_string(error));
    }
    analyzed_ = true;
    ++statistics_.symbolicAnalysisCount;
    const auto estimatedPeakKiB = std::max(iparm_[14], iparm_[15]
        + (outOfCore_ ? iparm_[62] : iparm_[16]));
    if (estimatedPeakKiB > 0) {
        statistics_.estimatedSolverPeakKiB = std::max(
            statistics_.estimatedSolverPeakKiB, static_cast<std::uint64_t>(estimatedPeakKiB));
    }
}

// 释放 PARDISO 的全部内部内存，并清空当前分解标记。
void MklPardisoSolver::release() {
    // A failed phase 11 can still leave allocated internal structures in pt.
    // Keep the CSR alive until phase -1 has released that partial handle.
    if (analyzed_ || std::any_of(pt_.begin(), pt_.end(), [](const void* p) { return p != nullptr; })) {
        const TinySystemThreads threads(n_);
        MKL_INT maxfct = 1;
        MKL_INT mnum = 1;
        MKL_INT mtype = 6;
        MKL_INT phase = -1;
        MKL_INT nrhs = 1;
        MKL_INT msglvl = 0;
        MKL_INT error = 0;
        MKL_INT idum = 0;
        MKL_Complex16 ddum{0.0, 0.0};
        pardiso(pt_.data(), &maxfct, &mnum, &mtype, &phase, &n_, &ddum,
                ia_.data(), ja_.data(), &idum, &nrhs, iparm_.data(), &msglvl,
                &ddum, &ddum, &error);
    }
    pt_.fill(nullptr);
    decltype(ia_){}.swap(ia_);
    decltype(ja_){}.swap(ja_);
    decltype(factorValues_){}.swap(factorValues_);
    decltype(rhsValues_){}.swap(rhsValues_);
    decltype(solutionValues_){}.swap(solutionValues_);
    n_ = 0;
    analyzed_ = false;
    factorized_ = false;
    initializeParameters();
}
#endif

// 兼容旧的一次性求解接口：先分解矩阵，再对单个 RHS 回代。
SolveResult MklPardisoSolver::solve(
    const SparseMatrix& matrix,
    const std::vector<std::complex<double>>& rhs, double tolerance) {
#ifndef BPFEM_USE_MKL
    (void)matrix;
    (void)rhs;
    (void)tolerance;
    throw std::runtime_error(
        "MKL PARDISO solver was requested, but this binary was built without BPFEM_USE_MKL.");
#else
    factorize(matrix);
    SolveResult result = solveFactorized(rhs);
    linalg::checkResidual(matrix, rhs, tolerance, result);
    return result;
#endif
}

// 缓存矩阵数值并执行 phase=22；相同稀疏模式不会重复 phase=11。
void MklPardisoSolver::factorize(const SparseMatrix& matrix) {
#ifndef BPFEM_USE_MKL
    (void)matrix;
    throw std::runtime_error(
        "MKL PARDISO factorization was requested, but this binary was built without BPFEM_USE_MKL.");
#else
    // A rejected replacement must also invalidate the old numerical factors
    // when compression or an allocation fails before phase 22.
    factorized_ = false;
    const MKL_INT n = static_cast<MKL_INT>(matrix.size());
    const auto& rowOffsets = matrix.rowOffsets();
    const auto& columnIndices = matrix.columnIndices();
    const auto& csrValues = matrix.values();
    if (n == 0 || csrValues.empty()) {
        release();
        throw std::invalid_argument("MKL PARDISO requires a nonempty matrix");
    }
    for (const auto value : csrValues) {
        linalg::requireFiniteSolveInput(value, "Non-finite MKL PARDISO matrix entry");
    }

    const bool samePattern = hasSamePattern(n, rowOffsets, columnIndices);
    if (!samePattern && analyzed_) {
        release();
    }

    const TinySystemThreads threads(n);
    // oneMKL takes A as const input in all phases. Keep one owned snapshot
    // for iterative refinement, independent of the caller's matrix lifetime.
    factorValues_ = csrValues;

    if (!samePattern) {
        analyzePattern(n, rowOffsets, columnIndices);
    }

    MKL_INT maxfct = 1;
    MKL_INT mnum = 1;
    MKL_INT mtype = 6;
    MKL_INT phase = 22;
    MKL_INT nrhs = 1;
    MKL_INT msglvl = 0;
    MKL_INT error = 0;
    MKL_INT idum = 0;
    MKL_Complex16 ddum{0.0, 0.0};

    iparm_[17] = -1;
    iparm_[18] = -1;
    const auto started = std::chrono::steady_clock::now();
    pardiso(pt_.data(), &maxfct, &mnum, &mtype, &phase, &n_,
            factorValues_.data(), ia_.data(), ja_.data(), &idum, &nrhs,
            iparm_.data(), &msglvl, &ddum, &ddum, &error);
    const double elapsed = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - started).count();
    statistics_.numericFactorizationSec += elapsed;
    if (error != 0) {
        release();
        throw std::runtime_error(
            "MKL PARDISO factorization failed with error " + std::to_string(error));
    }
    factorized_ = true;
    ++statistics_.numericFactorizationCount;
#endif
}

// 使用当前数值因子执行单 RHS phase=33；实现统一委托给批量入口。
SolveResult MklPardisoSolver::solveFactorized(
    const std::vector<std::complex<double>>& rhs) {
    SolveResult result;
    solveColumns(&rhs, 1, &result, true);
    return result;
}

bool MklPardisoSolver::supportsCheckedBatch() const {
#if defined(BPFEM_USE_MKL) && defined(_WIN64) && defined(MKL_ILP64)
    // Limit the opt-in path to the characterized in-core runtime and thread
    // budgets. Avoid small matrices with fewer rows than PARDISO workers.
    if (!factorized_ || outOfCore_ || n_ <= tinySystemLimit || iparm_[7] != 2) return false;
    const auto threads = mkl_domain_get_max_threads(MKL_DOMAIN_PARDISO);
    if (threads > n_ || (threads != 1 && threads != 2 && threads != 4)) return false;
    MKLVersion version{};
    mkl_get_version(&version);
    return version.MajorVersion == 2025 && version.MinorVersion == 0 && version.UpdateVersion == 3;
#else
    return false;
#endif
}

// 用一次 phase=33 回代多个列主序 RHS，减少 PARDISO 调用和线程调度开销。
std::vector<SolveResult> MklPardisoSolver::solveFactorizedBatch(
    const std::vector<std::vector<std::complex<double>>>& rhsList, bool preserveRefinement) {
    if (preserveRefinement && (!supportsCheckedBatch() || (rhsList.size() != 2 && rhsList.size() != 4))) {
        throw std::logic_error("Unsupported refined PARDISO batch");
    }
    std::vector<SolveResult> results(rhsList.size());
    solveColumns(rhsList.data(), rhsList.size(), results.data(), preserveRefinement);
    return results;
}

void MklPardisoSolver::solveColumns(const std::vector<std::complex<double>>* rhsList,
                                    std::size_t count, SolveResult* results, bool preserveRefinement) {
#ifndef BPFEM_USE_MKL
    (void)rhsList;
    (void)count;
    (void)results;
    (void)preserveRefinement;
    throw std::runtime_error(
        "MKL PARDISO batch solve was requested, but this binary was built without BPFEM_USE_MKL.");
#else
    if (!factorized_) {
        throw std::runtime_error(
            "MKL PARDISO solveFactorizedBatch called before a successful factorize");
    }
    if (count == 0) return;
    const auto n = static_cast<std::size_t>(n_);
    if (n == 0 || count > static_cast<std::size_t>(std::numeric_limits<MKL_INT>::max())
        || count > rhsValues_.max_size() / n) {
        throw std::overflow_error("MKL PARDISO RHS batch is too large");
    }
    for (std::size_t column = 0; column < count; ++column) {
        if (rhsList[column].size() != n) {
            throw std::runtime_error(
                "MKL PARDISO batch RHS size does not match the factorized matrix");
        }
        for (const auto value : rhsList[column]) {
            linalg::requireFiniteSolveInput(value, "Non-finite MKL PARDISO RHS");
        }
    }

    const std::size_t valueCount = n * count;
    // A short final batch often precedes the next full batch. Reclaim large
    // buffers only after two consecutive requests at half capacity or less.
    if (valueCount <= rhsValues_.capacity() / 2 && rhsValues_.size() <= rhsValues_.capacity() / 2) {
        decltype(rhsValues_){}.swap(rhsValues_);
        decltype(solutionValues_){}.swap(solutionValues_);
    }
    // B is a writable argument. X can be the result itself for one column
    // (iparm[5] == 0), while multiple columns need a contiguous output block.
    rhsValues_.clear();
    rhsValues_.reserve(valueCount);
    for (std::size_t column = 0; column < count; ++column) {
        rhsValues_.insert(rhsValues_.end(), rhsList[column].begin(), rhsList[column].end());
    }
    auto& x = count == 1 ? results[0].field : solutionValues_;
    x.resize(valueCount);

    MKL_INT maxfct = 1;
    MKL_INT mnum = 1;
    MKL_INT mtype = 6;
    MKL_INT phase = 33;
    MKL_INT msglvl = 0;
    MKL_INT error = 0;
    MKL_INT idum = 0;
    MKL_INT mutableNrhs = static_cast<MKL_INT>(count);
    const TinySystemThreads threads(n_);
    const MKL_INT savedRefinementSteps = iparm_[7];
    if (count > 1 && !preserveRefinement) {
        iparm_[7] = 0;
    }
    const auto started = std::chrono::steady_clock::now();
    pardiso(pt_.data(), &maxfct, &mnum, &mtype, &phase, &n_,
            factorValues_.data(), ia_.data(), ja_.data(), &idum, &mutableNrhs,
            iparm_.data(), &msglvl, rhsValues_.data(), x.data(), &error);
    statistics_.factorizedRhsSolveSec += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - started).count();
    iparm_[7] = savedRefinementSteps;
    if (error != 0) {
        release();
        throw std::runtime_error(
            "MKL PARDISO batch solve failed with error " + std::to_string(error));
    }
    statistics_.factorizedRhsSolveCount += count;
    ++statistics_.factorizedSolveCallCount;
    statistics_.batchRhsMax = std::max<std::uint64_t>(
        statistics_.batchRhsMax, static_cast<std::uint64_t>(count));

    for (std::size_t column = 0; column < count; ++column) {
        results[column].iterations = 1;
        if (count > 1) {
            const auto* first = x.data() + column * n;
            results[column].field.assign(first, first + n);
        }
    }
#endif
}

// 显式清除当前符号分析和数值因子；累计统计保持不变。
void MklPardisoSolver::clearFactorization() {
#ifdef BPFEM_USE_MKL
    release();
#endif
}

}  // namespace fem
