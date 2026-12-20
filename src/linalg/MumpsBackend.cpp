#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/linalg/SolveResidual.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#ifdef BPFEM_USE_MUMPS
#include <zmumps_c.h>
#endif

namespace fem::linalg {
namespace {

#ifdef BPFEM_USE_MUMPS
using Clock = std::chrono::steady_clock;

double elapsedSince(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

MUMPS_INT toMumpsInt(std::size_t value) {
    if (value > static_cast<std::size_t>(std::numeric_limits<MUMPS_INT>::max())) {
        throw std::overflow_error("MUMPS dimension or index is too large");
    }
    return static_cast<MUMPS_INT>(value);
}

// Only the verified MSVC x64 + ILP64 ZMUMPS interface passes the contiguous
// real/imaginary pairs through mumps_c.c to Fortran without accessing them as
// C structs. Keep a typed copy for all other ABIs and solve policies.
bool canBorrowInput(const ZMUMPS_STRUC_C& mumps) {
#if defined(_MSC_VER) && defined(_M_X64) && !defined(__clang__) && defined(MUMPS_INTSIZE64)
    using Value = std::complex<double>;
    constexpr bool compatible = std::is_trivially_copyable_v<Value>
        && sizeof(Value) == 2 * sizeof(double) && sizeof(Value) == sizeof(mumps_double_complex)
        && alignof(Value) == alignof(mumps_double_complex)
        && offsetof(mumps_double_complex, r) == 0 && offsetof(mumps_double_complex, i) == sizeof(double);
    constexpr char version[] = "5.9.2";
    return compatible && std::strcmp(MUMPS_VERSION, version) == 0
        && std::strncmp(mumps.version_number, version, sizeof(version)) == 0
        && mumps.sym == 2 && mumps.par == 1 && mumps.icntl[4] == 0 && mumps.icntl[17] == 0
        && mumps.icntl[21] == 0 && mumps.icntl[34] == 0
        && mumps.icntl[9] == 0 && mumps.icntl[10] == 0;
#else
    (void)mumps;
    return false;
#endif
}

std::uint64_t inputFingerprint(const std::vector<std::complex<double>>& values) {
    const auto* bytes = reinterpret_cast<const unsigned char*>(values.data());
    std::uint64_t hash = 14695981039346656037ULL;
    for (std::size_t i = 0; i < values.size() * sizeof(values[0]); ++i) {
        hash = (hash ^ bytes[i]) * 1099511628211ULL;
    }
    return hash;
}
#endif

}  // namespace

struct MumpsBackend::State {
#ifdef BPFEM_USE_MUMPS
    ZMUMPS_STRUC_C handle{};
    // The portable path owns all three arrays through job -2.
    std::unique_ptr<MUMPS_INT[]> rows;
    std::unique_ptr<MUMPS_INT[]> columns;
    std::unique_ptr<mumps_double_complex[]> values;
    // MUMPS overwrites the input RHS. Keep one typed buffer per active
    // factorization and expose it to the handle only during job 3.
    std::unique_ptr<mumps_double_complex[]> rhsValues;
    std::size_t rhsCapacity = 0;

    void run(MUMPS_INT job) {
        handle.job = job;
        zmumps_c(&handle);
        if (handle.infog[0] < 0) {
            throw std::runtime_error("ZMUMPS job " + std::to_string(job)
                + " failed, INFOG(1)=" + std::to_string(handle.infog[0])
                + ", INFOG(2)=" + std::to_string(handle.infog[1]));
        }
    }

    ~State() {
        handle.job = -2;
        zmumps_c(&handle);
    }
#endif
};

MumpsBackend::MumpsBackend(MumpsMode mode, double blrTolerance, std::filesystem::path oocDirectory)
    : mode_(mode), blrTolerance_(blrTolerance), oocDirectory_(std::move(oocDirectory)) {
#ifndef BPFEM_USE_MUMPS
    throw std::runtime_error("MUMPS requires a build with -DBPFEM_USE_MUMPS=ON");
#endif
}

MumpsBackend::~MumpsBackend() = default;

bool MumpsBackend::supportsEquivalentBatch() const {
#ifdef BPFEM_USE_MUMPS
    // A multi-RHS solve may suppress iterative refinement and error analysis.
    // Check the initialized controls rather than assuming library defaults.
    return state_ && state_->handle.icntl[9] == 0 && state_->handle.icntl[10] == 0;
#else
    return false;
#endif
}

void MumpsBackend::clearFactorization() {
    state_.reset();
}

void MumpsBackend::factorize(const SparseMatrix& matrix, const SolverConfig&) {
#ifdef BPFEM_USE_MUMPS
    clearFactorization();
    if (matrix.size() == 0 || matrix.values().empty()) {
        throw std::invalid_argument("MUMPS requires a nonempty matrix");
    }
    auto state = std::make_unique<State>();
    auto& mumps = state->handle;
    mumps.par = 1;
    mumps.sym = 2;
    mumps.comm_fortran = -987654;  // MUMPS sentinel for its default communicator.
    state->run(-1);
    std::fill_n(mumps.icntl, 4, 0);
    // Keep tree-based OpenMP scheduling off. The sequential-MPI build can
    // still use its other OpenMP kernels without reordering the tree for
    // a particular thread count.
    mumps.icntl[47] = 0;
    mumps.icntl[21] = mode_ == MumpsMode::OutOfCore ? 1 : 0;
    if (mode_ == MumpsMode::OutOfCore) {
        const auto directory = oocDirectory_.empty() ? std::filesystem::current_path() : oocDirectory_;
        const auto path = directory.string();
        if (!std::filesystem::is_directory(directory) || path.size() >= sizeof(mumps.ooc_tmpdir)) {
            throw std::invalid_argument("Invalid MUMPS out-of-core directory");
        }
        std::copy(path.c_str(), path.c_str() + path.size() + 1, mumps.ooc_tmpdir);
        const auto prefix = "bpfem-" + std::to_string(Clock::now().time_since_epoch().count());
        std::copy(prefix.c_str(), prefix.c_str() + prefix.size() + 1, mumps.ooc_prefix);
    }
    mumps.icntl[34] = mode_ == MumpsMode::BlockLowRank ? 2 : 0;
    if (mode_ == MumpsMode::BlockLowRank) {
        mumps.cntl[6] = blrTolerance_;
    }

    const auto& offsets = matrix.rowOffsets();
    const auto& columns = matrix.columnIndices();
    const auto& values = matrix.values();
    const auto n = matrix.size();
    mumps.n = toMumpsInt(n);
    if (offsets.size() != n + 1 || offsets.front() != 0 ||
        static_cast<std::size_t>(offsets.back()) != values.size() ||
        columns.size() != values.size()) {
        throw std::invalid_argument("MUMPS requires complete upper CSR storage");
    }
    mumps.nnz = static_cast<MUMPS_INT8>(values.size());
    // Convert the 0-based upper CSR to 1-based lower COO once per factorization.
    // Fill every slot before publishing pointers. C++17 new T[n] avoids a
    // redundant zero-fill of the three trivial arrays, unlike resize().
    state->rows.reset(new MUMPS_INT[values.size()]);
    state->columns.reset(new MUMPS_INT[values.size()]);
    const bool borrow = canBorrowInput(mumps);
    if (!borrow) state->values.reset(new mumps_double_complex[values.size()]);
    for (std::size_t row = 0; row < n; ++row) {
        const int begin = offsets[row], end = offsets[row + 1];
        if (end < begin || static_cast<std::size_t>(end) > values.size()) {
            throw std::invalid_argument("MUMPS invalid CSR row offsets");
        }
        const auto column = static_cast<MUMPS_INT>(row + 1);
        std::size_t minimum = row;
        for (int i = begin; i < end; ++i) {
            const auto index = static_cast<std::size_t>(columns[i]);
            if (index < minimum || index >= n) {
                throw std::invalid_argument("MUMPS requires strictly increasing upper CSR columns");
            }
            requireFiniteSolveInput(values[i], "Non-finite MUMPS matrix entry");
            minimum = index + 1;
            state->rows[i] = static_cast<MUMPS_INT>(index + 1);
            state->columns[i] = column;
            // Complex symmetric transpose, without conjugation.
            if (!borrow) state->values[i] = {values[i].real(), values[i].imag()};
        }
    }
    mumps.irn = state->rows.get();
    mumps.jcn = state->columns.get();
    // ZMUMPS 5.9.2, section 5.4.2.1: centralized assembled A is input only.
    // The C interface has no const qualifier. Never dereference this view in C++.
    const auto before = borrow ? inputFingerprint(values) : 0;
    mumps.a = borrow
        ? reinterpret_cast<mumps_double_complex*>(const_cast<std::complex<double>*>(values.data()))
        : state->values.get();
    auto started = Clock::now();
    state->run(1);
    statistics_.symbolicAnalysisSec += elapsedSince(started);
    ++statistics_.symbolicAnalysisCount;
    started = Clock::now();
    state->run(2);
    statistics_.numericFactorizationSec += elapsedSince(started);
    ++statistics_.numericFactorizationCount;
    if (borrow) {
        // The 5.9.2 solve driver needs the original COO for postprocessing
        // (ICNTL(10/11), see section 5.21.3). WCAWE checks the original CSR
        // outside MUMPS. End the borrow before the caller can destroy it.
        if (!canBorrowInput(mumps) || inputFingerprint(values) != before) {
            throw std::runtime_error("MUMPS changed the input matrix or its solve policy");
        }
        mumps.a = nullptr;
        mumps.irn = nullptr;
        mumps.jcn = nullptr;
        state->rows.reset();
        state->columns.reset();
    }
    state_ = std::move(state);
#else
    (void)matrix;
    throw std::logic_error("MUMPS support unavailable");
#endif
}

SolveResult MumpsBackend::solve(
    const SparseMatrix& matrix, const std::vector<std::complex<double>>& rhs,
    const SolverConfig& config) {
#ifdef BPFEM_USE_MUMPS
    factorize(matrix, config);
    auto result = solveFactorized(rhs, config);
    checkResidual(matrix, rhs, config.tolerance, result);
    return result;
#else
    (void)matrix;
    (void)rhs;
    (void)config;
    throw std::logic_error("MUMPS support unavailable");
#endif
}

SolveResult MumpsBackend::solveFactorized(
    const std::vector<std::complex<double>>& rhs, const SolverConfig&) {
    SolveResult result;
    solveColumns(&rhs, 1, &result);
    return result;
}

std::vector<SolveResult> MumpsBackend::solveFactorizedBatch(
    const std::vector<std::vector<std::complex<double>>>& rhsList, const SolverConfig&) {
    std::vector<SolveResult> results(rhsList.size());
    solveColumns(rhsList.data(), rhsList.size(), results.data());
    return results;
}

void MumpsBackend::solveColumns(const std::vector<std::complex<double>>* rhsList,
                                std::size_t count, SolveResult* results) {
#ifdef BPFEM_USE_MUMPS
    if (!state_) {
        throw std::logic_error("MUMPS solve requires a successful factorization");
    }
    if (count == 0) return;
    auto& mumps = state_->handle;
    if (!mumps.a && !canBorrowInput(mumps)) {
        throw std::logic_error("MUMPS solve policy requires the original COO matrix");
    }
    const auto n = static_cast<std::size_t>(mumps.n);
    const auto nrhs = toMumpsInt(count);
    auto& values = state_->rhsValues;
    constexpr auto maxEntries = std::numeric_limits<std::ptrdiff_t>::max() / sizeof(mumps_double_complex);
    if (count > maxEntries / n) {
        throw std::overflow_error("MUMPS RHS batch is too large");
    }
    for (std::size_t k = 0; k < count; ++k) {
        if (rhsList[k].size() != n) {
            throw std::invalid_argument("MUMPS RHS size does not match the matrix");
        }
    }
    const auto required = n * count;
    if (state_->rhsCapacity < required) {
        // The previous solution is already owned by SolveResult. Allocate
        // exactly the requested batch and overwrite the entire active span.
        values.reset(new mumps_double_complex[required]);
        state_->rhsCapacity = required;
    }
    for (std::size_t k = 0; k < count; ++k) {
        for (std::size_t row = 0; row < n; ++row) {
            const auto& value = rhsList[k][row];
            requireFiniteSolveInput(value, "Non-finite MUMPS RHS");
            values[k * n + row] = {value.real(), value.imag()};
        }
    }
    mumps.nrhs = nrhs;
    mumps.lrhs = mumps.n;
    mumps.rhs = values.get();
    const auto started = Clock::now();
    try {
        state_->run(3);
    } catch (...) {
        mumps.rhs = nullptr;
        clearFactorization();
        throw;
    }
    mumps.rhs = nullptr;
    statistics_.factorizedRhsSolveSec += elapsedSince(started);
    ++statistics_.factorizedSolveCallCount;
    statistics_.factorizedRhsSolveCount += count;
    statistics_.batchRhsMax = std::max<std::uint64_t>(statistics_.batchRhsMax, count);
    for (std::size_t k = 0; k < count; ++k) {
        auto& result = results[k];
        result.iterations = 1;
        result.field.reserve(n);
        for (std::size_t i = 0; i < n; ++i) {
            const auto& value = values[k * n + i];
            result.field.emplace_back(value.r, value.i);
        }
    }
#else
    (void)rhsList;
    (void)count;
    (void)results;
    throw std::logic_error("MUMPS support unavailable");
#endif
}

}  // namespace fem::linalg
