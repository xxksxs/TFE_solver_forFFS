#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#include <atomic>
#include <complex>
#include <vector>

namespace fem::linalg {

// maxIterations bounds the iterative methods. The original-system
// residual tolerance also governs acceptance of direct solves.
struct SolverConfig {
    int maxIterations = 400;
    double tolerance = 1.0e-7;
};

// Abstract sparse complex linear solver: A * x = b.
//
// Concrete backends:
//   - PardisoBackend  (MKL PARDISO direct solve, available iff BPFEM_USE_MKL)
//   - MumpsBackend    (ZMUMPS direct solve, available iff BPFEM_USE_MUMPS)
//   - BiCGStabBackend (BiCGSTAB iterative fallback, always available)
//   - GmresBackend    (restarted GMRES, always available)
//
// Construct a backend through fem::factory::makeSparseSolver(opts) so that the
// caller does not need to know which backend the build supports.
class ISparseSolver {
public:
    ISparseSolver() = default;
    // Session ownership belongs to the instance and does not transfer with a backend copy.
    ISparseSolver(const ISparseSolver&) noexcept {}
    ISparseSolver& operator=(const ISparseSolver&) noexcept { return *this; }
    virtual ~ISparseSolver() = default;

    // Solve A x = b. Implementations may keep internal symbolic factorization
    // state across calls when patternReuseEnabled() is true.
    virtual SolveResult solve(const SparseMatrix& A,
                              const std::vector<std::complex<double>>& b,
                              const SolverConfig& cfg = {}) = 0;

    // Scope optional numerical preparation to a single immutable matrix.
    virtual void beginMatrix(const SparseMatrix&) {}
    virtual void endMatrix() noexcept {}

    // When the caller knows the sparsity pattern stays constant across solves
    // (typical for frequency sweeps with a fixed mesh + DOF map), enabling
    // this lets direct backends reuse the symbolic factorization. Iterative
    // backends ignore the flag. Default is true: matches the existing
    // sweep-loop behavior.
    virtual void rememberPatternForReuse(bool /*enable*/) {}

    // Human-readable backend name for logging.
    virtual const char* name() const = 0;

private:
    friend class FactorizedSolveSession;
    std::atomic_flag fixedMatrixSessionActive_ = ATOMIC_FLAG_INIT;
};

}  // namespace fem::linalg

