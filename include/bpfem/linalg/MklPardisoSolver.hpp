#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#ifdef BPFEM_USE_MKL
#include <mkl.h>
#endif

#include <array>
#include <complex>
#include <vector>

namespace fem {

class MklPardisoSolver {
public:
    explicit MklPardisoSolver(bool outOfCore = false);
    ~MklPardisoSolver();

    MklPardisoSolver(const MklPardisoSolver&) = delete;
    MklPardisoSolver& operator=(const MklPardisoSolver&) = delete;

    SolveResult solve(const SparseMatrix& matrix, const std::vector<std::complex<double>>& rhs,
                      double tolerance = 1e-7);
    void factorize(const SparseMatrix& matrix);
    SolveResult solveFactorized(const std::vector<std::complex<double>>& rhs);
    std::vector<SolveResult> solveFactorizedBatch(
        const std::vector<std::vector<std::complex<double>>>& rhsList,
        bool preserveRefinement = false);
    bool supportsCheckedBatch() const;
    void clearFactorization();
    linalg::FactorizationStatistics factorizationStatistics() const { return statistics_; }

private:
    void solveColumns(const std::vector<std::complex<double>>* rhs, std::size_t count,
                      SolveResult* results, bool preserveRefinement);
    bool outOfCore_;
#ifdef BPFEM_USE_MKL
    void initializeParameters();
    bool hasSamePattern(MKL_INT n, const std::vector<int>& rowOffsets, const std::vector<int>& columnIndices) const;
    void analyzePattern(MKL_INT n, const std::vector<int>& rowOffsets, const std::vector<int>& columnIndices);
    void release();

    std::array<void*, 64> pt_{};
    std::array<MKL_INT, 64> iparm_{};
    std::vector<MKL_INT> ia_;
    std::vector<MKL_INT> ja_;
    std::vector<std::complex<double>> factorValues_;
    std::vector<std::complex<double>> rhsValues_;
    std::vector<std::complex<double>> solutionValues_;
    MKL_INT n_ = 0;
    bool analyzed_ = false;
    bool factorized_ = false;
#endif
    linalg::FactorizationStatistics statistics_;
};

}  // namespace fem
