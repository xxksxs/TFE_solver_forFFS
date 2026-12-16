#include "Checks.hpp"
#include "../../src/sweep/direct/PortBatch.hpp"

#include "bpfem/linalg/FactorizedSolveSession.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"
#include "bpfem/linalg/MklPardisoSolver.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace fastsweep_tests {

// 记录分解和 RHS 调用次数，用于验证 fast-sweep 的求解生命周期。
class CountingFactorizedSolver final
    : public fem::linalg::ISparseSolver,
      public fem::linalg::IFactorizedSparseSolver {
public:
    fem::SolveResult solve(const fem::SparseMatrix&,
                           const std::vector<Complex>& rhs,
                           const fem::linalg::SolverConfig&) override {
        ++legacySolveCount;
        return {rhs, 1, 0.0};
    }

    void factorize(const fem::SparseMatrix&,
                   const fem::linalg::SolverConfig&) override {
        factorized = true;
        ++factorizeCount;
    }

    fem::SolveResult solveFactorized(
        const std::vector<Complex>& rhs,
        const fem::linalg::SolverConfig&) override {
        if (!factorized) {
            throw std::runtime_error("solveFactorized called before factorize");
        }
        ++factorizedSolveCount;
        return {rhs, 1, 0.0};
    }

    // 模拟一次调用处理多个 RHS，并分别统计向量数与调用数。
    std::vector<fem::SolveResult> solveFactorizedBatch(
        const std::vector<std::vector<Complex>>& rhsList,
        const fem::linalg::SolverConfig&) override {
        if (!factorized) {
            throw std::runtime_error("solveFactorizedBatch called before factorize");
        }
        ++batchSolveCallCount;
        batchRhsMax = std::max(batchRhsMax, static_cast<int>(rhsList.size()));
        factorizedSolveCount += static_cast<int>(rhsList.size());
        std::vector<fem::SolveResult> results;
        results.reserve(rhsList.size());
        for (const auto& rhs : rhsList) {
            results.push_back({rhs, 1, 0.0});
        }
        return results;
    }

    void clearFactorization() override { factorized = false; }

    fem::linalg::FactorizationStatistics factorizationStatistics() const override {
        fem::linalg::FactorizationStatistics stats;
        stats.numericFactorizationCount = factorizeCount;
        stats.factorizedRhsSolveCount = factorizedSolveCount;
        stats.factorizedSolveCallCount = batchSolveCallCount;
        stats.batchRhsMax = batchRhsMax;
        return stats;
    }

    const char* name() const override { return "counting-factorized"; }
    bool supportsEquivalentBatch() const override { return equivalentBatch; }

    bool equivalentBatch = false;
    int factorizeCount = 0;
    int factorizedSolveCount = 0;
    int legacySolveCount = 0;
    int batchSolveCallCount = 0;
    int batchRhsMax = 0;
    bool factorized = false;
};

// 模拟不支持数值分解复用的迭代后端。
class CountingLegacySolver final : public fem::linalg::ISparseSolver {
public:
    fem::SolveResult solve(const fem::SparseMatrix&,
                           const std::vector<Complex>& rhs,
                           const fem::linalg::SolverConfig&) override {
        ++solveCount;
        return {rhs, 1, 0.0};
    }

    const char* name() const override { return "counting-legacy"; }

    int solveCount = 0;
};

void testCheckedMatrixProduct() {
    using namespace fem::linalg;
    fem::SparseMatrix matrix(1);
    matrix.add(0, 0, Complex(2.0, 0.0));
    CountingFactorizedSolver direct;
    FactorizedSolveSession session(direct, matrix);
    const auto checked = session.solveWithProduct(matrix, {Complex(1.0, 0.0)});
    require(checked.solution.status == fem::SolveStatus::ResidualTooLarge
            && checked.product == std::vector<Complex>{2.0}, "Expected the same A*x as the residual check");
    const auto zero = session.solveWithProduct(matrix, {Complex{}});
    require(zero.solution.status == fem::SolveStatus::Converged && zero.solution.residual == 0.0
            && zero.product == std::vector<Complex>{0.0}, "Zero RHS used stale A*x or changed normalization");
    bool rejected = false;
    try {
        fem::SparseMatrix other(1);
        (void)session.solveWithProduct(other, {Complex(1.0, 0.0)});
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected && direct.factorizedSolveCount == 2, "Session reused the product on another matrix");
    CountingLegacySolver unchecked;
    FactorizedSolveSession fallback(unchecked, matrix);
    require(fallback.solveWithProduct(matrix, {1.0}).product == checked.product,
            "Unchecked legacy solve lost its full-order product");
    struct CheckedSolver final : fem::linalg::ISparseSolver {
        const char* name() const override { return "checked"; }
        fem::SolveResult solve(const fem::SparseMatrix&, const std::vector<Complex>& rhs,
                               const SolverConfig&) override {
            return {rhs, 1, 0.0, 0.0, fem::SolveStatus::Converged};
        }
    } previous;
    FactorizedSolveSession previouslyChecked(previous, matrix);
    require(previouslyChecked.solveWithProduct(matrix, {1.0}).product.empty(),
            "A backend scalar residual cannot serve as an A*x vector");
}

// Verify the delivered columns as well as the call budget. The one-entry
// identity makes the existing counting backend an exact solver.
void testDirectColumnBlocks() {
    fem::SparseMatrix identity(1);
    identity.add(0, 0, 1.);
    for (bool equivalent : {false, true}) {
        CountingFactorizedSolver solver;
        solver.equivalentBatch = equivalent;
        fem::linalg::FactorizedSolveSession session(solver, identity);
        std::size_t columns = 0;
        fem::sweep::detail::solvePortColumns(session, 1, 9, true,
            [](std::size_t i) { return std::vector<Complex>{Complex(1. + i, -2.)}; },
            [&](std::size_t i, const fem::SolveResult& result) {
                require(i == columns++ && result.status == fem::SolveStatus::Converged &&
                        result.field.at(0) == Complex(1. + i, -2.), "Missing or reordered Direct RHS");
            });
        require(columns == 9 && solver.factorizedSolveCount == 9 &&
                solver.batchSolveCallCount == (equivalent ? 2 : 0) &&
                solver.batchRhsMax == (equivalent ? 4 : 0), "Direct ignored batch capability or tail");
    }
    require(fem::sweep::detail::directBatchWidth(2000000) == 1,
            "Direct requested several large fields despite the memory budget");
}

// 验证单点、多点和迭代回退路径的分解/回代次数。
void testFactorizedSolveSessionCounts() {
    testDirectColumnBlocks();
    fem::SparseMatrix matrix(1);
    matrix.add(0, 0, Complex(2.0, 0.0));
    const std::vector<Complex> rhs = {Complex(1.0, 0.0)};

    CountingFactorizedSolver wcaweSolver;
    {
        fem::linalg::FactorizedSolveSession session(wcaweSolver, matrix);
        for (int order = 0; order < 12; ++order) {
            (void)session.solve(rhs);
        }
    }
    require(wcaweSolver.factorizeCount == 1, "WCAWE must factorize once");
    require(wcaweSolver.factorizedSolveCount == 12, "WCAWE must backsolve 12 RHS vectors");
    require(wcaweSolver.legacySolveCount == 0, "WCAWE unexpectedly used legacy solve");

    CountingFactorizedSolver batchSolver;
    {
        fem::linalg::FactorizedSolveSession session(batchSolver, matrix);
        const auto results = session.solveBatch({rhs, rhs});
        require(results.size() == 2, "Batch session result count mismatch");
    }
    require(batchSolver.factorizeCount == 1, "Batch session must factorize once");
    require(batchSolver.factorizedSolveCount == 2, "Batch RHS vector count mismatch");
    require(batchSolver.batchSolveCallCount == 1, "Batch solve call count mismatch");
    require(batchSolver.batchRhsMax == 2, "Batch maximum RHS count mismatch");

    CountingFactorizedSolver mgaweSolver;
    for (int point = 0; point < 3; ++point) {
        fem::linalg::FactorizedSolveSession session(mgaweSolver, matrix);
        for (int order = 0; order < 4; ++order) {
            (void)session.solve(rhs);
        }
    }
    require(mgaweSolver.factorizeCount == 3, "MGAWE must factorize once per expansion point");
    require(mgaweSolver.factorizedSolveCount == 12, "MGAWE must backsolve 12 RHS vectors");

    CountingLegacySolver iterativeSolver;
    fem::linalg::FactorizedSolveSession fallback(iterativeSolver, matrix);
    require(!fallback.reusesFactorization(), "Legacy solver incorrectly reports factor reuse");
    for (int order = 0; order < 4; ++order) {
        (void)fallback.solve(rhs);
    }
    require(iterativeSolver.solveCount == 4, "Legacy solver fallback count mismatch");
}

#ifdef BPFEM_USE_MKL
// 验证真实 PARDISO 的 phase=22/33 解、残差和模式复用状态。
void testPardisoFactorizedLifecycle() {
    fem::SparseMatrix matrix(2);
    matrix.add(0, 0, Complex(4.0, 0.0));
    matrix.add(0, 1, Complex(1.0, 0.0));
    matrix.add(1, 0, Complex(1.0, 0.0));
    matrix.add(1, 1, Complex(3.0, 0.0));

    fem::MklPardisoSolver solver;
    solver.factorize(matrix);
    const auto first = solver.solveFactorized({Complex(1.0, 0.0), Complex(2.0, 0.0)});
    const auto second = solver.solveFactorized({Complex(2.0, 0.0), Complex(1.0, 0.0)});
    const auto batch = solver.solveFactorizedBatch({
        {Complex(1.0, 0.0), Complex(2.0, 0.0)},
        {Complex(2.0, 0.0), Complex(1.0, 0.0)}
    });
    require(batch.size() == 2, "PARDISO batch result count mismatch");
    requireNear(batch[0].field[0], first.field[0], 1.0e-12,
                "PARDISO batch first solution mismatch");
    requireNear(batch[1].field[1], second.field[1], 1.0e-12,
                "PARDISO batch second solution mismatch");
    const auto firstAx = matrix.multiply(first.field);
    const auto secondAx = matrix.multiply(second.field);
    const double firstResidual = std::hypot(
        std::abs(firstAx[0] - Complex(1.0, 0.0)),
        std::abs(firstAx[1] - Complex(2.0, 0.0))) / std::sqrt(5.0);
    const double secondResidual = std::hypot(
        std::abs(secondAx[0] - Complex(2.0, 0.0)),
        std::abs(secondAx[1] - Complex(1.0, 0.0))) / std::sqrt(5.0);
    require(firstResidual < 1.0e-12, "PARDISO first factorized residual too large");
    require(secondResidual < 1.0e-12, "PARDISO second factorized residual too large");

    auto stats = solver.factorizationStatistics();
    require(stats.symbolicAnalysisCount == 1, "PARDISO symbolic analysis count mismatch");
    require(stats.numericFactorizationCount == 1, "PARDISO numeric factorization count mismatch");
    require(stats.factorizedRhsSolveCount == 4, "PARDISO RHS solve count mismatch");
    require(stats.factorizedSolveCallCount == 3, "PARDISO solve call count mismatch");
    require(stats.batchRhsMax == 2, "PARDISO batch maximum mismatch");

    fem::SparseMatrix samePattern(2);
    samePattern.add(0, 0, Complex(5.0, 0.0));
    samePattern.add(0, 1, Complex(1.0, 0.0));
    samePattern.add(1, 0, Complex(1.0, 0.0));
    samePattern.add(1, 1, Complex(4.0, 0.0));
    solver.factorize(samePattern);
    stats = solver.factorizationStatistics();
    require(stats.symbolicAnalysisCount == 1, "Same pattern repeated symbolic analysis");
    require(stats.numericFactorizationCount == 2, "Same pattern refactorization count mismatch");

    fem::SparseMatrix changedPattern(2);
    changedPattern.add(0, 0, Complex(2.0, 0.0));
    changedPattern.add(1, 1, Complex(3.0, 0.0));
    solver.factorize(changedPattern);
    stats = solver.factorizationStatistics();
    require(stats.symbolicAnalysisCount == 2, "Changed pattern did not trigger analysis");

    solver.clearFactorization();
    bool threw = false;
    try {
        (void)solver.solveFactorized({Complex(1.0, 0.0), Complex(1.0, 0.0)});
    } catch (const std::runtime_error&) {
        threw = true;
    }
    require(threw, "PARDISO solveFactorized must reject missing factors");
}
#endif

}  // namespace fastsweep_tests
