#include "bpfem/factory/SparseSolverFactory.hpp"
#include "bpfem/core/RunProfile.hpp"
#include "bpfem/linalg/SolveResidual.hpp"
#include "bpfem/linalg/BiCGStabBackend.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"
#include "bpfem/linalg/GmresBackend.hpp"
#include "bpfem/linalg/IterativeOperator.hpp"
#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/linalg/PardisoBackend.hpp"
#include "bpfem/linalg/PreconIlu0.hpp"
#include "bpfem/linalg/PreconJacobi.hpp"
#include "bpfem/linalg/PreconSchwarz.hpp"
#include "bpfem/linalg/detail/CsrIndex.hpp"
#ifdef BPFEM_USE_MUMPS
#include "MumpsWorkspace.hpp"
#endif

#include <cmath>
#include <future>
#include <iostream>
#include <limits>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

using namespace fem;
using namespace fem::linalg;

namespace {

using Vector = std::vector<std::complex<double>>;

static_assert(!std::is_copy_constructible_v<GmresBackend> && std::is_move_constructible_v<GmresBackend>);
static_assert(!std::is_copy_constructible_v<BiCGStabBackend> && std::is_move_constructible_v<BiCGStabBackend>);

static_assert(!std::is_constructible_v<FactorizedSolveSession, ISparseSolver&, SparseMatrix&&>);
static_assert(std::is_constructible_v<FactorizedSolveSession, ISparseSolver&, const SparseMatrix&>);
static_assert(std::is_constructible_v<IterativeOperator, const SparseMatrix&, bool>);
static_assert(!std::is_constructible_v<IterativeOperator, SparseMatrix&&, bool>);
static_assert(!std::is_constructible_v<IterativeOperator, const SparseMatrix&&, bool>);

class CountingIdentity final : public IPreconditioner {
public:
    void setup(const SparseMatrix&) override {
        if (failSetup) {
            throw std::runtime_error("Injected setup failure");
        }
        ++preparations;
    }
    void apply(const Vector& x, Vector& y) const override {
        y = x;
        if (wrongDimension) y.pop_back();
        if (nonFiniteOutput) {
            y.front() = std::numeric_limits<double>::quiet_NaN();
        }
    }
    void clear() noexcept override { ++clears; }
    const char* name() const override { return "counting identity"; }
    int preparations = 0;
    int clears = 0;
    bool failSetup = false;
    bool nonFiniteOutput = false;
    bool wrongDimension = false;
};

void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

template<class Exception, class Operation>
void requireRejected(Operation operation, const char* message) {
    try {
        operation();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error(message);
}

class InexactIdentity final : public ISparseSolver, public IFactorizedSparseSolver {
public:
    bool optedIn = true;
    std::vector<double> scales;
    std::size_t calls = 0;
    int factors = 0;
    const char* name() const override { return "inexact identity"; }
    void factorize(const SparseMatrix&, const SolverConfig&) override { ++factors; }
    void clearFactorization() override {}
    FactorizationStatistics factorizationStatistics() const override { return {}; }
    bool supportsResidualCorrection() const override { return optedIn; }
    bool supportsEquivalentBatch() const override { return true; }
    SolveResult solve(const SparseMatrix&, const Vector&, const SolverConfig&) override {
        throw std::logic_error("Unexpected unprepared solve");
    }
    SolveResult solveFactorized(const Vector& rhs, const SolverConfig&) override {
        const auto scale = scales.at(calls++);
        auto x = rhs;
        for (auto& v : x) v *= scale;
        return {std::move(x), 1};
    }
};

void checkSelectiveRefinement() {
    SparseMatrix matrix(2);
    matrix.add(0, 0, 1.);
    matrix.add(1, 1, 1.);
    InexactIdentity backend;
    FactorizedSolveSession session(backend, matrix, {1, 1.e-10});
    const Vector first{{1., -2.}, 3.}, second{0., {2., -1.}};
    backend.scales = {1., .5, .5, 1.};
    RunProfile profile;
    {
        const ProfileScope scope(profile);
        auto batch = session.solveBatchWithProducts(matrix, {first, second});
        require(session.refineResidual(first, batch[0]) == 0 && backend.calls == 2 &&
                profile.sparseMultiply.calls == 2, "A good solution was refined or multiplied twice");
        require(session.refineResidual(second, batch[1]) == 2 && backend.calls == 4 &&
                profile.sparseMultiply.calls == 4 && backend.factors == 1,
                "Only the inaccurate RHS should reuse the original factors for correction");
        require(batch[1].solution.status == SolveStatus::Converged &&
                batch[1].solution.field == second && batch[1].product == second &&
                batch[1].solution.residual == 0., "Corrected field or A*x was stale");
    }
    auto run = [&](std::vector<double> scales, int steps, SolveStatus status) {
        backend.calls = 0;
        backend.scales = std::move(scales);
        auto checked = session.solveWithProduct(matrix, first);
        require(session.refineResidual(first, checked) == steps && checked.solution.status == status &&
                backend.calls == backend.scales.size(), "Bad refinement stop or residual status");
    };
    run({.25, 1.}, 1, SolveStatus::Converged);
    run({.5, .5, .5}, 2, SolveStatus::ResidualTooLarge);
    run({std::numeric_limits<double>::infinity()}, 0, SolveStatus::NonFinite);
    run({.5, std::numeric_limits<double>::quiet_NaN()}, 1, SolveStatus::NonFinite);
    backend.optedIn = false;
    run({.5}, 0, SolveStatus::ResidualTooLarge);
}

void checkRunProfileIsolation() {
    SparseMatrix matrix(1);
    matrix.add(0, 0, 2.);
    RunProfile outer, inner;
    {
        const ProfileScope scope(outer);
        Vector x{1.};
        matrix.multiply(x, x);
        require(outer.sparseMultiply.calls == 1, "Aliased multiply must record exactly one SpMV");
        requireRejected<std::runtime_error>([&] {
            const ProfileScope nested(inner);
            SolveResult result;
            result.field = {1.};
            checkResidual(matrix, x, 1.e-10, result);
            throw std::runtime_error("Exit nested profile");
        }, "Missing nested exit");
        matrix.multiply(x);
        require(inner.linearResidual.calls == 1 && inner.sparseMultiply.calls == 1
                && inner.linearResidual.seconds >= inner.sparseMultiply.seconds,
                "Linear residual must include its unique SpMV");
        require(outer.sparseMultiply.calls == 2 && outer.linearResidual.calls == 0,
                "Nested run counters leaked into the caller or scope was not restored");
    }
    matrix.multiply({1.});
    require(outer.sparseMultiply.calls == 2, "Run profile remained bound after scope exit");
}

void checkFixedPattern() {
    const auto pattern = SparseMatrix::createPattern(4, {{2, 0, 2}, {1, 1}, {}, {3}});
    SparseMatrix matrix(pattern), next(pattern);
    require(matrix.rowOffsets() == std::vector<int>{0, 2, 3, 3, 4} &&
            matrix.columnIndices() == std::vector<int>{0, 2, 1, 3},
            "Fixed CSR must sort and coalesce entries, retaining empty rows");
    matrix.add(2, 0, {3., 2.});
    matrix.add(0, 2, {1., -1.});
    matrix.add(1, 1, {2., 3.});
    Vector rhs(4, 2.);
    matrix.imposeZeroDirichlet({1}, rhs);
    require(rhs == Vector{2., 0., 2., 2.} &&
            matrix.multiply({1., 3., 2., 4.}) == Vector{{8., 2.}, 3., {4., 1.}, 0.},
            "Fixed CSR lost complex symmetry or the constrained diagonal");
    require(&matrix.columnIndices() == &next.columnIndices() && next.values() == Vector(4),
            "Fixed matrices must share indices and own independent values");
    requireRejected<std::runtime_error>([&] { matrix.add(0, 1, 1.); }, "Missing fixed entry accepted");
    requireRejected<std::runtime_error>([&] { matrix.add(2, 2, 1.); }, "Empty row accepted an entry");
    requireRejected<std::runtime_error>([&] { matrix.imposeZeroDirichlet({2}, rhs); },
                                        "Missing fixed diagonal accepted");
    requireRejected<std::out_of_range>([&] { matrix.add(-1, 1, 1.); }, "Negative index accepted");
    requireRejected<std::runtime_error>([] { SparseMatrix::createPattern(2, {{0}, {0}}); },
                                        "Lower triangle accepted in fixed pattern");
}

void checkFixedSlots() {
    const auto pattern = SparseMatrix::createPattern(3, {{0, 2}, {1}, {2}});
    SparseMatrix matrix(pattern);
    require(pattern->slot(2, 0) == 1 && pattern->slot(2, 2) == 3,
            "Fixed CSR lookup did not use the canonical upper triangle");
    matrix.addAt(pattern->slot(2, 0), {2., 3.});
    matrix.addAt(1, {1., -1.});
    matrix.addAt(3, {7., 0.});
    require(matrix.multiply({1., 2., 3.}) == Vector{{9., 6.}, 0., {24., 2.}},
            "Fixed CSR slot failed to accumulate the complex upper triangle");
    requireRejected<std::out_of_range>([&] { matrix.addAt(4, 1.); }, "Out-of-range CSR slot accepted");
    SparseMatrix dynamic(1);
    dynamic.add(0, 0, 1.);
    dynamic.compress();
    requireRejected<std::logic_error>([&] { dynamic.addAt(0, 1.); }, "Unstable dynamic slot accepted");
}

void checkReusableProduct(const SparseMatrix& matrix) {
    Vector x{1., {0., 1.}, 2.};
    Vector out(8, -1.);
    const auto* storage = out.data();
    const Vector expectedProduct{{4., 1.}, {3., 6.}, {6., 0.}};
    matrix.multiply(x, out);
    require(out.data() == storage && out == expectedProduct, "SpMV discarded reusable storage or computed wrong values");
    matrix.multiply(Vector(3), out);
    require(out == Vector(3), "Repeated SpMV retained an earlier product");
    matrix.multiply(x, x);
    require(x == expectedProduct, "In-place SpMV corrupted the input");
    requireRejected<std::runtime_error>([&] { matrix.multiply(Vector(2), out); }, "Short SpMV input accepted");
}

void checkMixedUpperRows() {
    SparseMatrix fixed(SparseMatrix::createPattern(7, {{1, 3, 4}, {}, {2, 4}, {3, 5}, {5}, {}, {}}));
    SparseMatrix dynamic(7);
    const Vector x{{1., 1.}, 2., {0., 1.}, {1., -1.}, -2., {3., 1.}, 5.};
    const Vector expectedY{{6., -6.}, {5., -1.}, {-6., -2.}, {-3., 5.}, {5., -4.}, {-1., 9.}, 0.};
    for (auto* a : {&fixed, &dynamic}) {
        a->add(1, 0, {2., -3.});
        a->add(0, 3, {1., 1.});
        a->add(0, 4, 0.);
        a->add(2, 2, {0., -2.});
        a->add(2, 4, {4., 1.});
        a->add(3, 3, 2.);
        a->add(3, 5, {-1., 2.});
        a->add(4, 5, {1., -3.});
        Vector out(10, 9.);
        a->multiply(x, out);
        require(out == expectedY, "Missing diagonal, empty row, or symmetric scatter changed complex SpMV");
        auto alias = x;
        a->multiply(alias, alias);
        require(alias == expectedY, "In-place mixed-row SpMV corrupted a later input");
        auto nonfinite = x;
        nonfinite[4] = std::numeric_limits<double>::quiet_NaN();
        require(std::isnan(a->multiply(nonfinite)[0].real()) == (a == &fixed),
                "Fixed explicit zero or compressed dynamic zero changed semantics");
        a->add(4, 0, 1.);
        auto updated = expectedY;
        updated[0] += x[4];
        updated[4] += x[0];
        require(a->multiply(x) == updated, "SpMV retained stale values after reassembly");
    }
    SparseMatrix cancellation(4);
    cancellation.add(0, 2, 1.e16);
    cancellation.add(2, 2, -1.e16);
    cancellation.add(2, 3, 1.);
    require(cancellation.multiply(Vector(4, 1.))[2] == 1., "SpMV reassociated lower, diagonal and upper terms");
}

void checkProducts() {
    checkMixedUpperRows();
    SparseMatrix fixed(SparseMatrix::createPattern(3, {{0, 1}, {1}, {2}})), dynamic(3);
    for (auto* matrix : {&fixed, &dynamic}) {
        matrix->add(0, 0, 6.);
        matrix->add(1, 0, {1., 2.});
        matrix->add(1, 1, {4., -2.});
        matrix->add(2, 2, 3.);
        checkReusableProduct(*matrix);
    }
}

SparseMatrix testMatrix() {
    SparseMatrix matrix(4);
    matrix.add(0, 0, {5.0, 1.0});
    matrix.add(0, 1, {1.0, 2.0});
    matrix.add(1, 1, {-4.0, 0.3});
    matrix.add(1, 2, {0.7, -0.8});
    matrix.add(2, 2, {6.0, 0.4});
    matrix.add(2, 3, {-0.4, 0.6});
    matrix.add(3, 3, {-5.0, -0.5});
    return matrix;
}

const Vector expected{{1.0, 1.0}, {2.0, -1.0}, {-0.7, 0.0}, {0.2, 0.8}};
const Vector otherExpected{{-0.8, 0.0}, {0.2, 0.8}, {0.0, -1.0}, {0.4, -0.5}};
const SolverConfig strict{80, 1e-11};

void check(const SolveResult& result, const Vector& solution) {
    require(result.status == SolveStatus::Converged, "Solve did not converge");
    require(result.residual <= strict.tolerance, "Original-matrix residual is too large");
    require(result.field.size() == solution.size(), "Incorrect solution size");
    for (std::size_t i = 0; i < solution.size(); ++i) {
        require(std::abs(result.field[i] - solution[i]) < 1e-9, "Wrong complex solution");
    }
}

void checkSessionIsolation(ISparseSolver& solver, const SparseMatrix& matrix) {
    auto next = matrix;
    next.add(0, 0, {0.5, 0.9});
    {
        FactorizedSolveSession first(solver, matrix, strict);
        check(first.solve(matrix.multiply(expected)), expected);
        bool rejected = false;
        try {
            FactorizedSolveSession overlapping(solver, next, strict);
        } catch (const std::logic_error&) {
            rejected = true;
        }
        require(rejected, "A second session can replace the active matrix");
        check(first.solve(matrix.multiply(otherExpected)), otherExpected);
    }
    FactorizedSolveSession second(solver, next, strict);
    check(second.solve(next.multiply(expected)), expected);
}

template<class Backend>
void checkFailedReplacement(Backend& solver, const SparseMatrix& matrix) {
    const auto rhs = matrix.multiply(expected);
    Vector invalid = rhs;
    invalid.back().imag(std::numeric_limits<double>::infinity());
    solver.factorize(matrix);
    const auto calls = solver.factorizationStatistics().factorizedSolveCallCount;
    requireRejected<std::invalid_argument>([&] { solver.solveFactorizedBatch({rhs, invalid}); },
                                           "Forwarded a non-finite RHS to a direct backend");
    require(calls == solver.factorizationStatistics().factorizedSolveCallCount,
            "Part of the rejected RHS batch was solved");
    auto bad = matrix;
    bad.add(1, 1, {std::numeric_limits<double>::quiet_NaN(), 0.});
    const auto verify = [&](const SparseMatrix& rejected) {
        const auto before = solver.factorizationStatistics();
        requireRejected<std::invalid_argument>([&] { solver.factorize(rejected); },
                                               "Direct backend accepted invalid matrix data");
        requireRejected<std::conditional_t<std::is_same_v<Backend, MumpsBackend>, std::logic_error, std::runtime_error>>(
            [&] { solver.solveFactorized(rhs); },
            "A failed replacement kept the previous factor usable");
        const auto after = solver.factorizationStatistics();
        require(before.symbolicAnalysisCount == after.symbolicAnalysisCount &&
                before.numericFactorizationCount == after.numericFactorizationCount,
                "Analysis or factorization ran on invalid input");
        check(solver.solve(matrix, rhs, strict), expected);
    };
    verify(bad);
    verify(SparseMatrix(0));
    verify(SparseMatrix(matrix.size()));
}

template<class Backend>
void checkBatchProducts(Backend& solver, const SparseMatrix& matrix) {
    const auto before = solver.factorizationStatistics();
    FactorizedSolveSession session(solver, matrix, strict);
    const auto first = matrix.multiply(expected);
    const auto second = matrix.multiply(otherExpected);
    auto small = first;
    for (auto& entry : small) entry *= 1e-52;
    auto other = matrix;
    requireRejected<std::invalid_argument>([&] { session.solveBatchWithProducts(other, {first, second}); },
                                            "Products requested for a different matrix");
    requireRejected<std::invalid_argument>([&] { session.solveBatchWithProducts(matrix, {first, Vector(1), second}); },
                                            "A malformed tail was partially solved");
    require(session.solveBatchWithProducts(matrix, {}).empty(), "Empty product batch generated results");
    RunProfile profile;
    const ProfileScope scope(profile);
    auto columns = session.solveBatchWithProducts(matrix, {second, Vector(4), first, small});
    require(columns.size() == 4 && profile.sparseMultiply.calls == 4 && profile.linearResidual.calls == 4,
            "Batch products need one residual and one matrix application per column");
    for (const auto& column : columns) {
        require(column.product == matrix.multiply(column.solution.field), "Batch returned a stale product");
    }
    check(columns[0].solution, otherExpected);
    check(columns[1].solution, Vector(4));
    check(columns[2].solution, expected);
    for (auto& entry : columns[3].solution.field) entry /= 1e-52;
    check(columns[3].solution, expected);
    const auto after = solver.factorizationStatistics();
    require(after.factorizedRhsSolveCount == before.factorizedRhsSolveCount + 4 &&
            after.factorizedSolveCallCount == before.factorizedSolveCallCount +
                (session.supportsCheckedBatch() ? 1 : 4), "Batch reused a wrong solve policy");
}

#ifdef BPFEM_USE_MKL
void checkPardisoStorage() {
    constexpr int n = 16;
    SparseMatrix matrix(n);
    Vector field(n);
    for (int i = 0; i < n; ++i) {
        matrix.add(i, i, {4. + i, -.25});
        if (i) matrix.add(i - 1, i, {.5, .75});
        field[i] = {.25 * i, .5 - i};
    }
    PardisoBackend backend;
    const auto original = matrix.values();
    const Vector rhs = matrix.multiply(field);
    {
        auto temporary = matrix;
        backend.factorize(temporary);
        require(temporary.values() == original, "PARDISO modified the input matrix");
        temporary.add(0, 0, 100.);
    }
    auto first = backend.solveFactorized(rhs);
    const std::vector<Vector> block{rhs, Vector(n), rhs, Vector(n)};
    auto batch = backend.solveFactorizedBatch(block);
    require(block == std::vector<Vector>{rhs, Vector(n), rhs, Vector(n)} && rhs == matrix.multiply(field),
            "PARDISO modified input right hand sides");
    for (int i = 0; i < 2; ++i) {
        auto single = backend.solveFactorized(rhs);
        checkResidual(matrix, rhs, strict.tolerance, single);
        check(single, field);
    }
    auto next = matrix;
    next.add(0, 0, {-2., .5});
    backend.factorize(next);
    const auto nextRhs = next.multiply(field);
    auto second = backend.solveFactorized(nextRhs);
    backend.clearFactorization();
    checkResidual(next, nextRhs, strict.tolerance, second);
    check(second, field);
    checkResidual(matrix, rhs, strict.tolerance, first);
    check(first, field);
    for (std::size_t i = 0; i < block.size(); ++i) {
        checkResidual(matrix, block[i], strict.tolerance, batch.at(i));
        check(batch.at(i), i % 2 ? Vector(n) : field);
    }
    const auto stats = backend.factorizationStatistics();
    require(stats.symbolicAnalysisCount == 1 && stats.numericFactorizationCount == 2 &&
            stats.factorizedRhsSolveCount == 8 && stats.factorizedSolveCallCount == 5 &&
            stats.batchRhsMax == 4, "PARDISO lost analysis reuse or counted storage operations");
}

void checkTinyPardisoThreads() {
    // Repeated factorization/release of tiny dense complex systems exposed
    // a heap failure even without a solve on threaded oneMKL 2025.3.
    const int saved = mkl_set_num_threads_local(2);
    const int budget = mkl_domain_get_max_threads(MKL_DOMAIN_PARDISO);
    for (int n : {1, 2, 4, 8, 9}) {
        SparseMatrix matrix(n);
        for (int i = 0; i < n; ++i) {
            matrix.add(i, i, i % 2 ? std::complex<double>(-4., .3) : std::complex<double>(5., 1.));
            for (int j = i + 1; j < n; ++j) matrix.add(i, j, {1., 2.});
        }
        PardisoBackend backend;
        for (int repeat = 0; repeat < 8; ++repeat) {
            backend.factorize(matrix);
            require(mkl_domain_get_max_threads(MKL_DOMAIN_PARDISO) == budget, "PARDISO changed caller's thread budget");
            if (repeat == 0) {
                if (n <= 8) require(!backend.supportsCheckedBatch(), "Tiny system accepted refined batches");
#if defined(_WIN64) && defined(MKL_ILP64)
                MKLVersion version{};
                mkl_get_version(&version);
                if (n == 9 && budget == 2 && version.MajorVersion == 2025 &&
                    version.MinorVersion == 0 && version.UpdateVersion == 3) {
                    require(backend.supportsCheckedBatch(), "Larger system retained tiny-system restrictions");
                }
#endif
                const Vector ones(n, 1.);
                const auto solved = backend.solveFactorized(matrix.multiply(ones));
                for (const auto& x : solved.field) require(std::abs(x - 1.) < 1.e-10, "Tiny solve changed solution");
            }
            backend.clearFactorization();
            require(mkl_domain_get_max_threads(MKL_DOMAIN_PARDISO) == budget, "Release leaked local thread policy");
        }
    }
    mkl_set_num_threads_local(saved);
}

void checkPardisoRefinement() {
    // Suppressing refinement on this scaled 2x2 block causes a large original-system
    // residual on oneMKL 2025.3. Pad it with independent diagonal unknowns.
    SparseMatrix matrix(16);
    matrix.add(0, 0, 1.0000000000000001e-20);
    matrix.add(0, 1, 3.e-11);
    for (int i = 1; i < 16; ++i) matrix.add(i, i, -1.);
    PardisoBackend backend;
    require(!backend.supportsCheckedBatch(), "Unprepared PARDISO advertised batch products");
    {
        FactorizedSolveSession session(backend, matrix, strict);
        require(!session.supportsEquivalentBatch(), "Direct batch behavior changed");
        Vector first(16), second(16);
        first[0] = second[1] = 1.;
        const auto reference = session.solve(first);
        const auto columns = session.solveBatchWithProducts(matrix, {first, second});
        require(columns.size() == 2 && columns[0].solution.status == reference.status &&
                columns[0].solution.residual <= std::max(reference.residual, strict.tolerance),
                "Checked PARDISO batch lost iterative refinement");
        require(session.solve(first).status == reference.status, "Batch changed subsequent single RHS policy");
    }
    backend.clearFactorization();
    require(!backend.supportsCheckedBatch(), "Cleared PARDISO advertised batch products");
    SparseMatrix tiny(2);
    tiny.add(0, 0, 1.);
    tiny.add(1, 1, 1.);
    FactorizedSolveSession session(backend, tiny, strict);
    require(!session.supportsCheckedBatch(), "Tiny PARDISO system accepted checked batches");
    const auto before = backend.factorizationStatistics();
    const auto fallback = session.solveBatchWithProducts(tiny, {{1., 0.}, {0., 1.}});
    check(fallback.at(0).solution, {1., 0.});
    check(fallback.at(1).solution, {0., 1.});
    require(backend.factorizationStatistics().factorizedSolveCallCount == before.factorizedSolveCallCount + 2,
            "Tiny PARDISO system combined separate solves");
}
#endif

template<class Backend>
void checkPreparedBatch(Backend& solver, const SparseMatrix& matrix, bool equivalent) {
    using SizeError = std::conditional_t<std::is_same_v<Backend, MumpsBackend>, std::invalid_argument, std::runtime_error>;
    using StateError = std::conditional_t<std::is_same_v<Backend, MumpsBackend>, std::logic_error, std::runtime_error>;
    const auto before = solver.factorizationStatistics();
    const auto first = matrix.multiply(expected);
    const auto second = matrix.multiply(otherExpected);
    {
        FactorizedSolveSession session(solver, matrix, strict);
        require(session.supportsEquivalentBatch() == equivalent, "Unexpected direct batch refinement policy");
        require(session.solveBatch({}).empty(), "Empty batch produced output");
        check(session.solve(first), expected);
        const auto columns = session.solveBatch({second, first, Vector(matrix.size())});
        check(columns.at(0), otherExpected);
        check(columns.at(1), expected);
        check(columns.at(2), Vector(matrix.size()));
        requireRejected<SizeError>([&] { session.solveBatch({second, Vector(1)}); },
                                   "Malformed batch was accepted");
        check(session.solve(second), otherExpected);
        check(session.solveBatch({first}).at(0), expected);
        check(columns.at(0), otherExpected);
    }
    const auto after = solver.factorizationStatistics();
    require(after.numericFactorizationCount == before.numericFactorizationCount + 1 &&
            after.factorizedRhsSolveCount == before.factorizedRhsSolveCount + 6 &&
            after.factorizedSolveCallCount == before.factorizedSolveCallCount + 4 &&
            after.batchRhsMax == 3, "Mixed single/batch counters include rejected RHS or extra calls");
    solver.clearFactorization();
    require(!solver.supportsEquivalentBatch(), "Unprepared solver advertises a usable batch");
    requireRejected<StateError>([&] { solver.solveFactorized(first); },
                                "Cleared factorization reused a stale solution");
}

void checkConcurrentSessionIsolation(ISparseSolver& solver, const SparseMatrix& matrix) {
    auto next = matrix;
    next.add(0, 0, {0.5, 0.9});
    const auto rhs = matrix.multiply(expected);
    const auto nextRhs = next.multiply(otherExpected);
    std::promise<void> start;
    std::promise<void> localAttempted;
    auto startSignal = start.get_future();
    auto localAttemptedSignal = localAttempted.get_future();
    auto open = [&](const SparseMatrix& coefficients) {
        try {
            return std::make_unique<FactorizedSolveSession>(solver, coefficients, strict);
        } catch (const std::logic_error&) {
            return std::unique_ptr<FactorizedSolveSession>{};
        }
    };
    auto worker = std::async(std::launch::async, [&] {
        startSignal.wait();
        auto session = open(next);
        localAttemptedSignal.wait();
        if (session) {
            check(session->solve(nextRhs), otherExpected);
        }
        return static_cast<bool>(session);
    });

    start.set_value();
    std::unique_ptr<FactorizedSolveSession> local;
    try {
        local = open(matrix);
    } catch (...) {
        localAttempted.set_value();
        throw;
    }
    localAttempted.set_value();
    const bool workerWon = worker.get();
    require(static_cast<bool>(local) != workerWon, "Exactly one concurrent session must acquire the solver");
    if (local) {
        check(local->solve(rhs), expected);
        local.reset();
    }
    FactorizedSolveSession reopened(solver, next, strict);
    check(reopened.solve(nextRhs), otherExpected);
}

void checkFactoryPreconditionerIsolation(LinearSolverKind kind) {
    Options options;
    options.linearSolver = kind;
    options.preconditioner = PreconditionerKind::Jacobi;
    auto firstSolver = factory::makeSparseSolver(options);
    auto secondSolver = factory::makeSparseSolver(options);
    SparseMatrix firstMatrix(4), secondMatrix(4);
    for (int i = 0; i < 4; ++i) {
        firstMatrix.add(i, i, {2.0 + static_cast<double>(i), 0.4});
        secondMatrix.add(i, i, {3.0, 1.0 + static_cast<double>(i)});
    }
    const SolverConfig oneIteration{1, strict.tolerance};
    FactorizedSolveSession first(*firstSolver, firstMatrix, oneIteration);
    {
        FactorizedSolveSession second(*secondSolver, secondMatrix, oneIteration);
        check(first.solve(firstMatrix.multiply(expected)), expected);
        check(second.solve(secondMatrix.multiply(otherExpected)), otherExpected);
    }
    check(first.solve(firstMatrix.multiply(otherExpected)), otherExpected);
}

void checkMultiplyStorage(const SparseMatrix& matrix, bool useMkl) {
    const IterativeOperator op(matrix, useMkl);
    Vector out(matrix.size(), {99.0, 1.0});
    const auto* data = out.data();
    for (const Vector& x : {expected, otherExpected, Vector(matrix.size())}) {
        const auto reference = matrix.multiply(x);
        op.multiply(x, out);
        require(out.size() == x.size() && out.data() == data,
                "Repeated SpMV should reuse output storage");
        auto inPlace = x;
        op.multiply(inPlace, inPlace);
        require(inPlace == out && op.multiply(x) == out, "SpMV overloads or in-place semantics disagree");
        for (std::size_t i = 0; i < out.size(); ++i) {
            require(std::abs(out[i] - reference[i]) < 1.e-12, "SpMV changed a complex entry");
        }
    }
}

void checkIlu0Dimensions() {
    SparseMatrix matrix(2);
    matrix.add(0, 0, {2.0, 0.0});
    matrix.add(1, 1, {4.0, 0.0});
    PreconIlu0 preconditioner;
    preconditioner.setup(matrix);

    Vector field{{2.0, 4.0}, {8.0, -4.0}};
    preconditioner.apply(field, field);
    require(field == Vector{{1.0, 2.0}, {2.0, -1.0}},
            "ILU(0) changed the valid in-place solve");

    for (const std::size_t size : {3, 1, 0}) {
        Vector output;
        bool rejected = false;
        try {
            preconditioner.apply(Vector(size), output);
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        require(rejected, "ILU(0) accepted an input length outside the prepared matrix");
    }
}

template<class Backend>
void testIteration(const SparseMatrix& matrix) {
    Backend solver;
    auto precon = std::make_shared<CountingIdentity>();
    solver.setPreconditioner(precon);
    const auto rhs = matrix.multiply(expected);
    const Vector zero(expected.size());
    {
        FactorizedSolveSession session(solver, matrix, strict);
        const auto results = session.solveBatch({rhs, zero, matrix.multiply(otherExpected)});
        check(results.at(0), expected);
        check(results.at(1), zero);
        check(results.at(2), otherExpected);
        constexpr double rhsScale = 1e-24;
        auto smallRhs = rhs;
        for (auto& entry : smallRhs) {
            entry *= rhsScale;
        }
        auto smallResult = session.solve(smallRhs);
        for (auto& entry : smallResult.field) {
            entry /= rhsScale;
        }
        check(smallResult, expected);
        require(results[1].iterations == 0, "Zero RHS should require no iterations");
        require(precon->preparations == 1, "Prepared solve repeated preconditioner setup");
    }
    require(precon->clears == 1, "Session exit did not clear the prepared preconditioner");
    auto next = matrix;
    next.add(0, 0, {0.5, 0.9});
    check(solver.solve(next, next.multiply(expected), strict), expected);
    require(precon->preparations == 2, "New matrix did not rebuild the preconditioner");
    const auto failure = solver.solve(matrix, rhs, {1, 1e-15});
    require(failure.status == SolveStatus::IterationLimit && failure.iterations == 1,
            "Unconverged solve must report its iteration limit");
    const auto independent = matrix.multiply(failure.field);
    Vector error(rhs.size());
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        error[i] = rhs[i] - independent[i];
    }
    require(std::abs(failure.residual - vectorNorm(error) / vectorNorm(rhs)) < 1e-14,
            "Failure must report its true residual");
    const SparseMatrix singular(matrix.size());
    const auto breakdown = solver.solve(singular, rhs, strict);
    require(breakdown.status == SolveStatus::Breakdown && breakdown.residual == 1.0,
            "Inconsistent zero matrix must report breakdown with unit true residual");
    auto invalid = matrix;
    invalid.add(0, 0, {std::numeric_limits<double>::quiet_NaN(), 0.0});
    const auto nonFinite = solver.solve(invalid, rhs, strict);
    require(nonFinite.status == SolveStatus::NonFinite && !std::isfinite(nonFinite.residual),
            "Non-finite matrix must report a non-finite true residual");
    require(solver.solve(invalid, zero, strict).status == SolveStatus::NonFinite,
            "Zero RHS must also be checked on the original matrix");
    precon->wrongDimension = true;
    bool dimensionRejected = false;
    try {
        (void)solver.solve(matrix, rhs, strict);
    } catch (const std::runtime_error& error) {
        dimensionRejected = std::string(error.what()).find("preconditioner") != std::string::npos;
    }
    require(dimensionRejected, "Incorrect output length must be detected at the preconditioner boundary");
    precon->wrongDimension = false;
    precon->nonFiniteOutput = true;
    const auto invalidPreconditioner = solver.solve(matrix, rhs, strict);
    require(invalidPreconditioner.status == SolveStatus::NonFinite
                && invalidPreconditioner.residual == 1.0,
            "Non-finite preconditioner must be reported even when the last iterate is finite");
    precon->nonFiniteOutput = false;
    precon->failSetup = true;
    bool rejected = false;
    try {
        FactorizedSolveSession invalidSession(solver, matrix, strict);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    require(rejected, "Session must propagate preparation errors");
    precon->failSetup = false;
    checkSessionIsolation(solver, matrix);
}

#include "SparseContracts.hpp"
#include "SparseRecovery.hpp"

}  // namespace

int main() {
    try {
        checkSparseContracts();
        checkSparseRecovery();
        checkRunProfileIsolation();
        checkSelectiveRefinement();
        checkFixedPattern();
        checkFixedSlots();
        checkProducts();
        const auto matrix = testMatrix();
        checkIlu0Dimensions();
        checkMultiplyStorage(matrix, false);
        testIteration<GmresBackend>(matrix);
        testIteration<BiCGStabBackend>(matrix);
        GmresBackend concurrent;
        checkConcurrentSessionIsolation(concurrent, matrix);
        checkFactoryPreconditionerIsolation(LinearSolverKind::Gmres);
        checkFactoryPreconditionerIsolation(LinearSolverKind::BiCGStab);
#ifdef BPFEM_USE_MKL
        PardisoBackend pardiso;
        checkPreparedBatch(pardiso, matrix, false);
        checkTinyPardisoThreads();
        checkPardisoStorage();
        checkPardisoRefinement();
        checkFailedReplacement(pardiso, matrix);
        checkBatchProducts(pardiso, matrix);
        checkSessionIsolation(pardiso, matrix);
        checkConcurrentSessionIsolation(pardiso, matrix);
        checkMultiplyStorage(matrix, true);
        const IterativeOperator sparseBlas(matrix, true);
        const auto rhs = matrix.multiply(expected);
        const auto actual = sparseBlas.multiply(expected);
        for (std::size_t i = 0; i < rhs.size(); ++i) {
            require(std::abs(rhs[i] - actual[i]) < 1e-12, "MKL sparse operator changed matrix semantics");
        }
        GmresBackend solver;
        solver.setMklSpmv(true);
        solver.setPreconditioner(std::make_shared<PreconSchwarz>(
            2, 0, [] { return std::make_unique<PardisoBackend>(); }));
        check(solver.solve(matrix, rhs, strict), expected);
#endif
#ifdef BPFEM_USE_MUMPS
        checkMumpsWorkspace();
        for (const auto mode : {MumpsMode::InCore, MumpsMode::BlockLowRank, MumpsMode::OutOfCore}) {
            MumpsBackend mumps(mode, 1e-12);
            require(mumps.supportsResidualCorrection(), "MUMPS must allow checked RHS correction");
            checkPreparedBatch(mumps, matrix, true);
            checkBatchProducts(mumps, matrix);
            checkSessionIsolation(mumps, matrix);
            checkFailedReplacement(mumps, matrix);
            const auto factorizationsBefore = mumps.factorizationStatistics().numericFactorizationCount;
            FactorizedSolveSession session(mumps, matrix, strict);
            const auto b = matrix.multiply(expected);
            const auto results = session.solveBatch({b, matrix.multiply(otherExpected)});
            check(results.at(0), expected);
            check(results.at(1), otherExpected);
            require(mumps.factorizationStatistics().numericFactorizationCount == factorizationsBefore + 1,
                    "MUMPS batch did not reuse its factorization");
        }
        GmresBackend localMumps;
        localMumps.setPreconditioner(std::make_shared<PreconSchwarz>(
            2, 1, [] { return std::make_unique<MumpsBackend>(MumpsMode::InCore, 1e-12); }));
        check(localMumps.solve(matrix, matrix.multiply(expected), strict), expected);
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
