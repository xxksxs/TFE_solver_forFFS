#include "Checks.hpp"
#include "BoundaryChecks.hpp"
#include "../../src/sweep/wcawe/WcawePortCorrection.hpp"
#include "../../src/sweep/wcawe/WcaweGroup.hpp"
#include "../../src/sweep/wcawe/WcaweExpansion.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"
#include "WaveguideFixture.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/EnvironmentValue.hpp"
#include "bpfem/core/RunProfile.hpp"
#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/linalg/PardisoBackend.hpp"
#include "bpfem/sweep/direct/DirectSweep.hpp"
#include "bpfem/sweep/wcawe/WcaweSweep.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/fastsweep/PolynomialWcaweRecurrence.hpp"
#include "bpfem/fastsweep/UpperTriangularBlockAction.hpp"
#include "bpfem/fastsweep/WellConditionedBasisBuilder.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace fastsweep_tests {

void testIncrementalWcaweGram() {
    using namespace fem::fastsweep;
    WellConditionedBasisBuilder builder;
    for (int passes : {1, 2}) {
        builder.reset(16, 1.0e-13, passes);
        for (int column = 0; column < 16; ++column) {
            std::vector<Complex> candidate(19);
            candidate[column] = {1.0, 0.25};
            candidate[16] = {0.25, column * 0.1};
            candidate[17] = {-0.1 * column, 0.0625};
            const auto step = builder.appendCandidate(candidate);
            require(step.accepted && step.orthogonalityError == orthogonalityError(builder.basis()),
                    "Incremental Gram error differs from the full matrix");
            if (column == 5) {
                const auto u = builder.upperTriangularU();
                require(!builder.appendCandidate(candidate).accepted && builder.dimension() == 6
                        && u == builder.upperTriangularU(), "Rejected candidate changed the basis or U");
            }
        }
        const auto basis = builder.takeBasis();
        require(basis.size() == 16 && builder.dimension() == 0, "Basis transfer did not release columns");
        const auto next = builder.appendCandidate({1.0, 0.0});
        require(next.accepted && next.orthogonalityError == 0.0, "Stale Gram error after basis transfer");
        builder.reset(2, 1.0e-13, passes);
        require(builder.appendCandidate({1.0}).orthogonalityError == 0.0, "Stale Gram error after reset");
        builder.clear();
        require(builder.dimension() == 0 && builder.stride() == 0 && builder.upperTriangularU().empty(),
                "Clear did not release WCAWE state");
    }
}

// Two unit vectors with v^H w = 0 but v^T w = i. A nearly dependent
// candidate exposes a missing second MGS pass and a conjugated projection.
static void checkComplexWcaweKernels() {
    using namespace fem::fastsweep;
    for (const int pairs : {4, 4096}) {
        std::vector<Complex> v(2 * pairs + 1), w(v.size()), candidate(v.size());
        const double a = 0.5 / std::sqrt(double(pairs));
        for (int k = 0; k < pairs; ++k) {
            v[k] = w[k] = {a, a};
            v[pairs + 1 + k] = {a, -a};
            w[pairs + 1 + k] = {-a, a};
        }
        const Complex coefficient{0.37, -0.51};
        for (std::size_t k = 0; k < v.size(); ++k) candidate[k] = coefficient * v[k] + 1.e-6 * w[k];
        WellConditionedBasisBuilder builder;
        builder.reset(3, 1.e-13, 2);
        require(builder.appendCandidate(v).accepted, "Complex WCAWE first column rejected");
        const auto step = builder.appendCandidate(candidate);
        require(step.accepted && step.reorthogonalizationPasses == 2
                && step.basisRelationResidual < 1.e-12 && step.orthogonalityError < 1.e-12
                && orthogonalityError(builder.basis()) < 1.e-12, "Complex WCAWE MGS or reconstruction failed");
        requireNear(builder.upperTriangularU()[1], coefficient, 1.e-12, "Expected Hermitian MGS coefficient");
        requireNear(step.diagonalAbs, 1.e-6, 1.e-14, "Unexpected independent component");
        require(!builder.appendCandidate(v).accepted && builder.dimension() == 2,
                "Dependent complex WCAWE candidate accepted");
        requireNear(vectors::project(v, w), {0., 1.}, 1.e-12, "WCAWE projection conjugated the basis");
    }
}

void testWellConditionedBasisBuilder() {
    checkComplexWcaweKernels();
    fem::fastsweep::WellConditionedBasisBuilder builder;
    builder.reset(2, 1.0e-14, 2);
    require(rejects<std::runtime_error>([&] {
        builder.appendCandidate({std::numeric_limits<double>::infinity()});
    }) && builder.dimension() == 0, "A nonfinite WCAWE norm was treated as dependent");
    const auto first = builder.appendCandidate(
        {Complex(2.0, 0.0), Complex(0.0, 0.0)});
    const auto second = builder.appendCandidate(
        {Complex(2.0, 0.0), Complex(1.0e-8, 0.0)});
    require(first.accepted, "WCAWE builder rejected first candidate");
    require(second.accepted, "WCAWE builder rejected independent candidate");
    require(builder.dimension() == 2, "WCAWE builder dimension mismatch");
    require(builder.upperTriangularU().size() == 4,
            "WCAWE U does not use the requested fixed stride");
    requireNear(builder.upperTriangularU()[2], Complex(0.0, 0.0), 0.0,
                "WCAWE U has a nonzero lower-triangular entry");
    require(second.orthogonalityError < 1.0e-10,
            "WCAWE orthogonality error too large");
    require(second.basisRelationResidual < 1.0e-12,
            "WCAWE candidate=V*U relation error too large");
}

// 计算小型行主序稠密矩阵乘积，作为 P_U 显式参考实现。
std::vector<Complex> multiplyDenseMatrices(const std::vector<Complex>& left,
                                           const std::vector<Complex>& right,
                                           int size) {
    std::vector<Complex> product(
        static_cast<std::size_t>(size * size), Complex(0.0, 0.0));
    for (int row = 0; row < size; ++row) {
        for (int column = 0; column < size; ++column) {
            for (int inner = 0; inner < size; ++inner) {
                product[static_cast<std::size_t>(row * size + column)] +=
                    left[static_cast<std::size_t>(row * size + inner)]
                    * right[static_cast<std::size_t>(inner * size + column)];
            }
        }
    }
    return product;
}

// 用逐列 LU 求出小型矩阵逆，仅用于校验生产代码没有显式求逆且乘积顺序正确。
std::vector<Complex> invertDenseReference(const std::vector<Complex>& matrix,
                                          int size) {
    std::vector<Complex> inverse(
        static_cast<std::size_t>(size * size), Complex(0.0, 0.0));
    for (int column = 0; column < size; ++column) {
        std::vector<Complex> work = matrix;
        std::vector<Complex> rhs(static_cast<std::size_t>(size), Complex(0.0, 0.0));
        rhs[static_cast<std::size_t>(column)] = Complex(1.0, 0.0);
        require(fem::fastsweep::denseSolve(work, rhs, size),
                "Explicit U subblock reference solve failed");
        for (int row = 0; row < size; ++row) {
            inverse[static_cast<std::size_t>(row * size + column)] =
                rhs[static_cast<std::size_t>(row)];
        }
    }
    return inverse;
}

// 验证式 (9) 的非单位复杂 U 子块乘积，重点覆盖逆序回代。
void testUpperTriangularBlockAction() {
    using fem::fastsweep::UpperTriangularBlockAction;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    require(rejects<std::runtime_error>([&] {
        UpperTriangularBlockAction::solveSubblock({1., nan, 0., 1.}, 2, 2, 0, {1., 1.}, 1.e-14);
    }), "WCAWE returned a nonfinite triangular action");
    require(rejects<std::runtime_error>([&] {
        UpperTriangularBlockAction::solveSubblock({1.}, 1, 1, 0, {nan}, 1.e-14);
    }), "WCAWE accepted a nonfinite triangular RHS");
    require(rejects<std::invalid_argument>([] {
        UpperTriangularBlockAction::solveSubblock({1.}, 1, 1, (std::numeric_limits<int>::max)(), {1.}, 1.e-14);
    }), "WCAWE overflowed the available U region");
    constexpr int stride = 5;
    std::vector<Complex> upper(25, Complex(0.0, 0.0));
    for (int row = 0; row < stride; ++row) {
        for (int column = row; column < stride; ++column) {
            upper[static_cast<std::size_t>(row * stride + column)] =
                row == column
                    ? Complex(1.5 + 0.4 * row, 0.1 * (row + 1))
                    : Complex(0.07 * (row + 1) * (column + 2),
                              -0.03 * (column - row));
        }
    }

    constexpr int n = 5;
    constexpr int m = 3;
    constexpr int w = 1;
    constexpr int blockSize = n - m;
    std::vector<Complex> product = {
        Complex(1.0, 0.0), Complex(0.0, 0.0),
        Complex(0.0, 0.0), Complex(1.0, 0.0)
    };
    for (int t = w; t <= m; ++t) {
        std::vector<Complex> block(4, Complex(0.0, 0.0));
        for (int row = 0; row < blockSize; ++row) {
            for (int column = 0; column < blockSize; ++column) {
                block[static_cast<std::size_t>(row * blockSize + column)] =
                    upper[static_cast<std::size_t>((t - 1 + row) * stride
                                                   + t - 1 + column)];
            }
        }
        product = multiplyDenseMatrices(
            product, invertDenseReference(block, blockSize), blockSize);
    }

    std::uint64_t solveCount = 0;
    const auto actual =
        fem::fastsweep::UpperTriangularBlockAction::applyToLastUnitVector(
            upper, stride, n - 1, n, m, w, 1.0e-14, &solveCount);
    requireNear(actual[0], product[1], 1.0e-13,
                "P_U first component mismatch");
    requireNear(actual[1], product[3], 1.0e-13,
                "P_U second component mismatch");
    require(solveCount == 3, "P_U triangular solve count mismatch");
}

// 计算小型行主序复矩阵与向量的乘积，供通用多项式 WCAWE 单测使用。
std::vector<Complex> applyDenseMatrix(const std::vector<Complex>& matrix,
                                      const std::vector<Complex>& vector,
                                      int size) {
    std::vector<Complex> result(static_cast<std::size_t>(size), Complex(0.0, 0.0));
    for (int row = 0; row < size; ++row) {
        for (int column = 0; column < size; ++column) {
            result[static_cast<std::size_t>(row)] +=
                matrix[static_cast<std::size_t>(row * size + column)]
                * vector[static_cast<std::size_t>(column)];
        }
    }
    return result;
}

// 计算向量相对正交基张成空间的投影残差。
double projectionResidual(
    const std::vector<Complex>& vector,
    const std::vector<std::vector<Complex>>& basis) {
    std::vector<Complex> residual(vector);
    for (const auto& basisVector : basis) {
        const Complex coefficient = fem::fastsweep::hdot(basisVector, vector);
        for (std::size_t row = 0; row < residual.size(); ++row) {
            residual[row] -= coefficient * basisVector[row];
        }
    }
    return fem::fastsweep::norm2(residual)
        / std::max(fem::fastsweep::norm2(vector), 1.0e-300);
}

// 验证论文式 (7)、式 (8)、U=I 退化以及真正 WCAWE 的矩子空间匹配。
void testWcawePortCombination() {
    using Builder = fem::fastsweep::PolynomialPortMomentBuilder;
    using Vector = std::vector<Complex>;
    fem::FEMAssembler::AffineSystem affine;
    affine.portCoupling = {{{0, 1.0}, {2, 0.125}, {2, -0.0625}},
                           {{2, 0.75}, {3, -0.2}, {1, 0.0}}};
    const auto ports = Builder::buildPortVectors(affine, 4);
    Builder::PortTaylorSeries series;
    series.excitation = {{{2.0, -1.0}}, {{1.0, 2.0}}};
    // The legacy dense lift assigns the final weight at a repeated DOF.
    // Distinct port contributions then add there, in virtual-port order.
    const Vector expectedRhs{{2.,-1.}, {}, {0.625,1.5625}, {-0.2,-0.4}};
    require(Builder::rhsCoefficient(series, ports, 4, 0) == expectedRhs, "Dense RHS fixture mismatch");
    const fem::fastsweep::SparsePortVectors compact(affine, 4);
    require(Builder::rhsCoefficient(series, compact, 0) == expectedRhs,
            "Sparse excitation lost overlapping ports or changed repeated DOF semantics");
    const Vector testColumn{{2., 1.}, 0., {4., -4.}, {5., 10.}};
    require(compact.project(0, testColumn) == Complex{1.75,1.25} &&
            compact.project(1, testColumn) == Complex{2.,-5.},
            "Sparse port projection changed the bilinear test or reversed a coefficient");
    series.lambda = {0.0, 1.0, 1.0e-30, 0.0, 0.0};
    series.admittance = {{1.0, 2.0, 3.0, 4.0, 0.0}, {0.0, 0.5, 1.5, -2.0, 0.0}};
    require(rejects<std::invalid_argument>([&] {
        Builder::applyMatrixCoefficient(affine, series, {ports.front()}, 3, testColumn);
    }), "WCAWE port matrix silently lost a virtual port");
    auto invalidAffine = affine;
    invalidAffine.portCoupling[0].emplace_back(4, 1.);
    require(rejects<std::out_of_range>([&] {
        Builder::applyMatrixCoefficient(invalidAffine, series, 3, testColumn);
    }), "WCAWE matrix indexed a DOF outside the field");
    // The compact RHS lift intentionally ignores invalid entries and keeps
    // the last weight. It is not the physical matrix action above.
    const fem::fastsweep::SparsePortVectors filtered(invalidAffine, 4);
    require(Builder::rhsCoefficient(series, filtered, 0) == expectedRhs, "Changed sparse RHS filtering");
    const std::vector<Vector> basis{{1.0, 2.0, {1.0, -0.3}, 0.5},
                                    {0.75, {-1.0, 0.3}, -2.0, 4.0}};
    const Vector action{{0.25, -0.5}, {0.125, 1.0}};
    require(!Builder::applyPortCombination(affine, series, 0, basis, action),
            "A0 includes stiffness even when its mass coefficient is zero");
    require(!Builder::applyPortCombination(affine, series, 2, basis, action),
            "Small nonzero mass coefficient was treated as a pure port term");
    Vector combined(4);
    for (std::size_t column = 0; column < action.size(); ++column) {
        for (std::size_t i = 0; i < combined.size(); ++i) combined[i] += action[column] * basis[column][i];
    }
    for (std::size_t m : {3u, 4u}) {
        const auto expected = Builder::applyMatrixCoefficient(affine, series, ports, m, combined);
        const auto actual = Builder::applyPortCombination(affine, series, m, basis, action);
        require(actual && *actual == expected, "Pure port term changed the dense accumulation order");
    }
    auto bad = basis;
    bad.back().push_back(0.0);
    bool rejected = false;
    try {
        (void)Builder::applyPortCombination(affine, series, 3, bad, action);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected, "Mismatched basis dimensions accepted");

    // Multiple overlapping contributions must be combined before applying
    // the triangular weight, not scaled separately at each port.
    using Model = fem::fastsweep::PolynomialWcaweModel;
    using Recurrence = fem::fastsweep::PolynomialWcaweRecurrence;
    series.excitation = {{0., {0.11,-0.24}, {}, {1.35,0.3}, {}},
                         {0., {-0.23,1.2}, {}, {-2.1,0.07}, {}}};
    series.admittance[1][4] = 1.3;
    const std::vector<Vector> columns{basis[0], basis[1], testColumn, expectedRhs};
    const Vector u{1.1, {0.21,0.4}, 0.1, 0.3, 0.,
                   0., 1.31, -0.6, 0.5, 0.,
                   0., 0., 0.83, {0.02,0.17}, 0.,
                   0., 0., 0., 1.05, 0.,
                   0., 0., 0., 0., 0.};
    Model dense;
    dense.fullDimension = 4;
    dense.rhsDegree = dense.matrixDegree = 4;
    dense.rhsCoefficientAt = [&](auto m) { return Builder::rhsCoefficient(series, ports, 4, m); };
    dense.applyHigherOrder = {[](const Vector& x) { return x; }, [](const Vector& x) { return x; }};
    for (std::size_t m : {3u, 4u}) {
        dense.applyHigherOrder.push_back([&, m](const Vector& x) {
            return Builder::applyMatrixCoefficient(affine, series, m, x);
        });
    }
    const auto expected = Recurrence::assembleCorrectedRhs(dense, columns, u, 5, 5, 1.e-12);
    Model sparse = dense;
    sparse.rhsCoefficientAt = [](std::size_t) -> Vector { throw std::logic_error("Dense excitation"); };
    sparse.applyHigherOrder[2] = sparse.applyHigherOrder[3] =
        [](const Vector&) -> Vector { throw std::logic_error("Dense port combination"); };
    fem::fastsweep::WcawePortCorrection correction(affine, compact, series);
    correction.bind(sparse);
    Vector wrongSize(5);
    require(rejects<std::invalid_argument>([&] { sparse.addSparseRhs(1, 1., wrongSize); }),
            "WCAWE sparse RHS accepted an accumulator with the wrong dimension");
    auto excess = series;
    excess.admittance.push_back(series.admittance.front());
    require(rejects<std::invalid_argument>([&] {
        fem::fastsweep::WcawePortCorrection invalid(affine, compact, excess);
        invalid.bind(sparse);
    }), "WCAWE sparse correction silently lost an admittance");
    for (int repeat = 0; repeat < 2; ++repeat) {
        require(Recurrence::assembleCorrectedRhs(sparse, columns, u, 5, 5, 1.e-12) == expected,
                "Sparse correction changed accumulation order, dropped mass, or reused stale values");
    }
    for (bool excitation : {true,false}) {
        if (excitation) series.excitation[0][2] = std::numeric_limits<double>::infinity();
        else series.admittance[0][3] = std::numeric_limits<double>::quiet_NaN();
        rejected = false;
        try {
            (void)Recurrence::assembleCorrectedRhs(sparse, columns, u, 5, 5, 1.e-12);
        } catch (const std::runtime_error&) {
            rejected = true;
        }
        require(rejected, "Non-finite sparse coefficient was accepted");
        series.excitation[0][2] = {};
    }
}

// A(t) = I - t B - t^3 C, b = e1, both B and C complex symmetric.
// The cubic matrix term is the first one with two noncommuting U blocks
// for w=2. Isolate it by keeping the RHS constant and A2 zero.
static void checkCubicWcaweMoment() {
    using namespace fem::fastsweep;
    using Vector = std::vector<Complex>;
    const Complex i{0., 1.};
    PolynomialWcaweModel model;
    model.fullDimension = 6;
    model.matrixDegree = 3;
    model.applyA0 = [](const Vector& v) { return v; };
    model.rhsCoefficientAt = [](std::size_t) { return Vector{1., 0., 0., 0., 0., 0.}; };
    model.applyHigherOrder = {
        [i](const Vector& v) {
            return Vector{-2.*v[1], -2.*v[0]-i*v[1]-3.*v[2], -3.*v[1]-4.*v[3],
                          -4.*v[2]-v[4], -v[3], 0.};
        },
        [](const Vector&) { return Vector(6); },
        [](const Vector& v) { return Vector{-18.*v[5], 0., 0., 0., 0., -18.*v[0]}; }
    };
    WcaweBuildOptions options;
    options.requestedOrder = 5;
    // [t^4] A(t)^(-1) e1 = (B^4 + BC + CB) e1, evaluated by hand.
    const Vector moment{48., 50.*i, 168., 24.*i, 24., 0.};
    const auto build = [&] {
        auto result = PolynomialWcaweRecurrence::build(model, model.applyA0, options);
        require(result.achievedOrder == 5 && result.maxOrthogonalityError < 1.e-12 &&
                result.maxRecurrenceResidual < 1.e-12, "Cubic WCAWE example lost rank or orthogonality");
        return result;
    };
    const auto correct = build();
    const auto normal = projectionResidual(moment, correct.basis);

    // v1..v4 = e1,e2,e3,(4e4+3e6)/5. At n=5 the 2x2 U blocks
    // [[2,i],[0,3]], diag(3,5) give p2=(-i/30,1/15). Reversing
    // the product gives (-i/18,1/15), hence A3 V p2 = i e6.
    // The two runs have identical first four columns. Use their actual U
    // and deliberately solve block 2 before block 3 in the negative control.
    Vector swapped{0., 1.};
    for (int start : {1, 2}) {
        swapped = UpperTriangularBlockAction::solveSubblock(
            correct.upperTriangularU, 5, 4, start, swapped, options.breakdownTolerance);
    }
    model.applyCombination = [&](std::size_t m, const auto& v, const Vector& p) -> std::optional<Vector> {
        if (m != 3 || p.size() != 2) return std::nullopt;
        Vector x(6);
        for (std::size_t k = 0; k < x.size(); ++k) x[k] = swapped[0]*v[0][k] + swapped[1]*v[1][k];
        return model.applyHigherOrder[2](x);
    };
    const auto reversed = projectionResidual(moment, build().basis);
    require(normal < 1.e-12, "WCAWE lost the exact cubic moment despite an orthogonal basis");
    // (-3,-5i,4) on the last three coordinates is normal to the wrong
    // span. Its overlap with x4 has modulus 48 and ||x4||^2 = 34180.
    requireNear(reversed, 48./std::sqrt(50.*34180.), 1.e-12,
                "Reversing the cubic U correction did not give the expected projection defect");
}

void testPolynomialWcaweRecurrence() {
    checkCubicWcaweMoment();
    using Correction = fem::fastsweep::PolynomialWcaweRecurrence;
    fem::fastsweep::PolynomialWcaweModel malformed;
    malformed.fullDimension = malformed.matrixDegree = 1;
    malformed.applyHigherOrder = {[](const auto&) { return std::vector<Complex>{1.}; }};
    require(rejects<std::invalid_argument>([&] {
        Correction::assembleCorrectedRhs(malformed, {{1., 2.}}, {1., 0., 0., 0.}, 2, 2, 1.e-12);
    }), "WCAWE corrected a right-hand side with a wrong-sized basis");
    malformed.rhsDegree = 1;
    malformed.addSparseRhs = [](std::size_t, Complex, auto& rhs) { rhs.clear(); };
    require(rejects<std::runtime_error>([&] {
        Correction::assembleCorrectedRhs(malformed, {{1.}}, {1., 0., 0., 0.}, 2, 2, 1.e-12);
    }), "WCAWE accepted a resized RHS from a coefficient accumulator");
    constexpr int size = 6;
    constexpr int order = 4;
    std::vector<Complex> a0(36, Complex(0.0, 0.0));
    std::vector<Complex> a1(36, Complex(0.0, 0.0));
    std::vector<Complex> a2(36, Complex(0.0, 0.0));
    for (int row = 0; row < size; ++row) {
        a0[static_cast<std::size_t>(row * size + row)] =
            Complex(2.0 + 0.3 * row, 0.05 * row);
        a0[static_cast<std::size_t>(row * size + (row + 1) % size)] +=
            Complex(0.08, -0.02);
        a1[static_cast<std::size_t>(((row + 1) % size) * size + row)] =
            Complex(0.35 + 0.03 * row, 0.02);
        a1[static_cast<std::size_t>(row * size + row)] +=
            Complex(-0.07 * (row + 1), 0.01);
        a2[static_cast<std::size_t>(((row + 2) % size) * size + row)] =
            Complex(0.04 + 0.01 * row, -0.015);
    }
    const std::vector<Complex> b0 = {
        {2.0, 0.2}, {0.7, -0.1}, {-0.4, 0.3},
        {1.1, 0.0}, {0.2, -0.5}, {-0.8, 0.1}
    };
    const std::vector<Complex> b1 = {
        {0.1, -0.2}, {0.5, 0.1}, {0.3, -0.4},
        {-0.2, 0.2}, {0.7, 0.0}, {0.4, -0.1}
    };
    const std::vector<Complex> b2 = {
        {-0.05, 0.1}, {0.2, -0.1}, {0.15, 0.05},
        {0.3, -0.2}, {-0.25, 0.1}, {0.1, 0.2}
    };
    auto rhsAt = [&](std::size_t coefficientOrder) {
        if (coefficientOrder == 0) return b0;
        if (coefficientOrder == 1) return b1;
        if (coefficientOrder == 2) return b2;
        return std::vector<Complex>(size, Complex(0.0, 0.0));
    };
    auto solve = [&](const std::vector<Complex>& rhs) {
        std::vector<Complex> matrix = a0;
        std::vector<Complex> solution = rhs;
        require(fem::fastsweep::denseSolve(matrix, solution, size),
                "Small WCAWE A0 solve failed");
        return solution;
    };
    std::vector<fem::fastsweep::WcaweLinearOperator> operators;
    operators.push_back([&](const std::vector<Complex>& vector) {
        return applyDenseMatrix(a1, vector, size);
    });
    operators.push_back([&](const std::vector<Complex>& vector) {
        return applyDenseMatrix(a2, vector, size);
    });

    fem::fastsweep::PolynomialWcaweModel model;
    model.fullDimension = size;
    model.matrixDegree = 2;
    model.rhsDegree = 2;
    model.applyA0 = [&](const std::vector<Complex>& vector) {
        return applyDenseMatrix(a0, vector, size);
    };
    model.applyHigherOrder = operators;
    model.rhsCoefficientAt = rhsAt;
    fem::fastsweep::WcaweBuildOptions options;
    options.requestedOrder = order;
    options.breakdownTolerance = 1.0e-13;
    const auto result =
        fem::fastsweep::PolynomialWcaweRecurrence::build(model, solve, options);
    require(result.achievedOrder == order,
            "Polynomial WCAWE did not reach the requested order");
    using Recurrence = fem::fastsweep::PolynomialWcaweRecurrence;
    using Candidate = fem::fastsweep::WcaweSolvedCandidate;
    int applied = 0;
    model.applyA0 = [&](const std::vector<Complex>& vector) {
        ++applied;
        return applyDenseMatrix(a0, vector, size);
    };
    const auto reused = Recurrence::buildWithProduct(model, [&](const auto& rhs) {
        auto field = solve(rhs);
        return Candidate{field, applyDenseMatrix(a0, field, size)};
    }, options);
    require(applied == 0 && reused.basis == result.basis && reused.upperTriangularU == result.upperTriangularU
            && reused.maxRecurrenceResidual == result.maxRecurrenceResidual,
            "A checked A*x was recomputed or changed the recurrence");
    const auto fallback = Recurrence::buildWithProduct(model, [&](const auto& rhs) {
        return Candidate{solve(rhs), {}};
    }, options);
    require(applied == order && fallback.basis == result.basis,
            "A missing A*x must trigger independent application at every order");
    const auto mismatch = Recurrence::buildWithProduct(model, [&](const auto& rhs) {
        return Candidate{solve(rhs), std::vector<Complex>(size)};
    }, options);
    require(mismatch.terminationReason == fem::fastsweep::WcaweTerminationReason::ToleranceExceeded,
            "A successful solve cannot skip the independent WCAWE recurrence residual");
    bool rejected = false;
    try {
        Recurrence::buildWithProduct(model, [&](const auto& rhs) {
            return Candidate{solve(rhs), std::vector<Complex>(size, std::numeric_limits<double>::infinity())};
        }, options);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    require(rejected, "A nonfinite A*x was accepted");
    require(result.maxRecurrenceResidual < 1.0e-11,
            "WCAWE equation (7) residual too large");
    require(result.maxBasisRelationResidual < 1.0e-12,
            "WCAWE equation (8) residual too large");
    require(result.maxOrthogonalityError < 1.0e-11,
            "WCAWE basis orthogonality error too large");

    std::vector<fem::fastsweep::PolynomialMomentRecurrence::LinearOperator>
        momentOperators = operators;
    const auto moments =
        fem::fastsweep::PolynomialMomentRecurrence::generatePolynomialMoments(
            order, rhsAt, momentOperators, solve);
    for (const auto& moment : moments) {
        require(projectionResidual(moment, result.basis) < 1.0e-10,
                "WCAWE basis failed traditional moment subspace matching");
    }

    std::vector<Complex> identityU(
        static_cast<std::size_t>(order * order), Complex(0.0, 0.0));
    for (int index = 0; index < order; ++index) {
        identityU[static_cast<std::size_t>(index * order + index)] =
            Complex(1.0, 0.0);
    }
    for (int n = 1; n <= order; ++n) {
        const std::vector<std::vector<Complex>> history(
            moments.begin(), moments.begin() + n - 1);
        const auto rhs =
            fem::fastsweep::PolynomialWcaweRecurrence::assembleCorrectedRhs(
                model, history, identityU, order, n, 1.0e-14);
        const auto identityCandidate = solve(rhs);
        std::vector<Complex> difference(identityCandidate);
        for (std::size_t row = 0; row < difference.size(); ++row) {
            difference[row] -= moments[static_cast<std::size_t>(n - 1)][row];
        }
        require(fem::fastsweep::norm2(difference)
                    / std::max(fem::fastsweep::norm2(identityCandidate), 1.0e-300)
                < 1.0e-12,
                "WCAWE U=I did not recover traditional AWE");
    }
}

// 用论文第 III-A 节对应的反例证明“归一化历史向量直接递推”不能替代 U 校正。
void testWcaweRejectsNaiveNormalizedRecurrence() {
    constexpr int size = 3;
    const std::vector<Complex> b0 = {
        Complex(2.0, 0.0), Complex(0.0, 0.0), Complex(0.0, 0.0)
    };
    const std::vector<Complex> b1 = {
        Complex(0.0, 0.0), Complex(0.0, 0.0), Complex(1.0, 0.0)
    };
    auto applyIdentity = [](const std::vector<Complex>& vector) { return vector; };
    auto applyA1 = [](const std::vector<Complex>& vector) {
        return std::vector<Complex>{
            Complex(0.0, 0.0), vector[0], Complex(0.0, 0.0)
        };
    };
    auto rhsAt = [&](std::size_t order) {
        if (order == 0) return b0;
        if (order == 1) return b1;
        return std::vector<Complex>(size, Complex(0.0, 0.0));
    };

    fem::fastsweep::PolynomialWcaweModel model;
    model.fullDimension = size;
    model.matrixDegree = 1;
    model.rhsDegree = 1;
    model.applyA0 = applyIdentity;
    model.applyHigherOrder = {applyA1};
    model.rhsCoefficientAt = rhsAt;
    fem::fastsweep::WcaweBuildOptions options;
    options.requestedOrder = 2;
    options.breakdownTolerance = 1.0e-14;
    const auto correct =
        fem::fastsweep::PolynomialWcaweRecurrence::build(
            model, applyIdentity, options);

    const std::vector<Complex> trueSecondMoment = {
        Complex(0.0, 0.0), Complex(-2.0, 0.0), Complex(1.0, 0.0)
    };
    require(projectionResidual(trueSecondMoment, correct.basis) < 1.0e-12,
            "Correct WCAWE failed the naive-recurrence counterexample");

    fem::fastsweep::WellConditionedBasisBuilder naive;
    naive.reset(2, 1.0e-14, 2);
    require(naive.appendCandidate(b0).accepted,
            "Naive counterexample rejected its first vector");
    std::vector<Complex> naiveRhs = b1;
    const auto a1v1 = applyA1(naive.basis().front());
    for (int row = 0; row < size; ++row) {
        naiveRhs[static_cast<std::size_t>(row)] -=
            a1v1[static_cast<std::size_t>(row)];
    }
    require(naive.appendCandidate(naiveRhs).accepted,
            "Naive counterexample rejected its second vector");
    require(projectionResidual(trueSecondMoment, naive.basis()) > 0.1,
            "Counterexample cannot distinguish naive normalized recurrence");
}

namespace {
// Simulate a factorization that loses accuracy on the first basis vector
// and on the first independent moment. Both must reuse the same factors.
struct InexactExpansion final : fem::linalg::ISparseSolver, fem::linalg::IFactorizedSparseSolver {
    DenseReferenceSolver dense;
    bool neverConverge = false;
    const fem::SparseMatrix* matrix = nullptr;
    int preparations = 0;
    void factorize(const fem::SparseMatrix& a, const fem::linalg::SolverConfig&) override {
        ++preparations;
        matrix = &a;
    }
    bool supportsResidualCorrection() const override { return true; }
    fem::SolveResult solveFactorized(const std::vector<Complex>& rhs,
                                     const fem::linalg::SolverConfig& cfg) override {
        auto result = dense.solve(*matrix, rhs, cfg);
        if (neverConverge || dense.solveCount == 1 || dense.solveCount == 4) {
            for (auto& value : result.field) value *= 0.75;
        }
        return result;
    }
    fem::SolveResult solve(const fem::SparseMatrix&, const std::vector<Complex>&,
                           const fem::linalg::SolverConfig&) override {
        throw std::logic_error("Unexpected fresh factorization");
    }
    const char* name() const override { return "inexact expansion"; }
    void clearFactorization() override { matrix = nullptr; }
    fem::linalg::FactorizationStatistics factorizationStatistics() const override { return {}; }
};
} // namespace

static void checkExpansionStorage() {
    using namespace fem::sweep;
    struct Solver final : fem::linalg::ISparseSolver {
        DenseReferenceSolver reference;
        std::weak_ptr<const fem::ElementData> lease;
        void beginMatrix(const fem::SparseMatrix&) override {
            require(lease.expired(), "WCAWE kept the element cache during expansion factorization");
        }
        fem::SolveResult solve(const fem::SparseMatrix& a, const std::vector<Complex>& b,
                               const fem::linalg::SolverConfig& cfg) override {
            return reference.solve(a, b, cfg);
        }
        const char* name() const override { return "dense expansion reference"; }
    } solver;
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    modes.setPrecomputed(20, makePortMode(20, topology.edgeZeroDofForNodes(1, 3)));
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}, {2, 20, 1}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    {
        const auto full = assembler.buildAffineSystem();
        const auto massOnly = assembler.buildMassAndPorts();
        require(massOnly.K.size() == 0 && full.K.size() == topology.edgeCount()
                && massOnly.M.values() == full.M.values() && massOnly.M.rowOffsets() == full.M.rowOffsets()
                && massOnly.M.columnIndices() == full.M.columnIndices() && massOnly.portCoupling == full.portCoupling,
                "Mass-only assembly kept stiffness or changed the mass/port operator");
        const auto second = fem::fastsweep::PolynomialPortMomentBuilder::buildUnitPortRhs(
            modes, massOnly, 1.e9, 1);
        require(second == assembler.buildUnitPortRhs(1.e9, 1), "WCAWE second RHS depended on stiffness");
        auto snapshot = assembler.elementData();
        const auto first = (*snapshot)[0];
        const auto mass = first.massGeo[0];
        const std::weak_ptr<const fem::ElementData> old = snapshot;
        std::vector<Complex> rhs, rebuiltRhs;
        const auto expansion = assembler.assembleAndReleaseElements(1.e9, rhs);
        require(first.massGeo[0] == mass, "Expansion assembly invalidated an existing element view");
        const auto rebuilt = assembler.assemble(1.e9, rebuiltRhs);
        require(snapshot != assembler.elementData() && expansion.values() == rebuilt.values() && rhs == rebuiltRhs,
                "A later assembly reused detached elements or changed the expansion system");
        snapshot.reset();
        require(old.expired(), "WCAWE retained a detached element snapshot");
    }
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
    const std::vector<double> grid{.98e9, 1.e9, 1.02e9};
    {
        InexactExpansion inexact;
        WcaweOptions options;
        options.order = 2;
        options.checkMoments = true;
        WcaweSweep sweep(project, assembler, modes, options);
        require(sweep.buildOffline(1.e9, inexact, {}) == 2 && inexact.preparations == 1 &&
                inexact.dense.solveCount == 6, "WCAWE did not refine both recurrence and check moments");
        struct Scratch {
            std::filesystem::path dir = std::filesystem::temp_directory_path() /
                ("bpfem-wcawe-rhs-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
            Scratch() { require(std::filesystem::create_directory(dir), "Cannot create WCAWE test directory"); }
            ~Scratch() { std::error_code ec; std::filesystem::remove_all(dir, ec); }
        } output;
        InexactExpansion corrected;
        SweepContext single{project, assembler, modes, extractor, corrected, log, output.dir};
        WcaweSweep(project, assembler, modes, options).run(grid, single);
        std::ifstream input(output.dir / "diagnostics.json");
        std::ostringstream contents;
        contents << input.rdbuf();
        const auto json = contents.str();
        require(json.find("\"wcawe_logical_rhs_count\": 4,") != std::string::npos &&
                json.find("\"wcawe_refinement_rhs_count\": 2,") != std::string::npos &&
                json.find("\"initial_relative_residual\": ") != std::string::npos &&
                json.find("\"final_relative_residual\": ") != std::string::npos &&
                json.find("\"rhs_index\": 4,") != std::string::npos &&
                json.find("\"moment_check\": true") != std::string::npos,
                "WCAWE legacy diagnostics lost linear residuals or moment corrections");
        corrected.neverConverge = true;
        bool rejected = false;
        try {
            sweep.buildOffline(1.e9, corrected, {});
        } catch (const std::runtime_error& e) {
            const std::string error(e.what());
            rejected = error.find("initial relative residual=") != std::string::npos &&
                       error.find("final relative residual=") != std::string::npos &&
                       error.find("refinement steps=2") != std::string::npos;
        }
        require(rejected, "WCAWE exhausted correction without a residual trace");
    }
    for (bool matrix : {false, true}) {
        ctx.fullSMatrix = matrix;
        std::vector<Complex> reference;
        for (bool diagnostics : {false, true}) {
            WcaweOptions options;
            options.order = 2;
            options.checkMoments = true;
            if (diagnostics) options.reportedTrueResidualTolerance = 1.e-3;
            solver.lease = assembler.elementData();
            require(!solver.lease.expired(), "Missing initial element snapshot");
            fem::RunProfile profile;
            fem::ProfileScope scope(profile);
            const auto result = WcaweSweep(project, assembler, modes, options).run(grid, ctx);
            require(profile.elementIntegration.calls == 0 && profile.affineAssembly.calls == 1
                    && profile.frequencyAssembly.calls == 1, "WCAWE repeated the expansion assembly");
            require(profile.wcaweSampleResidual.calls == (diagnostics ? grid.size() * (matrix ? 2 : 1) : 0),
                    "Missing true residuals after releasing the element cache");
            std::vector<Complex> values;
            for (const auto& point : result.matrixPoints) {
                values.insert(values.end(), point.values.begin(), point.values.end());
            }
            for (const auto& point : result.points) values.insert(values.end(), {point.s11, point.s21});
            if (!diagnostics) reference = values;
            require(values.size() == grid.size() * (matrix ? 4 : 2) && reference == values,
                    "Residual sampling changed the WCAWE scattering coefficients");
        }
    }
}

namespace {
#if defined(BPFEM_USE_MKL) || defined(BPFEM_USE_MUMPS)
struct BatchWidthScope {
    static constexpr const char* key = "BPFEM_WCAWE_BATCH_WIDTH";
    const std::string previous = fem::detail::environmentValue(key);
#ifdef _MSC_VER
    static int set(const char* value) { return _putenv_s(key, value); }
    ~BatchWidthScope() { set(previous.c_str()); }
#else
    const bool present = std::getenv(key) != nullptr;
    static int set(const char* value) { return setenv(key, value, 1); }
    ~BatchWidthScope() { if (present) set(previous.c_str()); else unsetenv(key); }
#endif
};
#endif

struct GroupReports final : fem::sweep::SweepOutputSink {
    using Report = fem::fastsweep::FastSweepDiagnostics;
    mutable std::vector<Report> columns;
    mutable Report summary;
    void diagnostics(const Report& report, std::optional<std::size_t> i, fem::Logger*) const override {
        if (!i) summary = report;
        else {
            require(*i == columns.size(), "WCAWE column reports out of order");
            columns.push_back(report);
        }
    }
};

void checkModalWcawe() {
    using namespace fem::sweep;
    const auto mesh = makeTfeGuide();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {1});
    fem::ProjectDefinition project;
    // Unit columns must not inherit this non-unit, phased project excitation.
    project.ports = {{2, 20, 1, true, 2.5, 47.}, {8, 10, 1}};
    for (const auto& port : project.ports) modes.setMultiMode(port.faceId, builder.build(port.faceId));
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver reference;
    std::ostringstream console;
    fem::Logger log(console);
    SweepContext direct{project, assembler, modes, extractor, reference, log, {}};
    direct.fullSMatrix = direct.modalTfe = true;
    const std::vector<double> grid{9.999e9, 10.e9, 10.001e9};
    const auto expected = DirectSweep{}.run(grid, direct);

    InexactExpansion solver;
    SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
    ctx.fullSMatrix = ctx.modalTfe = true;
    WcaweOptions oversized;
    oversized.order = (std::numeric_limits<int>::max)();
    require(rejects<std::overflow_error>([&] {
        WcaweSweep invalid(project, assembler, modes, oversized);
    }), "WCAWE accepted an unrepresentable fixed-stride U matrix");
    const auto reports = std::make_shared<GroupReports>();
    ctx.outputSink = reports;
    ctx.wantsMatrixField = [](auto, auto) { return true; };
    std::vector<std::vector<Complex>> lifted;
    ctx.onMatrixFieldSolved = [&](auto incident, auto f, const auto& x) {
        require(x.size() == topology.edgeCount(), "Modal WCAWE exported compact coordinates as a field");
        lifted.push_back(extractor.extractMatrixColumn(f, incident, x));
    };
    WcaweOptions options;
    options.order = 4;
    options.residualDiagnostics = true;
    const auto result = WcaweSweep(project, assembler, modes, options).run(grid, ctx);
    require(solver.preparations == 1 && lifted.size() == 6 && result.matrixPoints.size() == grid.size(),
            "Modal WCAWE must share one factorization and solve both columns");
    require(reports->columns.size() == 2 && reports->summary.wcaweLinearSolves.size() == 2,
            "Modal WCAWE missing per-column diagnostics");
    for (std::size_t j = 0; j < 2; ++j) {
        const auto& solves = reports->summary.wcaweLinearSolves[j].solves;
        require(solves.size() == 4 && reports->columns[j].residualSamples.size() == grid.size(),
                "Modal WCAWE did not check every RHS and frequency");
        for (const auto& solve : solves)
            require(solve.finalResidual <= 1.e-10, "Modal WCAWE accepted an inaccurate RHS");
        for (std::size_t k = 0; k < grid.size(); ++k) {
            const auto& s = result.matrixPoints[k].values;
            for (std::size_t i = 0; i < 2; ++i) {
                requireNear(s.at(2*j+i), expected.matrixPoints[k].values.at(2*j+i), 1.e-9,
                            "Modal WCAWE did not reproduce the restricted-trace direct solution");
                requireNear(lifted[j*grid.size()+k].at(i), s.at(2*j+i), 1.e-10,
                            "Modal WCAWE field scaling or ordering disagrees with scattering");
            }
        }
        const auto& middle = reports->columns[j].residualSamples[1];
        require(middle.trueRelative && *middle.trueRelative < 1.e-10 &&
                middle.taylorRelative && *middle.taylorRelative < 1.e-10,
                "Modal WCAWE sampled the wrong equation at the expansion point");
    }
    // No retained K or global field map. This is the production S-only path.
    options.residualDiagnostics = false;
    auto checkPortsOnly = [&](auto& backend) {
        SweepContext ports{project, assembler, modes, extractor, backend, log, {}};
        ports.fullSMatrix = ports.modalTfe = true;
        const auto stats = std::make_shared<GroupReports>();
        ports.outputSink = stats;
        const auto scattering = WcaweSweep(project, assembler, modes, options).run(grid, ports);
        require(stats->summary.wcaweLinearSolves.size() == 2 && stats->summary.residualSamples.empty(),
                "Modal WCAWE lost expansion solve diagnostics without sampled residuals");
        for (const auto& column : stats->summary.wcaweLinearSolves) {
            require(column.solves.size() == 4, "Missing modal WCAWE expansion RHS");
            for (const auto& rhs : column.solves)
                require(rhs.finalResidual <= 1.e-10, "Inaccurate modal WCAWE backsolve");
        }
        for (std::size_t k = 0; k < grid.size(); ++k)
            for (std::size_t i = 0; i < 4; ++i)
                requireNear(scattering.matrixPoints.at(k).values.at(i), result.matrixPoints[k].values[i],
                            1.e-10, "Modal WCAWE storage release changed scattering");
    };
    checkPortsOnly(reference);
#ifdef BPFEM_USE_MKL
    fem::linalg::PardisoBackend pardiso;
    checkPortsOnly(pardiso);
    require(pardiso.factorizationStatistics().numericFactorizationCount == 1,
            "Modal WCAWE repeated the PARDISO factorization");
#endif
#ifdef BPFEM_USE_MUMPS
    fem::linalg::MumpsBackend mumps(fem::linalg::MumpsMode::InCore, 0.);
    checkPortsOnly(mumps);
    require(mumps.factorizationStatistics().numericFactorizationCount == 1,
            "Modal WCAWE repeated the MUMPS factorization");
#endif
    ctx.fullSMatrix = false;
    bool rejected = false;
    try { WcaweSweep(project, assembler, modes, options).run(grid, ctx); }
    catch (const std::invalid_argument&) { rejected = true; }
    require(rejected, "Modal WCAWE silently switched to ordinary legacy port loading");
}

#if defined(BPFEM_USE_MKL) || defined(BPFEM_USE_MUMPS)
void testThreePortGroup() {
    using namespace fem::sweep;
    BatchWidthScope scope;
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.ports = {{2, 10, 1}, {8, 20, 1}, {13, 30, 1}};
    for (int i = 0; i < 3; ++i) {
        const auto face = project.ports[i].faceId;
        auto mode = makePortMode(face, topology.edgeZeroDofForNodes(1, i + 2));
        mode.cutoffWavenumberSquared = 50. * (i + 1);
        modes.setPrecomputed(face, std::move(mode));
    }
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    const std::vector<double> grid{.98e9, 1.e9, 1.02e9};
    auto verify = [&](auto makeBackend) {
        SweepResult serial;
        for (bool request : {false, true}) {
            require(scope.set(request ? "4" : "1") == 0, "Cannot set test batch width");
            auto solver = makeBackend();
            SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
            auto reports = std::make_shared<GroupReports>();
            ctx.outputSink = reports;
            ctx.fullSMatrix = true;
            std::size_t fields = 0;
            ctx.wantsMatrixField = [](auto, auto) { return true; };
            ctx.onMatrixFieldSolved = [&](auto i, auto f, const auto& x) {
                require(i == fields / 3 && f == grid.at(fields % 3) && !x.empty(), "WCAWE field callback order");
                ++fields;
            };
            WcaweOptions options;
            options.order = 3;
            auto result = WcaweSweep(project, assembler, modes, options).run(grid, ctx);
            const bool paired = request && solver.supportsCheckedBatch();
            const auto stats = solver.factorizationStatistics();
            const bool traces = solver.supportsResidualCorrection();
            require(reports->summary.wcaweLinearSolves.size() == (traces ? 3u : 0u),
                    "WCAWE summary lost, duplicated or invented column diagnostics");
            require(stats.numericFactorizationCount == 1 && stats.factorizedRhsSolveCount == 9 &&
                    stats.factorizedSolveCallCount == (paired ? 6 : 9) && stats.batchRhsMax == (paired ? 2 : 1),
                    "WCAWE lost its scalar tail or changed the number of RHS solves");
            require(reports->columns.size() == 3 && fields == 9 && result.matrixPoints.size() == 3 &&
                    reports->summary.factorizedSolveCallCount == stats.factorizedSolveCallCount &&
                    reports->summary.batchRhsMax == stats.batchRhsMax && reports->summary.factorizedRhsSolveCount == 9,
                    "WCAWE lost a column or double-counted shared solves");
            for (std::size_t i = 0; i < 3; ++i) {
                const auto& d = reports->columns[i];
                require(d.wcaweLinearSolves.size() == (traces ? 1u : 0u), "WCAWE wrong column trace count");
                if (traces) {
                    const auto& column = d.wcaweLinearSolves.front();
                    const auto& summary = reports->summary.wcaweLinearSolves[i];
                    require(column.incidentChannel == i + 1 && summary.incidentChannel == i + 1 &&
                            column.solves.size() == 3 && summary.solves.size() == 3,
                            "WCAWE batch lost its channel or RHS index");
                    for (const auto& solve : summary.solves) {
                        require(!solve.momentCheck && solve.refinementSteps == 0 &&
                                solve.initialResidual == solve.finalResidual && solve.finalResidual <= 1.e-10,
                                "WCAWE accepted RHS recorded a spurious correction");
                    }
                }
                require(d.romDimension == 3 && d.factorizedRhsSolveCount == 3 && d.factorizedSolveCallCount == 3 &&
                        d.batchRhsMax == (paired && i < 2 ? 2 : 1), "Incorrect WCAWE column statistics");
                if (request) {
                    for (std::size_t j = 0; j < 9; ++j) {
                        require(std::abs(result.matrixPoints[i].values.at(j) - serial.matrixPoints[i].values.at(j))
                                < 1.e-10, "WCAWE batch changed complex scattering or incident order");
                    }
                }
            }
            if (!request) serial = std::move(result);
        }
    };
#ifdef BPFEM_USE_MKL
    verify([] { return fem::linalg::PardisoBackend{}; });
#endif
#ifdef BPFEM_USE_MUMPS
    verify([] { return fem::linalg::MumpsBackend(fem::linalg::MumpsMode::InCore, 0.); });
#endif
}
#endif
}  // namespace

// 验证 U 对角 breakdown 后立即停止，不允许跳过失败列继续访问下一阶 P_U。
void testWcaweBreakdownStopsRecurrence() {
    checkExpansionStorage();
    checkModalWcawe();
#if defined(BPFEM_USE_MKL) || defined(BPFEM_USE_MUMPS)
    testThreePortGroup();
#endif
    int solveCount = 0;
    fem::fastsweep::PolynomialWcaweModel model;
    model.fullDimension = 3;
    model.matrixDegree = 1;
    model.rhsDegree = 0;
    model.applyA0 = [](const std::vector<Complex>& vector) { return vector; };
    model.applyHigherOrder = {
        [](const std::vector<Complex>& vector) { return vector; }
    };
    model.rhsCoefficientAt = [](std::size_t order) {
        return order == 0
            ? std::vector<Complex>{Complex(1.0, 0.0), Complex(0.0, 0.0),
                                   Complex(0.0, 0.0)}
            : std::vector<Complex>(3, Complex(0.0, 0.0));
    };
    fem::fastsweep::WcaweBuildOptions options;
    options.requestedOrder = 4;
    options.breakdownTolerance = 1.0e-13;
    const auto result = fem::fastsweep::PolynomialWcaweRecurrence::build(
        model,
        [&](const std::vector<Complex>& rhs) {
            ++solveCount;
            return rhs;
        },
        options);
    require(result.achievedOrder == 1,
            "WCAWE breakdown retained a dependent candidate");
    require(result.terminationReason
                == fem::fastsweep::WcaweTerminationReason::
                    NearSingularUpperTriangularFactor,
            "WCAWE breakdown termination reason mismatch");
    require(solveCount == 2,
            "WCAWE continued solving after the first breakdown");

    using namespace fem::fastsweep;
    using Vector = std::vector<Complex>;
    using fem::sweep::wcawe::batchWidth;
    require(batchWidth(4, 504968, 16) == 4 && batchWidth(4, 800000, 16) == 2 &&
            batchWidth(4, 2000000, 16) == 1 && batchWidth(2, 100, 12) == 2 &&
            batchWidth(4, 100, std::numeric_limits<std::size_t>::max()) == 1,
            "WCAWE failed to bound additional full-vector storage");
    auto shifted = model;
    shifted.applyHigherOrder = {[](const Vector& x) { return Vector{0., x[0], x[1]}; }};
    const auto serial = PolynomialWcaweRecurrence::build(shifted, shifted.applyA0, options);
    std::vector<std::vector<std::size_t>> visits;
    const auto results = WcaweGroup::build({model, shifted}, options, [&](const auto& active, const auto& rhs) {
        visits.push_back(active);
        std::vector<WcaweSolvedCandidate> answers;
        for (const auto& x : rhs) answers.push_back({x, x});
        return answers;
    });
    require(visits == std::vector<std::vector<std::size_t>>{{0,1},{0,1},{1},{1}},
            "A stopped column persisted or interrupted another independent recurrence");
    require(results.size() == 2 && results[0].basis == result.basis && results[1].basis == serial.basis &&
            results[0].upperTriangularU == result.upperTriangularU && results[1].upperTriangularU == serial.upperTriangularU &&
            results[1].terminationReason == WcaweTerminationReason::HappyBreakdown,
            "Grouped recurrence mixed independent bases or changed breakdown");
    const auto bad = WcaweGroup::build({model, shifted}, options, [](const auto&, const auto& rhs) {
        std::vector<WcaweSolvedCandidate> answers;
        for (const auto& x : rhs) answers.push_back({x, x});
        if (answers.size() == 2) answers[1].checkedProduct[0] += 1.;
        return answers;
    });
    require(bad[0].basis == result.basis && bad[1].terminationReason == WcaweTerminationReason::ToleranceExceeded,
            "A failed residual was ignored or attributed to another column");
}

}  // namespace fastsweep_tests
