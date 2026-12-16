#include "Checks.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/fastsweep/PolynomialWcaweRecurrence.hpp"
#include "bpfem/fastsweep/UpperTriangularBlockAction.hpp"
#include "bpfem/fastsweep/WellConditionedBasisBuilder.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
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

void testWellConditionedBasisBuilder() {
    fem::fastsweep::WellConditionedBasisBuilder builder;
    builder.reset(2, 1.0e-14, 2);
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
}

void testPolynomialWcaweRecurrence() {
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

// 验证 U 对角 breakdown 后立即停止，不允许跳过失败列继续访问下一阶 P_U。
void testWcaweBreakdownStopsRecurrence() {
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
}

}  // namespace fastsweep_tests
