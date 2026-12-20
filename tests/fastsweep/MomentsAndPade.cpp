#include "Checks.hpp"
#include "BoundaryChecks.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/PadeApproximant.hpp"
#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace fastsweep_tests {

static void testVectorDimensions() {
    using namespace fem::fastsweep;
    const std::vector<Complex> x{1., 2.};
    require(rejects<std::invalid_argument>([&] { bilinear({1.}, x); }), "Truncated bilinear product");
    require(rejects<std::invalid_argument>([&] { hdot({1.}, x); }), "Truncated Hermitian product");
    std::vector<Complex> w{1.};
    require(rejects<std::invalid_argument>([&] { modifiedGramSchmidt(w, {x}); }), "MGS accepted a ragged basis");
}

static void testVectorBoundaries() {
    using namespace fem::fastsweep;
    // Both 3-4-5 norms are representable, but their squared norms are not.
    for (const double scale : {1.e200, 1.e-200}) {
        const double length = norm2({Complex(3. * scale, 4. * scale)});
        require(std::isfinite(length) && std::abs(length / scale - 5.) < 1.e-14,
                "ROM norm overflowed or underflowed on a representable 3-4-5 vector");
    }
}

static void testNonfiniteGram() {
    const double nan = std::numeric_limits<double>::quiet_NaN();
    require(!std::isfinite(fem::fastsweep::orthogonalityError({{nan}})), "A NaN Gram entry cannot mean zero error");
}

static void testNonfiniteMoments() {
    using Recurrence = fem::fastsweep::PolynomialMomentRecurrence;
    const auto broken = [](const std::vector<Complex>&) {
        return std::vector<Complex>{std::numeric_limits<double>::infinity()};
    };
    require(rejects<std::runtime_error>([&] {
        Recurrence::generatePolynomialMoments({{1.}}, {}, broken);
    }), "Nonfinite polynomial moment accepted");
    const auto unchanged = [](const auto& x) { return x; };
    require(rejects<std::runtime_error>([&] {
        Recurrence::generatePolynomialMoments({{1.}, {0.}}, {broken}, unchanged);
    }), "Nonfinite polynomial coefficient applied");
    const fem::SparseMatrix mass(1);
    require(rejects<std::runtime_error>([&] {
        Recurrence::generateFirstOrderMassMoments(mass, {1.}, 1, broken);
    }), "Nonfinite first-order mass moment accepted");
}

void testPolynomialMomentRecurrence() {
    testVectorDimensions();
    testVectorBoundaries();
    testNonfiniteGram();
    testNonfiniteMoments();
    std::vector<std::vector<Complex>> rhs = {
        {Complex(1.0, 0.0)},
        {Complex(0.0, 0.0)},
        {Complex(0.0, 0.0)}
    };
    std::vector<fem::fastsweep::PolynomialMomentRecurrence::LinearOperator> ops;
    ops.push_back([](const std::vector<Complex>& x) {
        return std::vector<Complex>{x[0]};
    });
    auto solve = [](const std::vector<Complex>& b) {
        return std::vector<Complex>{b[0] / Complex(2.0, 0.0)};
    };

    const auto moments =
        fem::fastsweep::PolynomialMomentRecurrence::generatePolynomialMoments(rhs, ops, solve);
    require(moments.size() == 3, "PolynomialMomentRecurrence returned wrong count");
    requireNear(moments[0][0], Complex(0.5, 0.0), 1.0e-14, "moment 0 mismatch");
    requireNear(moments[1][0], Complex(-0.25, 0.0), 1.0e-14, "moment 1 mismatch");
    requireNear(moments[2][0], Complex(0.125, 0.0), 1.0e-14, "moment 2 mismatch");
}

// 用中心有限差分验证 P1 线性化的 A1*x 与 b1 导数符号和尺度。
void testLosslessP1FiniteDifference() {
    fem::FEMAssembler::AffineSystem affine;
    affine.M = fem::SparseMatrix(2);
    affine.M.add(0, 0, Complex(2.0, 0.0));
    affine.M.add(1, 1, Complex(3.0, 0.0));
    fem::fastsweep::PolynomialPortMomentBuilder::LosslessLinearization linearization;
    linearization.matrixAtExpansion = fem::SparseMatrix(2);
    linearization.matrixAtExpansion.add(0, 0, Complex(4.0, 0.0));
    linearization.matrixAtExpansion.add(0, 1, Complex(0.5, 0.0));
    linearization.matrixAtExpansion.add(1, 0, Complex(0.5, 0.0));
    linearization.matrixAtExpansion.add(1, 1, Complex(5.0, 0.0));
    linearization.lambdaScale = 1.7;
    linearization.portAdmittanceFirstCoefficients = {0.25};
    linearization.rhs0 = {Complex(1.0, 0.2), Complex(-0.3, 0.1)};
    linearization.rhs1 = {Complex(0.05, -0.02), Complex(-0.04, 0.03)};
    const std::vector<std::vector<Complex>> portVectors = {
        {Complex(1.0, 0.0), Complex(0.5, 0.0)}
    };
    const std::vector<Complex> x = {Complex(0.7, -0.1), Complex(-0.2, 0.3)};
    const auto derivative =
        fem::fastsweep::PolynomialPortMomentBuilder::applyLosslessFirstOrderMatrix(
            affine, linearization, portVectors, x);
    const auto base = linearization.matrixAtExpansion.multiply(x);
    constexpr double step = 1.0e-6;
    std::vector<Complex> plus(2);
    std::vector<Complex> minus(2);
    for (std::size_t i = 0; i < 2; ++i) {
        plus[i] = base[i] + step * derivative[i];
        minus[i] = base[i] - step * derivative[i];
        const Complex finiteDifference = (plus[i] - minus[i]) / (2.0 * step);
        const double relativeError = std::abs(finiteDifference - derivative[i])
            / std::max(std::abs(derivative[i]), 1.0e-12);
        require(relativeError <= 1.0e-7, "P1 A1*x finite-difference mismatch");

        const Complex rhsPlus = linearization.rhs0[i] + step * linearization.rhs1[i];
        const Complex rhsMinus = linearization.rhs0[i] - step * linearization.rhs1[i];
        const Complex rhsDerivative = (rhsPlus - rhsMinus) / (2.0 * step);
        require(std::abs(rhsDerivative - linearization.rhs1[i])
                    / std::max(std::abs(linearization.rhs1[i]), 1.0e-12) <= 1.0e-7,
                "P1 b1 finite-difference mismatch");
    }
}

void testPadeApproximant() {
    using fem::fastsweep::PadeApproximant;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    require(rejects<std::runtime_error>([&] { PadeApproximant::build({nan}, 0, 0); }),
            "Nonfinite constant Padé moment accepted");
    require(rejects<std::runtime_error>([&] { PadeApproximant::buildBestEffort({1., nan}, 0, 1); }),
            "Nonfinite moment silently became a lower-order Padé model");
    const auto regular = PadeApproximant::buildBestEffort({1., 0., 0.}, 1, 1);
    require(regular.denominatorOrder() == 0 && regular.evaluate(.5) == Complex(1.),
            "A singular finite moment system should retain the lower-order fallback");
    const auto huge = PadeApproximant::build({1., 1.e308}, 1, 0);
    require(rejects<std::runtime_error>([&] { huge.evaluate(2.); }), "Padé returned a nonfinite quotient");
    require(rejects<std::runtime_error>([] {
        PadeApproximant::build({1.}, (std::numeric_limits<int>::max)(), 1);
    }), "Unrepresentable Padé moment count accepted");
    const std::vector<Complex> moments = {
        Complex(1.0, 0.0),
        Complex(2.0, 0.0),
        Complex(4.0, 0.0)
    };
    const auto pade = fem::fastsweep::PadeApproximant::build(moments, 0, 1);
    require(pade.numeratorOrder() == 0, "Pade numerator order mismatch");
    require(pade.denominatorOrder() == 1, "Pade denominator order mismatch");
    requireNear(pade.denominator()[1], Complex(-2.0, 0.0), 1.0e-14,
                "Pade denominator coefficient mismatch");
    requireNear(pade.evaluate(Complex(0.1, 0.0)), Complex(1.25, 0.0), 1.0e-14,
                "Pade evaluation mismatch");

    // [0/2] for 1/(1 - 2t + 3t²). The denominator's first row uses c[-1] = 0.
    const auto subdiagonal = fem::fastsweep::PadeApproximant::build({1.0, 2.0, 1.0}, 0, 2);
    requireNear(subdiagonal.denominator()[1], Complex(-2.0, 0.0), 1.0e-14,
                "Subdiagonal Padé first coefficient mismatch");
    requireNear(subdiagonal.denominator()[2], Complex(3.0, 0.0), 1.0e-14,
                "Subdiagonal Padé second coefficient mismatch");
}

}  // namespace fastsweep_tests
