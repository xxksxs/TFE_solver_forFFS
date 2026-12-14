#include "Checks.hpp"

#include "bpfem/fastsweep/LanczosPadeModel.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fastsweep_tests {

// 验证二阶双边 Lanczos 在完整二维空间中精确恢复传递函数和状态。
void testLanczosPadeModel() {
    using Vector = std::vector<Complex>;
    auto applyRight = [](const Vector& x) {
        return Vector{
            Complex(0.2, 0.0) * x[0] + Complex(0.1, 0.0) * x[1],
            Complex(-0.4, 0.0) * x[0] + Complex(0.3, 0.0) * x[1]
        };
    };
    auto applyTranspose = [](const Vector& x) {
        return Vector{
            Complex(0.2, 0.0) * x[0] + Complex(-0.4, 0.0) * x[1],
            Complex(0.1, 0.0) * x[0] + Complex(0.3, 0.0) * x[1]
        };
    };
    const Vector rightStart = {Complex(1.0, 0.0), Complex(2.0, 0.0)};
    const Vector output = {Complex(0.7, 0.0), Complex(-0.4, 0.0)};

    fem::fastsweep::LanczosPadeModel model;
    model.build(rightStart, output, applyRight, applyTranspose, 2, 1.0e-13);
    const Complex parameter(0.35, 0.0);
    Vector exact = rightStart;
    std::vector<Complex> system = {
        Complex(1.0 - 0.35 * 0.2, 0.0), Complex(-0.35 * 0.1, 0.0),
        Complex(0.35 * 0.4, 0.0), Complex(1.0 - 0.35 * 0.3, 0.0)
    };
    require(fem::fastsweep::denseSolve(system, exact, 2),
            "Lanczos reference solve failed");
    const Complex expected = output[0] * exact[0] + output[1] * exact[1];
    requireNear(model.evaluate(parameter), expected, 1.0e-11,
                "Lanczos-Pade transfer mismatch");
    const auto reconstructed = model.reconstruct(parameter);
    requireNear(reconstructed[0], exact[0], 1.0e-11,
                "Lanczos-Pade state component 0 mismatch");
    requireNear(reconstructed[1], exact[1], 1.0e-11,
                "Lanczos-Pade state component 1 mismatch");
    require(model.dimension() == 2, "Lanczos-Pade dimension mismatch");
    require(model.biorthogonalityError() < 1.0e-11,
            "Lanczos biorthogonality error too large");
}

// 验证标准三项递推的双正交性、投影三对角性和前 2q 阶矩匹配。
void testStandardBilateralLanczosInvariants() {
    using Vector = std::vector<Complex>;
    const std::vector<Complex> matrix = {
        {0.20, 0.01}, {0.10, -0.02}, {-0.05, 0.01}, {0.03, 0.00},
        {-0.40, 0.03}, {0.30, 0.00}, {0.08, -0.01}, {-0.02, 0.01},
        {0.07, 0.00}, {-0.09, 0.02}, {0.25, -0.02}, {0.11, 0.00},
        {-0.01, 0.01}, {0.06, 0.00}, {-0.12, 0.03}, {0.18, -0.01}
    };
    auto applyRight = [&](const Vector& x) {
        Vector out(4, Complex(0.0, 0.0));
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                out[static_cast<std::size_t>(i)] +=
                    matrix[static_cast<std::size_t>(i * 4 + j)]
                    * x[static_cast<std::size_t>(j)];
            }
        }
        return out;
    };
    auto applyTranspose = [&](const Vector& x) {
        Vector out(4, Complex(0.0, 0.0));
        for (int i = 0; i < 4; ++i) {
            for (int j = 0; j < 4; ++j) {
                out[static_cast<std::size_t>(i)] +=
                    matrix[static_cast<std::size_t>(j * 4 + i)]
                    * x[static_cast<std::size_t>(j)];
            }
        }
        return out;
    };
    const Vector rightStart = {{1.0, 0.1}, {2.0, -0.2}, {-1.0, 0.3}, {0.5, 0.0}};
    const Vector output = {{0.7, 0.0}, {-0.4, 0.1}, {0.2, -0.1}, {0.3, 0.0}};

    fem::fastsweep::LanczosPadeModel model;
    constexpr int q = 3;
    model.build(rightStart, output, applyRight, applyTranspose, q,
                1.0e-13, true, true);
    require(model.dimension() == q, "Standard Lanczos dimension mismatch");
    require(model.biorthogonalityError() < 1.0e-11,
            "Standard Lanczos W^T V error too large");
    require(model.recurrenceResidual() < 1.0e-11,
            "Standard Lanczos recurrence residual too large");
    require(model.validateMomentMatching(applyRight, 2 * q) < 1.0e-11,
            "Standard Lanczos 2q moment matching failed");

    const auto& rightBasis = model.rightBasis();
    const auto& leftBasis = model.leftBasis();
    const auto& reduced = model.reducedOperator();
    for (int i = 0; i < q; ++i) {
        for (int j = 0; j < q; ++j) {
            const Complex projected = fem::fastsweep::bilinear(
                leftBasis[static_cast<std::size_t>(i)],
                applyRight(rightBasis[static_cast<std::size_t>(j)]));
            requireNear(projected, reduced[static_cast<std::size_t>(i * q + j)],
                        1.0e-11, "Standard Lanczos T=W^TGV mismatch");
        }
    }
#ifdef BPFEM_USE_MKL
    require(model.poleResidueReady(), "Pole-residue decomposition was not enabled");
    require(model.poleResidueReconstructionError() < 1.0e-12,
            "Pole-residue reconstruction error too large");
#endif
}

// 验证 happy breakdown、保留有效前缀，以及拒绝投影失效的 look-ahead。
void testLanczosBreakdownPaths() {
    using Vector = std::vector<Complex>;
    const Vector start = {Complex(1.0, 0.0), Complex(0.0, 0.0), Complex(0.0, 0.0)};
    const Vector output = start;

    auto identity = [](const Vector& x) { return x; };
    fem::fastsweep::LanczosPadeModel happy;
    happy.build(start, output, identity, identity, 3, 1.0e-13);
    require(happy.breakdownDetected() && happy.happyBreakdown(),
            "Happy breakdown was not identified");
    require(happy.dimension() == 1, "Happy breakdown retained an invalid column");

    const std::vector<Complex> failedMatrix = {
        0.0, 0.0, 1.0,
        1.0, 0.0, 0.0,
        0.0, 0.0, 0.0
    };
    auto multiply = [](const std::vector<Complex>& matrix,
                       const Vector& x,
                       bool transpose) {
        Vector out(3, Complex(0.0, 0.0));
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                const int index = transpose ? j * 3 + i : i * 3 + j;
                out[static_cast<std::size_t>(i)] +=
                    matrix[static_cast<std::size_t>(index)] * x[static_cast<std::size_t>(j)];
            }
        }
        return out;
    };
    fem::fastsweep::LanczosPadeModel failed;
    failed.build(start, output,
                 [&](const Vector& x) { return multiply(failedMatrix, x, false); },
                 [&](const Vector& x) { return multiply(failedMatrix, x, true); },
                 3, 1.0e-13);
    require(failed.breakdownDetected() && !failed.happyBreakdown(),
            "Ordinary coupling breakdown was not identified");
    require(failed.lookAheadCount() == 1, "Failed look-ahead count mismatch");
    require(failed.ready() && failed.dimension() == 1,
            "Failed look-ahead did not retain its usable prefix");
    requireNear(failed.evaluate(0.2), 1.0, 1.0e-12,
                "Failed look-ahead changed the usable prefix transfer");

    const std::vector<Complex> cycleMatrix = {
        0.0, 0.0, 1.0,
        1.0, 0.0, 0.0,
        0.0, 1.0, 0.0
    };
    // Its first two columns give T = W^T G V. A third column violates
    // off-tridiagonal entries even though the first look-ahead step passed.
    const std::vector<Complex> offTridiagonalMatrix = {
        0.0, 0.0, 1.0,
        1.0, 0.5, 0.0,
        0.0, 0.2, 0.5
    };
    const auto buildModel = [&](fem::fastsweep::LanczosPadeModel& model,
                                const std::vector<Complex>& matrix, int order, bool paired) {
        const auto applyRight = [&](const Vector& x) { return multiply(matrix, x, false); };
        const auto applyTranspose = [&](const Vector& x) { return multiply(matrix, x, true); };
        if (paired) {
            model.buildPaired(start, output, applyRight, [&](const Vector& right, const Vector& left) {
                return std::make_pair(applyRight(right), applyTranspose(left));
            }, order, 1.0e-13);
        } else {
            model.build(start, output, applyRight, applyTranspose, order, 1.0e-13);
        }
    };
    const auto expectRejection = [&](const std::vector<Complex>& matrix, int order, bool paired) {
        fem::fastsweep::LanczosPadeModel invalid;
        bool rejected = false;
        try {
            buildModel(invalid, matrix, order, paired);
        } catch (const std::runtime_error& error) {
            rejected = std::string(error.what()).find("look-ahead projection check failed") != std::string::npos;
        }
        require(rejected, "Lanczos look-ahead with invalid W^T G V must be rejected");
        require(invalid.lookAheadCount() == 1 && invalid.breakdownDetected(),
                "Rejected look-ahead diagnostics were lost");
        require(!invalid.ready() && invalid.dimension() == 0 && !invalid.poleResidueReady(),
                "Rejected look-ahead left a usable model");
    };
    for (const bool paired : {false, true}) {
        expectRejection(cycleMatrix, 2, paired);
        expectRejection(offTridiagonalMatrix, 3, paired);

        fem::fastsweep::LanczosPadeModel consistentProjection;
        buildModel(consistentProjection, offTridiagonalMatrix, 2, paired);
        require(consistentProjection.ready() && consistentProjection.lookAheadCount() == 1
                    && consistentProjection.dimension() == 2,
                "Look-ahead with a consistent projection was rejected");
        requireNear(consistentProjection.reducedOperator()[2], std::sqrt(0.2), 1.0e-13,
                    "Look-ahead changed the projected subdiagonal");
    }
}

}  // namespace fastsweep_tests
