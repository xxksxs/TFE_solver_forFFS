#include "Checks.hpp"
#include "WaveguideFixture.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/sweep/alps/AlpsSweep.hpp"

#include "bpfem/fastsweep/LanczosPadeModel.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/sweep/alps/BlockLanczos.hpp"

#include <cmath>
#include <cstddef>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fastsweep_tests {

#ifdef BPFEM_USE_MKL
static void testAlpsFullProjection() {
    const auto mesh = makeWavePortTestMesh();
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    auto input = makePortMode(10, topology.edgeZeroDofForNodes(1, 2));
    auto output = makePortMode(20, topology.edgeZeroDofForNodes(1, 3));
    input.cutoffWavenumberSquared = 210.;
    output.cutoffWavenumberSquared = 160.;
    modes.setPrecomputed(10, input);
    modes.setPrecomputed(20, output);
    fem::ProjectDefinition project;
    project.ports = {{2, 10, 1, true, 0.3, 42.}, {8, 20, 1}};
    project.sweep.startHz = .8e9;
    project.sweep.endHz = 1.2e9;
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extract(project, modes);
    DenseReferenceSolver solver;
    fem::sweep::AlpsOptions options;
    options.fullProjection = true;
    options.order = 3;
    fem::sweep::AlpsSweep alps(project, assembler, modes, options);
    alps.buildOffline(1.e9, solver, {});
    require(solver.solveCount <= 6, "ALPS block method exceeded two RHS per block");
    for (double frequency : {.8e9, 1.e9, 1.2e9}) {
        std::vector<Complex> rhs;
        const auto matrix = assembler.assemble(frequency, rhs);
        const auto direct = extract.extract(frequency, solver.solve(matrix, rhs, {}).field);
        const auto actual = alps.evaluate(frequency);
        requireNear(actual.s11, direct.s11, 1.e-9, "ALPS restored reflection differs from Direct");
        requireNear(actual.s21, direct.s21, 1.e-9, "ALPS restored transmission differs from Direct");
        const auto field = alps.reconstructField(frequency);
        const auto image = matrix.multiply(field);
        for (std::size_t i = 0; i < rhs.size(); ++i)
            requireNear(image[i], rhs[i], 1.e-8, "ALPS full field violates reference equation");
    }
    options.fullProjection = false;
    options.projectedPade = true;
    options.order = 2;
    fem::sweep::AlpsSweep corrected(project, assembler, modes, options);
    corrected.buildOffline(1.e9, solver, {});
    const auto center = corrected.evaluate(1.e9);
    requireNear(center.s11, alps.evaluate(1.e9).s11, 1.e-9, "Projected Pade lost expansion point");
    const auto lifted = extract.extract(.8e9, corrected.reconstructField(.8e9));
    requireNear(corrected.evaluate(.8e9).s21, lifted.s21, 1.e-10, "Projected S21 uses another field");
    std::ostringstream logText;
    fem::Logger log(logText);
    const fem::sweep::SweepContext context{project, assembler, modes, extract, solver, log, {}};
    const auto projected = alps.run({.8e9, 1.e9, 1.2e9}, context);
    requireNear(projected.points.at(1).s11, center.s11, 1.e-9, "ALPS run changed center response");
    options.projectedPade = false;
    fem::sweep::AlpsSweep original(project, assembler, modes, options);
    original.run({.8e9, 1.e9, 1.2e9}, context);
    for (const auto* tag : {"pade_factorized", "pade_input", "pade_output",
                            "block_factorized", "block_basis", "projection_ready"}) {
        require(logText.str().find(tag) != std::string::npos, "Missing ALPS working set snapshot");
    }
    // Invalid run requests must not expose the preceding projection to the caller.
    bool rejected = false;
    try {
        (void)alps.run({}, context);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected && !alps.ready() && alps.dimension() == 0 && alps.retainedColumns() == 0,
            "ALPS exposed stale projection after failed rebuild");
    require(alps.buildOffline(1.e9, solver, {}) > 0, "ALPS could not recover after a rejected sweep");
}

// A1 q = lambda A0 q, lambda = 2 / ((f/f0)^2 - 1).
// The two port starts couple to disjoint pairs. Scalar Lanczos from port 1
// would miss two of the four poles even if continued to exact breakdown.
static void testAlpsPencil() {
    using namespace fem::fastsweep;
    using Vector = std::vector<Complex>;
    using Block = std::vector<Vector>;
    const double target[] = {8., 9.5, 10.5, 12.};
    Vector a0;
    for (double f : target) a0.emplace_back(((f / 10.) * (f / 10.) - 1.) / 2., 0.);
    const auto A = [&](Vector x) {
        for (int i = 0; i < 4; ++i) x[i] *= a0[i];
        return x;
    };
    const auto B = [](const Vector& x) { return x; };
    const auto solve = [&](Block columns) {
        for (auto& x : columns) for (int i = 0; i < 4; ++i) x[i] /= a0[i];
        return columns;
    };
    const Block ports{{1., 1., 0., 0.}, {0., 0., 1., 1.}};
    const auto fixed = buildBlockLanczos(ports, A, B, solve, {10., 9., 11., 1, 1.e-12, false});
    require(fixed.steps == 1 && fixed.basis.size() == 2 && fixed.converged == 0,
            "Fixed ALPS block budget or eigen-residual is incorrect");
    const auto result = buildBlockLanczos(ports, A, B, solve, {10., 9., 11., 6, 1.e-12, true});
    require(result.steps == 2 && result.basis.size() == 4 && result.converged == 4,
            "Adaptive ALPS failed to capture both coupled spectral pairs");
    require(result.reason == "converged_frequency_bracket", "ALPS did not certify covered band");
    for (int i = 0; i < 4; ++i) {
        requireNear(result.frequenciesHz.at(i), target[i], 1.e-11, "Wrong ALPS frequency map");
        require(result.residuals.at(i) < 1.e-11, "Wrong full ALPS eigen-residual");
    }
    const auto limited = buildBlockLanczos(ports, A, B, solve, {10., 9., 11., 1, 1.e-12, true});
    require(limited.reason == "block_limit", "ALPS reported coverage before eigen-convergence");
    const auto selected = buildBlockLanczos(ports, A, B, solve,
        {10., 9., 11., 2, 1.e-12, false, true});
    require(selected.basis.size() == 2, "Ritz selection retained out-of-band vectors");
    for (const auto& v : selected.basis) {
        require(std::abs(v[0]) + std::abs(v[3]) <= 1.e-10 * norm2(v),
                "ALPS selected a direction outside the requested interval");
    }
    for (auto o : {BlockLanczosOptions{10., 9., 11., 1, 1.e-12, true, true},
                   BlockLanczosOptions{10., 9.8, 10.2, 2, 1.e-12, false, true}}) {
        bool rejected = false;
        try { (void)buildBlockLanczos(ports, A, B, solve, o); }
        catch (const std::runtime_error& e) {
            rejected = std::string(e.what()).find("ALPS Ritz selection") != std::string::npos;
        }
        require(rejected, "ALPS silently substituted a non-Ritz model");
    }
}
#endif

// 验证二阶双边 Lanczos 在完整二维空间中精确恢复传递函数和状态。
void testLanczosPadeModel() {
#ifdef BPFEM_USE_MKL
    testAlpsPencil();
    testAlpsFullProjection();
#endif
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
