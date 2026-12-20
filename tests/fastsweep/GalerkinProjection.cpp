#include "WaveguideFixture.hpp"
#include "BoundaryChecks.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/linalg/PardisoBackend.hpp"
#include "bpfem/tfe/ModalSystem.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"
#include "bpfem/sweep/awe/AweSweep.hpp"
#include "bpfem/sweep/MgaweSweep.hpp"
#include "bpfem/sweep/WcaweSweep.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <sstream>
#include <utility>
#include <vector>

namespace fastsweep_tests {

namespace {

void testDenseBatchPivoting() {
    using fem::fastsweep::denseSolveBatch;
    using Vector = std::vector<Complex>;
    const Vector matrix{0., 1., {0., 2.}, 1., 0., 2., 3., 5., 1.};
    const std::vector<Vector> exact{{1., 0., 0.}, {0., 1., 0.}, {0., 0., 1.},
                                    {{1., -1.}, {2., 3.}, {-4., 2.}}};
    for (std::size_t width = 1; width <= exact.size(); ++width) {
        auto a = matrix;
        std::vector<Vector> rhs(width, Vector(3));
        for (std::size_t j = 0; j < width; ++j)
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t k = 0; k < 3; ++k)
                    rhs[j][i] += matrix[i * 3 + k] * exact[j][k];
        double ratio = 0.;
        require(denseSolveBatch(a, rhs, 3, &ratio), "Complex batch solve failed");
        require(std::isfinite(ratio) && ratio >= 1., "Invalid shared LU pivot ratio");
        for (std::size_t j = 0; j < width; ++j)
            for (std::size_t i = 0; i < 3; ++i)
                requireNear(rhs[j][i], exact[j][i], 1.e-12, "Incorrect pivot or RHS column");
    }
    Vector singular{1., 2., 2., 4.};
    std::vector<Vector> columns{{1., 2.}, {2., 1.}};
    require(!denseSolveBatch(singular, columns, 2), "Singular batch accepted");
    Vector a{1., 0., 0., 1.};
    columns[1].pop_back();
    require(!denseSolveBatch(a, columns, 2), "Ragged RHS block accepted");
    columns[1].push_back(std::numeric_limits<double>::infinity());
    require(!denseSolveBatch(a, columns, 2), "Non-finite second column accepted");
}

void testSharedGalerkinColumns() {
    using Model = fem::fastsweep::GalerkinReducedModel;
    using Vector = std::vector<Complex>;
    const fem::Mesh mesh;
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    for (int n = 1; n <= 4; ++n) {
        fem::ProjectDefinition project;
        fem::FEMAssembler::AffineSystem affine;
        affine.K = fem::SparseMatrix(n);
        affine.M = fem::SparseMatrix(n);
        affine.lossless = true;
        std::vector<Vector> basis(n, Vector(n)), ports(n, Vector(n));
        for (int i = 0; i < n; ++i) {
            const int face = 10 + i;
            modes.setPrecomputed(face, makePortMode(face, i));
            // Project drive is intentionally unrelated to the unit incident columns.
            project.ports.push_back({i + 1, face, 1, i == 0, 7., 60.});
            affine.K.add(i, i, 5. + i);
            if (i) affine.K.add(i - 1, i, 2.);
            affine.M.add(i, i, 0.01);
            basis[i][i] = i % 2 ? Complex(0., 1.) : Complex(1.);
            // Virtual ordering is reversed relative to the physical channels.
            const int port = n - 1 - i;
            ports[i][port] = 1.;
            affine.portCoupling.push_back({{port, 1.}});
            affine.portFaceIds.push_back(10 + port);
            affine.projectPortIndex.push_back(port);
            affine.isExcitationMode.push_back(port == 0);
            affine.portCutoffSquared.push_back(0.);
        }
        for (const auto projection : {Model::Projection::Transpose, Model::Projection::Hermitian}) {
            Model shared;
            shared.build(project, affine, modes, basis, ports, projection);
            auto compactAffine = affine;
            Model compact;
            compact.build(project, compactAffine, modes, basis, ports, projection);
            compact.releaseFullOrderStorage();
            compactAffine.K = fem::SparseMatrix{};
            compactAffine.M = fem::SparseMatrix{};
            require(compact.ready() && compact.dimension() == n, "Releasing the basis invalidated the ROM");
            for (const double f : {1.e9, 1.1e9}) {
                const auto all = shared.solveReducedBatch(f);
                const auto reducedOnly = compact.solveReducedBatch(f);
                require(reducedOnly == all, "Basis release changed the reduced solve");
                require(all.size() == project.ports.size(), "Missing Galerkin incident column");
                const double k = 2. * fem::pi * f / fem::c0;
                const double norm = fem::powerNormalizationFactor(modes.solve(10), f);
                for (std::size_t j = 0; j < all.size(); ++j) {
                    Model single;
                    single.build(project, affine, modes, basis, ports, projection, j);
                    const auto reference = single.evaluateMatrixColumn(f);
                    const auto column = shared.matrixColumn(f, j, all[j]);
                    require(compact.matrixColumn(f, j, reducedOnly[j]) == column,
                            "Basis release changed S parameters");
                    const auto field = shared.liftField(all[j]);
                    const auto image = affine.K.multiply(field);
                    require(column.size() == all.size(), "Incomplete Galerkin receive channels");
                    for (std::size_t i = 0; i < all.size(); ++i) {
                        const double unit = i == j ? 1. : 0.;
                        requireNear(image[i] + Complex(-0.01 * k * k, k) * field[i],
                                    Complex(0., 2. * k * norm * unit), 1.e-10, "Incorrect unit RHS");
                        requireNear(column[i], field[i] / norm - unit, 1.e-12, "Incorrect receive projection");
                        requireNear(column[i], reference[i], 1.e-12, "Batch differs from single-column solve");
                    }
                }
            }
            const auto rejects = [](auto operation) {
                try { operation(); } catch (const std::logic_error&) { return true; }
                return false;
            };
            require(rejects([&] { compact.liftField(Vector(n)); }), "Lift accepted after basis release");
            require(rejects([&] { compact.reconstructField(1.e9); }), "Reconstruction accepted after basis release");
            require(rejects([&] { compact.relativeResidual(1.e9); }), "Residual accepted after basis release");
            require(rejects([&] { compact.basisOrthogonalityError(); }), "Missing basis reported as orthogonal");
            require(rejects([&] { std::move(compact).releaseBasis(); }), "Released basis could be consumed");
            compact.build(project, affine, modes, basis, ports, projection);
            require(compact.liftField(Vector(n, 1.)) == shared.liftField(Vector(n, 1.)),
                    "Rebuilt model cannot lift full fields");
        }
    }
}

}  // namespace

void testGalerkinReducedModel() {
    testDenseBatchPivoting();
    testSharedGalerkinColumns();
    fem::ProjectDefinition project;
    project.ports.push_back({1, 10, 1, true, 1.0, 0.0});
    project.ports.push_back({2, 20, 1, false, 0.0, 0.0});

    fem::FEMAssembler::AffineSystem affine;
    affine.K = fem::SparseMatrix(2);
    affine.K.add(0, 0, Complex(1.0, 0.0));
    affine.K.add(1, 1, Complex(1.0, 0.0));
    affine.M = fem::SparseMatrix(2);
    affine.portCoupling = {{{0, 1.0}}, {{1, 1.0}}};
    affine.portCutoffSquared = {0.0, 0.0};
    affine.portFaceIds = {10, 20};
    affine.projectPortIndex = {0, 1};
    affine.isExcitationMode = {true, false};
    affine.lossless = true;

    fem::Mesh mesh;
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver portModeSolver(mesh, topology);
    portModeSolver.setPrecomputed(10, makePortMode(10, 0));
    portModeSolver.setPrecomputed(20, makePortMode(20, 1));

    std::vector<std::vector<Complex>> basis = {
        {Complex(1.0, 0.0), Complex(0.0, 0.0)},
        {Complex(0.0, 0.0), Complex(1.0, 0.0)}
    };
    std::vector<std::vector<Complex>> portVectors = {
        {Complex(1.0, 0.0), Complex(0.0, 0.0)},
        {Complex(0.0, 0.0), Complex(1.0, 0.0)}
    };

    fem::fastsweep::GalerkinReducedModel model;
    const auto* basisStorage = basis.data();
    const auto* columnStorage = basis.front().data();
    model.build(project, affine, portModeSolver, std::move(basis), portVectors);
    require(model.dimension() == 2, "Galerkin ROM dimension mismatch");
    require(model.basisOrthogonalityError() < 1.0e-14,
            "Galerkin basis orthogonality error too large");
    const auto sp = model.evaluate(1.0e9);
    require(std::isfinite(sp.s11.real()) && std::isfinite(sp.s11.imag()),
            "Galerkin S11 is not finite");
    require(std::isfinite(sp.s21.real()) && std::isfinite(sp.s21.imag()),
            "Galerkin S21 is not finite");
    const auto field = model.reconstructField(1.0e9);
    require(field.size() == 2, "Galerkin reconstructed field size mismatch");
    auto copy = model;
    auto moved = std::move(copy);
    require(moved.ready() && moved.reconstructField(1.e9) == field, "Moving Galerkin lost its field");
    require(!copy.ready() && !copy.lastSolveSucceeded() && copy.dimension() == 0 && copy.fullDimension() == 0,
            "Moved-from Galerkin model advertises missing operators");
    require(rejects<std::runtime_error>([&] { copy.solveReduced(1.e9); }) && !copy.lastSolveSucceeded(),
            "Moved-from Galerkin model attempted a reduced solve");
    auto returned = std::move(model).releaseBasis();
    require(!model.ready() && model.dimension() == 0, "Consumed Galerkin model remains usable");
    require(returned.size() == 2 && returned.data() == basisStorage && returned.front().data() == columnStorage,
            "Adaptive projection copied the full basis");
    model.build(project, affine, portModeSolver, std::move(returned), portVectors);
    require(model.reconstructField(1.0e9) == field, "Returning the basis changed its field");

    // A failed rebuild must not combine the new dimension with old reduced matrices.
    require(rejects<std::runtime_error>([&] {
        model.build(project, affine, portModeSolver, {{1., 0.}}, {});
    }), "Accepted a Galerkin model with missing port vectors");
    require(!model.ready() && model.dimension() == 0, "Failed Galerkin rebuild retained a usable model");
    require(!model.lastSolveSucceeded(), "Failed Galerkin rebuild retained success from the old model");
    require(rejects<std::runtime_error>([&] { model.solveReduced(1.e9); }),
            "A failed Galerkin rebuild exposed stale operators");
    auto ragged = portVectors;
    ragged[0].push_back(1.);
    require(rejects<std::invalid_argument>([&] {
        model.build(project, affine, portModeSolver, portVectors, ragged);
    }), "Galerkin ignored an oversized port vector");
    model.build(project, affine, portModeSolver, portVectors, portVectors);
    require(model.ready() && model.reconstructField(1.e9) == field,
            "Galerkin failed to recover after invalid input");

    // A passive second port below cutoff still contributes the Direct j*k0 boundary term.
    // A complex one-column basis makes V^T and V^H produce different answers.
    const double f = 1.0e9;
    const double k = 2.0 * fem::pi * f / fem::c0;
    affine.portCutoffSquared[1] = 4.0 * k * k;
    const Complex phase(0.0, 1.0);
    const Complex expected = Complex(0.0, 2.0 * k)
        * fem::powerNormalizationFactor(portModeSolver.solve(10), f);
    // Choose K22=2 so the two j*k terms cancel and the projected matrix is -1.
    affine.K.add(1, 1, 1.0);
    model.build(project, affine, portModeSolver, {{1.0, phase}}, portVectors);
    requireNear(model.solveReduced(f)[0], -expected, 1.0e-12,
                "Galerkin transpose projection or cutoff admittance mismatch");

    using Builder = fem::fastsweep::PolynomialPortMomentBuilder;
    const auto series = Builder::buildTaylorSeries(project, portModeSolver, affine,
        f, 4, Builder::Variable::WavenumberShift);
    auto malformed = series;
    malformed.admittance.push_back({1.});
    require(rejects<std::invalid_argument>([&] { model.solveReduced(f, &malformed); }) &&
                !model.lastSolveSucceeded(), "Galerkin accepted a Taylor law with the wrong port count");
    malformed = series;
    malformed.excitation[0].clear();
    require(rejects<std::invalid_argument>([&] { model.solveReduced(f, &malformed); }),
            "Galerkin silently zeroed a missing excitation polynomial");
    require(rejects<std::invalid_argument>([&] { Builder::rhsCoefficient(series, ragged, 2, 0); }),
            "Dense port RHS silently truncated a port vector");
    requireNear(series.admittance[1][0], k, 1.0e-14, "Cutoff port Taylor constant");
    requireNear(series.admittance[1][1], k, 1.0e-14, "Cutoff port Taylor slope");
    requireNear(series.admittance[1][2], 0.0, 1.0e-14, "Cutoff port Taylor curvature");
    requireNear(model.solveReduced(f, &series)[0], -expected, 1.0e-12,
                "Taylor ROM does not match the midpoint full-order projection");
    const double t = 1.0e-3;
    const auto x = model.solveReduced(f * (1.0 + t), &series)[0];
    requireNear(x, -expected * (1.0 + t), 1.0e-11, "Taylor ROM off-center coefficients");

    // With V=(1,i), the Hermitian port terms add, and the transpose terms cancel.
    using Projection = fem::fastsweep::GalerkinReducedModel::Projection;
    model.build(project, affine, portModeSolver, {{1.0, phase}}, portVectors, Projection::Hermitian);
    const auto hermitianCoordinate = expected / Complex(3.0, 2.0 * k);
    requireNear(model.solveReduced(f, &series)[0], hermitianCoordinate, 1.0e-12,
                "2001 Galerkin test must use V^H");
    const auto hermitianField = model.reconstructField(f, &series);
    requireNear(hermitianField[1], phase * hermitianCoordinate, 1.0e-12,
                "2001 reconstruction must use the original basis");

    // Compare both operators on the same field with a deliberately perturbed Taylor RHS.
    auto perturbed = series;
    perturbed.excitation[0][0] *= 2.0;
    const auto sample = fem::fastsweep::losslessResiduals(project, portModeSolver, affine,
        f, hermitianField, &perturbed);
    const auto applied0 = Complex(1.0, k) * hermitianField[0];
    const auto applied1 = Complex(2.0, k) * hermitianField[1];
    require(sample.trueRelative && sample.taylorRelative && !sample.zeroRhs && !sample.nearCutoff,
            "Expected two normalized residuals on the active branch");
    requireNear(*sample.trueRelative,
                std::max(std::abs(expected - applied0), std::abs(applied1)) / std::abs(expected),
                1.0e-13, "Exact operator residual");
    requireNear(*sample.taylorRelative,
                std::max(std::abs(2.0 * expected - applied0), std::abs(applied1)) / std::abs(2.0 * expected),
                1.0e-13, "Independent Taylor operator residual");

    const auto cutoff = fem::fastsweep::losslessResiduals(project, portModeSolver, affine,
        2.0 * f, hermitianField, &series);
    require(cutoff.nearCutoff && cutoff.trueRelative && !cutoff.taylorRelative,
            "A retained passive cutoff must disable Taylor, while preserving exact residual");
    project.ports[0].magnitudeW = 0.0;
    const auto unexcited = fem::fastsweep::losslessResiduals(project, portModeSolver, affine,
        f, std::vector<Complex>(2), &series);
    require(unexcited.zeroRhs && !unexcited.trueRelative && unexcited.trueAbsolute == 0.0,
            "Unexcited exact system must expose an undefined relative residual");
}

#ifdef BPFEM_USE_MKL
static void testModalMgaweFactorLifetime() {
    struct ObservedPardiso final : fem::linalg::PardisoBackend {
        std::vector<std::uint64_t> releasedAfter;
        void clearFactorization() override {
            releasedAfter.push_back(factorizationStatistics().numericFactorizationCount);
            fem::linalg::PardisoBackend::clearFactorization();
        }
    };
    const auto mesh = makeTfeGuide();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {2});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}, {2, 20, 1}};
    double lo = 0., hi = 1.e30;
    for (const auto& port : project.ports) {
        const auto multi = builder.build(port.faceId);
        require(multi.modes.size() == 2, "Missing MGAWE test guide modes");
        lo = std::max(lo, multi.modes.front().cutoffFrequencyHz());
        hi = std::min(hi, multi.modes.back().cutoffFrequencyHz());
        modes.setMultiMode(port.faceId, multi);
    }
    const std::vector<double> grid{.6*lo+.4*hi, .5*(lo+hi), .4*lo+.6*hi};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    const auto lastRhs = fem::tfe::ModalSystem(assembler, project, modes).rhs(grid.back(), 0);
    std::ostringstream console;
    fem::Logger log(console);
    fem::sweep::MgaweOptions options;
    options.chebyshev = options.residualMoments = options.hermitianProjection = true;
    options.matrixDegree = options.rhsDegree = 2;
    options.expansionPointCount = 3;
    options.localOrder = 2;
    options.reportedTrueResidualTolerance = 1.e-8;
    const auto run = [&](bool owned) {
        ObservedPardiso solver;
        fem::sweep::SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
        require(!ctx.releaseAfterLastFullOrderSolve, "MGAWE unexpectedly owns a library caller's solver");
        ctx.fullSMatrix = ctx.modalTfe = true;
        ctx.releaseAfterLastFullOrderSolve = owned;
        std::size_t fields = 0;
        ctx.wantsMatrixField = [](std::size_t, double) { return true; };
        ctx.onMatrixFieldSolved = [&](std::size_t, double, const auto& field) {
            require(!field.empty() && solver.releasedAfter.size() == (owned ? 1u : 0u),
                    "Modal MGAWE factor ownership incorrect during output");
            ++fields;
        };
        fem::sweep::MgaweSweep sweep(project, assembler, modes, options);
        auto out = sweep.run(grid, ctx);
        const auto stats = solver.factorizationStatistics();
        require(fields == 6 && out.matrixPoints.size() == grid.size() &&
                    stats.symbolicAnalysisCount == 1 && stats.numericFactorizationCount == 3 &&
                    stats.factorizedRhsSolveCount == 12,
                "Modal MGAWE did not preserve the pattern or shared expansion factors");
        if (owned) {
            require(solver.releasedAfter == std::vector<std::uint64_t>{3} &&
                        rejects<std::runtime_error>([&] { solver.solveFactorized(lastRhs); }),
                    "Modal MGAWE retained the final factors or released an earlier expansion");
        } else {
            require(solver.releasedAfter.empty() && solver.solveFactorized(lastRhs).field.size() == lastRhs.size(),
                    "Modal MGAWE released an external caller's factors");
        }
        return out.matrixPoints;
    };
    const auto kept = run(false);
    const auto freed = run(true);
    for (std::size_t i = 0; i < grid.size(); ++i) {
        require(kept[i].frequencyHz == freed[i].frequencyHz && kept[i].values.size() == 4 &&
                    kept[i].values == freed[i].values, "MGAWE factor release changed a scattering channel");
    }
}
#endif

void testMgaweDeflationIsRelativeToMomentNorm() {
#ifdef BPFEM_USE_MKL
    testModalMgaweFactorLifetime();
#endif
    DenseReferenceSolver solver;
    const auto mesh = makeWavePortTestMesh();
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    modes.setPrecomputed(20, makePortMode(20, topology.edgeZeroDofForNodes(1, 3)));

    {
        fem::ProjectDefinition project;
        project.ports = {{1, 10, 1, true, 1., 0.0}, {2, 20, 1, false, 0.0, 0.0}};
        fem::FEMAssembler assembler(mesh, project, topology, modes);
        fem::sweep::AweOptions oversized;
        oversized.order = (std::numeric_limits<int>::max)() / 2 + 1;
        fem::sweep::MgaweOptions oversizedMulti;
        oversizedMulti.expansionPointCount = 2;
        oversizedMulti.localOrder = oversized.order;
        require(rejects<std::overflow_error>([&] {
            fem::sweep::MgaweSweep invalid(project, assembler, modes, oversizedMulti);
        }), "MGAWE accepted an unrepresentable sum of local orders");
        oversizedMulti.expansions = {{1.e9, oversized.order}, {1.1e9, oversized.order}};
        require(rejects<std::overflow_error>([&] {
            fem::sweep::MgaweSweep invalid(project, assembler, modes, oversizedMulti);
        }), "MGAWE skipped explicit order overflow");
        require(rejects<std::overflow_error>([&] {
            fem::sweep::AweSweep invalid(project, assembler, modes, oversized);
        }), "AWE accepted an unrepresentable 2q moment count");
    }

    const auto run = [&](double power) {
        fem::ProjectDefinition project;
        project.ports = {{1, 10, 1, true, power, 0.0}, {2, 20, 1, false, 0.0, 0.0}};
        fem::FEMAssembler assembler(mesh, project, topology, modes);
        assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
        fem::sweep::MgaweOptions options;
        options.localOrder = 3;
        options.polynomialProjection = true;
        fem::sweep::MgaweSweep sweep(project, assembler, modes, options);
        const int dimension = sweep.buildOffline({1.0e9}, solver, {});
        return std::pair{dimension, sweep.evaluate(1.01e9)};
    };

    const auto [dimension, response] = run(1.0);
    const auto [weakDimension, weakResponse] = run(1.0e-30);
    require(dimension > 1 && dimension == weakDimension,
            "MGAWE basis dimension changed with incident power");
    requireNear(weakResponse.s11, response.s11, 1.0e-10, "MGAWE S11 changed with power scale");
    requireNear(weakResponse.s21, response.s21, 1.0e-10, "MGAWE S21 changed with power scale");
}

void testWcaweLowOrderProjection() {
    constexpr double expansionHz = 1.0e9;
    constexpr double evaluationHz = 1.12e9;
    DenseReferenceSolver solver;
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    modes.setPrecomputed(20, makePortMode(20, topology.edgeZeroDofForNodes(1, 3)));
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1.0, 0.0}, {2, 20, 1, false, 0.0, 0.0}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});

    std::vector<Complex> expansionRhs;
    const auto expansionMatrix = assembler.assemble(expansionHz, expansionRhs);
    const auto expansionField = solver.solve(expansionMatrix, expansionRhs, {}).field;
    std::vector<Complex> evaluationRhs;
    const auto evaluationMatrix = assembler.assemble(evaluationHz, evaluationRhs);
    // With zero port cutoff, the exact full system is quadratic in frequency.
    const Complex expectedScale = fem::fastsweep::bilinear(expansionField, evaluationRhs)
        / fem::fastsweep::bilinear(expansionField, evaluationMatrix.multiply(expansionField));

    for (const bool fieldPade : {false, true}) {
        fem::sweep::AweSweep awe(project, assembler, modes, {1, fieldPade});
        awe.buildOffline(expansionHz, solver, {});
        const auto before = awe.evaluate(evaluationHz);
        auto moved = std::move(awe);
        const auto after = moved.evaluate(evaluationHz);
        require(moved.ready() && before.s11 == after.s11 && before.s21 == after.s21,
                "Moving AWE changed the port response");
        require(!awe.ready() && rejects<std::runtime_error>([&] { awe.evaluate(evaluationHz); }),
                "Moved-from AWE advertises missing Padé coefficients");
    }

    for (const int order : {1, 2}) {
        fem::sweep::WcaweOptions wcaweOptions;
        wcaweOptions.order = order;
        fem::sweep::WcaweSweep wcawe(project, assembler, modes, wcaweOptions);
        require(wcawe.buildOffline(expansionHz, solver, {}) == order,
                "Low-order WCAWE did not reach its target dimension");
        const auto wcaweField = wcawe.reconstructField(evaluationHz);
        auto moved = std::move(wcawe);
        require(moved.ready() && moved.reconstructField(evaluationHz) == wcaweField,
                "Moving WCAWE lost its field");
        require(!wcawe.ready() && wcawe.dimension() == 0,
                "Moved-from WCAWE advertises missing polynomial coefficients");
        require(rejects<std::runtime_error>([&] { wcawe.reconstructField(evaluationHz); }),
                "Moved-from WCAWE attempted a reduced solve");

        fem::sweep::MgaweOptions mgaweOptions;
        mgaweOptions.localOrder = order;
        mgaweOptions.polynomialProjection = true;
        fem::sweep::MgaweSweep mgawe(project, assembler, modes, mgaweOptions);
        require(mgawe.buildOffline({expansionHz}, solver, {}) == order,
                "Single-point MGAWE did not reach its target dimension");
        const auto mgaweField = mgawe.reconstructField(evaluationHz);

        auto difference = wcaweField;
        for (std::size_t dof = 0; dof < difference.size(); ++dof) {
            difference[dof] -= mgaweField[dof];
        }
        require(fem::fastsweep::norm2(difference) < 1.0e-10 * fem::fastsweep::norm2(mgaweField),
                "Matched single-point WCAWE and MGAWE fields differ");

        if (order == 1) {
            difference = wcaweField;
            for (std::size_t dof = 0; dof < difference.size(); ++dof) {
                difference[dof] -= expectedScale * expansionField[dof];
            }
            require(fem::fastsweep::norm2(difference)
                        < 1.0e-10 * std::abs(expectedScale) * fem::fastsweep::norm2(expansionField),
                    "One-vector WCAWE failed the exact quadratic Galerkin projection");
        }
    }
}

}  // namespace fastsweep_tests
