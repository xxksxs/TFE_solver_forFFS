#include "WaveguideFixture.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/sweep/MgaweSweep.hpp"
#include "bpfem/sweep/WcaweSweep.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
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
    auto returned = std::move(model).releaseBasis();
    require(!model.ready() && model.dimension() == 0, "Consumed Galerkin model remains usable");
    require(returned.size() == 2 && returned.data() == basisStorage && returned.front().data() == columnStorage,
            "Adaptive projection copied the full basis");
    model.build(project, affine, portModeSolver, std::move(returned), portVectors);
    require(model.reconstructField(1.0e9) == field, "Returning the basis changed its field");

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

void testMgaweDeflationIsRelativeToMomentNorm() {
    DenseReferenceSolver solver;
    const auto mesh = makeWavePortTestMesh();
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    modes.setPrecomputed(20, makePortMode(20, topology.edgeZeroDofForNodes(1, 3)));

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

    for (const int order : {1, 2}) {
        fem::sweep::WcaweOptions wcaweOptions;
        wcaweOptions.order = order;
        fem::sweep::WcaweSweep wcawe(project, assembler, modes, wcaweOptions);
        require(wcawe.buildOffline(expansionHz, solver, {}) == order,
                "Low-order WCAWE did not reach its target dimension");
        const auto wcaweField = wcawe.reconstructField(evaluationHz);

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
