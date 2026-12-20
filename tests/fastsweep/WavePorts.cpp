#include "WaveguideFixture.hpp"
#include "BoundaryChecks.hpp"
#include "FemPortChecks.hpp"
#include "MagneticSymmetry.hpp"
#include "PortEigenReference.hpp"

#include "bpfem/bc/AbsorbingBC.hpp"
#include "bpfem/bc/FiniteConductorBC.hpp"
#include "bpfem/bc/ImpedanceBC.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/sweep/DirectSweep.hpp"
#include "bpfem/sweep/WcaweSweep.hpp"

#include <cmath>
#include <cstddef>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

namespace fastsweep_tests {

namespace {

void checkSparsePatternStorage(fem_port_checks::Checks& checks) {
    const std::unordered_set<int> constrained;
    std::vector<std::unordered_set<int>> rows(1);
    // Check the constructor alone. Calling add(1, 1) on the bad graph would be unsafe.
    checks.expect(rejects<std::invalid_argument>([&] {
        (void)fem::bc::SparsePatternBuilder(2, rows, constrained);
    }), "Sparse pattern accepted fewer row sets than its dimension");
    rows.resize(3);
    fem::bc::SparsePatternBuilder valid(2, rows, constrained);
    valid.add(1, 1);
    valid.add(2, 2);
    checks.expect(rows[1].count(1) && rows[2].empty(),
                  "Sparse pattern used the backing storage size as its dimension");
}

void checkUnsupportedBoundaries(fem_port_checks::Checks& checks) {
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}};
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    const auto wave = std::make_shared<fem::bc::WavePortBC>();
    std::vector<Complex> rhs;
    const std::vector<std::shared_ptr<fem::bc::IBoundaryCondition>> unsupported{
        std::make_shared<fem::bc::AbsorbingBC>(),
        std::make_shared<fem::bc::ImpedanceBC>(Complex{1., 1.}),
        std::make_shared<fem::bc::FiniteConductorBC>(5.8e7)
    };
    for (const auto& boundary : unsupported) {
        assembler.setBoundaryConditions({wave, boundary});
        const auto expectRejected = [&](const char* path, auto assemble) {
            try {
                assemble();
            } catch (const std::runtime_error& error) {
                if (std::string(error.what()).find(boundary->name()) != std::string::npos) return;
                throw;
            }
            checks.failures += std::string("\n  ") + path + " silently omitted " + boundary->name();
        };
        expectRejected("assemble", [&] { (void)assembler.assemble(1.e9, rhs); });
        expectRejected("buildAffineSystem", [&] { (void)assembler.buildAffineSystem(); });
        expectRejected("buildMassAndPorts", [&] { (void)assembler.buildMassAndPorts(); });
    }
    assembler.setBoundaryConditions({wave});
    (void)assembler.assemble(1.e9, rhs);
    checks.expect(assembler.buildAffineSystem().portFaceIds == std::vector<int>{10} &&
                  assembler.buildMassAndPorts().portFaceIds == std::vector<int>{10},
                  "Removing an unsupported boundary lost a valid wave port");
}

}  // namespace

fem::Mesh makeIntegrationLineTestMesh() {
    fem::Mesh mesh;
    mesh.pointsById = {{1, {}}, {2, {1, 0, 0}}, {3, {0, 1, 0}},
                       {4, {1, 1, 0}}, {5, {0.5, 0.5, 1}}};
    mesh.tetrahedra = {{1, 1, {1, 2, 3, 5}}, {2, 1, {2, 4, 3, 5}}};
    mesh.surfaceTriangles = {{1, 1, {3, 2, 1}}, {2, 1, {2, 4, 3}}};
    mesh.facets[1] = {1, 10, {1, 2}};
    return mesh;
}

void testDirectedPortLineIntegratesElementTraces() {
    checkFemPortInputs();
    fem_port_checks::Checks checks;
    checkSparsePatternStorage(checks);
    checkUnsupportedBoundaries(checks);
    if (!checks.failures.empty()) throw std::runtime_error("Boundary checks:" + checks.failures);
    constexpr int face = 10;
    const auto mesh = makeIntegrationLineTestMesh();
    const fem::Vec3 start{0, 0.25, 0};
    const fem::Vec3 end{1, 0.25, 0};
    for (const int order : {0, 1}) {
        const fem::EdgeTopology topology(mesh, order);
        const fem::PortModeSolver modes(mesh, topology);
        const auto forward = modes.integrationLineWeights(face, start, end);
        const auto reverse = modes.integrationLineWeights(face, end, start);
        require(!forward.empty(), "A covered integration line must produce FEM trace weights");
        const std::map<int, double> weights(forward.begin(), forward.end());
        const std::map<int, double> reversed(reverse.begin(), reverse.end());
        require(weights.size() == reversed.size(), "Reversing a port line changed the contributing DOFs");
        for (const auto& [dof, value] : weights) {
            requireNear(reversed.at(dof), -value, 1.0e-13, "Reverse line direction must negate the integral");
        }
        const auto zero = [&](int a, int b) { return weights.at(topology.edgeZeroDofForNodes(a, b)); };
        requireNear(zero(1, 2), 9.0 / 16.0, 1.0e-13, "Lower-triangle edge trace integral");
        requireNear(zero(2, 3), -3.0 / 8.0, 1.0e-13, "Shared edge trace across both triangles");
        requireNear(zero(3, 4), 1.0 / 16.0, 1.0e-13, "Upper-triangle edge trace integral");
        const auto diagonal = modes.integrationLineWeights(face, {1, 0, 0}, {0, 1, 0});
        require(diagonal.size() == 1 && diagonal.front().first == topology.edgeZeroDofForNodes(2, 3),
                "A line along an interior edge must use that edge trace only");
        requireNear(diagonal.front().second, 1.0, 1.0e-13, "Shared-edge integral was counted twice");
        if (order == 1) {
            const auto lower = topology.faceFirstDofsForNodes(1, 2, 3);
            const auto upper = topology.faceFirstDofsForNodes(2, 3, 4);
            requireNear(weights.at(topology.edgeDofsForNodes(1, 3).second), 3.0 / 128.0, 1.0e-13,
                        "First-order edge trace integral");
            requireNear(weights.at(lower[0]), 9.0 / 64.0, 1.0e-13, "Lower FaceFirst0 trace integral");
            requireNear(weights.at(lower[1]), -9.0 / 128.0, 1.0e-13, "Lower FaceFirst1 trace integral");
            requireNear(weights.at(upper[0]), -3.0 / 128.0, 1.0e-13, "Upper FaceFirst0 trace integral");
            requireNear(weights.at(upper[1]), 3.0 / 64.0, 1.0e-13, "Upper FaceFirst1 trace integral");
        }
        for (const fem::Vec3 invalidEnd : {start, fem::Vec3{1, 0.25, 0.1}, fem::Vec3{1.1, 0.25, 0}}) {
            bool rejected = false;
            try {
                (void)modes.integrationLineWeights(face, start, invalidEnd);
            } catch (const std::invalid_argument&) {
                rejected = true;
            }
            require(rejected, "An invalid or incompletely covered integration line was accepted");
        }
    }
}

void testDirectedPortLineOrientsEveryModeRepresentation() {
    constexpr int face = 10;
    const auto mesh = makeIntegrationLineTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const int dof = topology.edgeZeroDofForNodes(1, 3);
    auto mode = makePortMode(face, dof);
    mode.edgeDofs = {{dof, -2.0}};
    mode.couplingWeights = {{dof, -3.0}};
    mode.quadrature.front().modeFieldValue = {-4.0, 0.0, 0.0};
    modes.setPrecomputed(face, mode);
    const auto forward = modes.integrationLineWeights(face, {0, 0.25, 0}, {1, 0.25, 0});
    requireNear(modes.modeVoltage(face, forward), -3.0 / 8.0, 1.0e-13, "Signed mode line voltage");
    modes.orientSingleMode(face, forward);
    requireNear(modes.modeVoltage(face, forward), 3.0 / 8.0, 1.0e-13, "Mode voltage should be positive");
    requireNear(modes.solve(face).edgeDofs.front().second, 2.0, 0.0, "Modal DOF sign");
    requireNear(modes.solve(face).couplingWeights.front().second, 3.0, 0.0, "Port coupling sign");
    requireNear(modes.solve(face).quadrature.front().modeFieldValue.x, 4.0, 0.0, "Modal field sign");
    modes.orientSingleMode(face, forward);
    requireNear(modes.modeVoltage(face, forward), 3.0 / 8.0, 1.0e-13, "Port orientation is not idempotent");

    modes.setMultiMode(face, fem::MultiPortMode{face, {mode}, 0});
    modes.orientSingleMode(face, forward);
    const auto& multi = modes.multiMode(face)->modes.front();
    require(multi.edgeDofs == modes.solve(face).edgeDofs
        && multi.couplingWeights == modes.solve(face).couplingWeights
        && multi.quadrature.front().modeFieldValue.x == modes.solve(face).quadrature.front().modeFieldValue.x,
        "Polarity changed the scalar cache but left the retained mode unchanged");

    bool rejected = false;
    try {
        modes.orientSingleMode(face, {{topology.edgeZeroDofForNodes(3, 4), 1.0}});
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected, "A zero mode voltage cannot determine port polarity");
}

void testUndrivenHigherWaveModeUsesOutgoingBoundary() {
    checkPortEigenReference();
    magnetic_symmetry::check();
    constexpr double cutoffHz = 1.0e9;
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const auto driven = makePortMode(10, topology.edgeZeroDofForNodes(1, 2));
    const int higherDof = topology.edgeZeroDofForNodes(1, 3);
    const int secondHigherDof = topology.edgeZeroDofForNodes(1, 4);
    auto higher = makePortMode(10, higherDof);
    higher.couplingWeights.emplace_back(secondHigherDof, 0.5);
    const double cutoffK = 2.0 * fem::pi * cutoffHz / fem::c0;
    higher.cutoffWavenumberSquared = cutoffK * cutoffK;
    modes.setMultiMode(10, fem::MultiPortMode{10, {driven, higher}, 0});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1.0, 0.0}};
    const std::unordered_set<int> constrained;
    const auto verify = [&](const fem::bc::WavePortBC& boundary, const fem::PortModeSolver& portModes) {
        for (const double ratio : {0.8, 1.0, 1.2}) {
            const auto n = static_cast<std::size_t>(topology.edgeCount());
            std::vector<Complex> rhs(n), unit(n);
            const double frequency = cutoffHz * ratio;
            const fem::bc::AssemblyContext context{frequency, mesh, project, topology, portModes, constrained, 0};
            std::vector<std::unordered_set<int>> columnSets(n);
            fem::bc::SparsePatternBuilder pattern(n, columnSets, constrained);
            boundary.declareSparsity(pattern, context);
            std::vector<std::vector<int>> columns(n);
            for (std::size_t row = 0; row < n; ++row) {
                columns[row].assign(columnSets[row].begin(), columnSets[row].end());
            }
            fem::SparseMatrix matrix(fem::SparseMatrix::createPattern(n, columns));
            boundary.apply(matrix, rhs, context);
            unit[higherDof] = 1.0;
            const double k = 2.0 * fem::pi * frequency / fem::c0;
            const double delta = k * k - higher.cutoffWavenumberSquared;
            const Complex coefficient = delta >= 0.0 ? Complex{0.0, std::sqrt(delta)}
                                                      : Complex{std::sqrt(-delta), 0.0};
            const double weight = higher.couplingWeights.front().second;
            const auto action = matrix.multiply(unit);
            requireNear(action[higherDof], coefficient * weight * weight, 1.0e-12,
                        "An undriven higher TE mode must use the decaying, cutoff and propagating branches");
            requireNear(action[secondHigherDof], coefficient * weight * 0.5, 1.0e-12,
                        "A higher wave mode did not contribute its off-diagonal coupling");
            requireNear(rhs[higherDof], 0.0, 1.0e-12, "A boundary-only higher mode generated an incident wave");
        }
    };
    verify(fem::bc::WavePortBC{}, modes);

    const fem::PortModeSolver singleModePorts(mesh, topology);
    singleModePorts.setPrecomputed(10, driven);
    verify(fem::bc::WavePortBC({higher}, true), singleModePorts);
    fem::ResultExtractor(project, singleModePorts).validateMatrixPorts({cutoffHz});
}

void testUniformPortMaterialUsesDielectricCutoffAndPower() {
    constexpr double width = 0.12;
    constexpr double height = 0.06;
    constexpr double epsR = 4.0;
    constexpr double muR = 2.25;
    const double cutoff = fem::pi / width;
    const double areaIntegral = width * height / 2.0;
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    auto mode = makePortMode(10, topology.edgeZeroDofForNodes(1, 2));
    mode.cutoffWavenumberSquared = cutoff * cutoff;
    // Closed-form integral of |E_y|^2 for E_y = sin(pi*x/width).
    mode.quadrature.front().weight = areaIntegral;
    modes.setPrecomputed(10, mode);
    const auto& cachedMode = modes.solve(10);
    constexpr double frequency = 1.5e9;
    const double omega = 2.0 * fem::pi * frequency;
    const double k0 = omega / fem::c0;
    const double vacuumBeta = std::sqrt(k0 * k0 - cutoff * cutoff);
    const double vacuumPower = 0.5 * areaIntegral * vacuumBeta / (omega * fem::mu0);
    requireNear(fem::poyntingPowerIntegral(cachedMode, frequency) / vacuumPower, 1.0, 1.0e-14,
                "Vacuum wave port power changed");
    modes.setUniformMaterial(10, epsR, muR);
    requireNear(cachedMode.cutoffWavenumberSquared, cutoff * cutoff, 1.0e-12,
                "Uniform filling changed the transverse geometry eigenvalue");
    const double beta = std::sqrt(epsR * muR * k0 * k0 - cutoff * cutoff);
    const double power = 0.5 * areaIntegral * beta / (omega * fem::mu0 * muR);
    requireNear(fem::poyntingPowerIntegral(cachedMode, frequency) / power, 1.0, 1.0e-14,
                "Uniform dielectric and magnetic filling did not change wave port power");
    requireNear(cachedMode.cutoffFrequencyHz() / (fem::c0 / (2.0 * width)), 1.0 / std::sqrt(epsR * muR), 1.0e-14,
                "Reported cutoff frequency does not scale with the refractive index");
    require(fem::powerNormalizationFactor(cachedMode, 0.8e9) > 0.0,
            "Dielectric port below the vacuum cutoff was treated as non-propagating");
    require(fem::powerNormalizationFactor(cachedMode, 0.3e9) == 0.0,
            "Power normalization should vanish below the dielectric cutoff");
}

void testUniformPortMaterialMatchesAssemblyTaylorAndSweep() {
    using Builder = fem::fastsweep::PolynomialPortMomentBuilder;
    constexpr double epsR = 4.0;
    constexpr double muR = 2.25;
    constexpr double center = 1.0e9;
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.backgroundMaterial = "uniform";
    project.materials["uniform"] = fem::Material{"uniform", epsR, muR, 0.0};
    project.ports = {{1, 10, 1, true, 1.0, 0.0}, {2, 20, 1}};
    for (std::size_t i = 0; i < project.ports.size(); ++i) {
        const int face = project.ports[i].faceId;
        const int dof = topology.edgeZeroDofForNodes(1, static_cast<int>(i) + 2);
        auto mode = makePortMode(face, dof);
        mode.cutoffWavenumberSquared = 650.0;
        modes.setUniformMaterial(face, epsR, muR);
        modes.setPrecomputed(face, std::move(mode));
    }
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const auto affine = assembler.buildAffineSystem();
    const auto series = Builder::buildTaylorSeries(project, modes, affine, center, 4,
        Builder::Variable::WavenumberShift, 0);
    const double k0 = 2.0 * fem::pi * center / fem::c0;
    const double beta = std::sqrt(epsR * muR * k0 * k0 - 650.0);
    const double expectedAdmittance = beta / muR;
    requireNear(affine.portCutoffSquared.front(), 650.0 / (epsR * muR), 1.0e-13,
                "Affine port cutoff is not a threshold in free-space wavenumber squared");
    requireNear(series.admittance[0][0], expectedAdmittance, 1.0e-12,
                "Dielectric port Taylor admittance constant");
    requireNear(series.admittance[0][1], epsR * k0 * k0 / beta, 1.0e-12,
                "Dielectric port Taylor admittance derivative");
    const auto expectedRhs = Complex(0.0, 2.0 * expectedAdmittance)
        * fem::powerNormalizationFactor(modes.solve(10), center);
    requireNear(series.excitation[0][0], expectedRhs, 1.0e-11, "Dielectric port Taylor source");

    DenseReferenceSolver solver;
    std::vector<Complex> rhs;
    const auto matrix = assembler.assemble(center, rhs, 0);
    const auto dof = static_cast<std::size_t>(topology.edgeZeroDofForNodes(1, 2));
    std::vector<Complex> unitVector(matrix.size());
    unitVector[dof] = 1.0;
    requireNear(matrix.multiply(unitVector)[dof].imag(), expectedAdmittance, 1.0e-12,
                "Direct dielectric boundary operator must use beta/muR");
    requireNear(rhs[dof], expectedRhs, 1.0e-11, "Direct dielectric unit-power source");
    const auto field = solver.solve(matrix, rhs, {}).field;
    const auto residual = fem::fastsweep::losslessResiduals(project, modes, affine, center, field, &series, 0);
    require(residual.trueRelative && *residual.trueRelative < 1.0e-10
        && residual.taylorRelative && *residual.taylorRelative < 1.0e-10,
        "True and Taylor residuals should agree with the Direct operator at the expansion point");

    const fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    fem::sweep::SweepContext context{project, assembler, modes, extractor, solver, log, {}};
    context.fullSMatrix = true;
    const std::vector<double> frequencies{0.999e9, center, 1.001e9};
    fem::sweep::DirectSweep direct;
    const auto full = direct.run(frequencies, context);
    fem::sweep::WcaweOptions options;
    options.order = 3;
    fem::sweep::WcaweSweep wcawe(project, assembler, modes, options);
    const auto reduced = wcawe.run(frequencies, context);
    for (std::size_t f = 0; f < frequencies.size(); ++f) {
        require(reduced.matrixPoints[f].values.size() == full.matrixPoints[f].values.size(),
                "Dielectric WCAWE result changed the matrix dimension");
        for (std::size_t entry = 0; entry < full.matrixPoints[f].values.size(); ++entry) {
            requireNear(reduced.matrixPoints[f].values[entry], full.matrixPoints[f].values[entry], 1.0e-8,
                        "Dielectric Direct and WCAWE differ near the expansion frequency");
        }
    }
}

}  // namespace fastsweep_tests
