#include "WaveguideFixture.hpp"
#include "BoundaryChecks.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/post/FastSweepDiagnostics.hpp"
#include "bpfem/sweep/AlpsSweep.hpp"
#include "bpfem/sweep/AweSweep.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fastsweep_tests {

static void testFullMatrixDiagnostics() {
    fem::fastsweep::FastSweepDiagnostics summary;
    const Complex i{0., 1.};
    summary.observeFullMatrix({1.e9, {0., i, i, 0.}}, 2);
    require(summary.maxReciprocityError == 0. && summary.maxUnitarityError == 0.,
            "Reciprocal unitary matrix failed complex diagnostics");
    // Both columns have unit power, but coherent excitation gives gain sqrt(2).
    const fem::SParameterMatrixPoint aligned{2.e9, {0.8, 0.6 * i, 0.8, 0.6 * i}};
    summary.observeFullMatrix(aligned, 2);
    summary.observeFullMatrix({3.e9, {0., -i, i, 0.}}, 2);
    require(summary.maxReciprocityError == 2. && summary.maxReciprocityErrorHz == 3.e9,
            "Reciprocity peak should use the transpose, not the adjoint");
    requireNear(summary.maxUnitarityError.value(), 1., 1.e-12, "Incorrect column Gram matrix");
    require(summary.maxUnitarityErrorHz == 2.e9, "Unitarity peak frequency was lost");
#ifdef BPFEM_USE_MKL
    requireNear(summary.maxSingularValue.value(), std::sqrt(2.), 1.e-12, "Incorrect coherent gain");
    require(summary.maxSingularValueHz == 2.e9, "Singular value peak frequency was lost");
#else
    require(!summary.maxSingularValue && !summary.maxSingularValueHz, "Uncomputed gain must be absent");
#endif
    for (const auto n : {0u, 3u}) {
        bool rejected = false;
        try { summary.observeFullMatrix(aligned, n); }
        catch (const std::invalid_argument&) { rejected = true; }
        require(rejected, "Invalid matrix dimensions were accepted");
    }
}

void testUnitPortExcitationAndMatrixColumn() {
    testFullMatrixDiagnostics();
    constexpr double frequencyHz = 1.0e9;
    using Builder = fem::fastsweep::PolynomialPortMomentBuilder;
    const auto mesh = makeWavePortTestMesh();
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    modes.setPrecomputed(20, makePortMode(20, topology.edgeZeroDofForNodes(1, 3)));
    modes.setPrecomputed(30, makePortMode(30, topology.edgeZeroDofForNodes(1, 4)));
    fem::ProjectDefinition project;
    project.ports = {{2, 10, 1, true, 0.1, 72.0}, {8, 20, 1}, {13, 30, 1, true, 5.0, 90.0}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extractor(project, modes);
    extractor.validateMatrixPorts({frequencyHz});
    require(rejects<std::invalid_argument>([&] { extractor.portProjection({}, 10); }),
            "An incomplete field silently omitted the receive trace");
    require(rejects<std::invalid_argument>([&] {
        extractor.extractMatrixColumn(frequencyHz, 0, std::vector<Complex>(1));
    }), "A missing field component created a fabricated S-matrix column");
    auto invalid = std::vector<Complex>(topology.edgeCount());
    invalid.at(topology.edgeZeroDofForNodes(1, 2)) = {std::numeric_limits<double>::infinity(), 0.};
    require(rejects<std::runtime_error>([&] { extractor.portProjection(invalid, 10); }),
            "A non-finite overlap left the extractor");
    require(rejects<std::invalid_argument>([&] {
        extractor.extractFromPortProjections(frequencyHz, {}, {}, 1., std::numeric_limits<double>::quiet_NaN());
    }), "A NaN receiving normalization was mistaken for a non-propagating port");
    const auto affine = assembler.buildAffineSystem();
    const auto portVectors = Builder::buildPortVectors(affine, affine.K.size());
    DenseReferenceSolver solver;
    std::vector<Complex> firstRhs;
    const auto firstMatrix = assembler.assemble(frequencyHz, firstRhs, 0);
    for (std::size_t incident = 0; incident < project.ports.size(); ++incident) {
        std::vector<Complex> rhs;
        const auto matrix = assembler.assemble(frequencyHz, rhs, incident);
        require(matrix.values() == firstMatrix.values(), "The full-order operator depends on matrix column");
        require(incident == 0 || rhs != firstRhs, "Independent ports generated the same RHS");
        const auto directRhs = assembler.buildUnitPortRhs(frequencyHz, incident);
        const auto affineRhs = Builder::buildUnitPortRhs(modes, affine, frequencyHz, incident);
        const auto series = Builder::buildTaylorSeries(
            project, modes, affine, frequencyHz, 2, Builder::Variable::WavenumberShift, incident);
        const auto zeroth = Builder::rhsCoefficient(series, portVectors, rhs.size(), 0);
        for (std::size_t dof = 0; dof < rhs.size(); ++dof) {
            requireNear(directRhs[dof], rhs[dof], 1.0e-12, "Direct unit RHS differs from assembled RHS");
            requireNear(affineRhs[dof], rhs[dof], 1.0e-12, "Affine unit RHS differs from assembled RHS");
            requireNear(zeroth[dof], rhs[dof], 1.0e-12, "Taylor unit RHS differs from assembled RHS");
        }
        for (std::size_t mode = 0; mode < series.excitation.size(); ++mode) {
            require((series.excitation[mode][1] != Complex{}) == (mode == incident),
                    "Taylor excitation was assigned to the wrong port");
        }
        const auto field = solver.solve(matrix, rhs, {}).field;
        const auto residual = fem::fastsweep::losslessResiduals(
            project, modes, affine, frequencyHz, field, &series, incident);
        require(residual.trueRelative && *residual.trueRelative < 1.0e-10,
                "True residual does not use the incident matrix column");
    }
    std::vector<Complex> projection;
    for (std::size_t i = 0; i < project.ports.size(); ++i) {
        const auto norm = fem::powerNormalizationFactor(modes.solve(project.ports[i].faceId), frequencyHz);
        projection.push_back(Complex(static_cast<double>(i + 1), 0.5) * norm);
    }
    const auto column = extractor.extractMatrixColumnFromProjections(frequencyHz, 1, projection);
    requireNear(column[0], {1.0, 0.5}, 1.0e-12, "First receive port changed");
    requireNear(column[1], {1.0, 0.5}, 1.0e-12, "Unit incidence was not subtracted from the diagonal");
    requireNear(column[2], {3.0, 0.5}, 1.0e-12, "Third receive port was omitted");
}

void testDominantPortProjectionsAndCutoff() {
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    auto input = makePortMode(10, topology.edgeZeroDofForNodes(1, 2));
    auto output = makePortMode(20, topology.edgeZeroDofForNodes(1, 3));
    input.cutoffWavenumberSquared = 50.0;
    output.cutoffWavenumberSquared = 200.0;
    output.quadrature.front().weight = 2.5;
    // Both excited modes have index 1. The mode at index 0 has different weights and cutoff.
    modes.setMultiMode(10, {10, {makePortMode(10, topology.edgeZeroDofForNodes(1, 4)), input}, 1});
    modes.setMultiMode(20, {20, {makePortMode(20, topology.edgeZeroDofForNodes(2, 3)), output}, 1});
    fem::ProjectDefinition project;
    project.ports = {{8, 10, 2, true, 2.25, 37.0}, {2, 20, 2}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>(std::vector<fem::PortMode>{}, false)});
    const fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver solver;
    constexpr double frequency = 1.0e9;
    std::vector<Complex> rhs;
    const auto matrix = assembler.assemble(frequency, rhs);
    const auto expected = extractor.extract(frequency, solver.solve(matrix, rhs, {}).field);
    require(std::abs(expected.s21) > 1.0e-9, "Need nonzero dominant transmission");
    fem::sweep::AweSweep awe(project, assembler, modes, {2});
    fem::sweep::AlpsSweep alps(project, assembler, modes, {2});
    awe.buildOffline(frequency, solver, {});
    alps.buildOffline(frequency, solver, {});
    for (const auto& value : {awe.evaluate(frequency), alps.evaluate(frequency)}) {
        requireNear(value.s11, expected.s11, 1.0e-10, "Nonunit incident amplitude/phase or input mode changed");
        requireNear(value.s21, expected.s21, 1.0e-10, "Dominant output mode or normalization changed");
    }
    const auto onlyInput = awe.evaluate(5.0e8);
    require(onlyInput.s21 == Complex{} && std::abs(onlyInput.s11) > 1.0e-9,
            "AWE must keep reflection below output cutoff");
    for (const auto& value : {alps.evaluate(5.0e8), alps.evaluate(2.0e8), awe.evaluate(2.0e8)}) {
        require(value.s11 == Complex{} && value.s21 == Complex{}, "Legacy cutoff handling changed");
    }
}

void testFullMatrixFrequencyDerivative() {
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.ports = {{2, 10, 1}, {8, 20, 1}, {13, 30, 1}, {21, 40, 1}};
    const std::vector<int> dofs{topology.edgeZeroDofForNodes(1, 2), topology.edgeZeroDofForNodes(1, 3),
                                topology.edgeZeroDofForNodes(1, 4), topology.edgeZeroDofForNodes(2, 3)};
    for (std::size_t i = 0; i < project.ports.size(); ++i) {
        const int face = project.ports[i].faceId;
        auto mode = makePortMode(face, dofs[i]);
        mode.quadrature.front().weight += static_cast<double>(i);
        mode.cutoffWavenumberSquared = 50.0 + 50.0 * static_cast<double>(i);
        modes.setPrecomputed(face, std::move(mode));
    }
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver solver;
    std::ostringstream console;
    fem::Logger log(console);
    const fem::sweep::SweepContext context{project, assembler, modes, extractor, solver, log, {}};
    using fem::sweep::solveFullOrderMatrixSample;
    constexpr double frequency = 1.0e9;
    constexpr double step = 1.0e4;
    const auto middle = solveFullOrderMatrixSample(context, frequency, {}, true);
    const auto low = solveFullOrderMatrixSample(context, frequency - step);
    const auto high = solveFullOrderMatrixSample(context, frequency + step);
    require(middle.dSdfPerHz.size() == 16, "Frequency derivative must contain all four incident columns");
    require(low.dSdfPerHz.empty(), "Regular sampling should not evaluate derivatives");
    double error = 0.0;
    double reference = 0.0;
    for (std::size_t i = 0; i < 16; ++i) {
        const auto expected = (high.point.values[i] - low.point.values[i]) / (2.0 * step);
        error += std::norm(middle.dSdfPerHz[i] - expected);
        reference += std::norm(expected);
    }
    require(error < 1.0e-16 * reference, "Four-port derivative disagrees with centered differences");
    const auto guardedFrequency = 1.005 * fem::c0 * std::sqrt(200.0) / (2.0 * fem::pi);
    const auto guarded = solveFullOrderMatrixSample(context, guardedFrequency, {}, true);
    require(guarded.dSdfPerHz.empty() && guarded.derivativeStatus == "near_cutoff",
            "Near-cutoff sampling must keep S values and omit slopes");
}

}  // namespace fastsweep_tests
