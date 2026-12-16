#include "WaveguideFixture.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"
#include "bpfem/sweep/direct/DirectSweep.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include <memory>
#include <sstream>

namespace fastsweep_tests {

void testModalDirect() {
    const auto mesh = makeTfeGuide();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {1});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 2.5, 47.}, {2, 20, 1}};
    for (const auto& port : project.ports) modes.setMultiMode(port.faceId, builder.build(port.faceId));
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver solver;
    std::ostringstream console;
    fem::Logger log(console);
    fem::sweep::SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
    fem::sweep::DirectSweep direct;
    const std::vector<double> grid{9.e9, 10.e9};
    const auto old = direct.run(grid, ctx);
    ctx.modalTfe = true;
    auto legacy = direct.run(grid, ctx);
    require(std::abs(old.points.back().s11 - legacy.points.back().s11) > 1.e-7,
            "Modal selection must change the restricted trace space");
    const auto field = extractor.extract(grid.back(), legacy.lastEdgeDofs);
    requireNear(field.s11, legacy.points.back().s11, 1.e-10, "Incorrect reflected phase/power");
    requireNear(field.s21, legacy.points.back().s21, 1.e-10, "Incorrect transmitted phase/power");
    ctx.fullSMatrix = true;
    ctx.wantsMatrixField = [](std::size_t, double) { return true; };
    std::vector<std::vector<Complex>> columns;
    ctx.onMatrixFieldSolved = [&](std::size_t k, double f, const auto& x) {
        columns.push_back(extractor.extractMatrixColumn(f, k, x));
    };
    const auto matrix = direct.run(grid, ctx);
    require(matrix.matrixPoints.size() == 2 && columns.size() == 4, "Missing TFE columns or reconstructed fields");
    for (std::size_t k = 0; k < grid.size(); ++k) {
        const auto& s = matrix.matrixPoints[k].values;
        require(s.size() == 4, "Missing scattering entries");
        requireNear(s[0], legacy.points[k].s11, 1.e-10, "S11 depends on drive");
        requireNear(s[1], legacy.points[k].s21, 1.e-10, "S21 depends on drive");
        requireNear(s[1], s[2], 1.e-10, "TFE reciprocity");
        for (std::size_t j = 0; j < 2; ++j) {
            requireNear(std::norm(s[2*j])+std::norm(s[2*j+1]), 1., 1.e-10, "TFE column power");
            for (std::size_t i = 0; i < 2; ++i)
                requireNear(columns[2*k+j][i], s[2*j+i], 1.e-10, "TFE field projection vs modal readout");
        }
    }
#ifdef BPFEM_USE_MUMPS
    for (bool modal : {false, true}) {
        fem::linalg::MumpsBackend backend(fem::linalg::MumpsMode::InCore, 0.);
        fem::sweep::SweepContext batch{project, assembler, modes, extractor, backend, log, {}};
        batch.modalTfe = modal;
        batch.fullSMatrix = true;
        batch.wantsMatrixField = ctx.wantsMatrixField;
        columns.clear();
        batch.onMatrixFieldSolved = [&](std::size_t k, double f, const auto& field) {
            require(k == columns.size() % 2 && f == grid.at(columns.size() / 2),
                    "Direct batch changed field callback order");
            columns.push_back(extractor.extractMatrixColumn(f, k, field));
        };
        const auto result = direct.run(grid, batch);
        const auto stats = backend.factorizationStatistics();
        const bool grouped = backend.supportsEquivalentBatch();
        require(stats.numericFactorizationCount == 2 && stats.factorizedRhsSolveCount == 4 &&
                stats.factorizedSolveCallCount == (grouped ? 2 : 4) && stats.batchRhsMax == (grouped ? 2 : 1),
                "Direct batching did not respect the MUMPS solve settings");
        require(result.matrixPoints.size() == 2 && columns.size() == 4,
                "Missing Direct batch scattering matrix or output field");
        for (std::size_t k = 0; k < grid.size(); ++k) {
            const auto reference = modal ? matrix.matrixPoints[k].values
                                         : fem::sweep::solveFullOrderMatrixSample(ctx, grid[k]).point.values;
            for (std::size_t i = 0; i < 4; ++i) {
                const auto actual = result.matrixPoints[k].values.at(i);
                requireNear(actual, reference.at(i), 1.e-9, "Batch changed Direct complex S");
                requireNear(actual, columns[2*k+i/2].at(i%2), 1.e-9, "Batch field column mismatch");
            }
        }
        // VF shares the full-order sampler, but its sampling route stays scalar.
        if (!modal) {
            (void)fem::sweep::solveFullOrderMatrixSample(batch, grid.front());
            const auto after = backend.factorizationStatistics();
            require(after.factorizedSolveCallCount == stats.factorizedSolveCallCount + 2,
                    "Direct batching changed the VF sampling route");
        }
    }
#endif
}

}  // namespace fastsweep_tests
