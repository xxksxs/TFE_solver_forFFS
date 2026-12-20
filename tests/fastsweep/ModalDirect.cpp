#include "WaveguideFixture.hpp"
#include "ModalTraceReference.hpp"
#include "../../src/sweep/alps/ModalAlps.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"
#include "bpfem/sweep/alps/AlpsSweep.hpp"
#include "bpfem/sweep/direct/DirectSweep.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include <algorithm>
#include <memory>
#include <sstream>

namespace fastsweep_tests {

// Project the full compact operator with fixed physical traces. Exercise both
// the signal-only model and the model with an evanescent mode per port.
static void checkModalAlpsProjection(int order, bool includeEvanescent) {
    using Vector = fem::fastsweep::AlpsVector;
    using Block = fem::fastsweep::AlpsBlock;
    const auto mesh = makeTfeGuide();
    fem::EdgeTopology topology(mesh, order);
    fem::PortModeSolver modes(mesh, topology);
    fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {2});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 2.5, 47.}, {2, 20, 1}};
    double lo = 0., hi = 1.e20;
    for (const auto& port : project.ports) {
        auto pair = builder.build(port.faceId);
        lo = std::max(lo, pair.modes.at(0).cutoffFrequencyHz());
        hi = std::min(hi, pair.modes.at(1).cutoffFrequencyHz());
        if (!includeEvanescent) pair.modes.resize(1);
        modes.setMultiMode(port.faceId, std::move(pair));
    }
    require(lo < hi, "Expected a single-mode frequency interval");
    const auto f0 = (lo + hi) / 2.;
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::tfe::ModalSystem exact(assembler, project, modes);
    fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver solver;
    std::ostringstream console;
    fem::Logger log(console);
    fem::sweep::SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
    ctx.fullSMatrix = ctx.modalTfe = true;
    fem::sweep::alps::ModalAlps reduced(ctx, f0);
    const auto ni = exact.interiorSize();
    const auto n = ni + exact.modeCount();
    Block v(3, Vector(n));
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < v.size(); ++j)
            v[j][i] = Complex(std::cos((i+1)*(j+1.)), std::sin((i+2)*(j+2.)));
    }
    auto reference = v.front();
    const auto factors = exact.scales(f0);
    for (std::size_t i = ni; i < n; ++i) reference[i] *= factors[i-ni];
    exact.mass().multiply(reference, reference);
    for (std::size_t i = ni; i < n; ++i) reference[i] *= factors[i-ni];
    const auto a1 = reduced.applyA1(v.front());
    const double k0 = 2. * fem::pi * f0 / fem::c0;
    for (std::size_t i = 0; i < n; ++i) {
        const auto expected = 2. * k0 * k0 * reference[i];
        require(std::abs(a1.at(i)-expected) < 1.e-11 * (1.+std::abs(expected)), "Wrong TFE frozen mass term");
    }
    reduced.build(v);
    auto portsOnly = reduced;
    portsOnly.releaseFullOrderStorage();
    bool rejectedLift = false;
    try { (void)portsOnly.liftField(f0, Vector(v.size())); }
    catch (const std::logic_error&) { rejectedLift = true; }
    require(rejectedLift, "Matrix-only ALPS retained the full-order basis");
    if (includeEvanescent) {
        bool rejectedCutoff = false;
        try { (void)portsOnly.solveReducedBatch(hi); }
        catch (const std::invalid_argument&) { rejectedCutoff = true; }
        require(rejectedCutoff, "Port-only projection lost the evanescent cutoff check");
    }
    for (double f : {f0, .8*lo+.2*hi, .2*lo+.8*hi}) {
        // Preserve the physical trace of every basis column, including
        // evanescent rows. Project the original full matrix independently.
        const auto current = exact.scales(f);
        auto w = v;
        for (auto& col : w)
            for (std::size_t i = ni; i < n; ++i) col[i] *= factors[i-ni] / current[i-ni];
        const auto af = exact.matrix(f);
        const auto coords = reduced.solveReducedBatch(f);
        const auto portCoords = portsOnly.solveReducedBatch(f);
        require(portCoords == coords, "Releasing ALPS full-order data changed modal coordinates");
        require(coords.size() == 2, "Evanescent modes must not become incident channels");
        for (std::size_t j = 0; j < 2; ++j) {
            const auto rhs = exact.rhs(f, j);
            Vector x(n), atExpansion(n);
            for (std::size_t k = 0; k < w.size(); ++k)
                for (std::size_t i = 0; i < n; ++i) {
                    x[i] += w[k][i] * coords.at(j).at(k);
                    atExpansion[i] += v[k][i] * coords[j][k];
                }
            auto r = af.multiply(x);
            double err = 0.;
            for (std::size_t i = 0; i < n; ++i) {
                r[i] -= rhs[i];
                err = std::max(err, std::abs(r[i]));
            }
            for (const auto& col : w) {
                require(std::abs(fem::fastsweep::bilinear(col,r)) < 1.e-9 * std::abs(rhs[ni+j]),
                        "TFE ALPS failed the physical-trace transpose projection");
            }
            // In physical space the field must equal the original basis at f0
            // with the current reduced coefficients, even away from f0.
            const auto expectedField = exact.lift(f0, atExpansion);
            const auto field = reduced.liftField(f, coords[j]);
            require(field.size() == expectedField.size(), "TFE ALPS changed the lifted field size");
            for (std::size_t i = 0; i < field.size(); ++i)
                require(std::abs(field[i] - expectedField[i]) < 1.e-10, "TFE ALPS changed the physical trace");
            const auto sample = reduced.residual(f, j, coords[j]);
            require(std::abs(sample.trueRelative.value() - err/std::abs(rhs[ni+j])) < 1.e-10,
                    "Wrong incident TFE true residual");
            const auto s = reduced.matrixColumn(f, j, coords[j]);
            require(s == portsOnly.matrixColumn(f, j, portCoords[j]),
                    "ALPS matrix-only solve changed modal port response");
            require(s.size() == 2, "Evanescent rows leaked into the matrix");
            for (std::size_t i = 0; i < 2; ++i)
                require(std::abs(s[i] - x[ni+i] + (i==j ? 1. : 0.)) < 1.e-10, "Wrong modal S readout");
        }
    }
}

void testModalDirect() {
    checkModalTraceReference();
    for (int order : {0, 1}) {
        checkModalAlpsProjection(order, true);
        checkModalAlpsProjection(order, false);
    }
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
#ifdef BPFEM_USE_MKL
    // The shared start block contains both unit incident columns at f0, even
    // when the project specifies a single non-unit drive with nonzero phase.
    {
        fem::sweep::AlpsOptions opt;
        opt.fullProjection = true;
        opt.order = 1;
        fem::sweep::AlpsSweep alps(project, assembler, modes, opt);
        columns.clear();
        const auto center = alps.run({grid.front()}, ctx);
        require(center.matrixPoints.size() == 1 && center.matrixPoints.front().values.size() == 4 &&
                columns.size() == 2, "Block ALPS must solve both modal TFE unit drives");
        auto noFields = ctx;
        noFields.wantsMatrixField = {};
        noFields.onMatrixFieldSolved = {};
        opt.reportedTrueResidualTolerance = 1.e-8;
        fem::sweep::AlpsSweep residualOnly(project, assembler, modes, opt);
        const auto checked = residualOnly.run({grid.front()}, noFields);
        require(console.str().find("full_order_released") == std::string::npos,
                "Modal ALPS discarded data needed for fields or residuals");
        opt.reportedTrueResidualTolerance.reset();
        fem::sweep::AlpsSweep sOnly(project, assembler, modes, opt);
        const auto compact = sOnly.run({grid.front()}, noFields);
        require(console.str().find("full_order_released") != std::string::npos,
                "Modal ALPS failed to release unused full-order storage");
        for (std::size_t j = 0; j < 4; ++j) {
            const auto s = center.matrixPoints.front().values[j];
            requireNear(s, checked.matrixPoints.at(0).values.at(j), 1.e-12, "Modal ALPS residual-only solve");
            requireNear(s, compact.matrixPoints.at(0).values.at(j), 1.e-12, "Modal ALPS compact solve");
            requireNear(s, matrix.matrixPoints.front().values[j], 1.e-9,
                        "Modal ALPS differs from modal Direct at expansion frequency");
            requireNear(s, columns[j/2].at(j%2), 1.e-9, "Modal ALPS lifted field normalization");
        }
    }
#endif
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
