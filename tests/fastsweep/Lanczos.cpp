#include "Checks.hpp"
#include "BoundaryChecks.hpp"
#include "WaveguideFixture.hpp"
#include "../../src/sweep/alps/ModalAlps.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/linalg/PardisoBackend.hpp"
#include "bpfem/sweep/alps/AlpsSweep.hpp"
#include "bpfem/sweep/mgawe/MgaweSweep.hpp"
#include "bpfem/sweep/wcawe/WcaweSweep.hpp"

#include "bpfem/fastsweep/LanczosPadeModel.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/sweep/alps/BlockLanczos.hpp"
#include "bpfem/sweep/alps/AlpsBandSelector.hpp"
#include "bpfem/sweep/alps/PortFit.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace fastsweep_tests {

#ifdef BPFEM_USE_MKL
template <typename Backend>
static void checkBlockAlpsFactorLifetime(Backend& backend, const fem::sweep::SweepContext& context) {
    fem::sweep::SweepContext ctx{context.project, context.assembler, context.portModeSolver,
                                 context.extractor, backend, context.log, {}};
    ctx.fullSMatrix = true;
    struct Sink final : fem::sweep::SweepOutputSink {
        mutable fem::fastsweep::FastSweepDiagnostics summary;
        void diagnostics(const fem::fastsweep::FastSweepDiagnostics& d,
                         std::optional<std::size_t> incident, fem::Logger*) const override {
            if (!incident) summary = d;
        }
    };
    auto sink = std::make_shared<Sink>();
    ctx.outputSink = sink;
    fem::sweep::AlpsOptions opts;
    opts.fullProjection = true;
    opts.order = 2;
    fem::sweep::AlpsSweep sweep(ctx.project, ctx.assembler, ctx.portModeSolver, opts);
    for (std::size_t run = 1; run <= 2; ++run) {
        const auto result = sweep.run({.8e9, 1.e9, 1.2e9}, ctx);
        const auto stats = backend.factorizationStatistics();
        require(result.matrixPoints.size() == 3 && stats.numericFactorizationCount == run &&
                stats.factorizedSolveCallCount == 2*run && stats.factorizedRhsSolveCount == 4*run &&
                stats.batchRhsMax == 2, "ALPS lost backend counters or rebuilt a shared factorization");
        require(sink->summary.factorizedSolveCallCount == 2 && sink->summary.factorizedRhsSolveCount == 4 &&
                sink->summary.batchRhsMax == 2, "ALPS reported cumulative backend work for a single run");
        const auto rhs = ctx.assembler.buildUnitPortRhs(1.e9, 0);
        bool released = false;
        try { (void)backend.solveFactorized(rhs); }
        catch (const std::exception& e) { released = std::string(e.what()).find("factoriz") != std::string::npos; }
        require(released, "Block ALPS retained the full-order factorization");
    }

    // The same backend has a historical maximum width of two. The following
    // algorithms issue only scalar solves and must report a local width of one.
    const auto checkScalar = [&](auto& strategy, bool matrix, const char* message) {
        ctx.fullSMatrix = matrix;
        sink->summary = {};
        const auto before = backend.factorizationStatistics();
        strategy.run({.98e9, 1.e9, 1.02e9}, ctx);
        const auto after = backend.factorizationStatistics();
        require(after.factorizedRhsSolveCount > before.factorizedRhsSolveCount && after.batchRhsMax == 2 &&
                sink->summary.factorizedRhsSolveCount == after.factorizedRhsSolveCount - before.factorizedRhsSolveCount &&
                sink->summary.factorizedSolveCallCount == after.factorizedSolveCallCount - before.factorizedSolveCallCount &&
                sink->summary.batchRhsMax == 1, message);
    };
    fem::sweep::WcaweOptions wc;
    wc.order = 2;
    fem::sweep::WcaweSweep wcawe(ctx.project, ctx.assembler, ctx.portModeSolver, wc);
    checkScalar(wcawe, false, "WCAWE reported cumulative backend work for a single run");
    fem::sweep::MgaweOptions mg;
    mg.expansionPointCount = 1;
    mg.localOrder = 2;
    fem::sweep::MgaweSweep mgawe(ctx.project, ctx.assembler, ctx.portModeSolver, mg);
    checkScalar(mgawe, true, "Matrix MGAWE reported cumulative backend work for a single run");
    checkScalar(mgawe, false, "Legacy MGAWE missed work or inherited the last run");
    mg.adaptiveTrueResidual = true;
    fem::sweep::MgaweSweep adaptive(ctx.project, ctx.assembler, ctx.portModeSolver, mg);
    checkScalar(adaptive, false, "Adaptive MGAWE reported cumulative backend work for a single run");
}

static void testBlockAlpsScatteringMatrix() {
    using Diagnostics = fem::fastsweep::FastSweepDiagnostics;
    struct Sink final : fem::sweep::SweepOutputSink {
        mutable std::map<std::size_t, Diagnostics> columns;
        mutable Diagnostics summary;
        void diagnostics(const Diagnostics& d, std::optional<std::size_t> k, fem::Logger*) const override {
            if (k) columns.emplace(*k, d);
            else summary = d;
        }
    };
    const auto mesh = makeWavePortTestMesh();
    fem::EdgeTopology topology(mesh, 0);
    const std::vector<double> frequencies{.8e9, 1.e9, 1.2e9};
    const int edge[][2] = {{1, 2}, {1, 3}, {1, 4}, {2, 3}};
    for (std::size_t n : {1, 2, 3, 4}) {
        fem::PortModeSolver modes(mesh, topology);
        fem::ProjectDefinition project;
        for (int p = static_cast<int>(n) - 1; p >= 0; --p) {
            const auto face = 10 * (p + 1);
            auto mode = makePortMode(face, topology.edgeZeroDofForNodes(edge[p][0], edge[p][1]));
            mode.cutoffWavenumberSquared = 120. + 25. * p;
            modes.setPrecomputed(face, mode);
            // No source for N=1, nontrivial excitations otherwise. Matrix mode supplies its own units.
            project.ports.push_back({5 + 7 * p, face, 1, p > 0, p * 0.1, p * 18.});
        }
        fem::FEMAssembler assembler(mesh, project, topology, modes);
        assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
        const fem::ResultExtractor extract(project, modes);
        DenseReferenceSolver solver, direct;
        fem::sweep::AlpsOptions opts;
        opts.fullProjection = true;
        opts.order = 6;
        opts.reportedTrueResidualTolerance = 1.e-8;
        fem::sweep::AlpsSweep alps(project, assembler, modes, opts);
        std::ostringstream stream;
        fem::Logger log(stream);
        fem::sweep::SweepContext ctx{project, assembler, modes, extract, solver, log, {}};
        ctx.fullSMatrix = true;
        auto sink = std::make_shared<Sink>();
        ctx.outputSink = sink;
        ctx.wantsMatrixField = [n](std::size_t k, double f){ return k == n-1 && f == 1.e9; };
        std::vector<Complex> field;
        ctx.onMatrixFieldSolved = [&](std::size_t k, double f, const auto& x) {
            require(k == n-1 && f == 1.e9 && field.empty(), "Unexpected ALPS matrix field");
            field = x;
        };
        const auto out = alps.run(frequencies, ctx);
        require(out.matrixPoints.size() == frequencies.size() && out.points.empty(), "Missing ALPS matrix points");
        require(solver.solveCount <= n * opts.order, "Repeated ALPS block builds");
        require(sink->columns.size() == n && sink->summary.trueResidualWithinTolerance.value_or(false),
                "Missing or failed ALPS matrix residuals");
        double worst = 0.;
        for (std::size_t k = 0; k < n; ++k) {
            const auto& diagnostic = sink->columns.at(k);
            require(diagnostic.reducedFactorizationCount == 0 && diagnostic.reducedRhsSolveCount == 0,
                    "ALPS counted shared reduced work per incident column");
            double columnWorst = 0.;
            for (const auto& sample : diagnostic.residualSamples)
                columnWorst = std::max(columnWorst, sample.trueRelative.value());
            require(diagnostic.maximumRelativeResidual == columnWorst,
                    "ALPS missing maximum relative residual for incident column");
            worst = std::max(worst, columnWorst);
        }
        require(sink->summary.maximumRelativeResidual == worst,
                "ALPS missing maximum relative residual for matrix");
        const auto& d = sink->summary;
        require(d.initialBlockWidth == static_cast<int>(n) && !d.retainedBlockWidths.empty(),
                "Missing ALPS starting block width");
        int width = d.initialBlockWidth, retained = 0;
        std::size_t rhsCount = 0;
        for (int kept : d.retainedBlockWidths) {
            require(width > 0 && kept >= 0 && kept <= width, "Impossible ALPS block deflation");
            rhsCount += width;
            retained += kept;
            width = kept;
        }
        // Widths precede the final Euclidean QR, which can deflate further.
        require(rhsCount == solver.solveCount && retained >= d.romDimension &&
                rhsCount == static_cast<std::size_t>(d.romDimension + d.deflatedColumns),
                "ALPS retained widths differ from the shared Krylov basis or RHS count");
        require(d.reducedFactorizationCount == frequencies.size() &&
                d.reducedRhsSolveCount == frequencies.size()*n,
                "ALPS must factor once per frequency and solve every incident column");
        require(d.maxReciprocityError && d.maxUnitarityError && d.maxSingularValue &&
                d.maxReciprocityErrorHz && d.maxUnitarityErrorHz && d.maxSingularValueHz,
                "Missing ALPS full-matrix physics diagnostics");
        require(stream.str().find("full_order_released") == std::string::npos,
                "ALPS discarded full-order data requested for fields and residuals");
        auto reducedContext = ctx;
        reducedContext.wantsMatrixField = {};
        reducedContext.onMatrixFieldSolved = {};
        if (n == 2) {
            auto residuals = std::make_shared<Sink>();
            reducedContext.outputSink = residuals;
            auto strict = opts;
            strict.reportedTrueResidualTolerance = 1.e-30;
            fem::sweep::AlpsSweep residualOnly(project, assembler, modes, strict);
            const auto strictResult = residualOnly.run(frequencies, reducedContext);
            require(residuals->summary.trueResidualWithinTolerance == false &&
                    residuals->summary.maximumRelativeResidual == worst &&
                    strictResult.matrixPoints.size() == frequencies.size(),
                    "ALPS reporting tolerance suppressed output or changed the residual");
            auto fieldOptions = opts;
            fieldOptions.reportedTrueResidualTolerance.reset();
            fem::sweep::AlpsSweep fieldOnly(project, assembler, modes, fieldOptions);
            auto fieldContext = ctx;
            fieldContext.outputSink.reset();
            field.clear();
            fieldOnly.run(frequencies, fieldContext);
            require(!field.empty() && stream.str().find("full_order_released") == std::string::npos,
                    "ALPS prematurely released data with a single full-order request");
        }
        opts.reportedTrueResidualTolerance.reset();
        fem::sweep::AlpsSweep matrixOnly(project, assembler, modes, opts);
        auto compactSink = std::make_shared<Sink>();
        reducedContext.outputSink = compactSink;
        const auto reduced = matrixOnly.run(frequencies, reducedContext);
        require(compactSink->summary.maximumRelativeResidual < 0.,
                "ALPS invented an unrequested residual");
        require(compactSink->columns.size() == n &&
                compactSink->summary.maxPowerDeviation == sink->summary.maxPowerDeviation,
                "ALPS power diagnostics changed after full-order storage release");
        require(stream.str().find("full_order_released") != std::string::npos,
                "Missing ALPS working-set snapshot after full-order storage release");
        if (n == 2) {
            fem::linalg::PardisoBackend pardiso;
            checkBlockAlpsFactorLifetime(pardiso, ctx);
#ifdef BPFEM_USE_MUMPS
            fem::linalg::MumpsBackend mumps(fem::linalg::MumpsMode::InCore, 0.);
            checkBlockAlpsFactorLifetime(mumps, ctx);
#endif
        }
        require(reduced.matrixPoints.size() == out.matrixPoints.size(), "Reduced ALPS lost frequencies");
        for (std::size_t i = 0; i < frequencies.size(); ++i) {
            const auto f = frequencies[i];
            const auto& point = out.matrixPoints[i];
            require(point.frequencyHz == f && point.values.size() == n*n, "Malformed ALPS matrix");
            require(reduced.matrixPoints[i].values.size() == n*n, "Reduced ALPS lost matrix entries");
            for (std::size_t j = 0; j < n*n; ++j)
                requireNear(reduced.matrixPoints[i].values[j], point.values[j], 1.e-12,
                            "ALPS matrix changed after full-order storage release");
            for (std::size_t k = 0; k < n; ++k) {
                std::vector<Complex> rhs;
                auto a = assembler.assemble(f, rhs, k);
                auto x = direct.solve(a, rhs, {}).field;
                auto column = extract.extractMatrixColumn(f, k, x);
                for (std::size_t j = 0; j < n; ++j)
                    requireNear(point.values[k*n+j], column[j], 1.e-9, "ALPS matrix differs from Direct");
                require(sink->columns.at(k).residualSamples.size() == frequencies.size(), "Incomplete ALPS samples");
                if (ctx.wantsMatrixField(k, f)) {
                    require(field.size() == x.size(), "Missing ALPS matrix field");
                    for (std::size_t j = 0; j < x.size(); ++j)
                        requireNear(field[j], x[j], 1.e-9, "ALPS lifted wrong incident field");
                }
            }
        }
    }
}

// A zero second drive cannot be deflated as if it were an ordinary dependent
// direction. That would quietly publish a fictitious S22=-1 column.
static void testBlockAlpsMissingDrive() {
    const auto mesh = makeWavePortTestMesh();
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    auto missing = makePortMode(20, topology.edgeZeroDofForNodes(1, 3));
    missing.couplingWeights.front().second = 0.;
    modes.setPrecomputed(20, missing);
    fem::ProjectDefinition project;
    project.ports = {{2, 10, 1}, {8, 20, 1}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extract(project, modes);
    DenseReferenceSolver solver;
    std::ostringstream stream;
    fem::Logger log(stream);
    fem::sweep::SweepContext ctx{project, assembler, modes, extract, solver, log, {}};
    ctx.fullSMatrix = true;
    fem::sweep::AlpsOptions opts;
    opts.fullProjection = true;
    opts.order = 2;
    fem::sweep::AlpsSweep alps(project, assembler, modes, opts);
    bool rejected = false;
    try {
        (void)alps.run({1.e9}, ctx);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected && solver.solveCount == 0, "ALPS accepted a zero incident channel");
}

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
    for (const auto& [ports, spectrum] : {std::pair{true, false}, std::pair{false, true}, std::pair{true, true}}) {
        auto adaptive = options;
        adaptive.adapt.fitPorts = ports;
        adaptive.adapt.selectEigen = spectrum;
        fem::sweep::AlpsSweep offline(project, assembler, modes, adaptive);
        require(rejects<std::invalid_argument>([&] { offline.buildOffline(1.e9, solver, {}); })
                && !offline.ready() && solver.solveCount == 0,
                "ALPS legacy offline build silently ignored matrix adaptivity");
    }
    fem::sweep::AlpsSweep alps(project, assembler, modes, options);
    alps.buildOffline(1.e9, solver, {});
    require(solver.solveCount <= 6, "ALPS block method exceeded two RHS per block");
    // The projection must remain bound to its own full-order matrices
    // when another copy is reset, or when a container moves the sweep.
    auto saved = alps;
    auto moved = std::move(saved);
    require(!saved.ready() && moved.ready(), "Moved ALPS still advertises a usable projection");
    std::ostringstream resetText;
    fem::Logger resetLog(resetText);
    fem::sweep::SweepContext resetContext{project, assembler, modes, extract, solver, resetLog, {}};
    require(rejects<std::invalid_argument>([&] { alps.run({}, resetContext); }) && !alps.ready(),
            "Empty sweep must clear the previous ALPS state");
    require(rejects<std::runtime_error>([&] { (void)saved.reconstructField(1.e9); }),
            "Moved ALPS still accepts a field reconstruction");
    for (double frequency : {.8e9, 1.e9, 1.2e9}) {
        std::vector<Complex> rhs;
        const auto matrix = assembler.assemble(frequency, rhs);
        const auto direct = extract.extract(frequency, solver.solve(matrix, rhs, {}).field);
        const auto actual = moved.evaluate(frequency);
        requireNear(actual.s11, direct.s11, 1.e-9, "ALPS restored reflection differs from Direct");
        requireNear(actual.s21, direct.s21, 1.e-9, "ALPS restored transmission differs from Direct");
        const auto field = moved.reconstructField(frequency);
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
    requireNear(center.s11, moved.evaluate(1.e9).s11, 1.e-9, "Projected Pade lost expansion point");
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

static void testRejectedModalPortFit() {
    const auto mesh = makeTfeGuide();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {1});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}, {2, 20, 1}};
    for (const auto& port : project.ports) modes.setMultiMode(port.faceId, builder.build(port.faceId));
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver solver;
    std::ostringstream console;
    fem::Logger log(console);
    fem::sweep::SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
    ctx.modalTfe = ctx.fullSMatrix = true;
    fem::sweep::alps::ModalAlps modal(ctx, 10.e9);
    const auto exact = modal.portRatios(9.5e9);
    fem::AlpsAdaptivity config;
    config.conditionLimit = fem::sweep::alps::PortFit::condition(9.e9, 11.e9, 3);
    require(rejects<std::runtime_error>([&] { modal.fitPorts(9.e9, 11.e9, config); }),
            "Modal ALPS accepted the rejected first port degree");
    require(rejects<std::logic_error>([&] { (void)modal.fitReport(); }),
            "Modal ALPS exposed an incomplete fit after first-degree rejection");
    require(modal.portRatios(9.5e9) == exact, "Failed ALPS fit replaced the original port scales");
    modal.fitPorts(9.e9, 11.e9, {});
    require(modal.fitReport().degree == 7 && modal.portRatios(10.e9) == std::vector<double>{1., 1.},
            "Modal ALPS failed to recover after a rejected fit");
}

static void testAlpsBandReuse() {
    using namespace fem::fastsweep;
    const auto identity = [](AlpsVector x) { return x; };
    const auto solve = [](AlpsBlock x) { return x; };
    // The third coordinate weakly couples to two out-of-band directions.
    // The three-step prefix resolves one in-band pair, the starting block cannot certify it.
    const auto mass = [](const AlpsVector& x) {
        return AlpsVector{x[0] + 1.e-4*x[1], 1.e-4*(x[0]+x[2]) + 2.*x[1], 1.e-4*x[1] + 10.*x[2]};
    };
    AlpsBandSelector band({9., 10., 11.}, 1, 1.e-7, [](double) { return std::vector<double>{1.}; });
    const auto build = [&](int cap, double excitation = 1.) {
        return buildBlockLanczos({{0., 0., excitation}}, identity, mass, solve,
                                 {10., 9., 11., cap, 1.e-12, false, false, &band});
    };
    const auto& report = band.report;
    auto selected = [&] {
        const auto out = build(3);
        require(report.accepted && out.reason == "band_selected" && out.steps == 3
                && report.history.size() == 3 && !report.history.front().stable
                && std::isnan(report.history.front().sChange) && out.basis.size() == 2
                && report.eigenCount == 1 && report.background == 1,
                "ALPS failed to select from three independent block steps");
        require(!band.checkPreflight(0, {123.}), "ALPS reuse fixture needs a recorded mismatch");
    };
    selected();
    const auto shortRun = build(1);
    require(!report.accepted && shortRun.reason == "band_limit_full_basis"
            && report.history.size() == 1 && !report.history.front().stable
            && std::isnan(report.history.front().sChange) && !report.eigenCount && !report.background
            && !report.firstMismatchFrequencyHz && !report.preflightFactorizationCount,
            "ALPS reused a prior spectrum, compression or preflight result");
    selected();
    require(rejects<std::runtime_error>([&] { build(3, 0.); }) && !report.accepted
            && report.history.empty() && !report.firstMismatchFrequencyHz,
            "Failed ALPS restart left the prior compression visible");
    selected();
}

static void testAlpsPositiveFrequencies() {
    using namespace fem::fastsweep;
    // Stress an extremely broad mathematical interval. The endpoint margin exceeds
    // the lower bound. Zero lambda and a finite lambda whose frequency overflows
    // have no valid mapping. A zero or purely imaginary root is not positive.
    const double center = 1.e160;
    AlpsBandSelector band({center}, 1, 1.e-7, [](double) { return std::vector<double>{1.}; });
    const AlpsVector spectrum{0., 1.e-300, -2., -1., 10.};
    const auto mass = [&](AlpsVector x) {
        for (std::size_t i = 0; i < x.size(); ++i) x[i] *= spectrum[i];
        return x;
    };
    AlpsBlock q(spectrum.size(), AlpsVector(spectrum.size()));
    for (std::size_t i = 0; i < q.size(); ++i) q[i][i] = 1.;
    const auto out = buildBlockLanczos(q, [](AlpsVector x) { return x; }, mass, [](AlpsBlock x) { return x; },
                                       {center, .1, 2.*center, 1, 1.e-12, false, false, &band});
    require(band.report.history.back().inBand == 1 && out.converged == 1 && out.frequenciesHz.size() == 1
            && std::abs(out.frequenciesHz.front()/center - std::sqrt(1.2)) < 1.e-14,
            "ALPS counted a missing, zero or imaginary mapped pole as a positive frequency");
    for (const auto& pair : band.report.pairs) {
        require(pair.inBand == (pair.lambdaReal == 10.), "ALPS mapped an invalid root into the band");
        if (pair.lambdaReal == 0. || pair.lambdaReal == 1.e-300)
            require(!std::isfinite(pair.real) && !std::isfinite(pair.residual),
                    "ALPS claimed a frequency or checked residual for an unmapped pole");
    }
}

static void testAlpsRitzScale() {
    using namespace fem::fastsweep;
    // A0 = I, q = e2, A1 q = s [0.1, 1]^T. The two lengths fit in
    // double at s = 1e308 but their sum does not. Scaling A1 preserves rho.
    const auto identity = [](AlpsVector x) { return x; };
    const auto solve = [](AlpsBlock x) { return x; };
    for (double scale : {1., 1.e308}) {
        const auto mass = [&](const AlpsVector& x) {
            return AlpsVector{scale*(.1*x[0]+.1*x[1]), scale*(.1*x[0]+x[1])};
        };
        for (bool adaptive : {false, true}) {
            AlpsBandSelector band({2., 10., 18.}, 1, 1.e-7, [](double) { return std::vector<double>{1.}; });
            const auto out = buildBlockLanczos({{0., 1.}}, identity, mass, solve,
                {10., 2., 18., 1, 1.e-12, false, false, adaptive ? &band : nullptr});
            requireNear(out.residuals.at(0), .1/(1.+std::sqrt(1.01)), 1.e-14,
                        "ALPS Ritz residual changed with pencil scale");
            require(out.converged == 0, "ALPS denominator overflow certified an unresolved pole");
        }
    }
}

static void testAlpsPencilContracts() {
    using namespace fem::fastsweep;
    const double infinity = std::numeric_limits<double>::infinity();
    const auto unit = [](double) { return std::vector<double>{1.}; };
    const auto identity = [](AlpsVector x) { return x; };
    const auto mass = [](const AlpsVector& x) { return AlpsVector{x[0]+x[1], x[0]+10.*x[1]}; };
    const AlpsBlock start{{0., 1.}};
    const BlockLanczosOptions base{10., 9., 11., 1, 1.e-12, false};
    for (bool adaptive : {false, true}) {
        AlpsBandSelector band({9., 10., 11.}, 1, 1.e-7, unit);
        auto options = base;
        if (adaptive) options.band = &band;
        for (auto width : {1U, 3U}) {
            int calls0 = 0, calls1 = 0;
            const auto a0 = [&](AlpsVector x) {
                if (++calls0 > 1) x.assign(width, 1.);
                return x;
            };
            const auto a1 = [&](AlpsVector x) {
                if (++calls1 == 1) return mass(x);
                x.assign(width, 10.);
                return x;
            };
            // Equal but wrong image dimensions can falsely certify A1 u = 10 A0 u.
            require(rejects<std::runtime_error>([&] {
                buildBlockLanczos(start, a0, a1, [](AlpsBlock x) { return x; }, options);
            }), "ALPS certified Ritz images from another dimension");
        }
    }
    int solves = 0;
    const auto solve = [&](AlpsBlock x) {
        ++solves;
        for (auto& column : x) column.resize(2);
        return x;
    };
    for (auto member : {&BlockLanczosOptions::upperHz, &BlockLanczosOptions::expansionHz,
                        &BlockLanczosOptions::dropTolerance}) {
        auto bad = base;
        bad.*member = infinity;
        require(rejects<std::invalid_argument>([&] { buildBlockLanczos(start, identity, mass, solve, bad); })
                && solves == 0, "ALPS used nonfinite controls in a solve");
    }
    require(rejects<std::invalid_argument>([&] {
        buildBlockLanczos({{0., 1.}, {1.}}, identity, mass, solve, base);
    }) && solves == 0, "ALPS sent a ragged starting block to an external solver");
    for (double value : {0., -1., infinity, std::numeric_limits<double>::quiet_NaN()}) {
        require(rejects<std::invalid_argument>([&] { AlpsBandSelector bad({value}, 1, 1.e-7, unit); }),
                "ALPS allowed an invalid band frequency");
        AlpsBandSelector badScale({10.}, 1, 1.e-7, [=](double) { return std::vector<double>{value}; });
        auto options = base;
        options.band = &badScale;
        require(rejects<std::invalid_argument>([&] { buildBlockLanczos(start, identity, mass, solve, options); }),
                "ALPS accepted an invalid port scale ratio");
    }
}

static void testAdaptiveAlps() {
    testAlpsPencilContracts();
    testAlpsBandReuse();
    testAlpsPositiveFrequencies();
    testAlpsRitzScale();
    using namespace fem::fastsweep;
    using fem::sweep::alps::PortFit;
    AlpsBandSelector invalidBand({9., 11.}, 1, 1.e-7, [](double) { return std::vector<double>{1.}; });
    BlockLanczosResult state;
    state.basis = {{1.}};
    const auto identityOperator = [](const AlpsVector& x) { return x; };
    require(rejects<std::invalid_argument>([&] {
        invalidBand.inspect(state, {{1., 2.}}, identityOperator, identityOperator, {10.,9.,11.,3,1.e-12,false});
    }), "ALPS accepted a nonsquare projected pencil");
    require(rejects<std::invalid_argument>([&] {
        invalidBand.inspect(state, {{std::numeric_limits<double>::quiet_NaN()}},
                            identityOperator, identityOperator, {10.,9.,11.,3,1.e-12,false});
    }), "ALPS passed a NaN projected coefficient to the eigensolver");
    fem::AlpsAdaptivity config;
    PortFit fit;
    auto sample=[](double f) { return std::vector<double>{1.+.1*(f-10.), 2.+.1*std::pow(f-10.,3)}; };
    config.conditionLimit=PortFit::condition(9.,11.,5);
    fit.build(9.,11.,config,sample);
    require(fit.report.degree==3 && fit.report.conditions.size()==2 && fit.report.stop=="condition_limit"
            && fit.report.maxRelativeError<1.e-13 && std::abs(fit.evaluate(10.3)[1]-sample(10.3)[1])<1.e-13,
            "ALPS: equality at condition limit must return previous degree, exact cubic");
    config.degreeCap=3;
    fit.build(9.,11.,config,sample);
    require(fit.report.stop=="degree_cap" && fit.report.conditions.size()==1, "ALPS fit ignored cap");
    config.conditionLimit=PortFit::condition(9.,11.,3);
    bool failed=false;
    try { fit.build(9.,11.,config,sample); }
    catch (const std::runtime_error& e) { failed=std::string(e.what()).find("first_degree_rejected")!=std::string::npos; }
    require(failed,"ALPS returned degree one after rejected first trial");
    config.conditionLimit = 1.e12;
    require(rejects<std::runtime_error>([&] {
        fit.build(9., 11., config, [](double f) { return std::vector<double>{f == 11. ? 1. : 0.}; });
    }), "ALPS accepted a zero port scale");
    require(rejects<std::invalid_argument>([&] { (void)fit.evaluate(11.); }),
            "ALPS evaluated a partially accumulated Chebyshev series");
    for (auto [lo,hi,degree]:std::vector<std::tuple<double,double,int>>{{9.35,9.65,3},{9.,11.,7},{9.,11.6,9}}) {
        fit.build(lo,hi,{},[](double) { return std::vector<double>{1.}; });
        require(fit.report.degree==degree,"ALPS unexpected condition degree on chapter band");
    }

    // One-sided external evidence, duplicate in-band complex roots, and an
    // infinite mapped frequency. Only the first background direction couples.
    const auto identity=[](AlpsVector x) { return x; };
    const auto ratios=[](double) { return std::vector<double>{1.}; };
    const auto pole=[](Complex f) { return 2./(f*f/100.-1.); };
    auto trial=[&](Complex root, bool bad, bool overlap, bool guard=false) {
        AlpsBandSelector selector({9.1,10.,10.9},1,1.e-7,ratios,guard);
        BlockLanczosResult out;
        const AlpsVector spectrum{pole(12.),pole(root),pole(root),0.,pole(overlap?Complex(11.1,.3):Complex(12.5))};
        const auto multiply=[&](AlpsVector x) {
            for (int i=0;i<5;++i) x[(i+4)%5]*=spectrum[i]+(bad?1.e-4:0.);
            return x;
        };
        for (int size=3;size<=5;++size) {
            AlpsBlock h(size,AlpsVector(size));
            out.steps=size-2;
            out.basis.assign(size,AlpsVector(5));
            out.retainedBlockWidths.assign(size,1);
            for (int j=0;j<size;++j) {
                h[j][j]=spectrum[j];
                out.basis[j][(j+4)%5]=1.;
            }
            const auto original=out.basis;
            const bool accepted=selector.inspect(out,h,identity,multiply,{10.,9.,11.,3,1.e-12,false});
            if (accepted) {
                auto copy=selector;
                require(copy.backupPrefix(out.basis)==original,"Lost uncompressed ALPS prefix");
                require(!copy.checkPreflight(0,{123.}),"ALPS accepted a different preflight response");
                copy.rejectCompression("online_mismatch_full_prefix");
                require(copy.checkOnline(0,{1.}), "ALPS rejected its restored prefix");
                const auto& audit = copy.report;
                require(audit.preflightError && *audit.preflightError > 100. && audit.onlineError < 10.
                        && audit.firstMismatchFrequencyHz == 9.1 && audit.firstMismatchResponse == 1
                        && audit.firstMismatchIncident == 1 && audit.preflightFactorizationCount == 1
                        && audit.preflightRhsSolveCount == 1,
                        "ALPS lost the rejected candidate error when evaluating the restored prefix");
                require(!copy.report.accepted && !copy.report.eigenCount && !copy.report.background,
                        "ALPS retained rejected compression diagnostics");
                for (const auto& pair:copy.report.pairs)
                    require(!pair.selected,"ALPS reported rejected directions");
            }
            require(size==5 || !accepted,"ALPS stopped before two stable changes");
            require(!out.basis.empty() && (accepted || out.basis.size()==size),"ALPS fallback lost basis");
        }
        return selector.report;
    };
    const auto r=trial({9.5,.05},false,false);
    require(r.accepted && r.eigenCount==2 && r.background==1 && r.history.back().size==5
            && r.history.back().step==3, "ALPS lost a repeated root or required two brackets");
    require(trial(9.,false,false).accepted && trial(11.,false,false).accepted, "ALPS excluded band endpoints");
    require(trial(9.5,true,false).status=="unresolved_in_band", "ALPS accepted a false eigenpair");
    const auto response=trial(9.5,true,false,true);
    require(response.status=="response_only" && response.accepted && response.selectionError<1.e-7,
            "ALPS response check hid unresolved Ritz pairs");
    require(trial(12.,false,false).status=="no_in_band_root", "ALPS selected empty spectrum");
    require(trial(9.5,false,true).accepted,"ALPS let a broad outside pole veto stable response");
    require(rejects<std::overflow_error>([&] {
        AlpsBandSelector impossible({9.,11.},(std::numeric_limits<std::size_t>::max)(),1.e-7,ratios);
    }),"ALPS accepted an unrepresentable scattering matrix");

    // Only the second trace couples. At the expansion frequency the projected
    // operator is I and S22 = 2*j*omega*mu0 - 1. S21 precedes S12 on disk.
    AlpsBandSelector pair({10.,10.9},2,1.e-7,[](double) { return std::vector<double>{1.,1.}; });
    const AlpsVector eigenvalues{pole(12.),pole(9.5),pole(9.5),0.,pole(12.5)};
    const auto mass=[&](AlpsVector x) {
        for (std::size_t i=0;i<eigenvalues.size();++i) x[(i+5)%6]*=eigenvalues[i];
        return x;
    };
    for (int size=3;size<=5;++size) {
        BlockLanczosResult block;
        block.steps=size-2;
        block.basis.assign(size,AlpsVector(6));
        block.retainedBlockWidths.assign(size,1);
        AlpsBlock h(size,AlpsVector(size));
        for (int i=0;i<size;++i) {
            h[i][i]=eigenvalues[i];
            block.basis[i][(i+5)%6]=1.;
        }
        pair.inspect(block,h,identity,mass,{10.,9.,11.,3,1.e-12,false});
    }
    require(pair.report.accepted,"Missing accepted two-port ALPS preflight fixture");
    const AlpsVector center{-1.,0.,0.,Complex(-1.,40.*fem::pi*fem::mu0)};
    auto normal=pair;
    require(normal.checkPreflight(0,center) && normal.checkOnline(0,center)
                && normal.report.preflightError && *normal.report.preflightError<1.e-14
                && !normal.report.firstMismatchFrequencyHz && !normal.report.firstMismatchResponse
                && !normal.report.firstMismatchIncident, "ALPS normal preflight marked a false mismatch");
    const auto wrap=(std::numeric_limits<std::size_t>::max)()/4+1;
    require(rejects<std::runtime_error>([&] { normal.checkOnline(wrap,center); }),
            "ALPS wrapped an oversized matrix index");
    auto different=center;
    different[1]=1.e-4;
    different[2]=2.e-4;
    require(!pair.checkPreflight(0,different),"ALPS missed a two-port preflight mismatch");
    pair.rejectCompression("online_mismatch_full_prefix");
    require(pair.checkOnline(0,center) && pair.report.onlineError<1.e-14
                && pair.report.preflightError==2.e-4 && pair.report.firstMismatchFrequencyHz==10.
                && pair.report.firstMismatchResponse==2 && pair.report.firstMismatchIncident==1
                && pair.report.preflightFactorizationCount==1 && pair.report.preflightRhsSolveCount==2,
            "ALPS conflated the first mismatching channel with the largest error or the final result");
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
    const Block redundant{ports[0], ports[1], ports[0]};
    const auto invariant = buildBlockLanczos(redundant, A, B, solve, {10., 9., 11., 6, 1.e-12, false});
    require(invariant.reason == "invariant_subspace" && invariant.steps == 2 &&
            invariant.initialBlockWidth == 3 && invariant.retainedBlockWidths == std::vector<int>{2, 2, 0},
            "ALPS lost rank deficiency or the final empty block");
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

// 检查阶数预算、异常求值与重新构模的边界。
static void testLanczosPoleBoundary() {
    using Model = fem::fastsweep::LanczosPadeModel;
    // The legacy model accounts for q directions in each of two chains.
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    fem::sweep::AlpsOptions oversized;
    oversized.order = (std::numeric_limits<int>::max)() / 2 + 1;
    require(rejects<std::overflow_error>([&] {
        fem::sweep::AlpsSweep invalid(project, assembler, modes, oversized);
    }), "Bilateral ALPS accepted an unrepresentable two-channel column count");

    // c=r=1, G=2 yields 1/(1-2t). Final evaluation at the true pole must
    // fail identically for both the eigendecomposition and the reduced solve.
    const auto twice = [](Model::Vector x) { x[0] *= 2.; return x; };
    Model scalar;
    require(rejects<std::runtime_error>([&] { scalar.relativeTruncationError(.375); })
                && !scalar.lastSolveSucceeded(),
            "An unbuilt transfer cannot estimate truncation error");
    scalar.build({1.}, {1.}, twice, twice, 1);
    require(rejects<std::runtime_error>([&] { scalar.relativeTruncationError(.5); })
                && !scalar.lastSolveSucceeded(),
            "One-dimensional transfer hid a pole behind a zero order difference");
    require(rejects<std::runtime_error>([&] {
        scalar.relativeTruncationError(std::numeric_limits<double>::quiet_NaN());
    }) && !scalar.lastSolveSucceeded(), "Truncation accepted a non-finite transfer parameter");
    require(scalar.relativeTruncationError(.375) == 0. && scalar.lastSolveSucceeded(),
            "Valid scalar transfer should have no lower order to compare");
    require(rejects<std::runtime_error>([&] { scalar.evaluate(.5); }) && !scalar.lastSolveSucceeded(),
            "Lanczos reported success at an exact transfer pole");
    require(scalar.evaluate(.375) == Complex(4.) && scalar.lastSolveSucceeded(),
            "Lanczos failed a regular evaluation after a pole");

    // The normalized coordinates stay finite, while r[0]/(1-t/2)
    // overflows only during the final basis combination at t=1.
    const auto split = [](Model::Vector x) { x[0] *= .5; x[1] *= -.5; return x; };
    Model large;
    large.build({9.1e307, 9.1e307}, {.01, .01}, split, split, 2);
    require(rejects<std::runtime_error>([&] { large.reconstruct(1.); }) && !large.lastSolveSucceeded(),
            "Lanczos reported success after field reconstruction overflow");
    const auto recovered = large.reconstruct(.5);
    require(large.lastSolveSucceeded() && recovered.size() == 2
                && std::abs(recovered[0] / 9.1e307 - 4. / 3.) < 1.e-14
                && std::abs(recovered[1] / 9.1e307 - .8) < 1.e-14,
            "Lanczos could not recover the finite physical field");
#ifdef BPFEM_USE_MKL
    // G=4 puts a pole on the internal 1/4 reconstruction probe.
    const auto four = [](Model::Vector x) { x[0] *= 4.; return x; };
    require(rejects<std::runtime_error>([&] { scalar.build({1.}, {1.}, four, four, 1); }),
            "Failed Lanczos pole probe was not reported");
    require(!scalar.ready() && scalar.dimension() == 0 && !scalar.poleResidueReady(),
            "Lanczos exposed a failed pole-validation build");
#endif
    const double nan = std::numeric_limits<double>::quiet_NaN();
    require(rejects<std::invalid_argument>([&] { scalar.build({1.}, {1.}, twice, twice, 1, nan); }),
            "Lanczos accepted a nonfinite breakdown tolerance");
    scalar.build({1.}, {1.}, twice, twice, 1);
    require(scalar.evaluate(.25) == Complex(2.), "Lanczos rebuild retained stale data");
    require(rejects<std::runtime_error>([&] { scalar.buildPaired({1.}, {1.}, twice, {}, 1); })
                && !scalar.ready() && scalar.dimension() == 0,
            "Lanczos retained a stale model after rejecting a missing paired operator");

    // Order bounds iterations, not upfront storage. With n = 1, clamping
    // the iteration count to n would skip the paired call and breakdown.
    constexpr int budget = 4096;
    int pairs = 0;
    scalar.buildPaired({1.}, {1.}, twice, [&](const auto& r, const auto& l) {
        ++pairs;
        return std::make_pair(twice(r), twice(l));
    }, budget, 1.e-12, true, true);
    require(scalar.dimension() == 1 && scalar.happyBreakdown() && pairs == 1,
            "Lanczos order budget suppressed happy breakdown");
    require(scalar.rightBasis().capacity() < budget && scalar.leftBasis().capacity() < budget,
            "Lanczos retained full order capacity for a one-dimensional problem");
    require(rejects<std::runtime_error>([&] {
        scalar.validateMomentMatching([&](const auto&) { return Model::Vector{nan}; }, 2);
    }), "Lanczos reported a finite validation error for a non-finite moment");
    require(scalar.validateMomentMatching(twice, 2) == 0.,
            "Lanczos validation changed the valid transfer model");
}

static void testLanczosSmallLeadingPivot() {
    using Model = fem::fastsweep::LanczosPadeModel;
    // At t=1/8 the system is [d,-1; -1,1] x = [1,0]. A tiny leading
    // pivot can destabilize Thomas elimination even though cond2 is only 2.62.
    const double a = 8. * (1. - 1.1e-14);
    const auto op = [a](const Model::Vector& x) -> Model::Vector {
        return {a * x[0] + 8. * x[1], 8. * x[0]};
    };
    Model model;
    model.build({1., 0.}, {1., 0.}, op, op, 2);
    constexpr double t = .125;
    const double d = 1. - t * a;
    const auto field = model.reconstruct(t);
    require(field.size() == 2 && model.lastSolveSucceeded(), "Lanczos lost the two-state solution");
    requireNear(d * field[0] - field[1], 1., 1.e-12, "Lanczos leading row residual is too large");
    requireNear(field[1] - field[0], 0., 1.e-12, "Lanczos accepted an unstable Thomas solve");
    requireNear(model.evaluate(t), 1. / (d - 1.), 1.e-12, "Lanczos transfer failed at a small pivot");
}

static void testLanczosAliasedRebuild() {
    using Model = fem::fastsweep::LanczosPadeModel;
    const auto twice = [](Model::Vector x) { x[0] *= 2.; return x; };
    Model model;
    model.build({1.}, {1.}, twice, twice, 1);
    // Supplying the old one-by-one operator as both seeds gives 4/(1-2t).
    model.build(model.reducedOperator(), model.reducedOperator(), twice, twice, 1, 1.e-12, true, true);
    requireNear(model.evaluate(.25), 8., 1.e-14, "Lanczos cleared an aliased operator before copying it");
    // Unlike the operator, references to the old basis columns dangle on clear.
    model.build(model.rightBasis().front(), model.leftBasis().front(), twice, twice, 1);
    requireNear(model.evaluate(.25), 2., 1.e-14, "Lanczos invalidated aliased basis columns");
}

static void testLanczosMove() {
    using Model = fem::fastsweep::LanczosPadeModel;
    const auto twice = [](Model::Vector x) { x[0] *= 2.; return x; };
    Model source;
    source.build({1.}, {1.}, twice, twice, 1);
    Model destination = std::move(source);
    require(destination.ready() && destination.evaluate(.25) == Complex(2.),
            "Moved Lanczos model lost its response");
    require(!source.ready() && !source.poleResidueReady() && !source.lastSolveSucceeded() && source.dimension() == 0,
            "Moved-from Lanczos model advertises missing coefficients");
    require(rejects<std::runtime_error>([&] { source.evaluate(.25); }) && !source.lastSolveSucceeded(),
            "Moved-from Lanczos model returned a transfer response");
    require(rejects<std::runtime_error>([&] { source.validateMomentMatching(twice, 2); }),
            "Moved-from Lanczos model accepted moment validation");
    source = destination;
    require(source.evaluate(.25) == Complex(2.), "Copying back a moved Lanczos model failed");
}

// 验证二阶双边 Lanczos 在完整二维空间中精确恢复传递函数和状态。
void testLanczosPadeModel() {
    testLanczosPoleBoundary();
    testLanczosSmallLeadingPivot();
    testLanczosAliasedRebuild();
    testLanczosMove();
#ifdef BPFEM_USE_MKL
    testRejectedModalPortFit();
    testAdaptiveAlps();
    testAlpsPencil();
    testAlpsFullProjection();
    testBlockAlpsScatteringMatrix();
    testBlockAlpsMissingDrive();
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

    // The projected model consumes the paired right basis without copying its fields.
    fem::fastsweep::LanczosPadeModel paired;
    int singles = 0, pairs = 0;
    paired.buildPaired(rightStart, output,
        [&](const Vector& x) { ++singles; return applyRight(x); },
        [&](const Vector& v, const Vector& w) {
            ++pairs;
            return std::make_pair(applyRight(v), applyTranspose(w));
        }, q, 1.0e-13);
    require(pairs == q - 1 && singles == 1, "Paired Lanczos operator count changed");
    require(paired.reducedOperator() == model.reducedOperator()
                && paired.recurrenceResidual() == model.recurrenceResidual(),
            "Paired Lanczos changed recurrence or diagnostics");
    require(paired.rightBasis().size() == q, "Paired Lanczos did not retain all right columns");
    const auto* first = paired.rightBasis().front().data();
    const auto fields = std::move(paired).takeRightBasis();
    require(fields == model.rightBasis() && fields.front().data() == first,
            "Projected Pade copied or changed the right basis");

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

    // For G = [[1,1],[3u,1]], (1 + 3u) rounds to (1 + 4u).
    // Reorthogonalization reduces the right norm from 5u to sqrt(18)u,
    // crossing the 4.5u breakdown threshold. A stale norm misses this.
    constexpr double u = 0x1p-54;
    happy.build({1., 0.}, {1., 1.},
                [](const Vector& v) { return Vector{v[0] + v[1], 3. * u * v[0] + v[1]}; },
                [](const Vector& w) { return Vector{w[0] + 3. * u * w[1], w[0] + w[1]}; },
                2, 4.5 * u);
    require(happy.selectiveReorthogonalizationCount() == 1
                && happy.happyBreakdown() && happy.dimension() == 1,
            "Lanczos used a stale norm after reorthogonalization");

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
    // The cycle ties the two mixed pairs, keeping the original left
    // direction. Here the second pair wins and keeps the original right.
    const std::vector<Complex> keepRightMatrix = {
        0.0, 0.0, 1.0,
        1.0, 0.5, 0.0,
        0.0, 0.2, 0.0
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
        return invalid.recurrenceResidual();
    };
    for (const bool paired : {false, true}) {
        requireNear(expectRejection(cycleMatrix, 2, paired), std::sqrt(2.), 1.e-13,
                    "Lanczos changed the tie-breaking order of mixed look-ahead pairs");
        requireNear(expectRejection(keepRightMatrix, 2, paired), 0., 1.e-13,
                    "Lanczos lost the retained right direction in a mixed pair");
        expectRejection(offTridiagonalMatrix, 3, paired);

        fem::fastsweep::LanczosPadeModel consistentProjection;
        buildModel(consistentProjection, offTridiagonalMatrix, 2, paired);
        require(consistentProjection.ready() && consistentProjection.lookAheadCount() == 1
                    && consistentProjection.dimension() == 2,
                "Look-ahead with a consistent projection was rejected");
        requireNear(consistentProjection.reducedOperator()[2], std::sqrt(0.2), 1.0e-13,
                    "Look-ahead changed the projected subdiagonal");
        requireNear(consistentProjection.recurrenceResidual(), std::sqrt(0.29), 1.0e-13,
                    "Look-ahead lost the original unprojected recurrence residual");
    }

    // For this matrix the two-image pair wins: .2/.29 > .2/sqrt(.29).
    // Keep its two buffers through normalization, including in the paired path.
    int pairs = 0, singles = 0;
    std::uintptr_t rightAddress = 0, leftAddress = 0;
    const auto pair = [&](const Vector& v, const Vector& w) {
        ++pairs;
        auto images = std::make_pair(multiply(offTridiagonalMatrix, v, false),
                                     multiply(offTridiagonalMatrix, w, true));
        rightAddress = reinterpret_cast<std::uintptr_t>(images.first.data());
        leftAddress = reinterpret_cast<std::uintptr_t>(images.second.data());
        return images;
    };
    fem::fastsweep::LanczosPadeModel look;
    look.buildPaired(start, output, [&](const Vector& v) {
        ++singles;
        return multiply(offTridiagonalMatrix, v, false);
    }, pair, 2, 1.e-13, true, true);
    require(pairs == 2 && singles == 3 && look.lookAheadCount() == 1 && look.dimension() == 2,
            "Lanczos look-ahead or final projection callback count changed");
    require(reinterpret_cast<std::uintptr_t>(look.rightBasis().at(1).data()) == rightAddress
                && reinterpret_cast<std::uintptr_t>(look.leftBasis().at(1).data()) == leftAddress,
            "Lanczos copied the accepted look-ahead buffers");

    for (bool shortRight : {true, false}) {
        pairs = 0;
        require(rejects<std::invalid_argument>([&] {
            look.buildPaired(start, output, identity, [&](const Vector& v, const Vector& w) {
                auto images = pair(v, w);
                if (pairs == 2) (shortRight ? images.first : images.second).pop_back();
                return images;
            }, 2);
        }), "Lanczos accepted a short look-ahead image");
        require(pairs == 2 && !look.ready() && !look.lastSolveSucceeded()
                    && look.dimension() == 0 && look.rightBasis().empty() && look.leftBasis().empty(),
                "Invalid look-ahead image exposed a stale model");
    }
}

}  // namespace fastsweep_tests
