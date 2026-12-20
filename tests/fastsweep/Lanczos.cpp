#include "Checks.hpp"
#include "WaveguideFixture.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/linalg/PardisoBackend.hpp"
#include "bpfem/sweep/alps/AlpsSweep.hpp"

#include "bpfem/fastsweep/LanczosPadeModel.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/sweep/alps/BlockLanczos.hpp"
#include "bpfem/sweep/alps/AlpsBandSelector.hpp"
#include "bpfem/sweep/alps/PortFit.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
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
        const auto rhs = ctx.assembler.buildUnitPortRhs(1.e9, 0);
        bool released = false;
        try { (void)backend.solveFactorized(rhs); }
        catch (const std::exception& e) { released = std::string(e.what()).find("factoriz") != std::string::npos; }
        require(released, "Block ALPS retained the full-order factorization");
    }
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
static void testAdaptiveAlps() {
    using namespace fem::fastsweep;
    using fem::sweep::alps::PortFit;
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
                require(!copy.checkOnline(0,{123.}),"ALPS accepted a different online response");
                copy.rejectCompression("online_mismatch_full_prefix");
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
}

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

// 验证二阶双边 Lanczos 在完整二维空间中精确恢复传递函数和状态。
void testLanczosPadeModel() {
#ifdef BPFEM_USE_MKL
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
        requireNear(consistentProjection.recurrenceResidual(), std::sqrt(0.29), 1.0e-13,
                    "Look-ahead lost the original unprojected recurrence residual");
    }
}

}  // namespace fastsweep_tests
