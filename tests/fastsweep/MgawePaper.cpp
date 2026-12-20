#include "WaveguideFixture.hpp"
#include "BoundaryChecks.hpp"
#include "../../src/sweep/mgawe/MgaweReduction.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/sweep/mgawe/MgaweSweep.hpp"
#include "bpfem/sweep/mgawe/ModalMgawe.hpp"
#include "bpfem/sweep/wcawe/WcaweSweep.hpp"
#include "bpfem/tfe/ModalSystem.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include <chrono>
#include <cmath>
#include <fstream>
#include <memory>
#include <sstream>

namespace fastsweep_tests {
namespace {
using Vector = std::vector<Complex>;

struct TracingSolver final : fem::linalg::ISparseSolver {
    DenseReferenceSolver solver;
    int sessions = 0;
    void beginMatrix(const fem::SparseMatrix&) override { ++sessions; }
    std::vector<Vector> inputs;
    fem::SolveResult solve(const fem::SparseMatrix& a, const Vector& b,
                           const fem::linalg::SolverConfig& cfg) override {
        inputs.push_back(b);
        return solver.solve(a, b, cfg);
    }
    const char* name() const override { return "MGAWE recurrence probe"; }
};

void requireRelative(const Vector& actual, const Vector& expected, double tolerance, const char* message) {
    require(actual.size() == expected.size(), message);
    auto error = actual;
    for (std::size_t i = 0; i < error.size(); ++i) error[i] -= expected[i];
    require(fem::fastsweep::norm2(error) <= tolerance * fem::fastsweep::norm2(expected), message);
}

void checkFullSizeMgaweBasis() {
    using namespace fem::sweep::mgawe;
    using Model = fem::fastsweep::GalerkinReducedModel;
    constexpr int n = 4097;
    Vector v(n), near(n);
    v.front() = 1.;
    v.back() = {0., 1.};
    near.front() = {1. + 1.e-6, .5};
    near.back() = {-.5, 1. - 1.e-6};
    Basis basis;
    double timer = 0.;
    mergeDirections({v, near, v}, basis, 1.e-12, timer);
    require(basis.size() == 2 && fem::fastsweep::orthogonalityError(basis) < 1.e-13,
            "MGAWE lost the independent component or retained a duplicate");

    // For v=(1,0,...,i), K=diag(1,0,...,2), b=e0 the projected solution
    // is -v with the transpose and v/3 with the Hermitian test space.
    fem::Mesh mesh;
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}};
    Affine affine;
    affine.K = fem::SparseMatrix(n);
    affine.K.add(0, 0, 1.);
    affine.K.add(n - 1, n - 1, 2.);
    affine.M = fem::SparseMatrix(n);
    affine.portCoupling = {{{0, 1.}}};
    fem::fastsweep::SparsePortVectors ports(affine, n);
    Series series;
    series.expansionHz = 1.e9;
    series.lambda = {0.};
    series.excitation = {{1.}};
    series.admittance = {{0.}};
    for (auto projection : {Model::Projection::Transpose, Model::Projection::Hermitian}) {
        Model model;
        model.buildSparse(project, affine, modes, {basis.front()}, ports, projection);
        auto expected = v;
        for (auto& entry : expected) entry *= projection == Model::Projection::Transpose ? -1. : 1./3.;
        requireRelative(model.reconstructField(1.e9, &series), expected, 1.e-13,
                        "MGAWE used the wrong test space or conjugated the lifted field");
    }
}

void checkEvanescentModalMgawe() {
    const auto mesh = makeTfeGuide();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {2});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}, {2, 20, 1}};
    double low = 0., high = 1.e30;
    for (const auto& port : project.ports) {
        const auto multi = builder.build(port.faceId);
        require(multi.modes.size() == 2, "Missing second TE mode in guide fixture");
        low = std::max(low, multi.modes.front().cutoffFrequencyHz());
        high = std::min(high, multi.modes.back().cutoffFrequencyHz());
        modes.setMultiMode(port.faceId, multi);
    }
    require(low < high, "No propagating/evanescent interval in guide fixture");
    const double center = 0.5 * (low + high), half = 0.12 * (high - low);
    const std::vector<double> frequencies{center - half, center, center + half};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    TracingSolver trace;
    fem::sweep::SweepContext ctx{project, assembler, modes, extractor, trace, log, {}};
    ctx.modalTfe = ctx.fullSMatrix = true;
    fem::sweep::MgaweOptions options;
    options.chebyshev = options.residualMoments = options.hermitianProjection = true;
    // Use exactly three Lobatto nodes for both terms. A larger drive
    // degree would trigger truncation of the matrix's longer DCT series.
    options.matrixDegree = options.rhsDegree = 2;
    options.localOrder = 12;
    options.reportedTrueResidualTolerance = 1.e-8;
    const auto result = fem::sweep::mgawe::runModalMgawe(frequencies, ctx, options);
    require(result.matrixPoints.size() == 3 && trace.sessions == 3 && trace.inputs.size() == 72,
            "Evanescent modes must not create excitations or extra factorizations");
    const fem::tfe::ModalSystem exact(assembler, project, modes);
    require(exact.portCount() == 2 && exact.modeCount() == 4, "Unexpected signal or retained mode count");
    const auto ni = exact.interiorSize();
    DenseReferenceSolver solver;
    double peakEvanescent = 0.;
    for (const auto& point : result.matrixPoints) {
        const auto a = exact.matrix(point.frequencyHz);
        require(point.values.size() == 4, "Evanescent modes leaked into S rows");
        for (std::size_t p = 0; p < 2; ++p) {
            const auto x = solver.solve(a, exact.rhs(point.frequencyHz, p), {}).field;
            double power = 0.;
            for (std::size_t i = 0; i < 2; ++i) {
                const Complex expected = x[ni+i] - (i == p ? 1. : 0.);
                requireNear(point.values[2*p+i], expected, 2.e-8, "Evanescent MGAWE vs modal Direct");
                power += std::norm(point.values[2*p+i]);
                peakEvanescent = std::max(peakEvanescent, std::abs(x[ni+2+i]));
            }
            requireNear(power, 1., 2.e-8, "Evanescent traces counted as active power");
        }
    }
    require(peakEvanescent > 1.e-7, "No effective evanescent coupling in test");
    // At the center of a three-node interpolant, get A1 and b1 directly
    // from the edge systems. Compare against the actual second RHS of (3-6).
    ctx.fullSMatrix = false;
    trace.inputs.clear();
    options.expansionPointCount = 1;
    options.localOrder = 2;
    fem::sweep::mgawe::runModalMgawe(frequencies, ctx, options);
    const auto b0 = exact.rhs(center, 0);
    const auto x0 = solver.solve(exact.matrix(center), b0, {}).field;
    const auto left = exact.matrix(center - half).multiply(x0);
    const auto right = exact.matrix(center + half).multiply(x0);
    const auto bLeft = exact.rhs(center - half, 0);
    const auto bRight = exact.rhs(center + half, 0);
    Vector r(b0.size());
    for (std::size_t i = 0; i < r.size(); ++i) r[i] = 0.5 * (right[i] - left[i] - bRight[i] + bLeft[i]);
    const auto h = fem::fastsweep::hdot(x0, r) / fem::fastsweep::hdot(x0, b0);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] -= h * b0[i];
    requireRelative(trace.inputs.at(1), r, 2.e-8, "Incorrect evanescent TE diagonal in first residual");
    for (double edge : {high, high + half}) {
        trace.inputs.clear();
        trace.sessions = 0;
        bool rejected = false;
        try {
            (void)fem::sweep::mgawe::runModalMgawe({center, edge}, ctx, options);
        } catch (const std::runtime_error&) {
            rejected = true;
        } catch (const std::invalid_argument&) {
            rejected = true;
        }
        require(rejected && trace.sessions == 0 && trace.inputs.empty(),
                "Evanescent MGAWE must reject a reached or crossed higher cutoff before solving");
    }
}

void checkThreePortFemPaper() {
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    for (int i = 0; i < 3; ++i) {
        auto mode = makePortMode(10 + i, i);
        mode.cutoffWavenumberSquared = std::pow(2 * fem::pi * (0.5e9 + i * 0.15e9) / fem::c0, 2);
        modes.setPrecomputed(10 + i, mode);
        // Matrix columns must ignore the configured single-source amplitude and phase.
        project.ports.push_back({3-i, 10+i, 1, i == 1, i == 1 ? 2. : 0., 31.});
    }
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    TracingSolver trace;
    fem::sweep::SweepContext ctx{project, assembler, modes, extractor, trace, log, {}};
    ctx.fullSMatrix = true;
    struct Reports final : fem::sweep::SweepOutputSink {
        mutable fem::fastsweep::FastSweepDiagnostics columns[3];
        void diagnostics(const fem::fastsweep::FastSweepDiagnostics& d,
                         std::optional<std::size_t> incident, fem::Logger*) const override {
            if (incident) columns[*incident] = d;
        }
    };
    auto reports = std::make_shared<Reports>();
    ctx.outputSink = reports;
    const std::vector<double> frequencies{1.e9, 1.13e9, 1.3e9, 1.6e9};
    std::vector<Vector> fields[3];
    ctx.wantsMatrixField = [](std::size_t, double) { return true; };
    ctx.onMatrixFieldSolved = [&](std::size_t p, double f, const Vector& x) {
        require(frequencies.at(fields[p].size()) == f, "FEM MGAWE field frequency");
        fields[p].push_back(x);
    };
    fem::sweep::MgaweOptions options;
    options.chebyshev = options.residualMoments = options.hermitianProjection = true;
    options.matrixDegree = options.rhsDegree = 2;
    options.expansions = {{1.13e9, 6}, {1.6e9, 5}};
    options.reportedTrueResidualTolerance = 1.e-8;
    fem::sweep::MgaweSweep sweep(project, assembler, modes, options);
    const auto result = sweep.run(frequencies, ctx);
    require(trace.sessions == 2 && trace.inputs.size() == 33, "FEM paper must share A0 across incidents");
    require(result.matrixPoints.size() == frequencies.size(), "FEM paper matrix frequency count");
    for (std::size_t p = 0; p < 3; ++p) {
        const auto& diag = reports->columns[p];
        require(diag.model == "chebyshev_lobatto_residual_hermitian" && diag.romDimension > 0
                && diag.retainedColumns == diag.romDimension && diag.deflatedColumns + diag.romDimension == 11,
                "FEM paper column diagnostics must include deflated local directions");
        for (std::size_t k = 0; k < frequencies.size(); ++k) {
            const double f = frequencies[k];
            const auto& x = fields[p].at(k);
            // Test the interpolated full system at nodes and a shifted expansion.
            const double t = (f - 1.3e9) / 0.3e9;
            const double w[] = {0.5*t*(t-1), 1-t*t, 0.5*t*(t+1)};
            Vector ax(x.size()), b(x.size());
            for (int j = 0; j < 3; ++j) {
                Vector rhs;
                const auto image = assembler.assemble(1.e9 + j*0.3e9, rhs, p).multiply(x);
                for (std::size_t i = 0; i < x.size(); ++i) {
                    ax[i] += w[j]*image[i];
                    b[i] += w[j]*rhs[i];
                }
            }
            requireRelative(ax, b, 1.e-9, "FEM paper column does not satisfy interpolated A and unit RHS");
            const auto expected = extractor.extractMatrixColumn(f, p, x);
            const auto& values = result.matrixPoints[k].values;
            require(values.size() == 9, "Incomplete FEM paper matrix");
            for (std::size_t i = 0; i < 3; ++i) {
                requireNear(values[3*p+i], expected[i], 1.e-10, "FEM paper channel or normalization");
            }
            Vector rhs;
            auto residual = assembler.assemble(f, rhs, p).multiply(x);
            for (std::size_t i = 0; i < x.size(); ++i) residual[i] -= rhs[i];
            const auto& sample = diag.residualSamples.at(k);
            require(!sample.taylorRelative && sample.trueRelative &&
                    std::abs(*sample.trueRelative - fem::fastsweep::norm2(residual)/fem::fastsweep::norm2(rhs)) < 1.e-9,
                    "FEM paper must report the original system residual per incident");
        }
    }
}

void checkThreePortModalMgawe() {
    // A small algebraic fixture with three distinct single-DOF traces, unequal
    // cutoffs and a nonzero PP cross-block. Compare all nine complex entries.
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    for (int i = 0; i < 3; ++i) {
        const int face = 10 + i;
        auto mode = makePortMode(face, i);
        mode.cutoffWavenumberSquared = std::pow(2 * fem::pi * (0.5e9 + i * 0.15e9) / fem::c0, 2);
        mode.traceDofs = {i};
        mode.edgeDofs = {{i, 1.0}};
        modes.setMultiMode(face, {face, {mode}, 0});
        project.ports.push_back({1+i, face, 1});
    }
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::tfe::ModalSystem exact(assembler.buildAffineSystem(), project, modes);
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    TracingSolver trace;
    fem::sweep::SweepContext context{project, assembler, modes, extractor, trace, log, {}};
    context.modalTfe = context.fullSMatrix = true;
    fem::sweep::MgaweOptions options;
    options.chebyshev = options.residualMoments = options.hermitianProjection = true;
    options.localOrder = 6;
    const std::vector<double> frequencies = {1.0e9, 1.2e9, 1.4e9};
    context.outputDirectory = std::filesystem::temp_directory_path() /
        ("modal-mgawe-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    require(std::filesystem::create_directory(context.outputDirectory), "Cannot create modal MGAWE test directory");
    options.reportedTrueResidualTolerance = 1.e-7;
    const auto result = fem::sweep::mgawe::runModalMgawe(frequencies, context, options);
    for (int i = 0; i <= 3; ++i) {
        const auto dir = i ? context.outputDirectory / ("incident_" + std::to_string(i)) : context.outputDirectory;
        const auto path = dir / "diagnostics.json";
        std::ifstream stream(path);
        std::ostringstream json;
        json << stream.rdbuf();
        stream.close();
        const auto orders = i ? "[6, 6, 6]" : "[18, 18, 18]";
        require(json.str().find(std::string("\"local_orders\": ") + orders) != std::string::npos,
                "Modal MGAWE diagnostic order appears missing or double-counted");
        require(json.str().find("\"true_residual_acceptance\": \"met\"") != std::string::npos,
                "Modal MGAWE column true residual not evaluated");
        std::filesystem::remove(path);
        if (i) std::filesystem::remove(dir);
    }
    std::filesystem::remove(context.outputDirectory);
    require(trace.sessions == 3 && trace.inputs.size() == 54, "Three-port shared factorization lifecycle");
    DenseReferenceSolver direct;
    for (const auto& point : result.matrixPoints) {
        const auto a = exact.matrix(point.frequencyHz);
        for (std::size_t p = 0; p < 3; ++p) {
            const auto x = direct.solve(a, exact.rhs(point.frequencyHz, p), {}).field;
            double power = 0.;
            for (std::size_t i = 0; i < 3; ++i) {
                const auto s = point.values.at(3*p+i);
                requireNear(s, x.at(exact.interiorSize()+i) - (p == i ? 1. : 0.), 2.e-8,
                            "Three-port modal MGAWE scattering mismatch");
                power += std::norm(s);
            }
            requireNear(power, 1., 2.e-8, "Three-port modal MGAWE power deviation");
        }
    }
}

void checkModalMgawe() {
    const auto mesh = makeTfeGuide();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {1});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 2.25, 31.0}, {2, 20, 1}};
    for (const auto& p : project.ports) modes.setMultiMode(p.faceId, builder.build(p.faceId));
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::tfe::ModalSystem exact(assembler.buildAffineSystem(), project, modes);
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    TracingSolver trace;
    fem::sweep::SweepContext context{project, assembler, modes, extractor, trace, log, {}};
    context.modalTfe = true;
    fem::sweep::MgaweOptions options;
    options.chebyshev = options.residualMoments = options.hermitianProjection = true;
    options.matrixDegree = 2;
    options.rhsDegree = 1;
    options.localOrder = 12;
    options.reportedTrueResidualTolerance = 1.e-13;
    const std::vector<double> frequencies = {10.e9, 10.5e9, 11.e9, 12.e9};

    // Elementwise interpolation on independently assembled complete modal
    // matrices. A shifted expansion must use the interpolated constant too.
    const auto interpolateMatrix = [&](double f) {
        const double xi = (f - 11.e9) / 1.e9;
        const double w[] = {xi * (xi - 1) / 2, 1 - xi * xi, xi * (xi + 1) / 2};
        fem::SparseMatrix interpolated(exact.stiffness().size());
        for (int k = 0; k < 3; ++k) {
            const auto a = exact.matrix((10 + k) * 1.e9);
            for (std::size_t row = 0; row < a.size(); ++row) {
                for (int z = a.rowOffsets()[row]; z < a.rowOffsets()[row+1]; ++z) {
                    interpolated.add(static_cast<int>(row), a.columnIndices()[z], w[k] * a.values()[z]);
                }
            }
        }
        return interpolated;
    };
    DenseReferenceSolver solver;
    const Complex amplitude = std::polar(1.5, 31.0 * fem::pi / 180.0);
    auto run = [&] { return fem::sweep::mgawe::runModalMgawe(frequencies, context, options); };
    options.expansions = {{10.5e9, 1}};
    const auto one = run();
    const auto shifted = solver.solve(interpolateMatrix(10.5e9), exact.rhs(10.5e9, 0), {}).field;
    requireNear(one.points.at(1).s11, shifted.at(exact.interiorSize()) - 1.0, 2.e-9,
                "Explicit MGAWE did not use the shifted interpolated A0");
    options.expansions.clear();
    trace.inputs.clear();
    trace.sessions = 0;
    std::vector<Vector> fields;
    context.onFieldSolved = [&](double f, const Vector& x) {
        require(frequencies.at(fields.size()) == f, "Wrong modal MGAWE legacy field frequency");
        fields.push_back(x);
    };
    const auto legacy = run();
    require(fields.size() == frequencies.size(), "Missing modal MGAWE legacy fields");
    requireRelative(fields.back(), legacy.lastEdgeDofs, 1.e-12, "Legacy field callback differs from final lift");
    require(trace.sessions == 3 && trace.inputs.size() == 36, "Explicit MGAWE legacy fixed order");
    require(legacy.points.size() == frequencies.size(), "Explicit MGAWE dropped a residual-unmet point");
    context.fullSMatrix = true;
    trace.inputs.clear();
    trace.sessions = 0;
    std::vector<Vector> lastFields(2);
    context.wantsMatrixField = [&](std::size_t, double f) { return f == frequencies.back(); };
    context.onMatrixFieldSolved = [&](std::size_t incident, double, const Vector& x) { lastFields.at(incident) = x; };
    const auto full = run();
    require(trace.sessions == 3 && trace.inputs.size() == 72, "Explicit MGAWE must reuse A0 between columns");
    for (std::size_t k = 0; k < frequencies.size(); ++k) {
        const double f = frequencies[k];
        const auto a = interpolateMatrix(f);
        const auto& values = full.matrixPoints.at(k).values;
        for (std::size_t p = 0; p < 2; ++p) {
            const auto x = solver.solve(a, exact.rhs(f, p), {}).field;
            for (std::size_t i = 0; i < 2; ++i) {
                const auto target = x.at(exact.interiorSize() + i) - (i == p ? 1.0 : 0.0);
                requireNear(values.at(p*2 + i), target, 2.e-8, "Explicit MGAWE matrix channel or normalization");
                if (p == 0) requireNear(i ? legacy.points[k].s21 : legacy.points[k].s11, target, 2.e-8,
                                        "Explicit MGAWE legacy excitation or matrix mismatch");
            }
            if (k + 1 == frequencies.size()) {
                auto lifted = exact.lift(f, x);
                requireRelative(lastFields.at(p), lifted, 2.e-8, "Explicit MGAWE matrix field lift");
                if (p == 0) {
                    for (auto& e : lifted) e *= amplitude;
                    requireRelative(legacy.lastEdgeDofs, lifted, 2.e-8, "Explicit MGAWE legacy peak field");
                }
            }
        }
    }
}

}  // namespace

void testMgawePaper() {
    checkFullSizeMgaweBasis();
    checkEvanescentModalMgawe();
    checkModalMgawe();
    checkThreePortModalMgawe();
    checkThreePortFemPaper();
    const auto mesh = makeWavePortTestMesh();
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    auto input = makePortMode(10, topology.edgeZeroDofForNodes(1, 2));
    auto output = makePortMode(20, topology.edgeZeroDofForNodes(1, 3));
    input.cutoffWavenumberSquared = std::pow(2 * fem::pi * 0.92e9 / fem::c0, 2);
    output.cutoffWavenumberSquared = 0.7 * input.cutoffWavenumberSquared;
    modes.setPrecomputed(10, input);
    modes.setPrecomputed(20, output);
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 2.0, 31.0}, {2, 20, 1, false, 0.0, 0.0}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::sweep::MgaweOptions options;
    options.chebyshev = true;
    options.localOrder = 6;
    options.matrixDegree = 2;
    options.rhsDegree = 2;
    const std::vector<double> expansions{1.0e9, 1.29e9, 1.6e9};
    // Independent nodal interpolation of the full assembled A and b at the
    // degree-two Lobatto nodes, including a non-node expansion and complex drive.
    for (int pass = 0; pass < 3; ++pass) {
        options.residualMoments = pass > 0;
        options.hermitianProjection = pass == 2;
        DenseReferenceSolver solver;
        fem::sweep::MgaweSweep model(project, assembler, modes, options);
        model.buildOffline(expansions, solver, {});
        require(solver.solveCount == 18, "MGAWE must solve each requested order");
        require(model.retainedColumns() + model.deflatedColumns() == 18, "MGAWE column accounting");
        for (double f : {1.0e9, 1.13e9, 1.29e9, 1.30e9, 1.6e9}) {
            const auto x = model.reconstructField(f);
            const double t = (f - 1.3e9) / 0.3e9;
            const double weights[] = {0.5 * t * (t - 1), 1 - t*t, 0.5 * t * (t + 1)};
            std::vector<Complex> r(x.size()), b(x.size());
            for (int node = 0; node < 3; ++node) {
                std::vector<Complex> rhs;
                const auto a = assembler.assemble(1.0e9 + node * 0.3e9, rhs);
                const auto ax = a.multiply(x);
                for (std::size_t i = 0; i < x.size(); ++i) {
                    r[i] += weights[node] * (ax[i] - rhs[i]);
                    b[i] += weights[node] * rhs[i];
                }
            }
            require(fem::fastsweep::norm2(r) < 1.e-10 * fem::fastsweep::norm2(b),
                    "MGAWE failed assembled global polynomial at node or shifted point");
        }
    }
    DenseReferenceSolver solver;
    // One expansion, one vector. A complex mode makes V^T and V^H
    // distinguishable. Use independently assembled full matrices at Lobatto nodes.
    Vector b0, b1;
    const auto center = assembler.assemble(1.3e9, b0);
    const auto edge = assembler.assemble(1.6e9, b1);
    const auto v = solver.solve(center, b0, {}).field;
    const auto av = edge.multiply(v);
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    TracingSolver trace;
    const fem::sweep::SweepContext context{project, assembler, modes, extractor, trace, log, {}};
    options.expansionPointCount = 1;
    options.localOrder = 1;
    for (bool hermitian : {false, true}) {
        options.hermitianProjection = hermitian;
        const auto product = hermitian ? fem::fastsweep::hdot : fem::fastsweep::bilinear;
        const auto scale = product(v, b1) / product(v, av);
        auto expected = v;
        for (auto& x : expected) x *= scale;
        fem::sweep::MgaweSweep projected(project, assembler, modes, options);
        const auto result = projected.run({1.0e9, 1.6e9}, context);
        requireRelative(result.lastEdgeDofs, expected, 1.e-10, "Incorrect one-vector MGAWE test space");
    }
    // Check the second solve uses the Galerkin residual of (3-6), not
    // the raw-moment RHS. With z=(f-1.3 GHz)/0.3 GHz the central difference
    // gives the exact linear coefficient of the interpolating quadratic.
    Vector leftRhs;
    const auto leftApplied = assembler.assemble(1.0e9, leftRhs).multiply(v);
    auto defect = av;
    for (std::size_t i = 0; i < defect.size(); ++i) {
        defect[i] = 0.5 * (av[i] - leftApplied[i] - b1[i] + leftRhs[i]);
    }
    const auto correction = fem::fastsweep::hdot(v, defect) / fem::fastsweep::hdot(v, b0);
    for (std::size_t i = 0; i < defect.size(); ++i) defect[i] -= correction * b0[i];
    trace.inputs.clear();
    options.localOrder = 2;
    fem::sweep::MgaweSweep recurrence(project, assembler, modes, options);
    recurrence.run({1.0e9, 1.6e9}, context);
    require(trace.inputs.size() == 2, "Missing MGAWE residual solve");
    requireRelative(trace.inputs[1], defect, 1.e-9, "MGAWE residual direction does not match (3-6)");

    // A deliberately small ROM and unequal port cutoffs make the two independent
    // columns distinguishable. Reverse port order for the second legacy solve.
    {
        auto matrixContext = context;
        matrixContext.fullSMatrix = true;
        const std::vector<double> grid{1.0e9, 1.14e9, 1.6e9};
        const auto full = recurrence.run(grid, matrixContext);
        for (std::size_t p = 0; p < 2; ++p) {
            auto source = project;
            if (p) std::swap(source.ports[0].faceId, source.ports[1].faceId);
            fem::FEMAssembler single(mesh, source, topology, modes);
            single.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
            fem::ResultExtractor receive(source, modes);
            fem::sweep::SweepContext legacyContext{source, single, modes, receive, solver, log, {}};
            fem::sweep::MgaweSweep legacy(source, single, modes, options);
            const auto reference = legacy.run(grid, legacyContext);
            for (std::size_t i = 0; i < grid.size(); ++i) {
                const auto& s = full.matrixPoints.at(i).values;
                requireNear(s.at(2*p + p), reference.points.at(i).s11, 1.e-9, "FEM paper reflection vs legacy");
                requireNear(s.at(2*p + 1-p), reference.points.at(i).s21, 1.e-9, "FEM paper transmission vs legacy");
            }
        }
    }

    // When d=1 and p=2 the drive at xi=0 equals the DCT-I mean, while
    // the matrix retains its exact center value.
    options.localOrder = 1;
    options.rhsDegree = 1;
    fem::sweep::MgaweSweep mixed(project, assembler, modes, options);
    mixed.run({1.0e9, 1.6e9}, context);
    auto mean = b0;
    for (std::size_t i = 0; i < mean.size(); ++i) {
        mean[i] = 0.25 * (leftRhs[i] + 2.0 * b0[i] + b1[i]);
    }
    requireRelative(center.multiply(mixed.reconstructField(1.3e9)), mean, 1.e-10,
                    "MGAWE matrix/RHS degrees were not independent");

    // Wide band and the upper degree limit. All 25 Lobatto nodes must
    // recover the original assembled system even after merging local bases.
    options.localOrder = 12;
    options.matrixDegree = options.rhsDegree = 24;
    fem::sweep::MgaweSweep wide(project, assembler, modes, options);
    wide.buildOffline({1.0e9, 2.0e9, 3.0e9}, solver, {});
    require(wide.retainedColumns() + wide.deflatedColumns() == 36, "Lost high-order MGAWE columns");
    for (int j = 0; j <= 24; ++j) {
        const double f = 2.0e9 + 1.0e9 * std::cos(fem::pi * j / 24);
        Vector b;
        const auto a = assembler.assemble(f, b);
        requireRelative(a.multiply(wide.reconstructField(f)), b, 2.e-9,
                        "Wide-band MGAWE failed a high-order Chebyshev node");
    }
    // Very narrow nonzero band: scaling powers by (f_center/halfWidth)^24
    // overflows even though all sampled data and the normalized polynomial are finite.
    options.localOrder = 1;
    fem::sweep::MgaweSweep narrow(project, assembler, modes, options);
    narrow.run({1.3e9 - 1.e-5, 1.3e9 + 1.e-5}, context);
    requireRelative(narrow.reconstructField(1.3e9), v, 1.e-10, "Narrow-band Chebyshev scaling");
    auto saved = narrow;
    auto moved = std::move(saved);
    require(moved.ready() && !saved.ready(), "Moved MGAWE still advertises a built model");
    require(rejects<std::runtime_error>([&] { (void)saved.reconstructField(1.3e9); }),
            "Moved MGAWE still accepts reconstruction");
    solver.solveCount = 0;
    // A failed rebuild must discard the previous full-order basis in both
    // algorithms, including failures before the first factorization.
    bool refused = false;
    try {
        narrow.buildOffline({0.8e9, 1.2e9}, solver, {});
    } catch (const std::invalid_argument&) {
        refused = true;
    }
    require(refused && solver.solveCount == 0, "MGAWE must reject bands crossing cutoff before factorization");
    require(rejects<std::runtime_error>([&] { narrow.buildOffline({}, solver, {}); }),
            "MGAWE accepted no expansion points");
    requireRelative(moved.reconstructField(1.3e9), v, 1.e-10, "Failed rebuild invalidated MGAWE copy");
    fem::sweep::WcaweOptions woptions;
    woptions.order = 2;
    fem::sweep::WcaweSweep wcawe(project, assembler, modes, woptions);
    require(wcawe.buildOffline(1.3e9, solver, {}) == 2, "WCAWE rebuild fixture missing basis");
    refused = false;
    try {
        wcawe.buildOffline(0., solver, {});
    } catch (const std::invalid_argument&) {
        refused = true;
    }
    require(refused && solver.solveCount == 2, "WCAWE must reject an invalid expansion before solving");
    require(!narrow.ready() && !wcawe.ready() && narrow.dimension() == 0 && wcawe.dimension() == 0
            && narrow.retainedColumns() == 0 && narrow.deflatedColumns() == 0 && wcawe.deflatedColumns() == 0,
            "Failed rebuild exposed a previous MGAWE or WCAWE basis");
    require(wcawe.buildOffline(1.3e9, solver, {}) == 2 && narrow.buildOffline(expansions, solver, {}) > 0,
            "Sweep instance cannot recover after a rejected expansion");
}

}  // namespace fastsweep_tests
