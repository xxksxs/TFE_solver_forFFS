#include "WaveguideFixture.hpp"
#include "VtuFields.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/sweep/DirectSweep.hpp"
#include "bpfem/sweep/MgaweSweep.hpp"
#include "bpfem/sweep/WcaweSweep.hpp"
#include "bpfem/sweep/VfSweep.hpp"

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <utility>
#include <vector>

namespace fastsweep_tests {

struct DiagnosticDirectory {
    std::filesystem::path path = std::filesystem::temp_directory_path() /
        ("bpfem-test-diagnostics-" + std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));

    DiagnosticDirectory() {
        require(std::filesystem::create_directory(path), "Cannot create test diagnostics directory");
    }

    ~DiagnosticDirectory() {
        std::error_code ignored;
        std::filesystem::remove_all(path, ignored);
    }

    std::string value(const std::string& key, int column = 0) const {
        const auto directory = column ? path / ("incident_" + std::to_string(column)) : path;
        std::ifstream in(directory / "diagnostics.json");
        const std::string token = "\"" + key + "\": ";
        for (std::string line; std::getline(in, line);) {
            const auto position = line.find(token);
            if (position != std::string::npos) {
                const auto start = position + token.size();
                return line.substr(start, line.find(',', start) - start);
            }
        }
        throw std::runtime_error("Missing diagnostics key " + key);
    }
};

struct InMemoryOutput final : fem::sweep::SweepOutputSink {
    mutable std::vector<std::pair<std::string, std::optional<std::size_t>>> reports;
    mutable std::vector<std::size_t> basisColumns;
    mutable std::size_t derivativeSamples = 0;
    bool reject = false;

    void diagnostics(const fem::fastsweep::FastSweepDiagnostics& data,
                     std::optional<std::size_t> incident, fem::Logger*) const override {
        if (reject) throw std::runtime_error("diagnostic rejected");
        reports.emplace_back(data.algorithm, incident);
    }
    void basis(const fem::fastsweep::WcaweBuildResult& build,
               std::optional<std::size_t> incident, fem::Logger*) const override {
        require(!build.basis.empty() && !build.steps.empty(), "WCAWE basis released before delivery");
        basisColumns.push_back(incident.value());
    }
    void fullOrder(const std::map<double, fem::sweep::FullOrderMatrixSample>& samples,
                   const std::vector<double>& requested, const std::array<double, 3>&,
                   std::size_t ports, bool derivatives) const override {
        require(derivatives && requested == std::vector<double>{1.0e9} && ports == 2 &&
                samples.at(1.0e9).dSdfPerHz.size() == 4, "VF lost derivative or channel data");
        derivativeSamples = samples.size();
    }
};

void testSweepOutputIsolation() {
    {
        DiagnosticDirectory blocked;
        const auto sink = fem::sweep::directoryOutput(blocked.path);
        fem::fastsweep::FastSweepDiagnostics report;
        report.algorithm = "alps";
        for (const auto incident : {std::optional<std::size_t>{}, std::optional<std::size_t>{0}}) {
            const auto folder = incident ? blocked.path / "incident_1" : blocked.path;
            std::filesystem::create_directories(folder / "diagnostics.json");
            bool named = false;
            try {
                sink->diagnostics(report, incident, nullptr);
            } catch (const std::runtime_error& error) {
                const std::string text = error.what();
                named = text.find("ALPS") != std::string::npos &&
                        text.find("diagnostics.json") != std::string::npos;
            }
            require(named, "Blocked ALPS diagnostics did not identify the algorithm and file");
        }
    }
    DiagnosticDirectory scratch;
    struct RestoreWorkingDirectory {
        std::filesystem::path saved = std::filesystem::current_path();
        ~RestoreWorkingDirectory() {
            std::error_code ignored;
            std::filesystem::current_path(saved, ignored);
        }
    } restore;
    std::filesystem::current_path(scratch.path);
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    modes.setPrecomputed(20, makePortMode(20, topology.edgeZeroDofForNodes(1, 3)));
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1}, {2, 20, 1}};
    project.sweep.startHz = 0.9e9;
    project.sweep.endHz = 1.1e9;
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver solver;
    std::ostringstream console;
    fem::Logger log(console);
    fem::sweep::SweepContext context{project, assembler, modes, extractor, solver, log, {}};
    context.fullSMatrix = true;
    fem::sweep::VfOptions options;
    for (const auto* diagnostic : {"reference", "derivative"}) {
        options.diagnostic = diagnostic;
        const auto result = fem::sweep::VfSweep(options).run({1.0e9}, context);
        require(result.matrixPoints.size() == 1 && result.matrixPoints.front().values.size() == 4,
                "VF diagnostic lost in-memory S matrix");
        require(std::filesystem::is_empty(scratch.path), "VF diagnostics wrote to cwd with no output directory");
    }
    context.outputDirectory = scratch.path;
    const auto memory = std::make_shared<InMemoryOutput>();
    context.outputSink = memory;
    fem::sweep::VfSweep(options).run({1.0e9}, context);
    require(memory->derivativeSamples == 7 && memory->reports == decltype(memory->reports){{"vf", {}}}
            && std::filesystem::is_empty(scratch.path), "Injected VF sink must replace directory output");
    memory->reports.clear();
    context.outputDirectory.clear();
    fem::sweep::WcaweOptions wc;
    wc.order = 2;
    fem::sweep::WcaweSweep(project, assembler, modes, wc).run({1.0e9}, context);
    require(memory->basisColumns == std::vector<std::size_t>{0, 1} &&
            memory->reports == decltype(memory->reports){{"wcawe", 0}, {"wcawe", 1}, {"wcawe", {}}},
            "WCAWE lost zero-based columns or root report in memory");
    context.outputSink.reset();
    context.outputDirectory = scratch.path;
    std::filesystem::create_directory(scratch.path / "vf_full_order_samples.csv");
    bool rejected = false;
    try {
        fem::sweep::VfSweep(options).run({1.0e9}, context);
    } catch (const std::runtime_error&) {
        rejected = true;
    }
    require(rejected && !std::filesystem::exists(scratch.path / "diagnostics.json"),
            "VF cannot report success after a required write failed");

    project.ports.front().excited = true;
    project.ports.front().magnitudeW = 1.0;
    context.fullSMatrix = false;
    context.outputDirectory.clear();
    require(fem::sweep::DirectSweep{}.run({1.0e9}, context).points.size() == 1,
            "Legacy sweep needs to support an in-memory result");
    context.outputSink = memory;
    memory->reject = true;
    rejected = false;
    try {
        fem::sweep::DirectSweep{}.run({1.0e9}, context);
    } catch (const std::runtime_error& error) {
        rejected = std::string(error.what()) == "diagnostic rejected";
    }
    require(rejected, "Legacy Direct did not propagate the synchronous output failure");
    context.outputSink.reset();
    context.outputDirectory = scratch.path;
    std::filesystem::create_directory(scratch.path / "diagnostics.json");
    rejected = false;
    try {
        fem::sweep::DirectSweep{}.run({1.0e9}, context);
    } catch (const std::runtime_error& error) {
        rejected = std::string(error.what()).find("diagnostics.json") != std::string::npos;
    }
    require(rejected, "Legacy sweep accepted a blocked diagnostics.json");
}

void testDiagnosticStatesAndColumnSummary() {
    using namespace fem::fastsweep;
    DiagnosticDirectory output;
    const auto path = output.path / "diagnostics.json";
    FastSweepDiagnostics summary;
    summary.algorithm = "wcawe";
    require(writeDiagnosticsJson(path, summary), "Cannot write empty summary");
    require(output.value("true_residual_acceptance") == "\"not_evaluated\"",
            "Unassessed residual reported as an acceptance decision");
    require(output.value("maximum_relative_residual") == "null", "Missing residual must remain null");
    require(output.value("max_power_deviation") == "null", "Missing power must remain null");
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    const auto rejects = [](auto action) {
        try { action(); } catch (const std::exception&) { return true; }
        return false;
    };
    require(rejects([&] { requireNear(nan, 0., 1.e-8, "invalid comparison"); }) &&
            rejects([&] { requireNear(Complex(0., nan), Complex{}, 1.e-8, "invalid comparison"); }),
            "NaN masked a failed comparison in the test harness");
    const auto compact = modalResidualSample(1.e9, true, {4., 4.}, {3., 4.});
    require(compact.trueAbsolute == 1. && compact.trueRelative == .25 && compact.nearCutoff,
            "Modal diagnostic must use an infinity norm on the compact equation");
    const auto unloaded = modalResidualSample(1.e9, false, {1.}, {0.});
    require(unloaded.zeroRhs && !unloaded.trueRelative && unloaded.trueAbsolute == 1.,
            "Zero modal RHS has no relative residual");
    require(rejects([&] { modalResidualSample(1.e9, false, {}, {1.}); })
            && rejects([&] { modalResidualSample(1.e9, false, {nan}, {1.}); }),
            "Modal residual accepted a missing or non-finite field");
    FastSweepDiagnostics invalid;
    require(rejects([&] { invalid.observeColumnPower({1., nan}, 2); }),
            "NaN in a column was reported as zero power error");
    require(rejects([&] { invalid.observeFullMatrix({1.e9, {1., 0., nan, 1.}}, 2); }),
            "Nonfinite matrix silently entered the physical diagnostics");
    require(!invalid.maxReciprocityError && !invalid.maxPowerDeviation, "Invalid sample left a partial metric");
    invalid.residualSamples = {{1.e9, 0.1, 0.1, {}, false, false}};
    require(rejects([&] { assessTrueResidual(invalid, {1.e9}, nan); }),
            "An invalid residual tolerance was accepted");
    invalid.residualSamples.front().trueAbsolute = -0.1;
    assessTrueResidual(invalid, {1.e9}, 1.0);
    require(invalid.trueResidualWithinTolerance == false, "Negative absolute residual passed");
    FastSweepDiagnostics malformed;
    malformed.algorithm = "test\tcontrol\r\x01";
    malformed.basisOrthogonalityError = nan;
    require(writeDiagnosticsJson(path, malformed), "Cannot write escaped diagnostics");
    require(output.value("algorithm") == "\"test\\tcontrol\\r\\u0001\""
            && output.value("basis_orthogonality_error") == "null",
            "Diagnostics emitted invalid JSON for control characters or nonfinite values");
    FastSweepDiagnostics fallback;
    auto& report = fallback.alpsEigenSelection.emplace();
    report.preflightError = 2.;
    report.firstMismatchFrequencyHz = 1.e9;
    report.firstMismatchResponse = 1;
    report.firstMismatchIncident = 2;
    report.preflightFactorizationCount = 3;
    report.preflightRhsSolveCount = 6;
    require(writeDiagnosticsJson(path, fallback), "Cannot write fallback record");
    std::ifstream in(path);
    std::ostringstream record;
    record << in.rdbuf();
    for (const auto* expected : {"\"preflight_vs_prefix_max_abs\":2", "\"online_vs_prefix_max_abs\":0",
                                 "\"first_mismatch_frequency_hz\":1000000000", "\"first_mismatch_response\":1",
                                 "\"first_mismatch_incident\":2", "\"preflight_factorization_count\":3",
                                 "\"preflight_rhs_solve_count\":6"}) {
        require(record.str().find(expected) != std::string::npos,
                "ALPS fallback lost preflight data or combined it with the final online response");
    }
    FastSweepDiagnostics loss;
    loss.observeColumnPower({0.0, 0.5}, 2);
    require(writeDiagnosticsJson(path, loss) && output.value("max_power_deviation") == "0.75"
            && loss.maxPassivityError == 0.0, "Power deficit missed or counted as gain");
    FastSweepDiagnostics first;
    first.romDimension = 3;
    first.retainedColumns = 3;
    first.deflatedColumns = 1;
    first.residualSamples = {{1.0e9, 0.01, 2.0, 0.005, false, false}};
    auto second = first;
    second.residualSamples = {{1.0e9, 0.02, 1.0, std::nullopt, false, true}};
    summary.mergeColumn(first);
    summary.mergeColumn(second);
    require(summary.romDimension == 6 && summary.retainedColumns == 6 && summary.deflatedColumns == 2,
            "Column counts must be added once");
    const auto& worst = summary.residualSamples.at(0);
    require(worst.trueRelative == 0.02 && worst.trueAbsolute == 2.0 && !worst.taylorRelative && worst.nearCutoff,
            "Worst per-frequency diagnostics lost a column or invented a missing value");
    require(writeDiagnosticsJson(path, summary), "Cannot write diagnostic-only summary");
    require(output.value("true_residual_acceptance") == "\"diagnostic_only\"", "Reporting changed acceptance");
    assessTrueResidual(summary, {1.0e9}, 0.015);
    require(summary.maximumSampledTrueRelative() == 0.02 && summary.maximumRelativeResidual < 0.,
            "Physical peak should not change a strategy-specific residual");
    auto repeated = summary;
    repeated.residualSamples[0].trueRelative = 0.001;
    assessTrueResidual(repeated, {1.e9}, 0.015);
    require(repeated.maximumSampledTrueRelative() == 0.001 && repeated.trueResidualWithinTolerance == true,
            "Residual peak or acceptance was reused after a new measurement");
    repeated.residualSamples[0].trueRelative.reset();
    assessTrueResidual(repeated, {1.e9}, 0.015);
    require(!repeated.maximumSampledTrueRelative() && repeated.trueResidualWithinTolerance == false,
            "Missing relative residual was reported as zero");
    require(writeDiagnosticsJson(path, summary), "Unmet reporting tolerance should still write results");
    require(output.value("true_residual_acceptance") == "\"unmet\"", "Unmet residual reported as passed");
    summary.reducedSolveSucceeded = false;
    bool failed = false;
    try {
        writeDiagnosticsJson(path, summary);
    } catch (const std::runtime_error&) {
        failed = true;
    }
    require(failed && output.value("reduced_solve_succeeded") == "false",
            "A failed solve must retain its diagnostic record and propagate failure");
}

void testMatrixDiagnostics() {
    DiagnosticDirectory output;
    fem::fastsweep::FastSweepDiagnostics empty;
    require(fem::fastsweep::writeDiagnosticsJson(output.path / "diagnostics.json", empty),
            "Failed writing diagnostics");
    require(output.value("max_passivity_error") == "null", "Unevaluated column power must not be reported as zero");

    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    modes.setPrecomputed(10, makePortMode(10, topology.edgeZeroDofForNodes(1, 2)));
    modes.setPrecomputed(20, makePortMode(20, topology.edgeZeroDofForNodes(1, 3)));
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1}, {2, 20, 1}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    // Deliberately non-passive fields so a bogus zero diagnostic cannot pass.
    struct SyntheticSolver final : fem::linalg::ISparseSolver {
        const char* name() const override { return "synthetic"; }
        fem::SolveResult solve(const fem::SparseMatrix& matrix, const std::vector<Complex>&,
                               const fem::linalg::SolverConfig&) override {
            fem::SolveResult result;
            result.field.assign(matrix.size(), Complex(100.0, 0.0));
            result.status = fem::SolveStatus::Converged;
            return result;
        }
    } synthetic;
    fem::sweep::SweepContext context{project, assembler, modes, extractor, synthetic, log, output.path};
    context.fullSMatrix = true;
    const auto point = fem::sweep::DirectSweep{}.run({1.0e9}, context).matrixPoints.at(0);
    double worst = 0.0;
    for (int j = 0; j < 2; ++j) {
        const double excess = std::norm(point.values[2 * j]) + std::norm(point.values[2 * j + 1]) - 1.0;
        require(excess > 0.0, "Synthetic column must exceed unit power");
        requireNear(std::stod(output.value("max_passivity_error", j + 1)), excess, 1.0e-12,
                    "Direct did not measure the column power");
        worst = std::max(worst, excess);
    }
    requireNear(std::stod(output.value("max_passivity_error")), worst, 1.0e-12, "Direct root missed column power");
    require(output.value("max_power_deviation") != "null", "Direct lost column deviations in the root");
    requireNear(std::stod(output.value("max_power_deviation")), worst, 1.0e-12, "Direct root missed absolute power deviation");
}

void testSelectedMatrixFieldsMatchTheirScatteringColumns() {
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    auto mode = makePortMode(10, topology.edgeZeroDofForNodes(1, 2));
    mode.cutoffWavenumberSquared = 200.0;
    modes.setPrecomputed(10, mode);
    mode = makePortMode(20, topology.edgeZeroDofForNodes(1, 3));
    mode.cutoffWavenumberSquared = 160.0;
    modes.setPrecomputed(20, mode);
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1}, {2, 20, 1}};
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extractor(project, modes);
    std::ostringstream console;
    fem::Logger log(console);
    DenseReferenceSolver solver;
    const std::vector<double> frequencies{1.0e9, 1.04e9, 1.1e9};
    using Selection = std::pair<std::size_t, double>;
    const std::vector<Selection> expected{{0, frequencies.back()}, {1, frequencies.front()}};

    auto verify = [&](fem::sweep::ISweepStrategy& sweep, bool checkReportedResidual = false) {
        fem::sweep::SweepContext context{project, assembler, modes, extractor, solver, log, {}};
        context.fullSMatrix = true;
        solver.solveCount = 0;
        const auto baseline = sweep.run(frequencies, context);
        const auto baselineSolveCount = solver.solveCount;
        const auto pointForFrequency = [&](double frequency) -> const fem::SParameterMatrixPoint& {
            const auto point = std::find_if(baseline.matrixPoints.begin(), baseline.matrixPoints.end(),
                [frequency](const auto& point) { return point.frequencyHz == frequency; });
            require(point != baseline.matrixPoints.end(), "Matrix field frequency is absent from the result");
            return *point;
        };
        DiagnosticDirectory output;
        context.outputDirectory = output.path;
        using Clock = std::chrono::steady_clock;
        double callbackSeconds = 0.0;
        double directSolveSeconds = 0.0;
        context.onFrequencyStat = [&](double, double, double solveSec, const auto&) { directSolveSeconds += solveSec; };
        std::vector<Selection> emitted;
        context.wantsMatrixField = [&](std::size_t incident, double frequency) {
            return std::find(expected.begin(), expected.end(), Selection{incident, frequency}) != expected.end();
        };
        context.onMatrixFieldSolved = [&](std::size_t incident, double frequency, const auto& field) {
            const auto begin = Clock::now();
            std::this_thread::sleep_for(std::chrono::milliseconds(10));
            callbackSeconds += std::chrono::duration<double>(Clock::now() - begin).count();
            require(field.size() == topology.edgeCount(), "Matrix callback must receive the full field");
            emitted.emplace_back(incident, frequency);
            const auto column = extractor.extractMatrixColumn(frequency, incident, field);
            const auto& point = pointForFrequency(frequency);
            for (std::size_t receive = 0; receive < column.size(); ++receive) {
                requireNear(column[receive], point.values[incident * column.size() + receive], 1.0e-10,
                            "Matrix field and published scattering column are inconsistent");
            }
        };
        solver.solveCount = 0;
        const auto start = Clock::now();
        const auto withFields = sweep.run(frequencies, context);
        const double wall = std::chrono::duration<double>(Clock::now() - start).count();
        require(withFields.offlineBuildSec + withFields.onlineSweepSec + directSolveSeconds
                    + callbackSeconds <= wall + 1.0e-9,
                "Matrix field callbacks overlap compute time");
        const auto readTime = [&](int column) { return std::stod(output.value("orthogonalization_s", column)); };
        requireNear(readTime(0), withFields.orthogonalizationSec, 1.0e-14, "Root orthogonalization time mismatch");
        requireNear(readTime(1) + readTime(2), withFields.orthogonalizationSec, 1.0e-14,
                    "Column orthogonalization times do not add up");
        std::sort(emitted.begin(), emitted.end());
        require(emitted == expected, "Matrix sweep did not emit exactly the selected incident-frequency fields");
        require(solver.solveCount == baselineSolveCount, "Matrix field selection added full-order solves");
        if (checkReportedResidual) {
            for (int column : {1, 2}) {
                const auto state = output.value("true_residual_acceptance", column);
                require(state == "\"met\"" || state == "\"unmet\"",
                        "Residual reporting was lost when fields were selected");
            }
        }
        require(withFields.matrixPoints.size() == baseline.matrixPoints.size(), "Matrix field selection changed the grid");
        for (std::size_t i = 0; i < withFields.matrixPoints.size(); ++i) {
            require(withFields.matrixPoints[i].values == baseline.matrixPoints[i].values,
                    "Matrix field selection changed the scattering coefficients");
        }
    };

    fem::sweep::DirectSweep direct;
    verify(direct);
    fem::sweep::WcaweOptions wcaweOptions;
    wcaweOptions.order = 2;
    fem::sweep::WcaweSweep wcawe(project, assembler, modes, wcaweOptions);
    verify(wcawe);

    fem::sweep::MgaweOptions mgaweOptions;
    mgaweOptions.localOrder = 2;
    mgaweOptions.expansionPointCount = 2;
    mgaweOptions.polynomialProjection = true;
    fem::sweep::MgaweSweep fixedMgawe(project, assembler, modes, mgaweOptions);
    verify(fixedMgawe);
    auto reporting = mgaweOptions;
    reporting.reportedTrueResidualTolerance = 1.0e-8;
    fem::sweep::MgaweSweep withResiduals(project, assembler, modes, reporting);
    verify(withResiduals, true);
    mgaweOptions.adaptive = true;
    fem::sweep::MgaweSweep adaptiveMgawe(project, assembler, modes, mgaweOptions);
    verify(adaptiveMgawe);
    mgaweOptions.adaptiveTrueResidual = true;
    fem::sweep::MgaweSweep trueResidualMgawe(project, assembler, modes, mgaweOptions);
    verify(trueResidualMgawe);

    DiagnosticDirectory scratch;
    const auto fieldPath = scratch.path / "reference.vtu";
    vtu::testPolynomialFields(fieldPath);
    vtu::testSharedFace(fieldPath);
    vtu::testInvalidFields(fieldPath);
    vtu::testVertexIndex(fieldPath);
}

}  // namespace fastsweep_tests
