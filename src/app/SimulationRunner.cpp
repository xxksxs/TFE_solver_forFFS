#include "SimulationRunner.hpp"
#include "ModelBuilder.hpp"
#include "RunPublisher.hpp"

#include "bpfem/core/RunEnvironment.hpp"
#include "bpfem/factory/SparseSolverFactory.hpp"
#include "bpfem/factory/SweepStrategyFactory.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"
#include "bpfem/linalg/SolveResidual.hpp"
#include "bpfem/post/OutputWriter.hpp"

#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace fem {
namespace {

// oneMKL accepts its OOC prefix through the process environment. Never
// replace an explicit caller value. A prefix generated for one temporary
// output directory must not leak into a subsequent in-process run.
class PardisoScratch {
public:
    explicit PardisoScratch(const Options& options) {
        if (!options.pardisoOutOfCore) return;
#ifdef _WIN32
        std::size_t length = 0;
        if (getenv_s(&length, nullptr, 0, key_) != 0)
            throw std::runtime_error("Cannot read PARDISO out-of-core environment");
        if (length) return;
#else
        if (std::getenv(key_)) return;
#endif
        const auto scratch = std::filesystem::absolute(options.outDir / "pardiso-ooc");
        std::filesystem::create_directories(scratch);
        const auto prefix = (scratch / "factors").string();
#ifdef _WIN32
        const int status = _putenv_s(key_, prefix.c_str());
#else
        const int status = setenv(key_, prefix.c_str(), 0);
#endif
        if (status != 0) throw std::runtime_error("Could not configure PARDISO out-of-core files");
        owned_ = true;
    }

    ~PardisoScratch() {
        if (!owned_) return;
#ifdef _WIN32
        _putenv_s(key_, "");
#else
        unsetenv(key_);
#endif
    }

    PardisoScratch(const PardisoScratch&) = delete;
    PardisoScratch& operator=(const PardisoScratch&) = delete;
private:
    static constexpr auto key_ = "MKL_PARDISO_OOC_FILE_NAME";
    bool owned_ = false;
};

void recordStatistics(RunReport& report, const linalg::FactorizationStatistics& stats) noexcept {
    report.symbolicAnalysisCount = stats.symbolicAnalysisCount;
    report.numericFactorizationCount = stats.numericFactorizationCount;
    report.factorizedRhsSolveCount = stats.factorizedRhsSolveCount;
    report.factorizedSolveCallCount = stats.factorizedSolveCallCount;
    report.batchRhsMax = stats.batchRhsMax;
    report.estimatedSolverPeakKiB = stats.estimatedSolverPeakKiB;
    report.symbolicAnalysisSec = stats.symbolicAnalysisSec;
    report.numericFactorizationSec = stats.numericFactorizationSec;
    report.factorizedRhsSolveSec = stats.factorizedRhsSolveSec;
}

// The command owns its backend. Destroy the strategy, borrowed context and
// any remaining factors before allocating buffers for calibration and export.
sweep::SweepResult executeSweep(const Options& options, const SimulationModel& model,
                                RunReport& report, Logger& log) {
    auto& sweepStats = report.sweep;
    const auto& frequencies = model.frequencies;
    std::unique_ptr<linalg::ISparseSolver> sparseSolver = factory::makeSparseSolver(options);
    report.linearSolverBackend = sparseSolver->name();
    log.info("Linear solver backend: " + std::string(sparseSolver->name()));
    const auto effective = factory::effectivePreconditioner(options);
    report.effectivePreconditioner = preconditionerName(effective);
    if (effective != PreconditionerKind::None)
        log.info("Preconditioner: " + report.effectivePreconditioner);
    auto sweepStrategy = factory::makeSweepStrategy(options);
    report.sweepStrategyName = sweepStrategy->name();
    log.info("Sweep strategy: " + std::string(sweepStrategy->name()));

    sweepStats.reserve(frequencies.size());
    sweep::SweepContext sweepCtx{model.sweepModel(), *sparseSolver, log, options.outDir};
    sweepCtx.linearMaxIterations = options.maxIterations;
    sweepCtx.linearTolerance = options.tolerance;
    sweepCtx.fullSMatrix = options.fullSMatrix;
    sweepCtx.modalTfe = options.modalTfe;
    sweepCtx.releaseAfterLastFullOrderSolve = true;
    if (options.fullSMatrix && options.matrixFieldsRequested) {
        const int channel = options.fieldIncidentChannel.value_or(1);
        const auto fieldDirectory = std::filesystem::path("fields") / ("incident_" + std::to_string(channel));
        std::filesystem::create_directories(options.outDir / fieldDirectory);
        sweepCtx.wantsMatrixField = [&, channel](std::size_t incident, double f) {
            return incident + 1 == static_cast<std::size_t>(channel)
                && (options.writeAllFields || f == frequencies.back());
        };
        sweepCtx.onMatrixFieldSolved = [&, channel, fieldDirectory](std::size_t incident, double f,
                                                      const std::vector<std::complex<double>>& edgeDofs) {
            const auto index = report.matrixFields.size();
            const bool expectedFrequency = options.writeAllFields
                ? index < frequencies.size() && f == frequencies[index]
                : index == 0 && f == frequencies.back();
            if (incident + 1 != static_cast<std::size_t>(channel) || !expectedFrequency
                || edgeDofs.size() != model.topology.edgeCount()) {
                throw std::runtime_error("Unexpected S-matrix field channel, frequency or field size");
            }
            const auto relative = fieldDirectory / ("field_" + std::to_string(index + 1) + ".vtu");
            OutputWriter::writeVTU(options.outDir / relative, model.mesh, model.project, model.topology,
                edgeDofs, f, model.effectiveFieldOrder);
            report.matrixFields.push_back({channel, f, relative.generic_u8string()});
        };
    } else if (!options.fullSMatrix && options.writeAllFields) {
        sweepCtx.onFieldSolved = [&](double f, const std::vector<std::complex<double>>& edgeDofs) {
            if (!std::isfinite(f) || f <= 0. || edgeDofs.size() != model.topology.edgeCount())
                throw std::runtime_error("Unexpected legacy field frequency or size");
            // Preserve established filenames on ordinary grids. Distinct
            // sub-Hz points may round to the same integer frequency.
            const auto sample = std::to_string(report.legacyFields.size() + 1);
            const auto base = f < static_cast<double>(std::numeric_limits<long long>::max())
                ? "field_" + std::to_string(std::llround(f)) + "Hz" : "field_sample_" + sample;
            auto filename = base + ".vtu";
            if (std::filesystem::exists(options.outDir / filename)) filename = base + "_" + sample + ".vtu";
            OutputWriter::writeVTU(options.outDir / filename, model.mesh, model.project, model.topology,
                                   edgeDofs, f, model.effectiveFieldOrder);
            report.legacyFields.emplace_back(f, filename);
        };
    }
    sweepCtx.onFrequencyStat = [&](double f, double assembleSec, double solveSec,
                                    const SolveResult& result) {
        FrequencyStat fs;
        fs.frequencyHz = f;
        fs.assembleSec = assembleSec;
        fs.solveSec = solveSec;
        fs.iterations = result.iterations;
        fs.residual = result.residual;
        fs.absoluteResidual = result.absoluteResidual;
        fs.linearSolveStatus = linalg::solveStatusName(result.status);
        sweepStats.push_back(fs);
    };

    const auto* reusable = dynamic_cast<const linalg::IFactorizedSparseSolver*>(sparseSolver.get());
    sweep::SweepResult swept;
    try {
        swept = sweepStrategy->run(frequencies, sweepCtx);
    } catch (...) {
        // The backend still exists here. Preserve completed work even when
        // a later RHS, a convergence check or the field publisher fails.
        if (reusable) {
            try {
                recordStatistics(report, reusable->factorizationStatistics());
            } catch (...) {
                // A third-party counter query cannot mask the solve failure.
            }
        }
        throw;
    }
    report.offlineBuildSec = swept.offlineBuildSec;
    report.portLinearizationSec = swept.portLinearizationSec;
    report.lanczosOperatorSec = swept.lanczosOperatorSec;
    report.poleDecompositionSec = swept.poleDecompositionSec;
    report.orthogonalizationSec = swept.orthogonalizationSec;
    report.romProjectionSec = swept.romProjectionSec;
    report.onlineSweepSec = swept.onlineSweepSec;

    if (reusable) {
        const auto stats = reusable->factorizationStatistics();
        recordStatistics(report, stats);

        std::ostringstream solverSummary;
        solverSummary << std::fixed << std::setprecision(6)
                      << sparseSolver->name() << " reuse: symbolic=" << stats.symbolicAnalysisCount
                      << " (" << stats.symbolicAnalysisSec << " s), numeric="
                      << stats.numericFactorizationCount << " ("
                      << stats.numericFactorizationSec << " s), RHS="
                      << stats.factorizedRhsSolveCount << " vectors / "
                      << stats.factorizedSolveCallCount << " calls, batch_max="
                      << stats.batchRhsMax << " ("
                      << stats.factorizedRhsSolveSec << " s)";
        log.info(solverSummary.str());
    }
    return swept;
}

}  // namespace

void runSimulation(Options& options, RunPublisher& publisher, int argc, char** argv) {
    auto& log = publisher.log;
    auto& report = publisher.report;
    const ProfileScope profiling(report.profile);
    if (options.ignoredWcaweExpansionFrequencyHz > 0.0) {
        log.warn("--wcawe-expansion is ignored. WCAWE uses the midpoint of the sweep frequencies.");
    }
    if (options.usesLegacyTrueResidualOption) {
        log.warn("--require-true-residual is an alias for --report-true-residual. Residuals are reported and results are published.");
    }
    const PardisoScratch scratch(options);

    // -------------------- Env header --------------------
    // Captured once and emitted as [env] tagged lines so the log is
    // self-describing: which solver version, which build flags, which
    // host, which CPU, total/avail memory, full command line, cwd.
    const RunEnvironment env = captureRunEnvironment(argc, argv);
    writeEnvHeader(log, env);
    fillReportFromEnvironment(report, env, options);
    captureRunInputs(report, options, argv[0]);
    captureInputPairing(report, options);

    const auto model = buildModel(options, env, report, log);
    const auto swept = executeSweep(options, model, report, log);
    publisher.writeResults(options, model, swept);
}

}  // namespace fem
