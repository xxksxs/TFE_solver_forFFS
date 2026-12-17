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
#include <memory>
#include <sstream>
#include <stdexcept>

namespace fem {
namespace {

void configurePardisoOutOfCore(const std::filesystem::path& outputDirectory) {
    const auto scratch = std::filesystem::absolute(outputDirectory / "pardiso-ooc");
    std::filesystem::create_directories(scratch);
    const auto prefix = (scratch / "factors").string();
#ifdef _WIN32
    std::size_t existingLength = 0;
    const int query = getenv_s(&existingLength, nullptr, 0, "MKL_PARDISO_OOC_FILE_NAME");
    const int status = query != 0 ? query : existingLength != 0 ? 0
        : _putenv_s("MKL_PARDISO_OOC_FILE_NAME", prefix.c_str());
#else
    const int status = setenv("MKL_PARDISO_OOC_FILE_NAME", prefix.c_str(), 0);
#endif
    if (status != 0) {
        throw std::runtime_error("Could not configure PARDISO out-of-core files");
    }
}

}  // namespace

void runSimulation(Options& options, RunPublisher& publisher, int argc, char** argv) {
    auto& log = publisher.log;
    auto& report = publisher.report;
    const ProfileScope profiling(report.profile);
    auto& sweepStats = report.sweep;
    if (options.ignoredWcaweExpansionFrequencyHz > 0.0) {
        log.warn("--wcawe-expansion is ignored. WCAWE uses the midpoint of the sweep frequencies.");
    }
    if (options.usesLegacyTrueResidualOption) {
        log.warn("--require-true-residual is an alias for --report-true-residual. Residuals are reported and results are published.");
    }
    if (options.pardisoOutOfCore) {
        configurePardisoOutOfCore(options.outDir);
    }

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
    const auto& frequencies = model.frequencies;
    std::unique_ptr<linalg::ISparseSolver> sparseSolver = factory::makeSparseSolver(options);
    report.linearSolverBackend = sparseSolver->name();
    log.info("Linear solver backend: " + std::string(sparseSolver->name()));
    if (options.preconditioner != PreconditionerKind::None) {
        std::string preconName = "?";
        switch (options.preconditioner) {
            case PreconditionerKind::Jacobi: preconName = "Jacobi"; break;
            case PreconditionerKind::Ilu0:   preconName = "ILU(0)"; break;
            case PreconditionerKind::Schwarz: preconName = "Schwarz"; break;
            case PreconditionerKind::None:   break;
        }
        log.info("Preconditioner: " + preconName);
    }
    auto sweepStrategy = factory::makeSweepStrategy(options);
    report.sweepStrategyName = sweepStrategy->name();
    log.info("Sweep strategy: " + std::string(sweepStrategy->name()));

    sweepStats.reserve(frequencies.size());
    sweep::SweepContext sweepCtx{model.sweepModel(), *sparseSolver, log, options.outDir};
    sweepCtx.linearMaxIterations = options.maxIterations;
    sweepCtx.linearTolerance = options.tolerance;
    sweepCtx.fullSMatrix = options.fullSMatrix;
    sweepCtx.modalTfe = options.modalTfe;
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
            const std::filesystem::path fieldPath =
                options.outDir / ("field_" + std::to_string(static_cast<std::uint64_t>(std::llround(f))) + "Hz.vtu");
            OutputWriter::writeVTU(fieldPath, model.mesh, model.project, model.topology, edgeDofs, f, model.effectiveFieldOrder);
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

    sweep::SweepResult swept = sweepStrategy->run(frequencies, sweepCtx);
    report.offlineBuildSec = swept.offlineBuildSec;
    report.portLinearizationSec = swept.portLinearizationSec;
    report.lanczosOperatorSec = swept.lanczosOperatorSec;
    report.poleDecompositionSec = swept.poleDecompositionSec;
    report.orthogonalizationSec = swept.orthogonalizationSec;
    report.romProjectionSec = swept.romProjectionSec;
    report.onlineSweepSec = swept.onlineSweepSec;

    if (auto* reusable = dynamic_cast<linalg::IFactorizedSparseSolver*>(sparseSolver.get())) {
        const auto stats = reusable->factorizationStatistics();
        report.symbolicAnalysisCount = stats.symbolicAnalysisCount;
        report.numericFactorizationCount = stats.numericFactorizationCount;
        report.factorizedRhsSolveCount = stats.factorizedRhsSolveCount;
        report.factorizedSolveCallCount = stats.factorizedSolveCallCount;
        report.batchRhsMax = stats.batchRhsMax;
        report.estimatedSolverPeakKiB = stats.estimatedSolverPeakKiB;
        report.symbolicAnalysisSec = stats.symbolicAnalysisSec;
        report.numericFactorizationSec = stats.numericFactorizationSec;
        report.factorizedRhsSolveSec = stats.factorizedRhsSolveSec;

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

    publisher.writeResults(options, model, swept);
}

}  // namespace fem
