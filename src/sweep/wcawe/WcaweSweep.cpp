#include "bpfem/sweep/wcawe/WcaweSweep.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "../BacksolveWindow.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace fem::sweep {

// 构造 WCAWE 扫频器，并把阶数和 breakdown 阈值规整到可用范围。
WcaweSweep::WcaweSweep(const ProjectDefinition& project,
                       const FEMAssembler& assembler,
                       const PortModeSolver& portModeSolver,
                       WcaweOptions options)
    : project_(project),
      assembler_(assembler),
      portModeSolver_(portModeSolver),
      options_(options) {
    if (const auto tolerance = options_.reportedTrueResidualTolerance;
        tolerance && (!std::isfinite(*tolerance) || *tolerance <= 0.0)) {
        throw std::invalid_argument("WCAWE true residual reporting tolerance must be finite and positive");
    }
    options_.order = std::max(1, options_.order);
    // U is stored at the requested stride, even if the recurrence breaks down.
    // Reject impossible storage before building Taylor coefficients or factors.
    const auto order = static_cast<std::size_t>(options_.order);
    if (order > wcaweBuild_.upperTriangularU.max_size() / order) {
        throw std::overflow_error("WCAWE: requested U matrix exceeds the storage index range");
    }
    if (!std::isfinite(options_.dropTolerance) || options_.dropTolerance <= 0.0) {
        options_.dropTolerance = 1.0e-12;
    }
}

// 执行论文一致的 WCAWE 扫频，并写出递推、U、正交性和 ROM 诊断。
SweepResult WcaweSweep::run(const std::vector<double>& frequencies,
                            const SweepContext& ctx) {
    if (ctx.modalTfe && !ctx.fullSMatrix) {
        throw std::invalid_argument("Modal TFE WCAWE requires an S matrix");
    }
    const double expansionHz = frequencies.empty()
        ? 0.5 * (project_.sweep.startHz + project_.sweep.endHz)
        : 0.5 * (frequencies.front() + frequencies.back());

    ctx.log.info("WCAWE expansion frequency: "
                 + std::to_string(expansionHz / 1.0e9) + " GHz");
    ctx.log.info("WCAWE target basis order: " + std::to_string(options_.order));
    std::ostringstream dropTolerance;
    dropTolerance << std::scientific << std::setprecision(3)
                  << options_.dropTolerance;
    ctx.log.info("WCAWE U diagonal breakdown tolerance: " + dropTolerance.str());

    linalg::SolverConfig solverConfig;
    solverConfig.maxIterations = ctx.linearMaxIterations;
    solverConfig.tolerance = ctx.linearTolerance;
    if (ctx.fullSMatrix) {
        return runMatrix(frequencies, ctx, expansionHz, solverConfig);
    }
    const auto offlineStarted = std::chrono::steady_clock::now();
    const detail::BacksolveWindow work(ctx.solver);
    const int dimension = buildOffline(expansionHz, ctx.solver, solverConfig);
    const double offlineBuildSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - offlineStarted).count();
    ctx.log.info("WCAWE ROM dimension: " + std::to_string(dimension));
    ctx.log.info("WCAWE termination: "
                 + std::string(fastsweep::wcaweTerminationReasonName(
                     wcaweBuild_.terminationReason)));
    if (!wcaweBuild_.terminationMessage.empty()) {
        ctx.log.warn("WCAWE stopped early: " + wcaweBuild_.terminationMessage);
    }

    ctx.output()->basis(wcaweBuild_, {}, &ctx.log);

    SweepResult output;
    output.offlineBuildSec = offlineBuildSec;
    output.orthogonalizationSec = orthogonalizationSec_;
    output.romProjectionSec = romProjectionSec_;
    output.points.reserve(frequencies.size());
    const auto onlineStarted = std::chrono::steady_clock::now();
    for (std::size_t index = 0; index < frequencies.size(); ++index) {
        const double frequencyHz = frequencies[index];
        if (index == 0 || (index + 1) % 50 == 0
            || index + 1 == frequencies.size()) {
            ctx.log.info("WCAWE evaluating point "
                         + std::to_string(index + 1) + "/"
                         + std::to_string(frequencies.size()) + " @ "
                         + std::to_string(frequencyHz / 1.0e9) + " GHz");
        }
        output.points.push_back(evaluate(frequencyHz));
        output.lastFrequencyHz = frequencyHz;
    }
    output.onlineSweepSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - onlineStarted).count();
    if (!frequencies.empty()) {
        output.lastEdgeDofs = reconstructField(frequencies.back());
    }

    if (ctx.hasOutput() || options_.reportedTrueResidualTolerance) {
        auto diagnostics = columnDiagnostics(expansionHz);
        if (!wcaweBuild_.linearSolves.empty()) {
            diagnostics.wcaweLinearSolves.push_back({1, wcaweBuild_.linearSolves});
        }
        work.report(diagnostics);
        if (project_.ports.size() == 2) diagnostics.observeTwoPortPower(output.points);
        else diagnostics.maxPassivityError = fastsweep::maxPassivityError(output.points);
        if (diagnosticAffine_ && diagnosticTaylor_) {
            diagnostics.residualSamples.reserve(frequencies.size());
            for (const double frequency : frequencies) {
                const auto field = reconstructField(frequency);
                const StageTimer timer(&RunProfile::wcaweSampleResidual);
                diagnostics.residualSamples.push_back(fastsweep::losslessResiduals(project_, portModeSolver_,
                    *diagnosticAffine_, frequency, field, &*diagnosticTaylor_));
            }
        }
        if (const auto tolerance = options_.reportedTrueResidualTolerance) {
            fastsweep::assessTrueResidual(diagnostics, frequencies, *tolerance);
            if (diagnostics.trueResidualWithinTolerance == false) {
                ctx.log.warn("WCAWE true residual reporting tolerance was not met. Publishing the computed sweep.");
            }
        }
        ctx.output()->legacyDiagnostics(diagnostics, ctx.log);
    }
    (void)ctx.onFieldSolved;
    return output;
}

fastsweep::FastSweepDiagnostics WcaweSweep::columnDiagnostics(double expansionHz) const {
    fastsweep::FastSweepDiagnostics diagnostics;
    diagnostics.algorithm = name();
    diagnostics.model = "wavenumber_taylor_polynomial";
    diagnostics.expansionFrequenciesHz = {expansionHz};
    diagnostics.requestedOrder = options_.order;
    diagnostics.orthogonalizationSec = orthogonalizationSec_;
    diagnostics.romDimension = romDim_;
    diagnostics.retainedColumns = romDim_;
    diagnostics.deflatedColumns = deflatedColumns_;
    diagnostics.basisOrthogonalityError = wcaweBuild_.maxOrthogonalityError;
    diagnostics.wcaweMomentReconstructionError = wcaweBuild_.maxBasisRelationResidual;
    diagnostics.wcaweRecurrenceResidualMax = wcaweBuild_.maxRecurrenceResidual;
    diagnostics.wcaweBasisRelationResidualMax = wcaweBuild_.maxBasisRelationResidual;
    diagnostics.wcaweOrthogonalityError = wcaweBuild_.maxOrthogonalityError;
    diagnostics.wcaweMinUpperDiagonalAbs = wcaweBuild_.minUpperDiagonalAbs;
    diagnostics.wcaweUpperDiagonalRatio = wcaweBuild_.upperDiagonalRatio;
    diagnostics.wcaweTriangularSolveCount = wcaweBuild_.triangularSolveCount;
    diagnostics.wcaweBreakdownOrder = romDim_ < options_.order ? romDim_ + 1 : 0;
    diagnostics.wcaweTerminationReason = fastsweep::wcaweTerminationReasonName(wcaweBuild_.terminationReason);
    diagnostics.wcaweMomentMatchingError = wcaweBuild_.momentMatchingError;
    diagnostics.fullMomentProjectionError = fullMomentProjectionError_;
    return diagnostics;
}

// 写出各阶 U 对角元、正交性误差及论文式 (7)、式 (8) 的残差。
bool WcaweSweep::writeBasisConditionCsv(
    const std::filesystem::path& path) const {
    return exportBasisConditionCsv(path, wcaweBuild_);
}

}  // namespace fem::sweep
