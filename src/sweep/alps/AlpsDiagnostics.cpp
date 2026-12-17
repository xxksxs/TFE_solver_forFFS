#include "bpfem/sweep/alps/AlpsSweep.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"

#include <algorithm>
#include <cmath>

namespace fem::sweep {

void AlpsSweep::describeProjection(fastsweep::FastSweepDiagnostics& diag, const SweepContext& ctx) const {
    diag.algorithm = name();
    diag.expansionFrequenciesHz = {expansionFrequencyHz_};
    diag.requestedOrder = options_.order;
    diag.romDimension = romDim_;
    diag.retainedColumns = retainedColumns_;
    diag.deflatedColumns = deflatedColumns_;
    diag.model = options_.selectedRitz ? "selected_ritz_full_projection"
        : options_.fullProjection ? "symmetric_block_lanczos_full_projection"
        : options_.projectedPade ? "pade_basis_full_projection" : "bilateral_pade_p1";
    if (projected()) {
        if (ctx.fullSMatrix) {
            diag.initialBlockWidth = pencil_.initialBlockWidth;
            diag.retainedBlockWidths = pencil_.retainedBlockWidths;
        }
        diag.lanczosBlockSteps = pencil_.steps;
        diag.convergedRitzCount = pencil_.converged;
        diag.ritzFrequenciesHz = pencil_.frequenciesHz;
        diag.ritzResiduals = pencil_.residuals;
        diag.stoppingReason = pencil_.reason;
    }
    diag.portLinearizationSec = portLinearizationSec_;
    diag.lanczosOperatorSec = lanczosOperatorSec_;
    diag.orthogonalizationSec = orthogonalizationSec_;
    diag.poleDecompositionSec = poleDecompositionSec_;
    if (auto* factorized = dynamic_cast<linalg::IFactorizedSparseSolver*>(&ctx.solver)) {
        const auto stats = factorized->factorizationStatistics();
        diag.factorizedRhsSolveCount = stats.factorizedRhsSolveCount;
        diag.factorizedSolveCallCount = stats.factorizedSolveCallCount;
        diag.batchRhsMax = stats.batchRhsMax;
    }
}

void AlpsSweep::writeDiagnostics(const std::vector<double>& frequencies, const SweepResult& result,
                                 const SweepContext& ctx) const {
    fastsweep::FastSweepDiagnostics diag;
    describeProjection(diag, ctx);
    if (numProjectPorts_ == 2) diag.observeTwoPortPower(result.points);
    if (projected()) {
        diag.basisOrthogonalityError = projection_.basisOrthogonalityError();
        diag.reducedSolveSucceeded = projection_.lastSolveSucceeded();
    }
    if (const auto tol = options_.reportedTrueResidualTolerance) {
        for (double f : frequencies) {
            diag.residualSamples.push_back(fastsweep::losslessResiduals(
                project_, portModeSolver_, affine_, f, reconstructField(f), nullptr));
        }
        fastsweep::assessTrueResidual(diag, frequencies, *tol);
        if (diag.trueResidualWithinTolerance == false)
            ctx.log.warn("ALPS true residual reporting tolerance was not met. Publishing the computed sweep.");
    }
    for (const auto& local : localModels_) {
        diag.reducedSolveSucceeded = diag.reducedSolveSucceeded
            && local.input.lastSolveSucceeded() && local.output.lastSolveSucceeded();
        diag.lanczosBiorthogonalityError = std::max(
            diag.lanczosBiorthogonalityError,
            std::max(local.input.biorthogonalityError(),
                     local.output.biorthogonalityError()));
        diag.lanczosTridiagonalLeakage = std::max(
            diag.lanczosTridiagonalLeakage,
            std::max(local.input.tridiagonalLeakage(),
                     local.output.tridiagonalLeakage()));
        const double coupling = std::min(
            local.input.finalCouplingMagnitude(), local.output.finalCouplingMagnitude());
        if (diag.lanczosFinalCoupling == 0.0 || coupling < diag.lanczosFinalCoupling) {
            diag.lanczosFinalCoupling = coupling;
        }
        diag.lanczosBreakdownDetected = diag.lanczosBreakdownDetected
            || local.input.breakdownDetected() || local.output.breakdownDetected();
        diag.momentMatchingError = std::max(
            diag.momentMatchingError,
            std::max(local.input.momentMatchingError(),
                     local.output.momentMatchingError()));
        diag.lanczosRecurrenceResidual = std::max(
            diag.lanczosRecurrenceResidual,
            std::max(local.input.recurrenceResidual(),
                     local.output.recurrenceResidual()));
        diag.lookAheadCount += local.input.lookAheadCount()
            + local.output.lookAheadCount();
        diag.selectiveReorthogonalizationCount +=
            local.input.selectiveReorthogonalizationCount()
            + local.output.selectiveReorthogonalizationCount();
        diag.poleResidueReconstructionError = std::max(
            diag.poleResidueReconstructionError,
            std::max(local.input.poleResidueReconstructionError(),
                     local.output.poleResidueReconstructionError()));
        if (!frequencies.empty()) {
            const auto parameterAt = [&](double frequencyHz) {
                const double k0 = 2.0 * pi * frequencyHz / c0;
                return (k0 * k0 - local.lambda0) / local.lambdaScale;
            };
            const double firstParameter = parameterAt(frequencies.front());
            const double lastParameter = parameterAt(frequencies.back());
            const double parameterMin = std::min(firstParameter, lastParameter);
            const double parameterMax = std::max(firstParameter, lastParameter);
            diag.spuriousPoleCount += local.input.countSuspectedSpuriousPoles(
                parameterMin, parameterMax);
            diag.spuriousPoleCount += local.output.countSuspectedSpuriousPoles(
                parameterMin, parameterMax);
        }
    }
    ctx.output()->legacyDiagnostics(diag, ctx.log);
}

}  // namespace fem::sweep
