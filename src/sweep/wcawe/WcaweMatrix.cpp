#include "bpfem/sweep/wcawe/WcaweSweep.hpp"

#include "WcaweExpansion.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <chrono>
#include <stdexcept>
#include <utility>

namespace fem::sweep {
namespace {

void addColumnDiagnostics(fastsweep::FastSweepDiagnostics& summary,
                          const fastsweep::FastSweepDiagnostics& column) {
    summary.localOrders.push_back(column.romDimension);
    summary.mergeColumn(column);
    summary.wcaweMomentReconstructionError = std::max(summary.wcaweMomentReconstructionError, column.wcaweMomentReconstructionError);
    summary.wcaweRecurrenceResidualMax = std::max(summary.wcaweRecurrenceResidualMax, column.wcaweRecurrenceResidualMax);
    summary.wcaweBasisRelationResidualMax = std::max(summary.wcaweBasisRelationResidualMax, column.wcaweBasisRelationResidualMax);
    summary.wcaweOrthogonalityError = std::max(summary.wcaweOrthogonalityError, column.wcaweOrthogonalityError);
    if (summary.localOrders.size() == 1 || column.wcaweMinUpperDiagonalAbs < summary.wcaweMinUpperDiagonalAbs) {
        summary.wcaweMinUpperDiagonalAbs = column.wcaweMinUpperDiagonalAbs;
    }
    summary.wcaweUpperDiagonalRatio = std::max(summary.wcaweUpperDiagonalRatio, column.wcaweUpperDiagonalRatio);
    summary.wcaweTriangularSolveCount += column.wcaweTriangularSolveCount;
    summary.wcaweMomentMatchingError = std::max(summary.wcaweMomentMatchingError, column.wcaweMomentMatchingError);
    summary.fullMomentProjectionError = std::max(summary.fullMomentProjectionError, column.fullMomentProjectionError);
    summary.factorizedRhsSolveCount += column.factorizedRhsSolveCount;
    summary.factorizedSolveCallCount += column.factorizedSolveCallCount;
    summary.batchRhsMax = std::max(summary.batchRhsMax, column.batchRhsMax);
    if (column.wcaweBreakdownOrder != 0
        && (summary.wcaweBreakdownOrder == 0 || column.wcaweBreakdownOrder < summary.wcaweBreakdownOrder)) {
        summary.wcaweBreakdownOrder = column.wcaweBreakdownOrder;
    }
}
}  // namespace

SweepResult WcaweSweep::runMatrix(const std::vector<double>& frequencies, const SweepContext& ctx,
                                  double expansionHz, const linalg::SolverConfig& solverConfig) {
    resetModel();
    SweepResult output;
    if (frequencies.empty()) return output;

    const auto portCount = project_.ports.size();
    output.lastFrequencyHz = frequencies.back();
    output.matrixPoints.reserve(frequencies.size());
    for (double frequencyHz : frequencies) {
        output.matrixPoints.push_back({frequencyHz, std::vector<Complex>(portCount * portCount)});
    }
    using Builder = fastsweep::PolynomialPortMomentBuilder;
    const auto offlineStarted = std::chrono::steady_clock::now();
    const auto affine = buildLosslessAffineSystem();
    const fastsweep::SparsePortVectors portVectors(affine, affine.K.size());
    std::vector<Complex> firstRhs;
    const auto a0 = assembler_.assemble(expansionHz, firstRhs, 0);
    linalg::FactorizedSolveSession solveSession(ctx.solver, a0, wcawe::expansionSolveConfig(solverConfig));
    output.offlineBuildSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - offlineStarted).count();

    fastsweep::FastSweepDiagnostics summary;
    summary.algorithm = name();
    summary.model = "wavenumber_taylor_polynomial";
    summary.expansionFrequenciesHz = {expansionHz};
    summary.requestedOrder = options_.order;
    const bool sampleResiduals = options_.reportedTrueResidualTolerance
        || (options_.residualDiagnostics && ctx.hasOutput());
    for (std::size_t incident = 0; incident < portCount; ++incident) {
        const std::string channel = std::to_string(incident + 1);
        try {
            const auto columnBuildStarted = std::chrono::steady_clock::now();
            const auto series = Builder::buildTaylorSeries(project_, portModeSolver_, affine, expansionHz,
                std::max(3, options_.order), Builder::Variable::WavenumberShift, incident);
            linalg::FactorizationStatistics statsBefore;
            {
                const auto rhs0 = incident == 0 ? std::move(firstRhs)
                    : Builder::buildUnitPortRhs(portModeSolver_, affine, expansionHz, incident);
                wcawe::requireExpansionRhs(rhs0, expansionHz);
                statsBefore = wcawe::factorizationStatistics(ctx.solver);
                buildColumn(affine, portVectors, series, a0, rhs0, solveSession, ctx.solver.name(), portCount);
            }  // No expansion RHS is needed for online evaluation.
            const auto statsAfter = wcawe::factorizationStatistics(ctx.solver);
            output.offlineBuildSec += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - columnBuildStarted).count();
            output.orthogonalizationSec += orthogonalizationSec_;
            output.romProjectionSec += romProjectionSec_;

            auto diagnostics = columnDiagnostics(expansionHz);
            diagnostics.factorizedRhsSolveCount = statsAfter.factorizedRhsSolveCount - statsBefore.factorizedRhsSolveCount;
            diagnostics.factorizedSolveCallCount = statsAfter.factorizedSolveCallCount - statsBefore.factorizedSolveCallCount;
            diagnostics.batchRhsMax = diagnostics.factorizedRhsSolveCount > 0 ? 1 : 0;
            ctx.log.info("WCAWE incident channel " + channel + " ROM dimension: " + std::to_string(romDim_)
                + ", termination: " + diagnostics.wcaweTerminationReason);
            if (!wcaweBuild_.terminationMessage.empty()) {
                ctx.log.warn("WCAWE incident channel " + channel + " stopped early: " + wcaweBuild_.terminationMessage);
            }

            using Clock = std::chrono::steady_clock;
            const auto onlineStarted = Clock::now();
            Clock::duration excluded{};
            std::vector<Complex> projections(portCount);
            for (auto& point : output.matrixPoints) {
                const auto coordinates = solveReduced(point.frequencyHz);
                for (std::size_t receive = 0; receive < portCount; ++receive) {
                    projections[receive] = fastsweep::bilinear(observationVectors_[receive], coordinates);
                }
                const auto column = ctx.extractor.extractMatrixColumnFromProjections(point.frequencyHz, incident, projections);
                std::copy(column.begin(), column.end(), point.values.begin() + incident * portCount);
                diagnostics.observeColumnPower(column, portCount);
                const bool emitField = ctx.onMatrixFieldSolved && ctx.wantsMatrixField
                    && ctx.wantsMatrixField(incident, point.frequencyHz);
                if (sampleResiduals || emitField) {
                    // Include lifting requested output fields in the online work.
                    // A lift needed only for residual reporting belongs to diagnostics.
                    auto pause = Clock::now();
                    const auto field = liftField(coordinates);
                    if (emitField) pause = Clock::now();
                    if (sampleResiduals) {
                        diagnostics.residualSamples.push_back(fastsweep::losslessResiduals(project_, portModeSolver_,
                            affine, point.frequencyHz, field, &series, incident));
                    }
                    if (emitField) ctx.onMatrixFieldSolved(incident, point.frequencyHz, field);
                    excluded += Clock::now() - pause;
                }
            }
            output.onlineSweepSec += std::chrono::duration<double>(Clock::now() - onlineStarted - excluded).count();
            if (const auto tolerance = options_.reportedTrueResidualTolerance) {
                fastsweep::assessTrueResidual(diagnostics, frequencies, *tolerance);
            }
            const auto sink = ctx.output();
            sink->basis(wcaweBuild_, incident);
            sink->diagnostics(diagnostics, incident);
            addColumnDiagnostics(summary, diagnostics);

            // Each column has independent recurrence coefficients and full-order basis storage.
            wcaweBuild_.basis.clear();
            ready_ = false;
        } catch (const std::exception& error) {
            wcaweBuild_.basis.clear();
            ready_ = false;
            throw std::runtime_error("WCAWE incident channel " + channel + ": " + error.what());
        }
    }

    summary.orthogonalizationSec = output.orthogonalizationSec;
    summary.wcaweTerminationReason = summary.wcaweBreakdownOrder == 0
        ? "reached_requested_order" : "one_or_more_columns_stopped_early";
    if (const auto tolerance = options_.reportedTrueResidualTolerance) {
        fastsweep::assessTrueResidual(summary, frequencies, *tolerance);
        if (summary.trueResidualWithinTolerance == false) {
            ctx.log.warn("WCAWE true residual reporting tolerance was not met. Publishing the computed sweep.");
        }
    }
    ctx.output()->diagnostics(summary);
    return output;
}

}  // namespace fem::sweep
