#include "bpfem/sweep/wcawe/WcaweSweep.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/core/RunProfile.hpp"
#include "bpfem/core/EnvironmentValue.hpp"

#include "WcaweExpansion.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"
#include "bpfem/tfe/ModalSystem.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace fem::sweep {
namespace {

// Unscaled electric trace coordinates preserve the polynomial recurrence.
// Only the expansion matrix, not its Taylor coefficients, needs a full CSR.
SparseMatrix electricExpansion(tfe::ModalSystem::ElectricTrace& trace, double frequency,
                               bool keepStiffness, std::vector<WcaweSweep::Complex>& drives) {
    const StageTimer timer(&RunProfile::modalMatrix);
    const auto scales = trace.scaling.scales(frequency);
    const double omega = 2. * pi * frequency;
    const double k = omega / c0;
    auto& affine = trace.affine;
    auto a = keepStiffness ? affine.K : std::exchange(affine.K, SparseMatrix{});
    const auto& mass = affine.M.values();
    for (std::size_t t = 0; t < mass.size(); ++t) a.addAt(t, -k * k * mass[t]);
    for (std::size_t p = 0; p < scales.size(); ++p) {
        const int row = affine.portCoupling[p].front().first;
        const double y = omega * mu0 / (scales[p] * scales[p]);
        a.add(row, row, {0., y});
        drives.emplace_back(0., 2. * y * std::sqrt(2.) * scales[p]);
    }
    return a;
}

std::size_t requestedWidth() {
    const auto value = fem::detail::environmentValue("BPFEM_WCAWE_BATCH_WIDTH");
    if (value == "4") return 4;
    if (value == "2") return 2;
    return 1;
}

void addColumnDiagnostics(fastsweep::FastSweepDiagnostics& summary,
                          const fastsweep::FastSweepDiagnostics& column) {
    summary.localOrders.push_back(column.romDimension);
    summary.mergeColumn(column);
    summary.wcaweLinearSolves.insert(summary.wcaweLinearSolves.end(),
                                      column.wcaweLinearSolves.begin(), column.wcaweLinearSolves.end());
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
        output.matrixPoints.push_back(SParameterMatrixPoint::zeros(frequencyHz, portCount));
    }
    using Builder = fastsweep::PolynomialPortMomentBuilder;
    const auto offlineStarted = std::chrono::steady_clock::now();
    const bool sampleResiduals = options_.reportedTrueResidualTolerance
        || (options_.residualDiagnostics && ctx.hasOutput());
    std::optional<tfe::ModalSystem::ElectricTrace> trace;
    FEMAssembler::AffineSystem standard;
    std::vector<Complex> firstRhs;
    std::vector<Complex> drives;
    if (ctx.modalTfe) {
        ctx.extractor.validateMatrixPorts(frequencies);
        trace.emplace(tfe::ModalSystem::assembleElectricTrace(
            assembler_, project_, portModeSolver_, ctx.onMatrixFieldSolved && ctx.wantsMatrixField));
        ctx.log.info("Modal TFE WCAWE electric trace: system=" + std::to_string(trace->affine.M.size())
            + ", unit incident channels=" + std::to_string(portCount));
    } else {
        standard = buildExpansionOperators();
    }
    const auto& affine = trace ? trace->affine : standard;
    const auto a0 = trace ? electricExpansion(*trace, expansionHz, sampleResiduals, drives)
                          : assembler_.assembleAndReleaseElements(expansionHz, firstRhs, 0);
    const fastsweep::SparsePortVectors portVectors(affine, affine.M.size());
    std::optional<linalg::FactorizedSolveSession> solveSession;
    solveSession.emplace(ctx.solver, a0, wcawe::expansionSolveConfig(solverConfig));
    output.offlineBuildSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - offlineStarted).count();

    fastsweep::FastSweepDiagnostics summary;
    summary.algorithm = name();
    summary.model = trace ? "tfe_modal_electric_trace_wavenumber_taylor_polynomial"
                          : "wavenumber_taylor_polynomial";
    summary.expansionFrequenciesHz = {expansionHz};
    summary.requestedOrder = options_.order;
    const auto requested = requestedWidth();
    const auto width = !options_.checkMoments && solveSession->supportsCheckedBatch()
        ? wcawe::batchWidth(requested, a0.size(), options_.order) : 1;
    if (requested > 1) {
        ctx.log.info("WCAWE requested batch width: " + std::to_string(requested)
            + ", permitted width: " + std::to_string(width));
    }
    std::vector<wcawe::Column> group;
    std::size_t first = 0;
    for (std::size_t incident = 0; incident < portCount; ++incident) {
        const std::string channel = std::to_string(incident + 1);
        std::string context = "WCAWE incident channel " + channel;
        try {
            const auto columnBuildStarted = std::chrono::steady_clock::now();
            if (incident == first + group.size()) {
                first = incident;
                const auto count = std::min(width, portCount - first);
                group.clear();
                group.resize(count == 3 ? 2 : count);
                for (std::size_t i = 0; i < group.size(); ++i) {
                    context = "WCAWE incident channel " + std::to_string(first + i + 1);
                    auto& entry = group[i];
                    {
                        const StageTimer timer(&RunProfile::wcaweTaylor);
                        entry.series = Builder::buildTaylorSeries(project_, portModeSolver_, affine, expansionHz,
                            std::max(3, options_.order), Builder::Variable::WavenumberShift, first + i);
                    }
                    if (trace) {
                        entry.rhs.assign(a0.size(), {});
                        entry.rhs[affine.portCoupling[first + i].front().first] = drives[first + i];
                    } else if (first == 0 && i == 0) {
                        // Only the first batch receives the RHS already assembled with A0.
                        entry.rhs.swap(firstRhs);
                    } else {
                        entry.rhs = Builder::buildUnitPortRhs(portModeSolver_, affine, expansionHz, first + i);
                    }
                    wcawe::requireExpansionRhs(entry.rhs, expansionHz);
                }
                if (group.size() > 1) {
                    context = "WCAWE incident channels " + channel + "-" + std::to_string(first + group.size());
                }
                const auto before = wcawe::factorizationStatistics(ctx.solver);
                buildColumns(affine, portVectors, a0, group, first, *solveSession, ctx.solver.name(), ctx.modalTfe);
                const auto after = wcawe::factorizationStatistics(ctx.solver);
                if (trace && first + group.size() == portCount) {
                    // Projection and field recovery only need the sparse operators.
                    solveSession.reset();
                    if (auto* backend = dynamic_cast<linalg::IFactorizedSparseSolver*>(&ctx.solver)) {
                        backend->clearFactorization();
                    }
                }
                // A shared solve participates in each active column's report.
                // Aggregate backend calls are counted once, never summed over columns.
                const auto calls = after.factorizedSolveCallCount - before.factorizedSolveCallCount;
                const auto rhsCount = after.factorizedRhsSolveCount - before.factorizedRhsSolveCount;
                summary.factorizedSolveCallCount += calls;
                summary.factorizedRhsSolveCount += rhsCount;
                if (group.size() == 1) {
                    auto& stats = group.front().stats;
                    stats.factorizedRhsSolveCount = rhsCount;
                    stats.factorizedSolveCallCount = calls;
                    stats.batchRhsMax = rhsCount ? 1 : 0;
                }
                context = "WCAWE incident channel " + channel;
            }
            auto& entry = group[incident - first];
            const auto& series = entry.series;
            activateColumn(affine, a0, entry, portCount);
            output.offlineBuildSec += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - columnBuildStarted).count();
            output.orthogonalizationSec += orthogonalizationSec_;
            output.romProjectionSec += romProjectionSec_;

            auto diagnostics = columnDiagnostics(expansionHz);
            diagnostics.model = summary.model;
            if (!wcaweBuild_.linearSolves.empty()) {
                diagnostics.wcaweLinearSolves.push_back({incident + 1, wcaweBuild_.linearSolves});
            }
            diagnostics.factorizedRhsSolveCount = entry.stats.factorizedRhsSolveCount;
            diagnostics.factorizedSolveCallCount = entry.stats.factorizedSolveCallCount;
            diagnostics.batchRhsMax = entry.stats.batchRhsMax;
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
                point.setColumn(incident, column);
                diagnostics.observeColumnPower(column, portCount);
                const bool emitField = ctx.onMatrixFieldSolved && ctx.wantsMatrixField
                    && ctx.wantsMatrixField(incident, point.frequencyHz);
                if (sampleResiduals || emitField) {
                    // Include lifting requested output fields in the online work.
                    // A lift needed only for residual reporting belongs to diagnostics.
                    auto pause = Clock::now();
                    auto field = liftField(coordinates);
                    std::vector<Complex> global;
                    if (emitField && trace) global = trace->lift(field);
                    if (emitField) pause = Clock::now();
                    if (sampleResiduals) {
                        const StageTimer timer(&RunProfile::wcaweSampleResidual);
                        diagnostics.residualSamples.push_back(fastsweep::losslessResiduals(project_, portModeSolver_,
                            affine, point.frequencyHz, field, &series, incident));
                    }
                    if (emitField) ctx.onMatrixFieldSolved(incident, point.frequencyHz, trace ? global : field);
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
            throw std::runtime_error(context + ": " + error.what());
        }
    }

    if (requested > 1) {
        ctx.log.info("WCAWE observed maximum batch width: " + std::to_string(summary.batchRhsMax)
            + ", factorized solves: " + std::to_string(summary.factorizedSolveCallCount)
            + ", RHS: " + std::to_string(summary.factorizedRhsSolveCount));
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
