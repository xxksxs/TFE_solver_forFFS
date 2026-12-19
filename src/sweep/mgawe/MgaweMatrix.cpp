#include "MgaweReduction.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <stdexcept>

namespace fem::sweep {
namespace {

using mgawe::Vector;
using mgawe::Basis;
using mgawe::Series;
using Builder = fastsweep::PolynomialPortMomentBuilder;
using Model = fastsweep::GalerkinReducedModel;
using Projection = Model::Projection;
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

struct MatrixColumn {
    fastsweep::FastSweepDiagnostics diagnostics;
    Basis basis;
    std::vector<Series> polynomials;
    std::vector<bool> covered;
    std::vector<bool> expandable;
    std::optional<double> next;
};

// Each expansion owns one factorization, shared by every incident column
// requesting that frequency in this adaptive round.
struct MatrixReduction {
    const ProjectDefinition& project;
    const FEMAssembler& assembler;
    const PortModeSolver& modes;
    const MgaweOptions& options;
    const mgawe::Affine& affine;
    const fastsweep::SparsePortVectors& portVectors;
    const SweepContext& ctx;
    const std::vector<double>& frequencies;

    void expand(double frequency, int order, const std::vector<std::size_t>& incidents,
                std::vector<MatrixColumn>& columns, fastsweep::FastSweepDiagnostics& aggregate) const {
        const auto variable = options.polynomialProjection ? Builder::Variable::WavenumberShift
                                                            : Builder::Variable::LambdaShift;
        const linalg::SolverConfig config{ctx.linearMaxIterations, ctx.linearTolerance};
        const int coefficientCount = options.polynomialProjection ? std::max(3, order) : order;
        auto buildSeries = [&](std::size_t incident) {
            if (options.chebyshev) {
                return mgawe::localPolynomial(columns[incident].polynomials.front(), frequency, order);
            }
            return Builder::buildTaylorSeries(project, modes, affine, frequency,
                                               coefficientCount, variable, incident);
        };
        const auto firstIncident = incidents.front();
        auto firstSeries = buildSeries(firstIncident);
        Vector firstRhs;
        auto a0 = assembler.assemble(frequency, firstRhs, firstIncident);
        if (options.chebyshev) {
            // A0 is common even off the Lobatto nodes. Correct it before factorization.
            mgawe::correctConstant(a0, firstRhs, firstSeries, affine, modes, portVectors);
        }
        linalg::FactorizedSolveSession session(ctx.solver, a0, config);
        int totalMoments = 0;
        for (const auto incident : incidents) {
            auto& column = columns[incident];
            auto series = incident == firstIncident ? std::move(firstSeries) : buildSeries(incident);
            const auto rhs = incident == firstIncident ? std::move(firstRhs)
                : options.chebyshev ? Builder::rhsCoefficient(series, portVectors, 0)
                : Builder::buildUnitPortRhs(modes, affine, frequency, incident);
            auto moments = options.residualMoments
                ? mgawe::residualBasis(affine, series, portVectors, a0, rhs, order,
                                       session, options.dropTolerance, column.diagnostics.orthogonalizationSec)
                : mgawe::generateLocalMoments(affine, series, portVectors, rhs, order,
                                               session, ctx.solver.name(), incident);
            // Local residual deflation removes directions, never requested solves.
            const auto solved = options.residualMoments ? order : static_cast<int>(moments.size());
            mgawe::mergeDirections(std::move(moments), column.basis, options.dropTolerance,
                                   column.diagnostics.orthogonalizationSec);
            totalMoments += solved;
            auto& diag = column.diagnostics;
            diag.expansionFrequenciesHz.push_back(frequency);
            diag.localOrders.push_back(solved);
            if (session.reusesFactorization()) {
                diag.factorizedRhsSolveCount += solved;
                diag.factorizedSolveCallCount += solved;
                diag.batchRhsMax = 1;
            }
            if (options.polynomialProjection && !options.chebyshev) column.polynomials.push_back(std::move(series));
        }
        aggregate.expansionFrequenciesHz.push_back(frequency);
        aggregate.localOrders.push_back(totalMoments);
    }

    const Series* polynomial(const MatrixColumn& column, double frequency) const {
        return mgawe::selectPolynomial(affine, column.polynomials, frequency, options.useLastPolynomial);
    }

    void chooseNext(std::size_t incident, MatrixColumn& column, const Model& model) const {
        auto& diag = column.diagnostics;
        const auto expansionBudget = static_cast<std::size_t>(options.expansionPointCount);
        const bool atBudget = diag.expansionFrequenciesHz.size() >= expansionBudget;
        column.next.reset();
        if (options.adaptiveTrueResidual) {
            diag.residualSamples.clear();
            double worstCandidate = -1.0;
            diag.maximumRelativeResidual = 0.0;
            for (std::size_t i = 0; i < frequencies.size(); ++i) {
                const double frequency = frequencies[i];
                const bool hasExcitation = column.expandable[i]
                    || fastsweep::hasLosslessExcitation(project, modes, affine, frequency, incident);
                const auto field = hasExcitation ? model.reconstructField(frequency) : Vector(affine.K.size());
                const auto sample = fastsweep::losslessResiduals(project, modes, affine,
                    frequency, field, polynomial(column, frequency), incident);
                diag.residualSamples.push_back(sample);
                if (sample.zeroRhs) continue;
                const double relative = sample.trueRelative.value_or(std::numeric_limits<double>::infinity());
                diag.maximumRelativeResidual = std::max(diag.maximumRelativeResidual, relative);
                const auto& used = diag.expansionFrequenciesHz;
                if (!atBudget && column.expandable[i] && relative > options.trueResidualTolerance
                    && relative > worstCandidate && std::find(used.begin(), used.end(), frequency) == used.end()) {
                    column.next = frequency;
                    worstCandidate = relative;
                }
            }
            fastsweep::assessTrueResidual(diag, frequencies, options.trueResidualTolerance);
            diag.stoppingReason = diag.trueResidualWithinTolerance == true ? "true_residual_tolerance"
                : atBudget ? "expansion_budget_exhausted" : "no_eligible_unmet_frequency";
        } else {
            std::vector<double> residuals;
            residuals.reserve(frequencies.size());
            for (double frequency : frequencies) {
                const auto* series = polynomial(column, frequency);
                const double residual = options.polynomialProjection && !series
                    ? std::numeric_limits<double>::infinity() : model.relativeResidual(frequency, series);
                residuals.push_back(std::isfinite(residual) ? residual : std::numeric_limits<double>::infinity());
            }
            const auto choice = mgawe::nextExpansion(frequencies, diag.expansionFrequenciesHz,
                                                      residuals, column.covered);
            diag.maximumRelativeResidual = choice.maxResidual;
            const bool converged = choice.maxResidual < mgawe::residualTolerance;
            if (!atBudget && !converged && choice.frequency > 0.0) column.next = choice.frequency;
            diag.stoppingReason = converged ? "residual_tolerance" : "expansion_budget_or_no_unused_point";
        }
    }

    void finish(std::size_t incident, MatrixColumn& column, const Model& model,
                SweepResult& out, double& diagnosticsSec, fastsweep::FastSweepDiagnostics& aggregate) const {
        const auto portCount = project.ports.size();
        auto& diag = column.diagnostics;
        diag.algorithm = aggregate.algorithm;
        diag.model = aggregate.model;
        diag.requestedOrder = options.localOrder;
        diag.romDimension = model.dimension();
        out.orthogonalizationSec += diag.orthogonalizationSec;
        diag.retainedColumns = model.dimension();
        diag.deflatedColumns = std::accumulate(diag.localOrders.begin(), diag.localOrders.end(), 0)
                             - diag.retainedColumns;
        const bool reportResidual = options.reportedTrueResidualTolerance.has_value();
        if (reportResidual) {
            const auto start = Clock::now();
            diag.residualSamples.reserve(frequencies.size());
            diagnosticsSec += elapsed(start);
        }
        const auto onlineStarted = Clock::now();
        double fieldOutputSec = 0.0;
        double residualSec = 0.0;
        for (auto& point : out.matrixPoints) {
            const auto* series = options.adaptiveTrueResidual ? nullptr : polynomial(column, point.frequencyHz);
            // The band uses (f - center) / halfBandwidth, not Taylor coordinates.
            std::optional<Series> translated;
            if (options.chebyshev && series) {
                translated = mgawe::localPolynomial(*series, point.frequencyHz, 1);
                series = &*translated;
            }
            const bool emitField = ctx.onMatrixFieldSolved && ctx.wantsMatrixField
                && ctx.wantsMatrixField(incident, point.frequencyHz);
            Vector field;
            Vector values;
            try {
                if (options.polynomialProjection && !options.adaptiveTrueResidual && !series) {
                    throw std::runtime_error("no polynomial expansion on the port cutoff branch at "
                                             + std::to_string(point.frequencyHz) + " Hz");
                }
                // A selected field already belongs to the online phase. Only a diagnostics-only lift
                // is excluded, and no full-space field survives this frequency.
                values = model.evaluateMatrixColumn(point.frequencyHz, series,
                    (emitField || reportResidual) ? &field : nullptr,
                    (reportResidual && !emitField) ? &residualSec : nullptr);
                if (values.size() != portCount) {
                    throw std::runtime_error("reduced model returned an incomplete incident column");
                }
                if (emitField) {
                    const auto beforeWrite = Clock::now();
                    ctx.onMatrixFieldSolved(incident, point.frequencyHz, field);
                    fieldOutputSec += elapsed(beforeWrite);
                }
            } catch (const std::exception& error) {
                throw std::runtime_error("MGAWE incident channel " + std::to_string(incident + 1) + ": " + error.what());
            }
            diag.reducedSolveSucceeded = diag.reducedSolveSucceeded && model.lastSolveSucceeded();
            diag.observeColumnPower(values, portCount);
            std::copy(values.begin(), values.end(), point.values.begin() + incident * portCount);
            if (reportResidual) {
                const auto start = Clock::now();
                diag.residualSamples.push_back(fastsweep::losslessResiduals(project, modes, affine,
                    point.frequencyHz, field, options.chebyshev ? nullptr : series, incident));
                residualSec += elapsed(start);
            }
        }
        // The offline timer spans finish. Exclude callbacks and diagnostics from both phases.
        out.onlineSweepSec += elapsed(onlineStarted) - fieldOutputSec - residualSec;
        diagnosticsSec += fieldOutputSec + residualSec;

        const auto diagnosticsStarted = Clock::now();
        if (const auto tolerance = options.reportedTrueResidualTolerance) {
            fastsweep::assessTrueResidual(diag, frequencies, *tolerance);
            if (diag.trueResidualWithinTolerance == false) {
                ctx.log.warn("MGAWE true residual reporting tolerance was not met for incident channel "
                             + std::to_string(incident + 1) + ". Publishing the computed sweep.");
            }
        }
        if (ctx.hasOutput()) diag.basisOrthogonalityError = model.basisOrthogonalityError();
        aggregate.mergeColumn(diag);
        if (diag.trueResidualTolerance) {
            aggregate.trueResidualTolerance = diag.trueResidualTolerance;
            aggregate.trueResidualWithinTolerance = aggregate.trueResidualWithinTolerance.value_or(true)
                && diag.trueResidualWithinTolerance.value_or(diag.unmetFrequenciesHz.empty());
            aggregate.unmetFrequenciesHz.insert(aggregate.unmetFrequenciesHz.end(),
                diag.unmetFrequenciesHz.begin(), diag.unmetFrequenciesHz.end());
        }
        ctx.output()->diagnostics(diag, incident, &ctx.log);
        column = {};
        diagnosticsSec += elapsed(diagnosticsStarted);
    }
};

}  // namespace

SweepResult MgaweSweep::runMatrix(const std::vector<double>& frequencies,
                                 const std::vector<double>& initialExpansions,
                                 const SweepContext& ctx) {
    const auto offlineStarted = Clock::now();
    resetModel();
    const auto affine = assembler_.buildAffineSystem();
    const auto portCount = project_.ports.size();
    if (portCount == 0 || affine.portCoupling.empty()) {
        throw std::runtime_error("MGAWE matrix: a nonempty set of port couplings is required");
    }
    if (!affine.lossless) {
        throw std::runtime_error("MGAWE matrix: lossy materials (conductivity or loss tangent) are not supported. Use --sweep direct.");
    }
    const fastsweep::SparsePortVectors portVectors(affine, affine.K.size());
    const MatrixReduction reduction{project_, assembler_, portModeSolver_, options_, affine,
                                    portVectors, ctx, frequencies};
    const auto projection = (options_.hermitianProjection || options_.useLastPolynomial)
        ? Projection::Hermitian : Projection::Transpose;
    std::vector<MatrixColumn> columns(portCount);
    if (options_.chebyshev) {
        assembler_.validateWavePortFrequencyDerivative();
        for (std::size_t incident = 0; incident < portCount; ++incident) {
            columns[incident].polynomials.push_back(mgawe::interpolateBand(
                project_, portModeSolver_, affine, frequencies, initialExpansions, options_, incident));
        }
    }
    SweepResult out;
    out.matrixPoints.reserve(frequencies.size());
    for (double frequency : frequencies) {
        out.matrixPoints.push_back({frequency, Vector(portCount * portCount)});
    }
    out.lastFrequencyHz = frequencies.back();
    const std::string modelName = options_.chebyshev ? "chebyshev_lobatto_residual_hermitian"
        : options_.adaptiveTrueResidual ? "exact_port_frequency_law_taylor_basis"
        : options_.useLastPolynomial ? "wavenumber_taylor_last_expansion_2001"
        : options_.polynomialProjection ? "wavenumber_taylor_polynomial" : "exact_port_frequency_law";
    fastsweep::FastSweepDiagnostics aggregate;
    aggregate.algorithm = name();
    aggregate.model = modelName;
    aggregate.requestedOrder = options_.localOrder;
    aggregate.stoppingReason = options_.adaptive ? "per_incident_adaptive" : "fixed_expansion_points";
    double diagnosticsSec = 0.0;

    auto buildModel = [&](std::size_t incident, std::vector<Vector>&& basis) {
        if (basis.empty()) {
            throw std::runtime_error("MGAWE matrix: global basis collapsed to zero dimension for incident channel "
                                     + std::to_string(incident + 1));
        }
        const auto start = Clock::now();
        fastsweep::GalerkinReducedModel model;
        model.buildSparse(project_, affine, portModeSolver_, std::move(basis), portVectors, projection, incident);
        out.romProjectionSec += elapsed(start);
        return model;
    };

    if (!options_.adaptive) {
        std::vector<std::size_t> incidents(portCount);
        std::iota(incidents.begin(), incidents.end(), std::size_t{0});
        for (std::size_t point = 0; point < initialExpansions.size(); ++point) {
            const int order = options_.expansions.empty() ? options_.localOrder : options_.expansions[point].second;
            reduction.expand(initialExpansions[point], order, incidents, columns, aggregate);
        }
        for (const auto incident : incidents) {
            columns[incident].diagnostics.stoppingReason = "fixed_expansion_points";
            auto model = buildModel(incident, std::move(columns[incident].basis));
            reduction.finish(incident, columns[incident], model, out, diagnosticsSec, aggregate);
        }
    } else {
        for (std::size_t incident = 0; incident < portCount; ++incident) {
            auto& column = columns[incident];
            const double center = initialExpansions.front();
            column.next = center;
            column.covered.resize(frequencies.size());
            if (options_.adaptiveTrueResidual) {
                column.next.reset();
                column.expandable.reserve(frequencies.size());
                for (double frequency : frequencies) {
                    const bool eligible = fastsweep::hasLosslessExcitation(project_, portModeSolver_, affine,
                        frequency, incident) && !fastsweep::nearPortCutoff(affine, frequency);
                    column.expandable.push_back(eligible);
                    if (eligible && (!column.next || std::abs(frequency - center) < std::abs(*column.next - center))) {
                        column.next = frequency;
                    }
                }
                if (!column.next) {
                    throw std::runtime_error("MGAWE matrix engineering mode: no eligible expansion for incident channel "
                                             + std::to_string(incident + 1));
                }
            }
        }
        for (;;) {
            std::map<double, std::vector<std::size_t>> groups;
            for (std::size_t incident = 0; incident < portCount; ++incident) {
                if (columns[incident].next) groups[*columns[incident].next].push_back(incident);
            }
            if (groups.empty()) break;
            for (const auto& [frequency, incidents] : groups) {
                reduction.expand(frequency, options_.localOrder, incidents, columns, aggregate);
            }
            for (const auto& group : groups) {
                for (const auto incident : group.second) {
                    auto& column = columns[incident];
                    auto model = buildModel(incident, std::move(column.basis));
                    reduction.chooseNext(incident, column, model);
                    if (column.next) {
                        // The next expansion appends to this column's original basis storage.
                        column.basis = std::move(model).releaseBasis();
                    } else {
                        reduction.finish(incident, column, model, out, diagnosticsSec, aggregate);
                    }
                }
            }
        }
    }

    out.offlineBuildSec = std::max(0.0, elapsed(offlineStarted) - out.onlineSweepSec - diagnosticsSec);
    aggregate.orthogonalizationSec = out.orthogonalizationSec;
    if (const auto* solver = dynamic_cast<const linalg::IFactorizedSparseSolver*>(&ctx.solver)) {
        const auto stats = solver->factorizationStatistics();
        aggregate.factorizedRhsSolveCount = stats.factorizedRhsSolveCount;
        aggregate.factorizedSolveCallCount = stats.factorizedSolveCallCount;
        aggregate.batchRhsMax = stats.batchRhsMax;
    }
    if (ctx.hasOutput()) {
        auto& unmet = aggregate.unmetFrequenciesHz;
        std::sort(unmet.begin(), unmet.end());
        unmet.erase(std::unique(unmet.begin(), unmet.end()), unmet.end());
        ctx.output()->diagnostics(aggregate, {}, &ctx.log);
    }
    return out;
}

}  // namespace fem::sweep
