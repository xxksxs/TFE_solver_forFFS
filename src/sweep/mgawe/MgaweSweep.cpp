#include "bpfem/sweep/mgawe/MgaweSweep.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/post/SweepOutput.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <chrono>
#include <complex>
#include <cmath>
#include <limits>
#include <cstddef>
#include <iomanip>
#include <map>
#include <numeric>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem::sweep {

namespace {
constexpr double residualTolerance = 1.0e-2;
using Vector = std::vector<std::complex<double>>;
using Builder = fastsweep::PolynomialPortMomentBuilder;
using PortTaylorSeries = Builder::PortTaylorSeries;
using Projection = fastsweep::GalerkinReducedModel::Projection;
using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

bool appendMoment(Vector&& moment, std::vector<Vector>& basis, double dropTolerance) {
    const double pre = fastsweep::norm2(moment);
    if (!std::isfinite(pre)) {
        throw std::runtime_error("MGAWE: a local moment has a non-finite norm");
    }
    if (pre == 0.0) return false;
    // Use the fraction outside the current space, independent of Taylor scale.
    for (auto& value : moment) value /= pre;
    const double post = fastsweep::modifiedGramSchmidt(moment, basis);
    if (post <= dropTolerance) return false;
    for (auto& value : moment) value /= post;
    basis.push_back(std::move(moment));
    return true;
}

const PortTaylorSeries* selectPolynomial(const FEMAssembler::AffineSystem& affine,
                                         const std::vector<PortTaylorSeries>& polynomials,
                                         double frequencyHz, bool useLastPolynomial) {
    const double k = 2.0 * pi * frequencyHz / c0;
    const double lambda = k * k;
    const PortTaylorSeries* nearest = nullptr;
    for (const auto& candidate : polynomials) {
        if (useLastPolynomial && &candidate != &polynomials.back()) continue;
        const bool sameBranch = std::all_of(affine.portCutoffSquared.begin(),
            affine.portCutoffSquared.end(), [&](double cutoff) {
                return (lambda > cutoff) == (candidate.lambda0 > cutoff);
            });
        if (sameBranch && (!nearest || std::abs(frequencyHz - candidate.expansionHz)
                                       < std::abs(frequencyHz - nearest->expansionHz))) {
            nearest = &candidate;
        }
    }
    return nearest;
}

template <typename OnMoment>
int generateLocalMoments(const FEMAssembler::AffineSystem& affine,
                         const PortTaylorSeries& series, const std::vector<Vector>& portVectors,
                         const Vector& rhs0, int requestedOrder, linalg::FactorizedSolveSession& session,
                         const char* solverName, OnMoment&& onMoment,
                         std::optional<std::size_t> incidentPort = std::nullopt) {
    using Recurrence = fastsweep::PolynomialMomentRecurrence;
    std::vector<Recurrence::LinearOperator> operators;
    for (int r = 1; r < requestedOrder; ++r) {
        operators.emplace_back([&, r](const Vector& x) {
            return Builder::applyMatrixCoefficient(affine, series, portVectors,
                static_cast<std::size_t>(r), x);
        });
    }
    int solvedMoments = 0;
    Recurrence::generatePolynomialMoments(static_cast<std::size_t>(requestedOrder),
        [&](std::size_t r) {
            return r == 0 ? rhs0 : Builder::rhsCoefficient(series, portVectors, rhs0.size(), r);
        },
        operators, [&](const Vector& rhs) {
            auto result = session.solve(rhs);
            if (result.status != SolveStatus::Converged) {
                auto context = std::string(solverName) + " at expansion "
                    + std::to_string(series.expansionHz) + " Hz, moment " + std::to_string(solvedMoments);
                if (incidentPort) context += ", incident channel " + std::to_string(*incidentPort + 1);
                linalg::requireConverged(result, context.c_str());
            }
            ++solvedMoments;
            onMoment(result.field);
            return std::move(result.field);
        });
    return solvedMoments;
}

struct ExpansionChoice {
    double frequency = 0.0;
    double maxResidual = 0.0;
};

// Slone et al. (2002), equations (19) and (25)-(27), on the requested grid.
ExpansionChoice nextExpansion(const std::vector<double>& frequencies,
                              const std::vector<double>& expansions,
                              const std::vector<double>& residuals,
                              std::vector<bool>& converged) {
    const int count = static_cast<int>(frequencies.size());
    const double maxResidual = *std::max_element(residuals.begin(), residuals.end());
    if (maxResidual < residualTolerance) return {0.0, maxResidual};

    // Recheck points already covered because the final global ROM is used at every frequency.
    // The paper permits retaining outputs computed with an earlier basis at accepted points.
    for (int i = 0; i < count; ++i) {
        converged[i] = converged[i] && residuals[i] < residualTolerance;
    }
    const auto latest = std::find(frequencies.begin(), frequencies.end(), expansions.back());
    const int center = static_cast<int>(latest - frequencies.begin());
    for (int i = center; i < count && residuals[i] < residualTolerance; ++i) converged[i] = true;
    for (int i = center - 1; i >= 0 && residuals[i] < residualTolerance; --i) converged[i] = true;

    auto used = [&](int i) {
        return std::find(expansions.begin(), expansions.end(), frequencies[i]) != expansions.end();
    };
    int peak = -1;
    for (int i = 0; i < count; ++i) {
        if (!used(i) && !converged[i]
            && (peak < 0 || residuals[i] > residuals[peak])) peak = i;
    }
    if (peak < 0) return {0.0, maxResidual};
    int left = peak;
    int right = peak;
    while (left > 0 && !converged[left - 1] && !used(left - 1)) --left;
    while (right + 1 < count && !converged[right + 1] && !used(right + 1)) ++right;

    const bool touchesLeft = left == 0;
    const bool touchesRight = right == count - 1;
    // The subband endpoints in (19) are grid points, including the band extrema.
    const int leftBoundary = touchesLeft ? 0 : left - 1;
    const int rightBoundary = touchesRight ? count - 1 : right + 1;
    const double leftWeight = touchesLeft ? 0.75 : (touchesRight ? 0.25 : 0.5);
    const int next = std::clamp(static_cast<int>(std::ceil(
        leftWeight * leftBoundary + (1.0 - leftWeight) * rightBoundary)), left, right);
    return {frequencies[next], maxResidual};
}

struct MatrixColumn {
    fastsweep::FastSweepDiagnostics diagnostics;
    std::vector<Vector> basis;
    std::vector<PortTaylorSeries> polynomials;
    std::vector<bool> covered;
    std::vector<bool> expandable;
    std::optional<double> next;
};

}  // namespace

MgaweSweep::MgaweSweep(const ProjectDefinition& project,
                       const FEMAssembler& assembler,
                       const PortModeSolver& portModeSolver,
                       MgaweOptions options)
    : project_(project),
      assembler_(assembler),
      portModeSolver_(portModeSolver),
      options_(options) {
    if (const auto tolerance = options_.reportedTrueResidualTolerance) {
        if (!std::isfinite(*tolerance) || *tolerance <= 0.0) {
            throw std::invalid_argument("MGAWE true residual reporting tolerance must be finite and positive");
        }
        if (options_.adaptiveTrueResidual || !options_.polynomialProjection) {
            throw std::invalid_argument("MGAWE true residual reporting applies to the paper polynomial ROM");
        }
    }
    if (options_.adaptiveTrueResidual) {
        options_.adaptive = true;
        options_.polynomialProjection = true;
        if (!std::isfinite(options_.trueResidualTolerance) || options_.trueResidualTolerance <= 0.0) {
            throw std::invalid_argument("MGAWE true residual tolerance must be finite and positive");
        }
    }
    if (options_.adaptive && !options_.expansions.empty()) {
        throw std::invalid_argument("MGAWE: explicit expansions are only supported in fixed-point modes");
    }
    if (options_.adaptive && options_.useLastPolynomial) {
        throw std::invalid_argument("MGAWE: --mgawe-2001 and --mgawe-adaptive are mutually exclusive");
    }
    options_.expansionPointCount = std::max(1, options_.expansionPointCount);
    options_.localOrder = std::max(1, options_.localOrder);
    if (!std::isfinite(options_.dropTolerance) || options_.dropTolerance <= 0.0) {
        options_.dropTolerance = 1.0e-10;
    }
}

SweepResult MgaweSweep::run(const std::vector<double>& frequencies, const SweepContext& ctx) {
    if (frequencies.empty()) {
        if (const auto tolerance = options_.reportedTrueResidualTolerance) {
            fastsweep::FastSweepDiagnostics diagnostics;
            diagnostics.algorithm = name();
            fastsweep::assessTrueResidual(diagnostics, frequencies, *tolerance);
            if (!ctx.outputDirectory.empty()) {
                post::SweepOutput(ctx.outputDirectory).legacyDiagnostics(diagnostics, ctx.log);
            }
        }
        return {};
    }

    const double left = frequencies.front();
    const double right = frequencies.back();
    const int pointCount = std::max(1, options_.expansionPointCount);
    std::vector<double> expansionFrequencies;
    expansionFrequencies.reserve(static_cast<std::size_t>(pointCount));
    if (pointCount == 1 || left == right) {
        expansionFrequencies.push_back(0.5 * (left + right));
    } else {
        for (int i = 0; i < pointCount; ++i) {
            const double t = static_cast<double>(i) / static_cast<double>(pointCount - 1);
            expansionFrequencies.push_back(left + t * (right - left));
        }
    }

    if (!options_.expansions.empty()) {
        expansionFrequencies.clear();
        for (const auto& [frequency, order] : options_.expansions) {
            if (!std::isfinite(frequency) || frequency <= 0.0 || order < 1
                || std::find(expansionFrequencies.begin(), expansionFrequencies.end(), frequency)
                    != expansionFrequencies.end()) {
                throw std::invalid_argument("MGAWE explicit expansion points must be positive and distinct");
            }
            expansionFrequencies.push_back(frequency);
        }
    }

    std::ostringstream points;
    points << std::fixed << std::setprecision(6);
    for (std::size_t i = 0; i < expansionFrequencies.size(); ++i) {
        if (i != 0) {
            points << ", ";
        }
        points << (expansionFrequencies[i] / 1.0e9);
    }
    if (!options_.adaptive) ctx.log.info("MGAWE expansion frequencies: [" + points.str() + "] GHz");
    ctx.log.info("MGAWE local AWE moment count per point: " + std::to_string(options_.localOrder));
    std::ostringstream dropTol;
    dropTol << std::scientific << std::setprecision(3) << options_.dropTolerance;
    ctx.log.info("MGAWE global MGS drop tolerance: " + dropTol.str());

    linalg::SolverConfig solverCfg;
    solverCfg.maxIterations = ctx.linearMaxIterations;
    solverCfg.tolerance = ctx.linearTolerance;
    const auto offlineStarted = std::chrono::steady_clock::now();
    if (options_.adaptive) {
        // Equation (18) uses ceil((1 + N) / 2) with one-based indices.
        expansionFrequencies = {frequencies[frequencies.size() / 2]};
    }
    if (ctx.fullSMatrix) return runMatrix(frequencies, expansionFrequencies, ctx);
    const int dim = build(expansionFrequencies, frequencies, ctx.solver, solverCfg);
    if (options_.adaptive) {
        std::ostringstream summary;
        summary << "MGAWE adaptive stop: "
                << (options_.adaptiveTrueResidual ? engineeringStopReason_
                    : (adaptiveConverged_ ? "residual tolerance" : "configured expansion-point limit"))
                << ", max relative residual " << maxRelativeResidual_ << ", expansions:";
        for (std::size_t i = 0; i < expansionFrequencies.size(); ++i) {
            summary << ' ' << expansionFrequencies[i] / 1.0e9 << "GHz/q=" << localOrders_[i];
        }
        ctx.log.info(summary.str());
    }
    const double offlineBuildSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - offlineStarted).count();
    ctx.log.info("MGAWE ROM dimension: " + std::to_string(dim));
    ctx.log.info("MGAWE retained candidate columns: " + std::to_string(retainedColumns_));
    ctx.log.info("MGAWE deflated candidate columns: " + std::to_string(deflatedColumns_));

    SweepResult out;
    out.offlineBuildSec = offlineBuildSec;
    out.orthogonalizationSec = orthogonalizationSec_;
    out.romProjectionSec = romProjectionSec_;
    out.points.reserve(frequencies.size());
    const auto onlineStarted = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < frequencies.size(); ++i) {
        const double f = frequencies[i];
        if (i == 0 || (i + 1) % 50 == 0 || i + 1 == frequencies.size()) {
            ctx.log.info("MGAWE evaluating point " + std::to_string(i + 1) + "/"
                         + std::to_string(frequencies.size())
                         + " @ " + std::to_string(f / 1.0e9) + " GHz");
        }
        out.points.push_back(evaluate(f));
        out.lastFrequencyHz = f;
    }
    out.onlineSweepSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - onlineStarted).count();
    if (!frequencies.empty()) {
        out.lastEdgeDofs = reconstructField(frequencies.back());
    }
    if (!ctx.outputDirectory.empty() || options_.reportedTrueResidualTolerance) {
        fastsweep::FastSweepDiagnostics diag;
        diag.algorithm = name();
        diag.model = options_.polynomialProjection ? "wavenumber_taylor_polynomial" : "exact_port_frequency_law";
        if (options_.useLastPolynomial) diag.model = "wavenumber_taylor_last_expansion_2001";
        diag.localOrders = localOrders_;
        diag.stoppingReason = options_.adaptive
            ? (adaptiveConverged_ ? "residual_tolerance" : "expansion_budget_or_no_unused_point")
            : "fixed_expansion_points";
        if (options_.adaptive) diag.maximumRelativeResidual = maxRelativeResidual_;
        if (options_.adaptiveTrueResidual) {
            diag.model = "exact_port_frequency_law_taylor_basis";
            diag.stoppingReason = engineeringStopReason_;
            diag.trueResidualTolerance = options_.trueResidualTolerance;
            diag.residualSamples = std::move(residualSamples_);
            diag.unmetFrequenciesHz = std::move(unmetFrequenciesHz_);
            if (const auto* factorized = dynamic_cast<const linalg::IFactorizedSparseSolver*>(&ctx.solver)) {
                const auto stats = factorized->factorizationStatistics();
                diag.factorizedRhsSolveCount = stats.factorizedRhsSolveCount;
                diag.factorizedSolveCallCount = stats.factorizedSolveCallCount;
                diag.batchRhsMax = stats.batchRhsMax;
            }
        }
        if (const auto tolerance = options_.reportedTrueResidualTolerance) {
            diag.residualSamples.reserve(frequencies.size());
            for (double frequency : frequencies) {
                diag.residualSamples.push_back(fastsweep::losslessResiduals(project_, portModeSolver_,
                    affine_, frequency, reconstructField(frequency), polynomialAt(frequency)));
            }
            fastsweep::assessTrueResidual(diag, frequencies, *tolerance);
            if (diag.trueResidualWithinTolerance == false) {
                ctx.log.warn("MGAWE true residual reporting tolerance was not met. Publishing the computed sweep.");
            }
        }
        diag.expansionFrequenciesHz = expansionFrequencies;
        diag.requestedOrder = options_.localOrder;
        diag.romDimension = romDim_;
        diag.orthogonalizationSec = out.orthogonalizationSec;
        diag.retainedColumns = retainedColumns_;
        diag.deflatedColumns = deflatedColumns_;
        diag.basisOrthogonalityError = model_.basisOrthogonalityError();
        diag.reducedSolveSucceeded = model_.lastSolveSucceeded();
        diag.maxPassivityError = fastsweep::maxPassivityError(out.points);
        if (!ctx.outputDirectory.empty()) {
            post::SweepOutput(ctx.outputDirectory).legacyDiagnostics(diag, ctx.log);
        }
    }
    (void)ctx.onFieldSolved;
    return out;
}

SweepResult MgaweSweep::runMatrix(const std::vector<double>& frequencies,
                                 const std::vector<double>& initialExpansions,
                                 const SweepContext& ctx) {
    const auto offlineStarted = Clock::now();
    ready_ = false;
    romDim_ = 0;
    retainedColumns_ = 0;
    deflatedColumns_ = 0;
    orthogonalizationSec_ = 0.0;
    romProjectionSec_ = 0.0;
    model_ = {};
    affine_ = FEMAssembler::AffineSystem();
    const auto affine = assembler_.buildAffineSystem();
    const auto portCount = project_.ports.size();
    if (portCount == 0 || affine.portCoupling.empty()) {
        throw std::runtime_error("MGAWE matrix: a nonempty set of port couplings is required");
    }
    if (!affine.lossless) {
        throw std::runtime_error("MGAWE matrix: lossy materials (conductivity or loss tangent) are not supported. Use --sweep direct.");
    }
    const auto portVectors = Builder::buildPortVectors(affine, affine.K.size());
    const auto variable = options_.polynomialProjection ? Builder::Variable::WavenumberShift
                                                        : Builder::Variable::LambdaShift;
    const auto projection = options_.useLastPolynomial ? Projection::Hermitian : Projection::Transpose;
    const linalg::SolverConfig config{ctx.linearMaxIterations, ctx.linearTolerance};
    std::vector<MatrixColumn> columns(portCount);
    SweepResult out;
    out.matrixPoints.reserve(frequencies.size());
    for (double frequency : frequencies) {
        out.matrixPoints.push_back({frequency, Vector(portCount * portCount)});
    }
    out.lastFrequencyHz = frequencies.back();
    const std::string modelName = options_.adaptiveTrueResidual ? "exact_port_frequency_law_taylor_basis"
        : options_.useLastPolynomial ? "wavenumber_taylor_last_expansion_2001"
        : options_.polynomialProjection ? "wavenumber_taylor_polynomial" : "exact_port_frequency_law";
    fastsweep::FastSweepDiagnostics aggregate;
    aggregate.algorithm = name();
    aggregate.model = modelName;
    aggregate.requestedOrder = options_.localOrder;
    aggregate.stoppingReason = options_.adaptive ? "per_incident_adaptive" : "fixed_expansion_points";
    double diagnosticsSec = 0.0;

    auto buildExpansion = [&](double frequency, int order, const std::vector<std::size_t>& incidents) {
        const int coefficientCount = options_.polynomialProjection ? std::max(3, order) : order;
        auto buildSeries = [&](std::size_t incident) {
            return Builder::buildTaylorSeries(project_, portModeSolver_, affine, frequency,
                                               coefficientCount, variable, incident);
        };
        const auto firstIncident = incidents.front();
        auto firstSeries = buildSeries(firstIncident);
        Vector firstRhs;
        const auto a0 = assembler_.assemble(frequency, firstRhs, firstIncident);
        linalg::FactorizedSolveSession session(ctx.solver, a0, config);
        int totalMoments = 0;
        for (const auto incident : incidents) {
            auto& column = columns[incident];
            auto series = incident == firstIncident ? std::move(firstSeries) : buildSeries(incident);
            const auto rhs = incident == firstIncident ? std::move(firstRhs)
                : Builder::buildUnitPortRhs(portModeSolver_, affine, frequency, incident);
            const int solved = generateLocalMoments(affine, series, portVectors, rhs, order, session,
                ctx.solver.name(), [&](const Vector& moment) {
                    const auto start = Clock::now();
                    appendMoment(Vector(moment), column.basis, options_.dropTolerance);
                    column.diagnostics.orthogonalizationSec += elapsed(start);
                }, incident);
            totalMoments += solved;
            auto& diag = column.diagnostics;
            diag.expansionFrequenciesHz.push_back(frequency);
            diag.localOrders.push_back(solved);
            if (session.reusesFactorization()) {
                diag.factorizedRhsSolveCount += solved;
                diag.factorizedSolveCallCount += solved;
                diag.batchRhsMax = 1;
            }
            if (options_.polynomialProjection) column.polynomials.push_back(std::move(series));
        }
        aggregate.expansionFrequenciesHz.push_back(frequency);
        aggregate.localOrders.push_back(totalMoments);
    };

    auto buildModel = [&](std::size_t incident, std::vector<Vector>&& basis) {
        if (basis.empty()) {
            throw std::runtime_error("MGAWE matrix: global basis collapsed to zero dimension for incident channel "
                                     + std::to_string(incident + 1));
        }
        const auto start = Clock::now();
        fastsweep::GalerkinReducedModel model;
        model.build(project_, affine, portModeSolver_, std::move(basis), portVectors, projection, incident);
        out.romProjectionSec += elapsed(start);
        return model;
    };

    auto polynomial = [&](const MatrixColumn& column, double frequency) {
        return selectPolynomial(affine, column.polynomials, frequency, options_.useLastPolynomial);
    };

    auto finishColumn = [&](std::size_t incident, const fastsweep::GalerkinReducedModel& model) {
        auto& column = columns[incident];
        auto& diag = column.diagnostics;
        diag.algorithm = name();
        diag.model = modelName;
        diag.requestedOrder = options_.localOrder;
        diag.romDimension = model.dimension();
        out.orthogonalizationSec += diag.orthogonalizationSec;
        diag.retainedColumns = model.dimension();
        diag.deflatedColumns = std::accumulate(diag.localOrders.begin(), diag.localOrders.end(), 0)
                             - diag.retainedColumns;
        const bool reportResidual = options_.reportedTrueResidualTolerance.has_value();
        if (reportResidual) {
            const auto start = Clock::now();
            diag.residualSamples.reserve(frequencies.size());
            diagnosticsSec += elapsed(start);
        }
        const auto onlineStarted = Clock::now();
        double fieldOutputSec = 0.0;
        double residualSec = 0.0;
        for (auto& point : out.matrixPoints) {
            const auto* series = options_.adaptiveTrueResidual ? nullptr : polynomial(column, point.frequencyHz);
            const bool emitField = ctx.onMatrixFieldSolved && ctx.wantsMatrixField
                && ctx.wantsMatrixField(incident, point.frequencyHz);
            Vector field;
            Vector values;
            try {
                if (options_.polynomialProjection && !options_.adaptiveTrueResidual && !series) {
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
                diag.residualSamples.push_back(fastsweep::losslessResiduals(project_, portModeSolver_, affine,
                    point.frequencyHz, field, series, incident));
                residualSec += elapsed(start);
            }
        }
        // The offline timer spans finishColumn. Exclude callbacks and diagnostics from both phases.
        out.onlineSweepSec += elapsed(onlineStarted) - fieldOutputSec - residualSec;
        diagnosticsSec += fieldOutputSec + residualSec;

        const auto diagnosticsStarted = Clock::now();
        if (const auto tolerance = options_.reportedTrueResidualTolerance) {
            fastsweep::assessTrueResidual(diag, frequencies, *tolerance);
            if (diag.trueResidualWithinTolerance == false) {
                ctx.log.warn("MGAWE true residual reporting tolerance was not met for incident channel "
                             + std::to_string(incident + 1) + ". Publishing the computed sweep.");
            }
        }
        if (!ctx.outputDirectory.empty()) diag.basisOrthogonalityError = model.basisOrthogonalityError();
        aggregate.mergeColumn(diag);
        if (diag.trueResidualTolerance) {
            aggregate.trueResidualTolerance = diag.trueResidualTolerance;
            aggregate.trueResidualWithinTolerance = aggregate.trueResidualWithinTolerance.value_or(true)
                && diag.trueResidualWithinTolerance.value_or(diag.unmetFrequenciesHz.empty());
            aggregate.unmetFrequenciesHz.insert(aggregate.unmetFrequenciesHz.end(),
                diag.unmetFrequenciesHz.begin(), diag.unmetFrequenciesHz.end());
        }
        post::SweepOutput(ctx.outputDirectory).diagnostics(diag, incident, &ctx.log);
        column = {};
        diagnosticsSec += elapsed(diagnosticsStarted);
    };

    if (!options_.adaptive) {
        std::vector<std::size_t> incidents(portCount);
        std::iota(incidents.begin(), incidents.end(), std::size_t{0});
        for (std::size_t point = 0; point < initialExpansions.size(); ++point) {
            const int order = options_.expansions.empty() ? options_.localOrder : options_.expansions[point].second;
            buildExpansion(initialExpansions[point], order, incidents);
        }
        for (const auto incident : incidents) {
            columns[incident].diagnostics.stoppingReason = "fixed_expansion_points";
            finishColumn(incident, buildModel(incident, std::move(columns[incident].basis)));
        }
    } else {
        const auto expansionBudget = static_cast<std::size_t>(options_.expansionPointCount);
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
                buildExpansion(frequency, options_.localOrder, incidents);
            }
            for (const auto& group : groups) {
                for (const auto incident : group.second) {
                    auto& column = columns[incident];
                    auto& diag = column.diagnostics;
                    const bool atBudget = diag.expansionFrequenciesHz.size() >= expansionBudget;
                    auto model = buildModel(incident, std::move(column.basis));
                    column.next.reset();
                    if (options_.adaptiveTrueResidual) {
                        diag.residualSamples.clear();
                        double worstCandidate = -1.0;
                        diag.maximumRelativeResidual = 0.0;
                        for (std::size_t i = 0; i < frequencies.size(); ++i) {
                            const double frequency = frequencies[i];
                            const bool hasExcitation = column.expandable[i]
                                || fastsweep::hasLosslessExcitation(project_, portModeSolver_, affine, frequency, incident);
                            const auto field = hasExcitation ? model.reconstructField(frequency) : Vector(affine.K.size());
                            const auto sample = fastsweep::losslessResiduals(project_, portModeSolver_, affine,
                                frequency, field, polynomial(column, frequency), incident);
                            diag.residualSamples.push_back(sample);
                            if (sample.zeroRhs) continue;
                            const double relative = sample.trueRelative.value_or(std::numeric_limits<double>::infinity());
                            diag.maximumRelativeResidual = std::max(diag.maximumRelativeResidual, relative);
                            const auto& used = diag.expansionFrequenciesHz;
                            if (!atBudget && column.expandable[i] && relative > options_.trueResidualTolerance
                                && relative > worstCandidate && std::find(used.begin(), used.end(), frequency) == used.end()) {
                                column.next = frequency;
                                worstCandidate = relative;
                            }
                        }
                        fastsweep::assessTrueResidual(diag, frequencies, options_.trueResidualTolerance);
                        diag.stoppingReason = diag.trueResidualWithinTolerance == true ? "true_residual_tolerance"
                            : atBudget ? "expansion_budget_exhausted" : "no_eligible_unmet_frequency";
                    } else {
                        std::vector<double> residuals;
                        residuals.reserve(frequencies.size());
                        for (double frequency : frequencies) {
                            const auto* series = polynomial(column, frequency);
                            const double residual = options_.polynomialProjection && !series
                                ? std::numeric_limits<double>::infinity() : model.relativeResidual(frequency, series);
                            residuals.push_back(std::isfinite(residual) ? residual : std::numeric_limits<double>::infinity());
                        }
                        const auto choice = nextExpansion(frequencies, diag.expansionFrequenciesHz,
                                                          residuals, column.covered);
                        diag.maximumRelativeResidual = choice.maxResidual;
                        const bool converged = choice.maxResidual < residualTolerance;
                        if (!atBudget && !converged && choice.frequency > 0.0) column.next = choice.frequency;
                        diag.stoppingReason = converged ? "residual_tolerance" : "expansion_budget_or_no_unused_point";
                    }
                    if (column.next) {
                        // The next expansion appends to this column's original basis storage.
                        column.basis = std::move(model).releaseBasis();
                    } else {
                        finishColumn(incident, model);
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
    if (!ctx.outputDirectory.empty()) {
        auto& unmet = aggregate.unmetFrequenciesHz;
        std::sort(unmet.begin(), unmet.end());
        unmet.erase(std::unique(unmet.begin(), unmet.end()), unmet.end());
        post::SweepOutput(ctx.outputDirectory).diagnostics(aggregate, {}, &ctx.log);
    }
    return out;
}

int MgaweSweep::buildOffline(const std::vector<double>& expansionFrequencies,
                             linalg::ISparseSolver& solver,
                             const linalg::SolverConfig& solverConfig) {
    auto points = expansionFrequencies;
    return build(points, {}, solver, solverConfig);
}

int MgaweSweep::build(std::vector<double>& expansionFrequencies,
                      const std::vector<double>& sweepFrequencies,
                      linalg::ISparseSolver& solver, const linalg::SolverConfig& solverConfig) {
    ready_ = false;
    polynomials_.clear();
    localOrders_.clear();
    adaptiveConverged_ = false;
    maxRelativeResidual_ = 0.0;
    engineeringStopReason_.clear();
    residualSamples_.clear();
    unmetFrequenciesHz_.clear();
    if (project_.ports.size() < 2) {
        throw std::runtime_error("MgaweSweep: at least two project ports are required");
    }
    if (expansionFrequencies.empty()) {
        throw std::runtime_error("MgaweSweep: at least one expansion point is required");
    }

    affine_ = assembler_.buildAffineSystem();
    if (affine_.portCoupling.empty()) {
        throw std::runtime_error("MgaweSweep: AffineSystem produced zero port entries");
    }
    if (!affine_.lossless) {
        throw std::runtime_error("MgaweSweep: lossy materials (conductivity or loss tangent) are not supported. Use --sweep direct.");
    }

    std::vector<bool> expandable(sweepFrequencies.size(), false);
    if (options_.adaptiveTrueResidual && !sweepFrequencies.empty()) {
        const double center = expansionFrequencies.front();
        std::optional<double> nearest;
        bool anyExcitation = false;
        for (std::size_t i = 0; i < sweepFrequencies.size(); ++i) {
            const double frequency = sweepFrequencies[i];
            const bool excited = fastsweep::hasLosslessExcitation(project_, portModeSolver_, affine_, frequency);
            anyExcitation = anyExcitation || excited;
            expandable[i] = excited && !fastsweep::nearPortCutoff(affine_, frequency);
            if (expandable[i] && (!nearest || std::abs(frequency - center) < std::abs(*nearest - center))) {
                nearest = frequency;
            }
        }
        if (!nearest) {
            if (!anyExcitation) {
                throw std::runtime_error("MGAWE engineering mode: zero excitation RHS at every requested frequency");
            }
            throw std::runtime_error(
                "MGAWE engineering mode: all frequencies with nonzero excitation are inside the port cutoff guard");
        }
        expansionFrequencies.front() = *nearest;
    }

    const auto portVectors =
        fastsweep::PolynomialPortMomentBuilder::buildPortVectors(affine_, affine_.K.size());

    basis_.clear();
    retainedColumns_ = 0;
    deflatedColumns_ = 0;
    orthogonalizationSec_ = 0.0;
    romProjectionSec_ = 0.0;
    const int candidateCount =
        static_cast<int>(expansionFrequencies.size()) * std::max(1, options_.localOrder);
    basis_.reserve(static_cast<std::size_t>(candidateCount));
    std::vector<bool> converged(sweepFrequencies.size(), false);

    for (std::size_t point = 0; point < expansionFrequencies.size(); ++point) {
        const double expansionHz = expansionFrequencies[point];
        const bool adaptive = options_.adaptive && !sweepFrequencies.empty();
        const auto variable = options_.polynomialProjection ? Builder::Variable::WavenumberShift
                                                            : Builder::Variable::LambdaShift;
        const int requestedOrder = !options_.expansions.empty()
            ? options_.expansions.at(point).second : options_.localOrder;
        // Keep at least three Taylor coefficients for the exact quadratic mass term online.
        auto series = Builder::buildTaylorSeries(project_, portModeSolver_, affine_, expansionHz,
            options_.polynomialProjection ? std::max(3, requestedOrder) : requestedOrder, variable);
        int solvedMoments;
        {
            Vector rhs0;
            const auto a0 = assembler_.assemble(expansionHz, rhs0);
            linalg::FactorizedSolveSession session(solver, a0, solverConfig);
            solvedMoments = generateLocalMoments(affine_, series, portVectors, rhs0, requestedOrder,
                session, solver.name(), [&](const Vector& moment) {
                    const auto start = Clock::now();
                    appendIfIndependent(Vector(moment));
                    orthogonalizationSec_ += elapsed(start);
                });
        }
        localOrders_.push_back(solvedMoments);
        if (options_.polynomialProjection) {
            polynomials_.push_back(std::move(series));
        }
        if (adaptive && !basis_.empty()) {
            const auto start = std::chrono::steady_clock::now();
            projectReducedModel(portVectors);
            romProjectionSec_ += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
            if (options_.adaptiveTrueResidual) {
                const auto next = assessTrueResiduals(sweepFrequencies, expansionFrequencies, expandable);
                if (next) expansionFrequencies.push_back(*next);
                continue;
            }
            std::vector<double> residuals;
            residuals.reserve(sweepFrequencies.size());
            for (double frequency : sweepFrequencies) {
                const auto* series = polynomialAt(frequency);
                const double residual = options_.polynomialProjection && !series
                    ? std::numeric_limits<double>::infinity() : model_.relativeResidual(frequency, series);
                residuals.push_back(std::isfinite(residual) ? residual : std::numeric_limits<double>::infinity());
            }
            const auto next = nextExpansion(sweepFrequencies, expansionFrequencies, residuals, converged);
            maxRelativeResidual_ = next.maxResidual;
            adaptiveConverged_ = maxRelativeResidual_ < residualTolerance;
            if (!adaptiveConverged_ && point + 1 < static_cast<std::size_t>(options_.expansionPointCount)
                && next.frequency > 0.0) {
                expansionFrequencies.push_back(next.frequency);
            }
        }
    }

    romDim_ = static_cast<int>(basis_.size());
    if (romDim_ == 0) {
        throw std::runtime_error("MgaweSweep: global basis collapsed to zero dimension");
    }

    const auto projectionStarted = std::chrono::steady_clock::now();
    if (!options_.adaptive || sweepFrequencies.empty()) projectReducedModel(portVectors);
    basis_.clear();
    romProjectionSec_ += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - projectionStarted).count();
    ready_ = true;
    return romDim_;
}

std::optional<double> MgaweSweep::assessTrueResiduals(const std::vector<double>& frequencies,
    const std::vector<double>& expansions, const std::vector<bool>& expandable) {
    residualSamples_.clear();
    unmetFrequenciesHz_.clear();
    maxRelativeResidual_ = 0.0;
    std::optional<double> next;
    double worstCandidate = -1.0;
    for (std::size_t index = 0; index < frequencies.size(); ++index) {
        const double frequency = frequencies[index];
        const bool hasExcitation = expandable[index]
            || fastsweep::hasLosslessExcitation(project_, portModeSolver_, affine_, frequency);
        const auto field = hasExcitation ? model_.reconstructField(frequency) : Vector(affine_.K.size());
        auto sample = fastsweep::losslessResiduals(project_, portModeSolver_, affine_,
            frequency, field, polynomialAt(frequency));
        if (!sample.zeroRhs) {
            const double relative = sample.trueRelative.value_or(std::numeric_limits<double>::infinity());
            maxRelativeResidual_ = std::max(maxRelativeResidual_, relative);
            if (relative > options_.trueResidualTolerance) {
                unmetFrequenciesHz_.push_back(frequency);
                const bool unused = std::find(expansions.begin(), expansions.end(), frequency) == expansions.end();
                if (expandable[index] && unused && relative > worstCandidate) {
                    next = frequency;
                    worstCandidate = relative;
                }
            }
        }
        residualSamples_.push_back(sample);
    }
    adaptiveConverged_ = unmetFrequenciesHz_.empty();
    if (adaptiveConverged_) {
        engineeringStopReason_ = "true_residual_tolerance";
        return std::nullopt;
    }
    if (expansions.size() >= static_cast<std::size_t>(options_.expansionPointCount)) {
        engineeringStopReason_ = "expansion_budget_exhausted";
        return std::nullopt;
    }
    if (!next) engineeringStopReason_ = "no_eligible_unmet_frequency";
    return next;
}

bool MgaweSweep::appendIfIndependent(std::vector<Complex>&& w) {
    const bool independent = appendMoment(std::move(w), basis_, options_.dropTolerance);
    if (independent) ++retainedColumns_;
    else ++deflatedColumns_;
    return independent;
}

void MgaweSweep::projectReducedModel(const std::vector<std::vector<Complex>>& portVectors) {
    using Projection = fastsweep::GalerkinReducedModel::Projection;
    model_.build(project_, affine_, portModeSolver_, basis_, portVectors,
                 options_.useLastPolynomial ? Projection::Hermitian : Projection::Transpose);
}

const MgaweSweep::PortTaylorSeries* MgaweSweep::polynomialAt(double frequencyHz) const {
    return selectPolynomial(affine_, polynomials_, frequencyHz, options_.useLastPolynomial);
}

const MgaweSweep::PortTaylorSeries* MgaweSweep::requirePolynomialAt(double frequencyHz) const {
    if (options_.adaptiveTrueResidual) return nullptr;
    const auto* series = polynomialAt(frequencyHz);
    if (options_.polynomialProjection && !series) {
        throw std::runtime_error("MGAWE: no polynomial expansion on the port cutoff branch at "
                                 + std::to_string(frequencyHz) + " Hz");
    }
    return series;
}

SParameterPoint MgaweSweep::evaluate(double frequencyHz) const {
    if (!ready_) return SParameterPoint{frequencyHz};
    if (options_.adaptiveTrueResidual
        && !fastsweep::hasLosslessExcitation(project_, portModeSolver_, affine_, frequencyHz)) {
        return SParameterPoint{frequencyHz};
    }
    return model_.evaluate(frequencyHz, requirePolynomialAt(frequencyHz));
}

std::vector<MgaweSweep::Complex> MgaweSweep::reconstructField(double frequencyHz) const {
    if (options_.adaptiveTrueResidual
        && !fastsweep::hasLosslessExcitation(project_, portModeSolver_, affine_, frequencyHz)) {
        return Vector(affine_.K.size());
    }
    return model_.reconstructField(frequencyHz, requirePolynomialAt(frequencyHz));
}

}  // namespace fem::sweep
