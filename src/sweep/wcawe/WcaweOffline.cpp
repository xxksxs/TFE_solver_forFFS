#include "bpfem/sweep/wcawe/WcaweSweep.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "WcaweExpansion.hpp"
#include "WcawePortCorrection.hpp"
#include "WcaweGroup.hpp"
#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <deque>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace fem::sweep {

// Release the previous basis and residual operators before allocating A0.
void WcaweSweep::resetModel() {
    ready_ = false;
    romDim_ = deflatedColumns_ = 0;
    wcaweBuild_ = {};
    diagnosticAffine_.reset();
    diagnosticTaylor_.reset();
    reducedMatrices_.clear();
    reducedRhs_.clear();
    observationVectors_.clear();
}

// The recurrence (including checkMoments) and projection use the separately
// assembled A0 and positive-order coefficients. Only sampled residuals use K.
FEMAssembler::AffineSystem WcaweSweep::buildExpansionOperators() const {
    auto affine = options_.residualDiagnostics || options_.reportedTrueResidualTolerance
        ? assembler_.buildAffineSystem() : assembler_.buildMassAndPorts();
    if (affine.portCoupling.empty()) {
        throw std::runtime_error(
            "WcaweSweep: AffineSystem produced zero port entries");
    }
    if (!affine.lossless) {
        throw std::runtime_error(
            "WcaweSweep: lossy materials are not supported. Use --sweep direct.");
    }
    return affine;
}

int WcaweSweep::buildOffline(double expansionFrequencyHz,
                             linalg::ISparseSolver& solver,
                             const linalg::SolverConfig& solverConfig) {
    resetModel();
    if (project_.ports.size() < 2) {
        throw std::runtime_error("WcaweSweep: at least two project ports are required");
    }

    auto affine = buildExpansionOperators();
    const fastsweep::SparsePortVectors portVectors(affine, affine.M.size());
    using Builder = fastsweep::PolynomialPortMomentBuilder;
    // 即使只生成一或两个基向量，在线方程仍保留 k² 的二次项。
    auto series = [&] {
        const StageTimer timer(&RunProfile::wcaweTaylor);
        return Builder::buildTaylorSeries(project_, portModeSolver_, affine,
            expansionFrequencyHz, std::max(3, options_.order), Builder::Variable::WavenumberShift);
    }();
    std::vector<Complex> rhs0;
    const auto a0 = assembler_.assembleAndReleaseElements(expansionFrequencyHz, rhs0);
    wcawe::requireExpansionRhs(rhs0, expansionFrequencyHz);
    linalg::FactorizedSolveSession solveSession(solver, a0, wcawe::expansionSolveConfig(solverConfig));
    std::vector<wcawe::Column> columns(1);
    columns.front().series = std::move(series);
    columns.front().rhs = std::move(rhs0);
    buildColumns(affine, portVectors, a0, columns, 0, solveSession, solver.name());
    activateColumn(affine, a0, columns.front(), 2);
    if (options_.residualDiagnostics || options_.reportedTrueResidualTolerance) {
        diagnosticAffine_ = std::move(affine);
        diagnosticTaylor_ = std::move(columns.front().series);
    }
    return romDim_;
}

void WcaweSweep::buildColumns(const FEMAssembler::AffineSystem& affine,
                              const fastsweep::SparsePortVectors& portVectors, const SparseMatrix& a0,
                              std::vector<wcawe::Column>& columns, std::size_t firstIncident,
                              linalg::FactorizedSolveSession& solveSession, const char* solverName,
                              bool recordAllSolves) {
    using Builder = fastsweep::PolynomialPortMomentBuilder;
    // All referenced columns and models have their final addresses before
    // binding. The correction workspace must not move while callbacks borrow it.
    std::deque<fastsweep::WcawePortCorrection> workspaces;
    std::vector<fastsweep::PolynomialWcaweModel> polynomials(columns.size());
    fastsweep::WcaweGroup::Models models;
    for (std::size_t i = 0; i < columns.size(); ++i) {
        const auto& column = columns[i];
        auto& polynomial = polynomials[i];
        polynomial.fullDimension = column.rhs.size();
        polynomial.matrixDegree = column.series.lambda.size() - 1;
        polynomial.rhsDegree = polynomial.matrixDegree;
        polynomial.applyA0 = [&a0](const auto& x) { return a0.multiply(x); };
        for (std::size_t r = 1; r <= polynomial.matrixDegree; ++r) {
            polynomial.applyHigherOrder.push_back([&affine, &column, r](const auto& x) {
                return Builder::applyMatrixCoefficient(affine, column.series, r, x);
            });
        }
        workspaces.emplace_back(affine, portVectors, column.series).bind(polynomial);
        polynomial.rhsCoefficientAt = [&column, &portVectors](std::size_t order) {
            return order == 0 ? column.rhs : Builder::rhsCoefficient(column.series, portVectors, order);
        };
        models.emplace_back(polynomial);
    }

    fastsweep::WcaweBuildOptions buildOptions;
    buildOptions.requestedOrder = options_.order;
    buildOptions.breakdownTolerance = options_.dropTolerance;
    buildOptions.recurrenceTolerance = wcawe::recurrenceTolerance;
    buildOptions.orthogonalityTolerance = 1.0e-10;
    buildOptions.reorthogonalizationPasses = 2;

    const auto expansionHz = columns.front().series.expansionHz;
    const bool canRefine = solveSession.supportsResidualCorrection();
    auto accept = [&](wcawe::Column& column, const auto& rhs,
                      linalg::FactorizedSolveSession::CheckedSolve& checked, bool momentCheck) {
        if (canRefine || recordAllSolves) {
            const double initial = checked.solution.residual;
            const int steps = canRefine ? solveSession.refineResidual(rhs, checked) : 0;
            column.build.linearSolves.push_back({initial, checked.solution.residual, steps, momentCheck});
            // Each correction is a scalar backsolve even in a shared batch.
            column.stats.factorizedRhsSolveCount += steps;
            column.stats.factorizedSolveCallCount += steps;
        }
        try {
            linalg::requireConverged(checked.solution, solverName);
        } catch (const std::runtime_error& failure) {
            if (!canRefine) throw;
            const auto& trace = column.build.linearSolves.back();
            std::ostringstream msg;
            msg << failure.what() << ", initial relative residual=" << trace.initialResidual
                << ", final relative residual=" << trace.finalResidual
                << ", refinement steps=" << trace.refinementSteps;
            if (momentCheck) msg << ", independent moment, logical RHS " << column.build.linearSolves.size();
            throw std::runtime_error(msg.str());
        }
    };
    std::size_t order = 0;
    auto solve = [&](const auto& active, const auto& rhs) {
        ++order;
        std::vector<fastsweep::WcaweSolvedCandidate> answers;
        answers.reserve(active.size());
        // Three active columns can remain after a breakdown. Use only
        // backend-certified widths and keep a scalar tail.
        for (std::size_t k = 0; k < active.size(); ) {
            const auto width = active.size() - k == 3 ? 2u : active.size() - k;
            std::vector<linalg::FactorizedSolveSession::CheckedSolve> checked;
            std::size_t current = k;
            try {
                if (width == 1) {
                    checked.push_back(solveSession.solveWithProduct(a0, rhs[k]));
                } else if (width == rhs.size()) {
                    checked = solveSession.solveBatchWithProducts(a0, rhs);
                } else {
                    checked = solveSession.solveBatchWithProducts(a0, {rhs.begin(), rhs.begin() + width});
                }
                for (; current < k + width; ++current) {
                    auto& solved = checked.at(current - k);
                    accept(columns[active[current]], rhs[current], solved, false);
                    answers.push_back({std::move(solved.solution.field), std::move(solved.product)});
                    auto& stats = columns[active[current]].stats;
                    ++stats.factorizedRhsSolveCount;
                    ++stats.factorizedSolveCallCount;
                    stats.batchRhsMax = std::max<std::uint64_t>(stats.batchRhsMax, width);
                }
            } catch (const std::exception& error) {
                if (columns.size() == 1 && order != 1) throw;
                // A backend exception before returning any solutions belongs
                // to the entire batch. Only a failed per-RHS check identifies
                // an individual incident channel.
                const auto channel = columns.size() == 1 || (width > 1 && checked.empty()) ? std::string{} :
                    "incident channel " + std::to_string(firstIncident + active[current] + 1) + " ";
                throw std::runtime_error("WCAWE " + channel + "at " + std::to_string(expansionHz)
                    + " Hz, RHS " + std::to_string(order) + ": " + error.what());
            }
            k += width;
        }
        return answers;
    };
    auto results = fastsweep::WcaweGroup::build(models, buildOptions, solve);
    for (std::size_t i = 0; i < columns.size(); ++i) {
        auto& build = results[i];
        using Termination = fastsweep::WcaweTerminationReason;
        const auto termination = build.terminationReason;
        if (termination == Termination::SolverFailure || termination == Termination::ToleranceExceeded
            || termination == Termination::NonFiniteValue) {
            const auto channel = columns.size() == 1 ? std::string{} :
                "incident channel " + std::to_string(firstIncident + i + 1) + " ";
            throw std::runtime_error("WCAWE " + channel + "at " + std::to_string(expansionHz)
                + " Hz, RHS " + std::to_string(build.achievedOrder + 1) + ": " + build.terminationMessage);
        }
        if (build.achievedOrder == 0) {
            throw std::runtime_error("WcaweSweep: paper WCAWE recurrence produced no usable basis");
        }
        build.linearSolves = std::move(columns[i].build.linearSolves);
        columns[i].build = std::move(build);
    }

    if (options_.checkMoments) {
        const auto& result = columns.front().build;
        const auto& polynomial = polynomials.front();
        const auto moments = fastsweep::PolynomialMomentRecurrence::generatePolynomialMoments(
            result.achievedOrder, polynomial.rhsCoefficientAt,
            polynomial.applyHigherOrder, [&](const std::vector<Complex>& rhs) {
                auto checked = solveSession.solveWithProduct(a0, rhs);
                accept(columns.front(), rhs, checked, true);
                return std::move(checked.solution.field);
            });
        auto& error = columns.front().momentProjectionError;
        error = 0.0;
        for (const auto& moment : moments) {
            auto remainder = moment;
            for (const auto& v : result.basis) {
                const auto coefficient = fastsweep::hdot(v, moment);
                for (std::size_t i = 0; i < moment.size(); ++i) remainder[i] -= coefficient * v[i];
            }
            const double momentNorm = fastsweep::norm2(moment);
            const double relative = fastsweep::norm2(remainder) / std::max(momentNorm, 1.0e-300);
            if (!std::isfinite(momentNorm) || !std::isfinite(relative)) {
                throw std::runtime_error("WCAWE encountered a non-finite moment projection check");
            }
            error = std::max(error, relative);
        }
        if (error > 1.0e-8) {
            throw std::runtime_error("WCAWE failed the independent full-order moment projection check");
        }
    }
}

void WcaweSweep::activateColumn(const FEMAssembler::AffineSystem& affine, const SparseMatrix& a0,
                                wcawe::Column& column, std::size_t observationCount) {
    ready_ = false;
    wcaweBuild_ = std::move(column.build);
    fullMomentProjectionError_ = column.momentProjectionError;
    orthogonalizationSec_ = wcaweBuild_.orthogonalizationSec;
    romDim_ = wcaweBuild_.achievedOrder;
    deflatedColumns_ = options_.order - romDim_;
    const auto projectionStarted = std::chrono::steady_clock::now();
    const auto& series = column.series;
    projectPolynomial(affine, series, a0, column.rhs, observationCount);
    std::vector<Complex>().swap(column.rhs);
    expansionFrequencyHz_ = series.expansionHz;
    expansionLambda_ = series.lambda0;
    portCutoffsSquared_ = affine.portCutoffSquared;
    romProjectionSec_ = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - projectionStarted).count();
    ready_ = true;
}

}  // namespace fem::sweep
