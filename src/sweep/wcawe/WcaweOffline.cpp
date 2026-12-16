#include "bpfem/sweep/wcawe/WcaweSweep.hpp"

#include "WcaweExpansion.hpp"
#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <chrono>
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

// 将工程高阶端口多项式适配成通用多项式模型，并按式 (7)-(9)构造 WCAWE 基。
FEMAssembler::AffineSystem WcaweSweep::buildLosslessAffineSystem() const {
    auto affine = assembler_.buildAffineSystem();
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

    auto affine = buildLosslessAffineSystem();
    const fastsweep::SparsePortVectors portVectors(affine, affine.K.size());
    using Builder = fastsweep::PolynomialPortMomentBuilder;
    // 即使只生成一或两个基向量，在线方程仍保留 k² 的二次项。
    auto series = Builder::buildTaylorSeries(project_, portModeSolver_, affine,
        expansionFrequencyHz, std::max(3, options_.order), Builder::Variable::WavenumberShift);
    std::vector<Complex> rhs0;
    const auto a0 = assembler_.assemble(expansionFrequencyHz, rhs0);
    wcawe::requireExpansionRhs(rhs0, expansionFrequencyHz);
    linalg::FactorizedSolveSession solveSession(solver, a0, wcawe::expansionSolveConfig(solverConfig));
    const int dimension = buildColumn(affine, portVectors, series, a0, rhs0, solveSession, solver.name(), 2);
    if (options_.residualDiagnostics || options_.reportedTrueResidualTolerance) {
        diagnosticAffine_ = std::move(affine);
        diagnosticTaylor_ = std::move(series);
    }
    return dimension;
}

int WcaweSweep::buildColumn(const FEMAssembler::AffineSystem& affine,
                            const fastsweep::SparsePortVectors& portVectors,
                            const PortTaylorSeries& series, const SparseMatrix& a0,
                            const std::vector<Complex>& rhs0,
                            linalg::FactorizedSolveSession& solveSession, const char* solverName,
                            std::size_t observationCount) {
    ready_ = false;
    wcaweBuild_ = {};
    fullMomentProjectionError_ = -1.0;
    const double expansionFrequencyHz = series.expansionHz;
    using Builder = fastsweep::PolynomialPortMomentBuilder;

    fastsweep::PolynomialWcaweModel polynomial;
    polynomial.fullDimension = rhs0.size();
    polynomial.matrixDegree = series.lambda.size() - 1;
    polynomial.rhsDegree = polynomial.matrixDegree;
    polynomial.applyA0 = [&a0](const std::vector<Complex>& vector) { return a0.multiply(vector); };
    for (std::size_t r = 1; r <= polynomial.matrixDegree; ++r) {
        polynomial.applyHigherOrder.push_back([&, r](const std::vector<Complex>& vector) {
            return Builder::applyMatrixCoefficient(affine, series, r, vector);
        });
    }
    polynomial.applyCombination = [&](std::size_t order, const auto& basis, const auto& action) {
        return Builder::applyPortCombination(affine, series, order, basis, action);
    };
    polynomial.rhsCoefficientAt = [&](std::size_t order) {
        return order == 0 ? rhs0 : Builder::rhsCoefficient(series, portVectors, order);
    };

    fastsweep::WcaweBuildOptions buildOptions;
    buildOptions.requestedOrder = options_.order;
    buildOptions.breakdownTolerance = options_.dropTolerance;
    buildOptions.recurrenceTolerance = wcawe::recurrenceTolerance;
    buildOptions.orthogonalityTolerance = 1.0e-10;
    buildOptions.reorthogonalizationPasses = 2;

    bool firstRhs = true;
    auto solveAtExpansion =
        [&](const std::vector<Complex>& rhs) {
            const bool isFirstRhs = firstRhs;
            firstRhs = false;
            try {
                auto checked = solveSession.solveWithProduct(a0, rhs);
                linalg::requireConverged(checked.solution, solverName);
                return fastsweep::WcaweSolvedCandidate{
                    std::move(checked.solution.field), std::move(checked.product)};
            } catch (const std::exception& error) {
                // The recurrence propagates the first solve failure directly.
                if (isFirstRhs) {
                    throw std::runtime_error("WCAWE at " + std::to_string(expansionFrequencyHz)
                        + " Hz, RHS 1: " + error.what());
                }
                throw;
            }
        };

    wcaweBuild_ = fastsweep::PolynomialWcaweRecurrence::buildWithProduct(
        polynomial, solveAtExpansion, buildOptions);
    orthogonalizationSec_ = wcaweBuild_.orthogonalizationSec;
    using Termination = fastsweep::WcaweTerminationReason;
    const auto termination = wcaweBuild_.terminationReason;
    if (termination == Termination::SolverFailure || termination == Termination::ToleranceExceeded
        || termination == Termination::NonFiniteValue) {
        throw std::runtime_error("WCAWE at " + std::to_string(expansionFrequencyHz)
            + " Hz, RHS " + std::to_string(wcaweBuild_.achievedOrder + 1)
            + ": " + wcaweBuild_.terminationMessage);
    }

    romDim_ = wcaweBuild_.achievedOrder;
    deflatedColumns_ = options_.order - romDim_;
    if (romDim_ == 0) {
        throw std::runtime_error(
            "WcaweSweep: paper WCAWE recurrence produced no usable basis");
    }

    if (options_.checkMoments) {
        const auto moments = fastsweep::PolynomialMomentRecurrence::generatePolynomialMoments(
            static_cast<std::size_t>(romDim_), polynomial.rhsCoefficientAt,
            polynomial.applyHigherOrder, [&](const std::vector<Complex>& rhs) {
                return solveAtExpansion(rhs).field;
            });
        fullMomentProjectionError_ = 0.0;
        for (const auto& moment : moments) {
            auto remainder = moment;
            for (const auto& v : wcaweBuild_.basis) {
                const auto coefficient = fastsweep::hdot(v, moment);
                for (std::size_t i = 0; i < moment.size(); ++i) remainder[i] -= coefficient * v[i];
            }
            fullMomentProjectionError_ = std::max(fullMomentProjectionError_,
                fastsweep::norm2(remainder) / std::max(fastsweep::norm2(moment), 1.0e-300));
        }
        if (fullMomentProjectionError_ > 1.0e-8) {
            throw std::runtime_error("WCAWE failed the independent full-order moment projection check");
        }
    }
    const auto projectionStarted = std::chrono::steady_clock::now();
    projectPolynomial(affine, series, a0, rhs0, observationCount);
    expansionFrequencyHz_ = series.expansionHz;
    expansionLambda_ = series.lambda0;
    portCutoffsSquared_ = affine.portCutoffSquared;
    romProjectionSec_ = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - projectionStarted).count();
    ready_ = true;
    return romDim_;
}

}  // namespace fem::sweep
