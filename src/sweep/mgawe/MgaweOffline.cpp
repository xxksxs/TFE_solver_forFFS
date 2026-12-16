#include "MgaweReduction.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace fem::sweep {

using mgawe::Vector;
using Builder = fastsweep::PolynomialPortMomentBuilder;

// Invalidate all previous state before assembling another full-order system.
void MgaweSweep::resetModel() {
    ready_ = false;
    model_ = {};
    affine_ = FEMAssembler::AffineSystem();
    romDim_ = retainedColumns_ = deflatedColumns_ = 0;
    orthogonalizationSec_ = romProjectionSec_ = 0.0;
    polynomials_.clear();
    localOrders_.clear();
    adaptiveConverged_ = false;
    maxRelativeResidual_ = 0.0;
    engineeringStopReason_.clear();
    residualSamples_.clear();
    unmetFrequenciesHz_.clear();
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
    resetModel();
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

    const fastsweep::SparsePortVectors portVectors(affine_, affine_.K.size());

    const bool adaptive = options_.adaptive && !sweepFrequencies.empty();
    mgawe::Basis basis;
    using Projection = fastsweep::GalerkinReducedModel::Projection;
    const auto projection = (options_.hermitianProjection || options_.useLastPolynomial)
        ? Projection::Hermitian : Projection::Transpose;
    auto project = [&] {
        const auto start = std::chrono::steady_clock::now();
        model_.buildSparse(project_, affine_, portModeSolver_, std::move(basis), portVectors, projection);
        romProjectionSec_ += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    };
    const int candidateCount =
        static_cast<int>(expansionFrequencies.size()) * std::max(1, options_.localOrder);
    basis.reserve(static_cast<std::size_t>(candidateCount));
    std::vector<bool> converged(sweepFrequencies.size(), false);
    if (options_.chebyshev) {
        assembler_.validateWavePortFrequencyDerivative();
        polynomials_.push_back(mgawe::interpolateBand(project_, portModeSolver_, affine_,
                                                       sweepFrequencies, expansionFrequencies, options_));
    }

    for (std::size_t point = 0; point < expansionFrequencies.size(); ++point) {
        const double expansionHz = expansionFrequencies[point];
        const auto variable = options_.polynomialProjection ? Builder::Variable::WavenumberShift
                                                            : Builder::Variable::LambdaShift;
        const int requestedOrder = !options_.expansions.empty()
            ? options_.expansions.at(point).second : options_.localOrder;
        // Keep at least three Taylor coefficients for the exact quadratic mass term online.
        auto series = options_.chebyshev
            ? mgawe::localPolynomial(polynomials_.front(), expansionHz, requestedOrder)
            : Builder::buildTaylorSeries(project_, portModeSolver_, affine_, expansionHz,
                options_.polynomialProjection ? std::max(3, requestedOrder) : requestedOrder, variable);
        mgawe::Basis directions;
        {
            Vector rhs0;
            auto a0 = assembler_.assemble(expansionHz, rhs0);
            if (options_.chebyshev) {
                mgawe::correctConstant(a0, rhs0, series, affine_, portModeSolver_, portVectors);
            }
            linalg::FactorizedSolveSession session(solver, a0, solverConfig);
            directions = options_.residualMoments
                ? mgawe::residualBasis(affine_, series, portVectors, a0, rhs0,
                    requestedOrder, session, options_.dropTolerance, orthogonalizationSec_)
                : mgawe::generateLocalMoments(affine_, series, portVectors, rhs0, requestedOrder,
                    session, solver.name());
        }
        mgawe::mergeDirections(std::move(directions), basis, options_.dropTolerance, orthogonalizationSec_);
        localOrders_.push_back(requestedOrder);
        if (options_.polynomialProjection && !options_.chebyshev) {
            polynomials_.push_back(std::move(series));
        }
        if (!adaptive || basis.empty()) continue;

        // Only the current owner needs the N x q basis. Take it back for
        // extension if and only if a further expansion is scheduled.
        project();
        if (options_.adaptiveTrueResidual) {
            const auto next = assessTrueResiduals(sweepFrequencies, expansionFrequencies, expandable);
            if (next) expansionFrequencies.push_back(*next);
        } else {
            std::vector<double> residuals;
            residuals.reserve(sweepFrequencies.size());
            for (double frequency : sweepFrequencies) {
                const auto* selected = polynomialAt(frequency);
                const double residual = options_.polynomialProjection && !selected
                    ? std::numeric_limits<double>::infinity() : model_.relativeResidual(frequency, selected);
                residuals.push_back(std::isfinite(residual) ? residual : std::numeric_limits<double>::infinity());
            }
            const auto next = mgawe::nextExpansion(sweepFrequencies, expansionFrequencies, residuals, converged);
            maxRelativeResidual_ = next.maxResidual;
            adaptiveConverged_ = maxRelativeResidual_ < mgawe::residualTolerance;
            if (!adaptiveConverged_ && point + 1 < static_cast<std::size_t>(options_.expansionPointCount)
                && next.frequency > 0.0) {
                expansionFrequencies.push_back(next.frequency);
            }
        }
        if (point + 1 < expansionFrequencies.size()) basis = std::move(model_).releaseBasis();
    }

    if (!adaptive && !basis.empty()) project();
    if (!model_.ready()) throw std::runtime_error("MgaweSweep: global basis collapsed to zero dimension");
    romDim_ = retainedColumns_ = model_.dimension();
    deflatedColumns_ = std::accumulate(localOrders_.begin(), localOrders_.end(), 0) - retainedColumns_;
    ready_ = true;
    return romDim_;
}

}  // namespace fem::sweep
