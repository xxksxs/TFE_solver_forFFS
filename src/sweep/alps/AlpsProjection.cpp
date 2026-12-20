#include "bpfem/sweep/alps/AlpsSweep.hpp"

#include "AlpsSupport.hpp"
#include "../BacksolveWindow.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <utility>

namespace fem::sweep {

using alps::Vector;

void AlpsSweep::buildProjection(double lower, double upper, linalg::ISparseSolver& solver,
                                const linalg::SolverConfig& config, Logger* log) {
    using Clock = std::chrono::steady_clock;
    using Block = fastsweep::AlpsBlock;
    const auto k = 2. * pi * expansionFrequencyHz_ / c0;
    const auto kMin = 2. * pi * std::min(lower, expansionFrequencyHz_) / c0;
    for (double cutoff : affine_->portCutoffSquared) {
        if (!(kMin * kMin > cutoff))
            throw std::runtime_error("ALPS projection requires both modes above cutoff throughout the sweep");
    }
    Block basis;
    if (options_.projectedPade) {
        // Same augmented P1 input chain as the original S11 model. Remove
        // the auxiliary scalar before projecting the physical equation.
        auto local = buildLocalModel(expansionFrequencyHz_, options_.order, solver, config, log);
        pencil_.reason = local.input.breakdownDetected() ? "pade_breakdown" : "fixed_pade_order";
        basis = std::move(local.input).takeRightBasis();
        for (auto& state : basis) {
            alps::requireAugmentedSize(state, fullDim_);
            state.pop_back();
        }
        deflatedColumns_ = options_.order - static_cast<int>(basis.size());
    } else {
        // v11 (4-2)..(4-4): freeze port admittances only for the pencil.
        // A(f) ~ A0 - (delta + delta^2/2) A1, A1 = 2*k0^2*M.
        Vector source;
        const auto a0 = assembler_.assemble(expansionFrequencyHz_, source);
        if (fastsweep::norm2(source) == 0.) throw std::runtime_error("ALPS zero input excitation");
        for (const int i : affine_->constrainedDofs) {
            for (auto& p : portVectors_) p.at(static_cast<std::size_t>(i)) = 0.;
        }
        const auto a1 = [&](const Vector& x) {
            auto y = affine_->M.multiply(x);
            for (auto& v : y) v *= 2. * k * k;
            return y;
        };
        basis = buildPencil(a0, a1, portVectors_, lower, upper, solver, config, log);
    }
    auto q = orthonormalize(std::move(basis));
    const auto start = Clock::now();
    projection_.build(project_, *affine_, portModeSolver_, std::move(q), portVectors_,
                      fastsweep::GalerkinReducedModel::Projection::Transpose);
    romProjectionSec_ = std::chrono::duration<double>(Clock::now() - start).count();
    romDim_ = retainedColumns_ = projection_.dimension();
    alps::snapshot(log, "projection_ready");
}

fastsweep::AlpsBlock AlpsSweep::buildPencil(
    const SparseMatrix& a0, const fastsweep::AlpsMultiply& a1, const fastsweep::AlpsBlock& starts,
    double lower, double upper, linalg::ISparseSolver& solver, const linalg::SolverConfig& config, Logger* log,
    fastsweep::AlpsBandSelector* band) {
    using Clock = std::chrono::steady_clock;
    const auto start = Clock::now();
    linalg::FactorizedSolveSession session(solver, a0, config);
    detail::BacksolveWindow work(solver);
    alps::snapshot(log, "block_factorized");
    const auto solve = [&](const fastsweep::AlpsBlock& rhs) {
        auto solutions = work.solveBatch(session, rhs);
        fastsweep::AlpsBlock block;
        block.reserve(solutions.size());
        for (auto& solution : solutions) {
            linalg::requireConverged(solution, solver.name());
            block.push_back(std::move(solution.field));
        }
        return block;
    };
    pencil_ = fastsweep::buildBlockLanczos(starts,
        [&](const Vector& x) { return a0.multiply(x); }, a1, solve,
        {expansionFrequencyHz_, lower, upper, options_.order, options_.dropTolerance,
         options_.adaptiveEigen, options_.selectedRitz, band});
    orthogonalizationSec_ = pencil_.orthogonalizationSeconds;
    poleDecompositionSec_ = pencil_.eigenSeconds;
    lanczosOperatorSec_ = std::max(0., std::chrono::duration<double>(Clock::now() - start).count()
        - orthogonalizationSec_ - poleDecompositionSec_);
    deflatedColumns_ = pencil_.deflated;
    work.report(backsolves_);
    alps::snapshot(log, "block_basis");
    return std::move(pencil_.basis);
}

fastsweep::AlpsBlock AlpsSweep::orthonormalize(fastsweep::AlpsBlock basis) {
    using Clock = std::chrono::steady_clock;
    // Use the full port-coupled Krylov span (Anderson et al., III-A.4)
    // unless the strict in-band Ritz comparison was explicitly requested.
    // Euclidean QR changes its coordinates only. The test space in the
    // online solve still uses the complex symmetric transpose Q^T.
    const auto qr = Clock::now();
    fastsweep::AlpsBlock q;
    for (auto& column : basis) {
        const double before = fastsweep::norm2(column);
        const double after = fastsweep::vectors::modifiedGramSchmidt(column, q);
        if (!std::isfinite(after)) throw std::runtime_error("ALPS non-finite projected basis");
        if (after <= options_.dropTolerance * before) { ++deflatedColumns_; continue; }
        for (auto& v : column) v /= after;
        q.push_back(std::move(column));
    }
    orthogonalizationSec_ += std::chrono::duration<double>(Clock::now() - qr).count();
    if (q.empty()) throw std::runtime_error("ALPS projection has no independent basis directions");
    return q;
}

}  // namespace fem::sweep
