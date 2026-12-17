#include "MgaweReduction.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"
#include "bpfem/fastsweep/PolynomialMomentRecurrence.hpp"

#include <chrono>
#include <cmath>
#include <stdexcept>

namespace fem::sweep::mgawe {
namespace {

void appendMoment(Vector&& moment, std::vector<Vector>& basis, double dropTolerance) {
    const double pre = fastsweep::norm2(moment);
    if (!std::isfinite(pre)) {
        throw std::runtime_error("MGAWE: a local moment has a non-finite norm");
    }
    if (pre == 0.0) return;
    // Use the fraction outside the current space, independent of Taylor scale.
    for (auto& value : moment) value /= pre;
    const double post = fastsweep::vectors::modifiedGramSchmidt(moment, basis);
    if (post <= dropTolerance) return;
    for (auto& value : moment) value /= post;
    basis.push_back(std::move(moment));
}

}  // namespace

void mergeDirections(Basis directions, Basis& basis, double dropTolerance, double& timer) {
    const auto start = std::chrono::steady_clock::now();
    for (auto& direction : directions) appendMoment(std::move(direction), basis, dropTolerance);
    timer += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
}

Basis generateLocalMoments(const Affine& affine, const Series& series, const fastsweep::SparsePortVectors& portVectors,
                           const Vector& rhs0, int requestedOrder, linalg::FactorizedSolveSession& session,
                           const char* solverName, std::optional<std::size_t> incidentPort) {
    using Builder = fastsweep::PolynomialPortMomentBuilder;
    using Recurrence = fastsweep::PolynomialMomentRecurrence;
    std::vector<Recurrence::LinearOperator> operators;
    for (int r = 1; r < requestedOrder; ++r) {
        operators.emplace_back([&, r](const Vector& x) {
            return Builder::applyMatrixCoefficient(affine, series,
                static_cast<std::size_t>(r), x);
        });
    }
    int solvedMoments = 0;
    return Recurrence::generatePolynomialMoments(static_cast<std::size_t>(requestedOrder),
        [&](std::size_t r) {
            return r == 0 ? rhs0 : Builder::rhsCoefficient(series, portVectors, r);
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
            return std::move(result.field);
        });
}

}  // namespace fem::sweep::mgawe
