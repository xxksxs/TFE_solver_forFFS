#pragma once

#include "MgawePaper.hpp"

namespace fem::sweep::mgawe {

inline constexpr double residualTolerance = 1.0e-2;

// Local orders and aggregate retained/deflated counts are signed int.
// Check the complete request before allocating the first full-order vector.
std::size_t checkedMomentCount(const MgaweOptions& options, std::size_t points,
                               std::size_t incidents = 1);

struct ExpansionChoice {
    double frequency = 0.0;
    double maxResidual = 0.0;
};

ExpansionChoice nextExpansion(const std::vector<double>& frequencies,
                              const std::vector<double>& expansions,
                              const std::vector<double>& residuals,
                              std::vector<bool>& converged);

const Series* selectPolynomial(const Affine& affine, const std::vector<Series>& polynomials,
                               double frequencyHz, bool useLastPolynomial);

// The moment recurrence owns its raw history until the last backsolve.
// Consume it in order to extend the global basis without a second N x q array.
Basis generateLocalMoments(const Affine& affine, const Series& series, const fastsweep::SparsePortVectors& portVectors,
                           const Vector& rhs0, int requestedOrder, linalg::FactorizedSolveSession& session,
                           const char* solverName, std::optional<std::size_t> incidentPort = std::nullopt);
void mergeDirections(Basis directions, Basis& basis, double dropTolerance, double& timer);

}  // namespace fem::sweep::mgawe
