#pragma once

#include "bpfem/linalg/IFactorizedSparseSolver.hpp"

#include <algorithm>
#include <complex>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem::sweep::wcawe {

inline constexpr double recurrenceTolerance = 1.0e-10;

inline linalg::SolverConfig expansionSolveConfig(linalg::SolverConfig config) {
    // A backsolve accepted at a looser tolerance could fail the corrected recurrence.
    config.tolerance = std::min(config.tolerance, recurrenceTolerance);
    return config;
}

inline void requireExpansionRhs(const std::vector<std::complex<double>>& rhs, double frequencyHz) {
    if (std::all_of(rhs.begin(), rhs.end(), [](auto value) { return value == std::complex<double>{}; })) {
        throw std::runtime_error("WCAWE at " + std::to_string(frequencyHz)
            + " Hz: zero excitation RHS at the expansion frequency");
    }
}

inline linalg::FactorizationStatistics factorizationStatistics(const linalg::ISparseSolver& solver) {
    if (const auto* factorized = dynamic_cast<const linalg::IFactorizedSparseSolver*>(&solver)) {
        return factorized->factorizationStatistics();
    }
    return {};
}

}  // namespace fem::sweep::wcawe
