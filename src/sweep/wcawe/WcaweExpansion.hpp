#pragma once

#include "bpfem/linalg/IFactorizedSparseSolver.hpp"
#include "bpfem/core/WcaweBuildResult.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"

#include <algorithm>
#include <complex>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem::sweep::wcawe {

struct Column {
    fastsweep::PolynomialPortMomentBuilder::PortTaylorSeries series;
    std::vector<std::complex<double>> rhs;
    fastsweep::WcaweBuildResult build;
    linalg::FactorizationStatistics stats;
    double momentProjectionError = -1.0;
};

// Bound the extra basis and full-vector storage, not the shared matrix,
// solver factors, or backend-internal workspace. Reserve seven vectors per
// additional column for expansion/corrected RHS, packed input/output, field,
// checked product and MGS scratch. Include two copies of the triangular U.
inline std::size_t batchWidth(std::size_t requested, std::size_t rows, std::size_t order) {
    constexpr std::size_t budget = (std::size_t{640} * 1024 * 1024) / sizeof(std::complex<double>);
    if ((requested != 2 && requested != 4) || rows == 0 || order == 0 ||
        order > budget / 2 / order || rows > budget / (order + 7)) return 1;
    const auto extraColumn = rows * (order + 7) + 2 * order * order;
    if (requested == 4 && extraColumn <= budget / 3) return 4;
    return extraColumn <= budget ? 2 : 1;
}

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
