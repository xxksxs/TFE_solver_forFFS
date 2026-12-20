#pragma once

#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <complex>
#include <cstddef>
#include <vector>

namespace fem::sweep::detail {

// Bound live vectors, not the solver's internal factors. Allow four vectors
// per column (caller RHS, field, packed RHS and packed solution), and never
// require a multi-column allocation to handle a single large field.
inline std::size_t directBatchWidth(std::size_t rows) {
    constexpr std::size_t entries = (std::size_t{128} * 1024 * 1024) / (4 * sizeof(std::complex<double>));
    return std::clamp<std::size_t>(entries / std::max<std::size_t>(rows, 1), 1, 4);
}

template<class Build, class Consume>
void solvePortColumns(linalg::FactorizedSolveSession& session, std::size_t rows, std::size_t count,
                      bool direct, Build&& build, Consume&& consume) {
    const auto width = direct && session.supportsEquivalentBatch() ? directBatchWidth(rows) : 1;
    for (std::size_t first = 0; first < count; ) {
        const auto n = std::min(width, count - first);
        if (n == 1) {
            auto result = session.solve(build(first));
            consume(first, result);
        } else {
            std::vector<std::vector<std::complex<double>>> rhs;
            rhs.reserve(n);
            for (std::size_t j = 0; j < n; ++j) rhs.push_back(build(first + j));
            auto results = session.solveBatch(rhs);
            rhs.clear();
            for (std::size_t j = 0; j < n; ++j) consume(first + j, results[j]);
        }
        first += n;
    }
}

}  // namespace fem::sweep::detail
