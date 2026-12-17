#pragma once

#include "bpfem/sweep/wcawe/PolynomialWcaweRecurrence.hpp"

#include <functional>
#include <vector>

namespace fem::fastsweep {

// The active list maps packed RHS offsets back to independent input columns.
// A single-column run uses exactly the same recurrence and acceptance checks.
class WcaweGroup {
public:
    using Models = std::vector<std::reference_wrapper<const PolynomialWcaweModel>>;
    using Solve = std::function<std::vector<WcaweSolvedCandidate>(
        const std::vector<std::size_t>&, const std::vector<std::vector<Complex>>&)>;
    static std::vector<WcaweBuildResult> build(const Models& models,
                                               const WcaweBuildOptions& options,
                                               const Solve& solve);
};

}  // namespace fem::fastsweep
