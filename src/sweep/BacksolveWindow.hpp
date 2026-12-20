#pragma once

#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace fem::sweep::detail {

// Backends accumulate work across factorizations and even after clearing
// their factors. A sweep reports only the solves in this window.
class BacksolveWindow {
    using Stats = linalg::FactorizationStatistics;
public:
    explicit BacksolveWindow(const linalg::ISparseSolver& solver)
        : backend_(dynamic_cast<const linalg::IFactorizedSparseSolver*>(&solver)), start_(snapshot()) {}

    // Both native direct backends issue one call per batch. The default
    // implementation of the external interface can instead solve each RHS.
    auto solveBatch(linalg::FactorizedSolveSession& session,
                    const std::vector<std::vector<std::complex<double>>>& rhs) {
        const auto before = snapshot();
        auto results = session.solveBatch(rhs);
        const auto after = snapshot();
        const auto calls = delta(after.factorizedSolveCallCount, before.factorizedSolveCallCount);
        const auto vectors = delta(after.factorizedRhsSolveCount, before.factorizedRhsSolveCount);
        if (calls == 1) {
            maxWidth_ = std::max(maxWidth_, vectors);
        } else if (after.batchRhsMax > before.batchRhsMax) {
            maxWidth_ = std::max(maxWidth_, after.batchRhsMax);
        } else if (calls < vectors) {
            // A third-party backend split a batch without publishing its
            // widths. Lifetime maxima cannot recover the per-run maximum.
            unknownWidth_ = true;
        }
        return results;
    }

    template<class Report>
    void report(Report& out) const {
        const auto end = snapshot();
        out.factorizedRhsSolveCount = delta(end.factorizedRhsSolveCount, start_.factorizedRhsSolveCount);
        out.factorizedSolveCallCount = delta(end.factorizedSolveCallCount, start_.factorizedSolveCallCount);
        out.batchRhsMax = out.factorizedRhsSolveCount && !unknownWidth_ ? maxWidth_ : 0;
    }

private:
    Stats snapshot() const { return backend_ ? backend_->factorizationStatistics() : Stats{}; }
    static std::uint64_t delta(std::uint64_t end, std::uint64_t start) {
        if (end < start) throw std::logic_error("Factorized solve counters decreased mid-sweep");
        return end - start;
    }
    const linalg::IFactorizedSparseSolver* backend_;
    Stats start_;
    std::uint64_t maxWidth_ = 1;
    bool unknownWidth_ = false;
};

}  // namespace fem::sweep::detail
