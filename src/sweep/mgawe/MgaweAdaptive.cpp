#include "MgaweReduction.hpp"

#include "bpfem/core/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace fem::sweep::mgawe {

const Series* selectPolynomial(const Affine& affine, const std::vector<Series>& polynomials,
                               double frequencyHz, bool useLastPolynomial) {
    const double k = 2.0 * pi * frequencyHz / c0;
    const double lambda = k * k;
    const Series* nearest = nullptr;
    for (const auto& candidate : polynomials) {
        if (useLastPolynomial && &candidate != &polynomials.back()) continue;
        const bool sameBranch = std::all_of(affine.portCutoffSquared.begin(),
            affine.portCutoffSquared.end(), [&](double cutoff) {
                return (lambda > cutoff) == (candidate.lambda0 > cutoff);
            });
        if (sameBranch && (!nearest || std::abs(frequencyHz - candidate.expansionHz)
                                       < std::abs(frequencyHz - nearest->expansionHz))) {
            nearest = &candidate;
        }
    }
    return nearest;
}

// Slone et al. (2002), equations (19) and (25)-(27), on the requested grid.
ExpansionChoice nextExpansion(const std::vector<double>& frequencies,
                              const std::vector<double>& expansions,
                              const std::vector<double>& residuals,
                              std::vector<bool>& converged) {
    const int count = static_cast<int>(frequencies.size());
    const double maxResidual = *std::max_element(residuals.begin(), residuals.end());
    if (maxResidual < residualTolerance) return {0.0, maxResidual};

    // Recheck points already covered because the final global ROM is used at every frequency.
    // The paper permits retaining outputs computed with an earlier basis at accepted points.
    for (int i = 0; i < count; ++i) {
        converged[i] = converged[i] && residuals[i] < residualTolerance;
    }
    const auto latest = std::find(frequencies.begin(), frequencies.end(), expansions.back());
    const int center = static_cast<int>(latest - frequencies.begin());
    for (int i = center; i < count && residuals[i] < residualTolerance; ++i) converged[i] = true;
    for (int i = center - 1; i >= 0 && residuals[i] < residualTolerance; --i) converged[i] = true;

    auto used = [&](int i) {
        return std::find(expansions.begin(), expansions.end(), frequencies[i]) != expansions.end();
    };
    int peak = -1;
    for (int i = 0; i < count; ++i) {
        if (!used(i) && !converged[i]
            && (peak < 0 || residuals[i] > residuals[peak])) peak = i;
    }
    if (peak < 0) return {0.0, maxResidual};
    int left = peak;
    int right = peak;
    while (left > 0 && !converged[left - 1] && !used(left - 1)) --left;
    while (right + 1 < count && !converged[right + 1] && !used(right + 1)) ++right;

    const bool touchesLeft = left == 0;
    const bool touchesRight = right == count - 1;
    // The subband endpoints in (19) are grid points, including the band extrema.
    const int leftBoundary = touchesLeft ? 0 : left - 1;
    const int rightBoundary = touchesRight ? count - 1 : right + 1;
    const double leftWeight = touchesLeft ? 0.75 : (touchesRight ? 0.25 : 0.5);
    const int next = std::clamp(static_cast<int>(std::ceil(
        leftWeight * leftBoundary + (1.0 - leftWeight) * rightBoundary)), left, right);
    return {frequencies[next], maxResidual};
}

}  // namespace fem::sweep::mgawe

namespace fem::sweep {

using mgawe::Vector;

std::optional<double> MgaweSweep::assessTrueResiduals(const std::vector<double>& frequencies,
    const std::vector<double>& expansions, const std::vector<bool>& expandable) {
    residualSamples_.clear();
    unmetFrequenciesHz_.clear();
    maxRelativeResidual_ = 0.0;
    std::optional<double> next;
    double worstCandidate = -1.0;
    for (std::size_t index = 0; index < frequencies.size(); ++index) {
        const double frequency = frequencies[index];
        const bool hasExcitation = expandable[index]
            || fastsweep::hasLosslessExcitation(project_, portModeSolver_, *affine_, frequency);
        const auto field = hasExcitation ? model_.reconstructField(frequency) : Vector(affine_->K.size());
        auto sample = fastsweep::losslessResiduals(project_, portModeSolver_, *affine_,
            frequency, field, polynomialAt(frequency));
        if (!sample.zeroRhs) {
            const double relative = sample.trueRelative.value_or(std::numeric_limits<double>::infinity());
            maxRelativeResidual_ = std::max(maxRelativeResidual_, relative);
            if (relative > options_.trueResidualTolerance) {
                unmetFrequenciesHz_.push_back(frequency);
                const bool unused = std::find(expansions.begin(), expansions.end(), frequency) == expansions.end();
                if (expandable[index] && unused && relative > worstCandidate) {
                    next = frequency;
                    worstCandidate = relative;
                }
            }
        }
        residualSamples_.push_back(sample);
    }
    adaptiveConverged_ = unmetFrequenciesHz_.empty();
    if (adaptiveConverged_) {
        engineeringStopReason_ = "true_residual_tolerance";
        return std::nullopt;
    }
    if (expansions.size() >= static_cast<std::size_t>(options_.expansionPointCount)) {
        engineeringStopReason_ = "expansion_budget_exhausted";
        return std::nullopt;
    }
    if (!next) engineeringStopReason_ = "no_eligible_unmet_frequency";
    return next;
}

}  // namespace fem::sweep
