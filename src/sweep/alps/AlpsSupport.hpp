#pragma once

#include "bpfem/core/Logger.hpp"

#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem::sweep::alps {

using Complex = std::complex<double>;
using Vector = std::vector<Complex>;

inline void requireBand(double center, double low, double high) {
    if (!std::isfinite(center) || !std::isfinite(low) || !std::isfinite(high)
        || center <= 0. || low <= 0. || high < low) {
        throw std::invalid_argument("ALPS requires finite positive frequencies and an ordered band");
    }
}

// Both callbacks can return the same wrong size. Comparing them to each other
// alone can certify a Ritz pair in a different space.
inline void requirePencilImages(const Vector& u, const Vector& a0u, const Vector& a1u) {
    if (a0u.size() != u.size() || a1u.size() != u.size())
        throw std::runtime_error("ALPS Ritz image dimension differs from the full vector");
}

// rho = ||A1 u - lambda A0 u|| / (||A1 u|| + |lambda| ||A0 u||).
// A finite numerator divided by an overflowing sum would certify a false zero.
inline double relativeRitzResidual(double residual, double a1, double lambdaAbs, double a0) {
    const double scale = a1 + lambdaAbs * a0;
    if (scale > 0. && std::isfinite(scale)) return residual / scale;
    if (!(scale > 0.) || !std::isfinite(a1) || !std::isfinite(a0) || !std::isfinite(lambdaAbs))
        return std::numeric_limits<double>::quiet_NaN();
    // Common rescaling on overflow only. Divide the larger factor first so that
    // a small multiplier cannot underflow before it meets its large partner.
    constexpr double limit = (std::numeric_limits<double>::max)();
    const double weight = lambdaAbs > a0 ? (lambdaAbs / limit) * a0 : (a0 / limit) * lambdaAbs;
    return (residual / limit) / (a1 / limit + weight);
}

inline void snapshot(Logger* log, const char* stage) {
    if (!log) return;
    const auto memory = queryProcessMemory();
    log->info(std::string("ALPS memory ") + stage + " current_bytes="
              + (memory.currentBytes ? std::to_string(memory.currentBytes) : "unavailable")
              + " peak_bytes=" + (memory.peakBytes ? std::to_string(memory.peakBytes) : "unavailable"));
}

inline void requireAugmentedSize(const Vector& state, std::size_t fullDimension) {
    if (state.size() != fullDimension + 1) {
        throw std::runtime_error("AlpsSweep: invalid augmented state dimension");
    }
}

// 从增广状态中取出完整场分量。
inline Vector fieldPart(const Vector& state, std::size_t fullDimension) {
    requireAugmentedSize(state, fullDimension);
    return Vector(state.begin(), state.begin() + static_cast<std::ptrdiff_t>(fullDimension));
}

}  // namespace fem::sweep::alps
