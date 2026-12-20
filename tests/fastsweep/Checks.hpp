#pragma once

#include "Cases.hpp"

#include <cmath>
#include <complex>
#include <stdexcept>

namespace fastsweep_tests {

using Complex = std::complex<double>;

inline void require(bool condition, const char* message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

inline void requireNear(double actual, double expected, double tolerance, const char* message) {
    if (!std::isfinite(tolerance) || !(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(message);
    }
}

inline void requireNear(Complex actual, Complex expected, double tolerance, const char* message) {
    if (!std::isfinite(tolerance) || !(std::abs(actual - expected) <= tolerance)) {
        throw std::runtime_error(message);
    }
}

}  // namespace fastsweep_tests
