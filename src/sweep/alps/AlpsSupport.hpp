#pragma once

#include "bpfem/core/Logger.hpp"

#include <complex>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem::sweep::alps {

using Complex = std::complex<double>;
using Vector = std::vector<Complex>;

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
