#pragma once

#include "bpfem/core/SimulationConfig.hpp"

#include <stdexcept>

namespace fem {

// The CLI, persisted options and result directories share these stable names.
// Eligibility, physics and the choice of implementation stay in their owners.
struct SweepNames {
    SweepStrategy strategy;
    const char* option;
    const char* directory;
};

inline constexpr SweepNames sweepNames[] = {
    {SweepStrategy::Direct, "direct", "DIRECT"},
    {SweepStrategy::Alps,   "alps",   "ALPS"},
    {SweepStrategy::Awe,    "awe",    "AWE"},
    {SweepStrategy::Gawe,   "gawe",   "GAWE"},
    {SweepStrategy::Mgawe,  "mgawe",  "MGAWE"},
    {SweepStrategy::Wcawe,  "wcawe",  "WCAWE"},
    {SweepStrategy::Vf,     "vf",     "VF"}
};

inline const SweepNames& namesFor(SweepStrategy strategy) {
    for (const auto& names : sweepNames) if (names.strategy == strategy) return names;
    throw std::invalid_argument("Unknown sweep strategy");
}

}  // namespace fem
