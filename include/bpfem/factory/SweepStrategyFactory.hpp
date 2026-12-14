#pragma once

#include "bpfem/core/SimulationConfig.hpp"
#include "bpfem/sweep/ISweepStrategy.hpp"

#include <memory>

namespace fem::factory {

// Captures settings by value. The model and solver are supplied only at run time.
std::unique_ptr<sweep::ISweepStrategy> makeSweepStrategy(const Options& options);

}  // namespace fem::factory
