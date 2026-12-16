#pragma once
#include "bpfem/sweep/ISweepStrategy.hpp"

namespace fem::sweep {
SweepResult runModalDirect(const std::vector<double>& frequencies, const SweepContext& ctx);
}  // namespace fem::sweep
