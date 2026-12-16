#pragma once

#include "bpfem/sweep/mgawe/MgaweSweep.hpp"

namespace fem::sweep::mgawe {

// Explicit modal trace unknowns (6.139), one propagating mode per port.
SweepResult runModalMgawe(const std::vector<double>& frequencies, const SweepContext& ctx,
                          const MgaweOptions& options);

}  // namespace fem::sweep::mgawe
