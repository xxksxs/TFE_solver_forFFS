#pragma once

#include "bpfem/core/VectorFitModel.hpp"
#include "bpfem/fastsweep/VectorFitDiagnostics.hpp"

#include <vector>

namespace fem::sweep::vf {

// Compare every complex response in a held-out full S matrix.
void checkAccuracy(const fastsweep::VectorFitModel& model,
                   const std::vector<SParameterMatrixPoint>& samples,
                   fastsweep::VectorFitDiagnostics& fit);

}  // namespace fem::sweep::vf
