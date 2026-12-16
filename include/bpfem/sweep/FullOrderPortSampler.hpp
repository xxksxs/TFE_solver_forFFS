#pragma once

#include "bpfem/core/FullOrderMatrixSample.hpp"
#include "bpfem/sweep/ISweepStrategy.hpp"

namespace fem::sweep {

// Validates the derivative's model assumptions and returns false near cutoff.
bool fullOrderMatrixDerivativeEligible(const SweepContext& ctx, double frequencyHz);

// Direct matrix output may batch independent incident columns on a backend
// with equivalent solve settings. VF sampling retains the scalar entry below.
FullOrderMatrixSample solveDirectMatrixSample(
    const SweepContext& ctx, double frequencyHz,
    const std::function<void(std::size_t, const SolveResult&)>& onColumn);

// The caller validates matrix ports and frequencies before sampling.
// The callback may observe each checked solve while its field is available.
FullOrderMatrixSample solveFullOrderMatrixSample(
    const SweepContext& ctx, double frequencyHz,
    const std::function<void(std::size_t, const SolveResult&)>& onColumn = {},
    bool requestDerivative = false,
    const std::function<bool(const SParameterMatrixPoint&)>& selectDerivative = {});

}  // namespace fem::sweep
