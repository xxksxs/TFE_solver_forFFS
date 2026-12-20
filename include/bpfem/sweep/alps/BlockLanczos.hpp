#pragma once

#include <complex>
#include <functional>
#include <string>
#include <vector>

namespace fem::fastsweep {

using AlpsVector = std::vector<std::complex<double>>;
using AlpsBlock = std::vector<AlpsVector>;
using AlpsMultiply = std::function<AlpsVector(const AlpsVector&)>;
using AlpsSolve = std::function<AlpsBlock(const AlpsBlock&)>;

class AlpsBandSelector;
struct BlockLanczosOptions {
    double expansionHz, lowerHz, upperHz;
    int maxSteps;
    double dropTolerance;
    bool adaptive;
    bool selectedRitz = false;
    AlpsBandSelector* band = nullptr;
};

struct BlockLanczosResult {
    AlpsBlock basis;
    std::vector<double> frequenciesHz, residuals;
    int initialBlockWidth = 0;
    // Columns retained per attempted block solve, before Euclidean QR or
    // optional Ritz selection. A trailing zero marks an invariant subspace
    // and does not add to the count of successful expansion steps.
    std::vector<int> retainedBlockWidths;
    int steps = 0;
    int converged = 0;
    int deflated = 0;
    double eigenSeconds = 0.;
    double orthogonalizationSeconds = 0.;
    std::string reason;
};

// Complex symmetric pencil A1 u = lambda A0 u, starts span A0^{-1} ports.
BlockLanczosResult buildBlockLanczos(const AlpsBlock& ports, const AlpsMultiply& A0,
                                    const AlpsMultiply& A1, const AlpsSolve& solve,
                                    const BlockLanczosOptions& options);

}  // namespace fem::fastsweep
