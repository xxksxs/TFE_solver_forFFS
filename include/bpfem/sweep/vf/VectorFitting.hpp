#pragma once

#include "bpfem/core/VectorFitModel.hpp"

#include <complex>
#include <cstddef>
#include <optional>
#include <vector>

namespace fem::fastsweep {

struct VectorFittingOptions {
    // Individual poles, counting both members of a conjugate pair.
    int poleCount = 6;
    int maxIterations = 10;
};

// Sample count required by the projected least-squares dimensions. Numerical
// rank additionally depends on the frequencies and channel responses.
std::size_t minimumVectorFitSamples(int poleCount, std::size_t responseChannels);

VectorFitModel fitVector(const std::vector<SParameterMatrixPoint>& samples,
                         const VectorFittingOptions& options,
                         const std::vector<std::vector<std::complex<double>>>& dSdfPerHz = {},
                         double derivativeLengthHz = 0.0);

struct VfObservationGains {
    double slope = 0.0;
    double newValue = 0.0;
};

std::optional<VfObservationGains> estimateVfObservationGains(
    const VectorFitModel& model, const std::vector<double>& trainingHz, const std::vector<double>& slopesHz,
    double slopeHz, double newHz, const std::vector<double>& scoringHz, double derivativeLengthHz);

}  // namespace fem::fastsweep
