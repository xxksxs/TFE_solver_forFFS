#pragma once

#include "bpfem/sweep/vf/VectorFitting.hpp"
#include "bpfem/sweep/ISweepStrategy.hpp"

namespace fem::sweep {

enum class VfSamplingMode { Fixed, Adaptive, AdaptiveProbe };

struct VfProbeOptions {
    int seedCount = 0;
    bool chebyshev = false;
    double maxGapHz = 0.0;
    int solveBudget = 0;
};

struct VfOptions {
    fastsweep::VectorFittingOptions fit;
    int trainingPoints = 13;
    int validationPoints = 6;
    VfSamplingMode samplingMode = VfSamplingMode::Fixed;
    VfProbeOptions probe;
    std::string diagnostic;
    std::string slopeMode;
    double absoluteTolerance = 1.0e-4;
    double relativeTolerance = 1.0e-2;
};

class VfSweep final : public ISweepStrategy {
public:
    explicit VfSweep(VfOptions options) : options_(options) {}

    SweepResult run(const std::vector<double>& frequencies, const SweepContext& ctx) override;
    const char* name() const override { return "vf"; }

private:
    VfOptions options_;
};

}  // namespace fem::sweep
