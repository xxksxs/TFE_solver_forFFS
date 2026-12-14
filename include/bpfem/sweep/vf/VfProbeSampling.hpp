#pragma once

#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/sweep/vf/VectorFitting.hpp"

#include <functional>
#include <memory>

namespace fem::sweep {

struct VfProbeSamplingConfig {
    double lowHz = 0.0;
    double highHz = 0.0;
    std::size_t seedCount = 0;
    bool chebyshev = false;
    double maxGapHz = 0.0;
    int solveBudget = 0;
    std::size_t blindCount = 0;
    std::size_t minimumTrainingCount = 0;
    std::size_t matrixChannels = 0;
    int poleCount = 0;
    double absoluteTolerance = 0.0;
    double relativeTolerance = 0.0;
};

struct VfProbeModel {
    std::function<std::vector<std::complex<double>>(double)> evaluate;
    bool fullRank = false;
    std::shared_ptr<const fastsweep::VectorFitModel> fitted;
};

struct VfProbeCallbacks {
    std::function<void(const std::vector<double>&)> validate;
    std::function<SParameterMatrixPoint(double, bool)> sample;
    std::function<std::optional<VfProbeModel>(const std::vector<SParameterMatrixPoint>&, int)> fit;
    // Runs during the probe solve, while its fields are still available. A
    // new-value candidate is absent if coverage or budget takes precedence.
    std::function<SParameterMatrixPoint(double, const VfProbeModel&, const std::vector<SParameterMatrixPoint>&,
        std::optional<double>, const std::function<bool(const SParameterMatrixPoint&)>&)> sampleControl;
};

struct VfProbeSamplingResult {
    fastsweep::VectorFitProbeDiagnostics diagnostics;
    std::vector<SParameterMatrixPoint> training;
    std::vector<SParameterMatrixPoint> controls;
    std::vector<SParameterMatrixPoint> blind;
    std::optional<VfProbeModel> model;
    std::string stopReason;
    std::string blindAccuracy = "not_evaluated";
    std::optional<double> maximumBlindAbsoluteError;
    std::optional<double> blindRelativeFrobenius;
};

void runVfProbeSampling(const VfProbeSamplingConfig& config, const VfProbeCallbacks& callbacks,
                        VfProbeSamplingResult& result);

}  // namespace fem::sweep
