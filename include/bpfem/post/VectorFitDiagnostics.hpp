#pragma once

#include <complex>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <vector>

namespace fem::fastsweep {

struct VectorFitProbeEvent {
    std::string kind;
    std::optional<double> frequencyHz;
    std::optional<double> maximumErrorRatio;
    bool zeroToleranceExceeded = false;
};

struct VectorFitProbeDiagnostics {
    std::vector<double> controlFrequenciesHz;
    std::vector<double> modelTrainingFrequenciesHz;
    std::vector<VectorFitProbeEvent> events;
    int solveBudget = 0;
    int fullSolveCount = 0;
    int promotionCount = 0;
    double maxGapLimitHz = 0.0;
    double maxGapHz = 0.0;
    std::uint64_t minimumRemainingCoveragePoints = 0;
    bool coverageSatisfied = false;
    bool rankSatisfied = false;
    bool controlsSatisfied = false;
    std::size_t denominatorRank = 0;
    std::size_t denominatorColumns = 0;
    std::size_t residueRank = 0;
    std::size_t residueColumns = 0;
    std::string assessment = "unmet";
};

struct VectorFitDiagnostics {
    std::string samplingMode = "fixed";
    int trainingBudget = 0;
    std::string samplingStopReason = "fixed_training_complete";
    int modelFits = 0;
    std::vector<double> trainingFrequenciesHz;
    std::vector<double> validationFrequenciesHz;
    std::vector<std::complex<double>> poles;
    double frequencyScaleHz = 0.0;
    int requestedPoleCount = 0;
    int iterations = 0;
    bool polesConverged = false;
    std::string accuracy = "not_evaluated";
    double absoluteTolerance = 0.0;
    double relativeTolerance = 0.0;
    std::optional<double> maximumAbsoluteError;
    std::optional<double> relativeFrobenius;
    double maximumSampleRelativeResidual = 0.0;
    double assemblySec = 0.0;
    double solveSec = 0.0;
    double trainingSamplingSec = 0.0;
    double modelBuildSec = 0.0;
    double validationSec = 0.0;
    std::string slopeMode;
    std::size_t slopeCount = 0;
    double slopeSec = 0.0;
    double slopeLengthHz = 0.0;
    std::optional<VectorFitProbeDiagnostics> probe;
};

}  // namespace fem::fastsweep
