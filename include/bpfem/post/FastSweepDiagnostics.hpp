#pragma once
#include "bpfem/core/AlpsAdaptivity.hpp"

#include "bpfem/core/Types.hpp"
#include "bpfem/post/MomentDiagnostics.hpp"
#include "bpfem/post/VectorFitDiagnostics.hpp"

#include <complex>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace fem::fastsweep {

struct SweepResidualSample {
    double frequencyHz = 0.0;
    std::optional<double> trueRelative;
    std::optional<double> trueAbsolute;
    std::optional<double> taylorRelative;
    bool zeroRhs = false;
    bool nearCutoff = false;
};

// Use the infinity norm on both sides of the compact power-wave equation.
// A zero right-hand side has an absolute residual only.
SweepResidualSample modalResidualSample(double frequencyHz, bool nearCutoff,
    const std::vector<std::complex<double>>& image, const std::vector<std::complex<double>>& rhs);

// Keep existing field names available to callers and schema-1 readers.
struct FastSweepDiagnostics : PadeDiagnostics, WcaweDiagnostics, LanczosDiagnostics {
    std::optional<AlpsPortReport> alpsPortFit;
    std::optional<AlpsBandReport> alpsEigenSelection;
    std::string algorithm;
    std::vector<double> expansionFrequenciesHz;
    std::string model;
    std::vector<int> localOrders;
    std::string stoppingReason;
    // Historical strategy-specific indicator. It may refer to a surrogate.
    double maximumRelativeResidual = -1.0;
    // Peak over the available physical samples; independent of that indicator.
    std::optional<double> maximumSampledTrueRelative() const noexcept;
    std::optional<double> trueResidualTolerance;
    std::optional<bool> trueResidualWithinTolerance;
    std::vector<SweepResidualSample> residualSamples;
    std::vector<double> unmetFrequenciesHz;
    double fullMomentProjectionError = -1.0;
    int requestedOrder = 0;
    int romDimension = 0;
    int retainedColumns = 0;
    int deflatedColumns = 0;
    double basisOrthogonalityError = 0.0;
    std::uint64_t factorizedRhsSolveCount = 0;
    std::uint64_t factorizedSolveCallCount = 0;
    std::uint64_t batchRhsMax = 0;
    double orthogonalizationSec = 0.0;
    bool reducedSolveSucceeded = true;
    // Positive outgoing-power excess over tested unit incident columns.
    // This is not a bound on coherent excitations (that requires sigma_max).
    std::optional<double> maxPassivityError;
    // Maximum |sum |S_ij|^2 - 1|. Only a conservation test for complete, lossless columns.
    std::optional<double> maxPowerDeviation;
    void observeTwoPortPower(const std::vector<SParameterPoint>& points);
    int lanczosBlockSteps = 0;
    int initialBlockWidth = 0;
    std::vector<int> retainedBlockWidths;
    std::size_t reducedFactorizationCount = 0;
    std::size_t reducedRhsSolveCount = 0;
    // Entrywise maxima of S - S^T and S^H S - I over the reported grid.
    std::optional<double> maxReciprocityError, maxReciprocityErrorHz;
    std::optional<double> maxUnitarityError, maxUnitarityErrorHz;
    std::optional<double> maxSingularValue, maxSingularValueHz;
    bool singularValueFailed = false;
    void observeFullMatrix(const SParameterMatrixPoint& point, std::size_t n);
    int convergedRitzCount = 0;
    std::vector<double> ritzFrequenciesHz;
    std::vector<double> ritzResiduals;
    // Common statistics only. Each strategy owns its backend counts and acceptance policy.
    // Full-order columns share the system dimension. Merge only their
    // per-frequency diagnostics, without summing shared model dimensions.
    void mergeResiduals(const FastSweepDiagnostics& column);
    void mergeColumn(const FastSweepDiagnostics& column);
    void observeColumnPower(const std::vector<std::complex<double>>& values, std::size_t channels,
                            std::size_t incident = 0);
    std::optional<VectorFitDiagnostics> vectorFit;
};

// Return positive excess of the reported outgoing power over incident power.
double maxPassivityError(const std::vector<SParameterPoint>& points);

// Record the final ROM's residuals against a reporting tolerance.
void assessTrueResidual(FastSweepDiagnostics& diagnostics,
                        const std::vector<double>& frequencies,
                        double tolerance);

// 将 fast-sweep 诊断结构写成 JSON 文件。
bool writeDiagnosticsJson(const std::filesystem::path& path,
                          const FastSweepDiagnostics& diagnostics);

}  // namespace fem::fastsweep
