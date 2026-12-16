#include "bpfem/post/FastSweepDiagnostics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace fem::fastsweep {

namespace {
void mergeWorstResiduals(std::vector<SweepResidualSample>& summary,
                          const std::vector<SweepResidualSample>& column) {
    if (summary.empty()) {
        summary = column;
        return;
    }
    if (summary.size() != column.size()) {
        throw std::invalid_argument("Inconsistent residual grid lengths across S-matrix columns");
    }
    const auto worst = [](const std::optional<double>& lhs, const std::optional<double>& rhs)
        -> std::optional<double> {
        if (!lhs || !rhs || !std::isfinite(*lhs) || !std::isfinite(*rhs)) return std::nullopt;
        return std::max(*lhs, *rhs);
    };
    // Each metric is a separate across-column maximum. The sidecars retain paired samples.
    for (std::size_t i = 0; i < column.size(); ++i) {
        auto& combined = summary[i];
        const auto& sample = column[i];
        if (combined.frequencyHz != sample.frequencyHz) {
            throw std::invalid_argument("Inconsistent residual frequencies across S-matrix columns");
        }
        combined.trueAbsolute = worst(combined.trueAbsolute, sample.trueAbsolute);
        combined.trueRelative = worst(combined.trueRelative, sample.trueRelative);
        combined.taylorRelative = worst(combined.taylorRelative, sample.taylorRelative);
        combined.zeroRhs = combined.zeroRhs && sample.zeroRhs;
        combined.nearCutoff = combined.nearCutoff || sample.nearCutoff;
    }
}
}  // namespace

void FastSweepDiagnostics::mergeColumn(const FastSweepDiagnostics& column) {
    mergeWorstResiduals(residualSamples, column.residualSamples);
    romDimension += column.romDimension;
    retainedColumns += column.retainedColumns;
    deflatedColumns += column.deflatedColumns;
    basisOrthogonalityError = std::max(basisOrthogonalityError, column.basisOrthogonalityError);
    reducedSolveSucceeded = reducedSolveSucceeded && column.reducedSolveSucceeded;
    maxPassivityError = std::max(maxPassivityError, column.maxPassivityError);
    maxPowerDeviation = std::max(maxPowerDeviation, column.maxPowerDeviation);
    maximumRelativeResidual = std::max(maximumRelativeResidual, column.maximumRelativeResidual);
}

void FastSweepDiagnostics::observeColumnPower(const std::vector<std::complex<double>>& values,
                                              std::size_t channels, std::size_t incident) {
    if (channels == 0 || incident >= values.size() / channels) {
        throw std::invalid_argument("Missing S-matrix column for power diagnostics");
    }
    double power = 0.0;
    for (std::size_t i = 0; i < channels; ++i) power += std::norm(values[incident * channels + i]);
    maxPassivityError = std::max(maxPassivityError.value_or(0.0), power - 1.0);
    maxPowerDeviation = std::max(maxPowerDeviation.value_or(0.0), std::abs(power - 1.0));
}

void FastSweepDiagnostics::observeTwoPortPower(const std::vector<SParameterPoint>& points) {
    for (const auto& point : points) {
        const double power = std::norm(point.s11) + std::norm(point.s21);
        if (!std::isfinite(power)) throw std::runtime_error("Non-finite two-port power");
        maxPassivityError = std::max(maxPassivityError.value_or(0.0), power - 1.0);
        maxPowerDeviation = std::max(maxPowerDeviation.value_or(0.0), std::abs(power - 1.0));
    }
}

// Report only positive excess in the two observed responses.
double maxPassivityError(const std::vector<SParameterPoint>& points) {
    double maxError = 0.0;
    for (const auto& point : points) {
        const double s11 = std::abs(point.s11);
        const double s21 = std::abs(point.s21);
        maxError = std::max(
            maxError, s11 * s11 + s21 * s21 - 1.0);
    }
    return maxError;
}

void assessTrueResidual(FastSweepDiagnostics& diagnostics,
                        const std::vector<double>& frequencies,
                        double tolerance) {
    diagnostics.trueResidualTolerance = tolerance;
    diagnostics.unmetFrequenciesHz.clear();
    const auto& samples = diagnostics.residualSamples;
    bool hasValidExcitation = false;
    for (std::size_t index = 0; index < frequencies.size(); ++index) {
        const double frequency = frequencies[index];
        if (index >= samples.size() || samples[index].frequencyHz != frequency
            || !samples[index].trueAbsolute || !std::isfinite(*samples[index].trueAbsolute)) {
            diagnostics.unmetFrequenciesHz.push_back(frequency);
            continue;
        }
        const auto& sample = samples[index];
        if (sample.zeroRhs) continue;
        if (!sample.trueRelative || !std::isfinite(*sample.trueRelative)
            || *sample.trueRelative < 0.0) {
            diagnostics.unmetFrequenciesHz.push_back(frequency);
            continue;
        }
        hasValidExcitation = true;
        if (*sample.trueRelative > tolerance) {
            diagnostics.unmetFrequenciesHz.push_back(frequency);
        }
    }
    diagnostics.trueResidualWithinTolerance = hasValidExcitation
        && diagnostics.unmetFrequenciesHz.empty() && samples.size() == frequencies.size();
}

}  // namespace fem::fastsweep
