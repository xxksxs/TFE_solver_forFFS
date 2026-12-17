#include "bpfem/post/FastSweepDiagnostics.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#ifdef BPFEM_USE_MKL
#include <mkl_lapacke.h>
#endif

namespace fem::fastsweep {

namespace {
#ifdef BPFEM_USE_MKL
std::optional<double> largestSingularValue(const SParameterMatrixPoint& point, std::size_t n) {
    const auto dim = static_cast<lapack_int>(n);
    // LAPACK overwrites the matrix. Keep the reported S parameters untouched.
    std::vector<MKL_Complex16> a;
    a.reserve(point.values.size());
    for (const auto z : point.values) a.push_back({z.real(), z.imag()});
    std::vector<double> singular(n), superb(n);
    MKL_Complex16 unused{};
    const auto status = LAPACKE_zgesvd(LAPACK_COL_MAJOR, 'N', 'N', dim, dim, a.data(), dim,
                                       singular.data(), &unused, 1, &unused, 1, superb.data());
    if (status != 0 || !std::isfinite(singular.front())) return std::nullopt;
    return singular.front();
}
#endif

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

void FastSweepDiagnostics::observeFullMatrix(const SParameterMatrixPoint& point, std::size_t n) {
    const auto& s = point.values;
    if (n == 0 || s.size() / n != n || s.size() % n != 0) {
        throw std::invalid_argument("Expected a complete square S matrix for diagnostics");
    }
    double reciprocity = 0., unitarity = 0.;
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i; j < n; ++j) {
            reciprocity = std::max(reciprocity, std::abs(s[i * n + j] - s[j * n + i]));
            std::complex<double> gram{};
            for (std::size_t k = 0; k < n; ++k) gram += std::conj(s[i * n + k]) * s[j * n + k];
            if (i == j) gram -= 1.;
            unitarity = std::max(unitarity, std::abs(gram));
        }
    }
    const auto record = [&](std::optional<double>& peak, std::optional<double>& hz, double value) {
        if (!peak || value > *peak) {
            peak = value;
            hz = point.frequencyHz;
        }
    };
    record(maxReciprocityError, maxReciprocityErrorHz, reciprocity);
    record(maxUnitarityError, maxUnitarityErrorHz, unitarity);
#ifdef BPFEM_USE_MKL
    if (!singularValueFailed) {
        if (const auto gain = largestSingularValue(point, n)) {
            record(maxSingularValue, maxSingularValueHz, *gain);
        } else {
            // No full-band maximum if SVD failed at any sample.
            singularValueFailed = true;
            maxSingularValue.reset();
            maxSingularValueHz.reset();
        }
    }
#endif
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
