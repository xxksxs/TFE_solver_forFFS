#include "VfOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace fem::sweep::vf {

void requireDistinctFrequencies(const std::vector<double>& frequencies) {
    if (std::adjacent_find(frequencies.begin(), frequencies.end(),
            [](double left, double right) { return !(left < right); })
        != frequencies.end()) {
        throw std::invalid_argument("VF frequency grid cannot represent distinct increasing samples");
    }
}

std::vector<double> trainingGrid(double low, double high, std::size_t count) {
    std::vector<double> points(count);
    points.front() = low;
    points.back() = high;
    for (std::size_t i = 1; i + 1 < count; ++i) {
        points[i] = low + (high - low) * (static_cast<double>(i) / static_cast<double>(count - 1));
    }
    return points;
}

std::vector<double> validationGrid(double low, double high, std::size_t intervals, std::size_t count) {
    if (count == 0) return {};
    // Choose evenly spread midpoints of a refinement of the training grid.
    // The midpoints are interior to the original intervals even when count > intervals.
    const std::size_t slots = intervals * (1 + (count - 1) / intervals);
    std::vector<double> points;
    points.reserve(count);
    for (std::size_t i = 0; i < count; ++i) {
        const double fraction = (static_cast<double>(i) + 0.5) / static_cast<double>(count);
        const auto slot = static_cast<std::size_t>(fraction * static_cast<double>(slots));
        points.push_back(low + (high - low)
            * ((static_cast<double>(slot) + 0.5) / static_cast<double>(slots)));
    }
    return points;
}

void checkAccuracy(const fastsweep::VectorFitModel& model,
                   const std::vector<SParameterMatrixPoint>& samples,
                   fastsweep::VectorFitDiagnostics& fit) {
    fit.accuracy = "not_evaluated";
    fit.maximumAbsoluteError.reset();
    fit.relativeFrobenius.reset();
    if (samples.empty()) return;

    double errorNorm = 0.0;
    double referenceNorm = 0.0;
    double maximum = 0.0;
    bool met = true;
    for (const auto& sample : samples) {
        if (sample.values.size() != model.directTerms().size()) {
            throw std::invalid_argument("VF held-out matrix channel count mismatch");
        }
        const auto prediction = model.evaluate(sample.frequencyHz);
        for (std::size_t i = 0; i < prediction.size(); ++i) {
            const double absoluteError = std::abs(prediction[i] - sample.values[i]);
            const double reference = std::abs(sample.values[i]);
            if (!std::isfinite(absoluteError) || !std::isfinite(reference)) {
                throw std::runtime_error("VF held-out complex S error is not finite");
            }
            const double tolerance = fit.absoluteTolerance + fit.relativeTolerance * reference;
            maximum = std::max(maximum, absoluteError);
            errorNorm = std::hypot(errorNorm, absoluteError);
            referenceNorm = std::hypot(referenceNorm, reference);
            if (absoluteError > tolerance) met = false;
        }
    }
    fit.maximumAbsoluteError = maximum;
    fit.accuracy = met ? "met" : "unmet";
    if (referenceNorm > 0.0) fit.relativeFrobenius = errorNorm / referenceNorm;
}

namespace {

// Select a midpoint with room on both sides, even when the validation grid
// contains the midpoint of the full training interval.
std::optional<double> unreservedMidpoint(
    double left, double right, const std::vector<double>& validation) {
    std::optional<double> best;
    double widest = 0.0;
    const auto consider = [&](double low, double high) {
        const double width = high - low;
        const double middle = low + 0.5 * width;
        if (width > widest && low < middle && middle < high) {
            widest = width;
            best = middle;
        }
    };
    for (auto point = std::upper_bound(validation.begin(), validation.end(), left);
         point != validation.end() && *point < right; ++point) {
        consider(left, *point);
        left = *point;
    }
    consider(left, right);
    return best;
}

double intervalModelDifference(double left, double right,
                               const fastsweep::VectorFitModel& current,
                               const fastsweep::VectorFitModel& previous,
                               const fastsweep::VectorFitDiagnostics& fit) {
    // Three-point Gauss-Legendre weights divided by two give the mean
    // squared error on this interval. Score the worst matrix channel.
    constexpr std::array<double, 3> nodes{-0.7745966692414834, 0.0, 0.7745966692414834};
    constexpr std::array<double, 3> weights{5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0};
    std::vector<double> channelErrors;
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const double frequency = left + (right - left) * (0.5 * (1.0 + nodes[i]));
        const auto currentValues = current.evaluate(frequency);
        const auto previousValues = previous.evaluate(frequency);
        channelErrors.resize(currentValues.size());
        for (std::size_t channel = 0; channel < currentValues.size(); ++channel) {
            const double magnitude = std::max(std::abs(currentValues[channel]), std::abs(previousValues[channel]));
            const double floor = std::numeric_limits<double>::epsilon() * std::max(1.0, magnitude);
            const double scale = std::max(floor, fit.absoluteTolerance + fit.relativeTolerance * magnitude);
            const double error = std::abs(currentValues[channel] - previousValues[channel]) / scale;
            channelErrors[channel] = std::hypot(channelErrors[channel], std::sqrt(weights[i]) * error);
        }
    }
    return *std::max_element(channelErrors.begin(), channelErrors.end());
}

}  // namespace

double nextTrainingFrequency(const fastsweep::VectorFitDiagnostics& fit,
                             const fastsweep::VectorFitModel& current,
                             const std::optional<fastsweep::VectorFitModel>& previous) {
    const bool explore = !previous || fit.modelFits % 3 == 0;
    std::optional<double> selected;
    double bestScore = -1.0;
    double widest = 0.0;
    for (std::size_t i = 1; i < fit.trainingFrequenciesHz.size(); ++i) {
        const double left = fit.trainingFrequenciesHz[i - 1];
        const double right = fit.trainingFrequenciesHz[i];
        const auto candidate = unreservedMidpoint(left, right, fit.validationFrequenciesHz);
        if (!candidate) continue;
        const double width = right - left;
        const double score = explore ? width : intervalModelDifference(left, right, current, *previous, fit);
        if (score > bestScore || (score == bestScore && width > widest)) {
            selected = candidate;
            bestScore = score;
            widest = width;
        }
    }
    if (!selected) {
        throw std::runtime_error("VF cannot represent another distinct training frequency outside the validation grid");
    }
    return *selected;
}

void recordModel(fastsweep::FastSweepDiagnostics& diagnostics, const fastsweep::VectorFitModel& model) {
    auto& fit = *diagnostics.vectorFit;
    fit.poles = model.poles;
    fit.frequencyScaleHz = model.frequencyScaleHz();
    fit.iterations = model.iterations;
    fit.polesConverged = model.converged;
    if (model.poles.empty()) {
        diagnostics.stoppingReason = "constant_response";
    } else {
        diagnostics.stoppingReason = model.converged ? "poles_converged" : "iteration_limit";
    }
}

}  // namespace fem::sweep::vf
