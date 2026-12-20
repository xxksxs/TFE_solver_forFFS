#include "bpfem/sweep/vf/VfProbeSampling.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <limits>
#include <set>
#include <stdexcept>
#include <utility>

namespace fem::sweep {
namespace {

using Point = SParameterMatrixPoint;
using Samples = std::vector<Point>;

double interpolate(double left, double right, double fraction) {
    return left + (right - left) * fraction;
}

bool indistinguishable(double first, double second, double scale) {
    return first == second || std::abs(first / scale - second / scale)
        <= 4.0 * std::numeric_limits<double>::epsilon();
}

bool occupied(double frequency, const std::set<double>& reserved, double scale) {
    const auto right = reserved.lower_bound(frequency);
    return (right != reserved.end() && indistinguishable(*right, frequency, scale))
        || (right != reserved.begin() && indistinguishable(*std::prev(right), frequency, scale));
}

std::optional<double> availableNear(double left, double right, double target,
                                     const std::set<double>& reserved, double scale) {
    const auto valid = [&](double f) { return f > left && f < right && !occupied(f, reserved, scale); };
    if (valid(target)) return target;
    const double step = (8.0 * std::numeric_limits<double>::epsilon()) * scale;
    for (int stepNumber = 1; stepNumber <= 4; ++stepNumber) {
        const double offset = step * stepNumber;
        if (valid(target - offset)) return target - offset;
        if (valid(target + offset)) return target + offset;
    }
    return std::nullopt;
}

void insertSorted(Samples& samples, const Point& point) {
    const auto place = std::lower_bound(samples.begin(), samples.end(), point.frequencyHz,
                                      [](const Point& sample, double f) { return sample.frequencyHz < f; });
    samples.insert(place, point);
}

std::vector<double> seedGrid(const VfProbeSamplingConfig& config) {
    std::vector<double> points(config.seedCount);
    points.front() = config.lowHz;
    points.back() = config.highHz;
    const double pi = std::acos(-1.0);
    for (std::size_t i = 1; i + 1 < points.size(); ++i) {
        const double fraction = static_cast<double>(i) / static_cast<double>(points.size() - 1);
        const double node = config.chebyshev ? 0.5 * (1.0 - std::cos(pi * fraction)) : fraction;
        points[i] = interpolate(config.lowHz, config.highHz, node);
    }
    return points;
}

std::vector<double> reserveBlindGrid(const VfProbeSamplingConfig& config, std::set<double>& reserved) {
    std::vector<double> points;
    points.reserve(config.blindCount);
    for (std::size_t i = 0; i < config.blindCount; ++i) {
        const auto divide = [&](double offset) {
            return interpolate(config.lowHz, config.highHz,
                               (static_cast<double>(i) + offset) / static_cast<double>(config.blindCount));
        };
        for (const double fraction : {1.0 / 3.0, 2.0 / 3.0, 0.5}) {
            const double f = divide(fraction);
            if (f > divide(0.0) && f < divide(1.0) && !occupied(f, reserved, config.highHz)) {
                points.push_back(f);
                reserved.insert(f);
                break;
            }
        }
        if (points.size() != i + 1) {
            throw std::invalid_argument("VF adaptive-probe cannot represent distinct blind frequencies");
        }
    }
    return points;
}

struct Error {
    bool pass = true;
    bool zeroToleranceExceeded = false;
    double ratio = 0.0;
    double maximumAbsolute = 0.0;
    double errorNorm = 0.0;
    double referenceNorm = 0.0;
};

bool finite(std::complex<double> z) { return std::isfinite(z.real()) && std::isfinite(z.imag()); }

Error testModel(const VfProbeModel& model, const Point& truth, const VfProbeSamplingConfig& config) {
    const auto prediction = model.evaluate(truth.frequencyHz);
    if (prediction.size() != truth.values.size()) {
        throw std::runtime_error("VF adaptive-probe model returned the wrong matrix size");
    }
    Error errors;
    for (std::size_t i = 0; i < prediction.size(); ++i) {
        const double difference = std::abs(prediction[i] - truth.values[i]);
        const double reference = std::abs(truth.values[i]);
        if (!std::isfinite(difference) || !std::isfinite(reference)) {
            throw std::runtime_error("VF adaptive-probe complex S error is not finite");
        }
        const double tolerance = config.absoluteTolerance + config.relativeTolerance * reference;
        const bool zeroExceeded = tolerance == 0.0 && difference > 0.0;
        const double ratio = zeroExceeded ? std::numeric_limits<double>::infinity()
            : tolerance == 0.0 ? 0.0 : difference / tolerance;
        errors.pass = errors.pass && difference <= tolerance;
        errors.zeroToleranceExceeded = errors.zeroToleranceExceeded || zeroExceeded;
        errors.ratio = std::max(errors.ratio, ratio);
        errors.maximumAbsolute = std::max(errors.maximumAbsolute, difference);
        errors.errorNorm = std::hypot(errors.errorNorm, difference);
        errors.referenceNorm = std::hypot(errors.referenceNorm, reference);
    }
    return errors;
}

void record(fastsweep::VectorFitProbeDiagnostics& diagnostics, std::string kind,
            std::optional<double> frequency = std::nullopt, const Error* error = nullptr) {
    diagnostics.events.push_back({std::move(kind), frequency,
        error && std::isfinite(error->ratio) ? std::optional<double>{error->ratio} : std::nullopt,
        error && error->zeroToleranceExceeded});
}

void assessCoverage(const std::set<double>& observed, const VfProbeSamplingConfig& config,
                    fastsweep::VectorFitProbeDiagnostics& diagnostics) {
    diagnostics.maxGapHz = 0.0;
    diagnostics.minimumRemainingCoveragePoints = 0;
    for (auto right = std::next(observed.begin()); right != observed.end(); ++right) {
        const double width = *right - *std::prev(right);
        diagnostics.maxGapHz = std::max(diagnostics.maxGapHz, width);
        const double missing = std::max(0.0, std::ceil(width / config.maxGapHz) - 1.0);
        const auto room = std::numeric_limits<std::uint64_t>::max() - diagnostics.minimumRemainingCoveragePoints;
        diagnostics.minimumRemainingCoveragePoints += missing >= static_cast<double>(room)
            ? room : static_cast<std::uint64_t>(missing);
    }
    diagnostics.coverageSatisfied = diagnostics.maxGapHz <= config.maxGapHz;
}

struct Candidate {
    double frequency = 0.0;
    double width = 0.0;
    double score = 0.0;
};

bool better(const Candidate& candidate, const std::optional<Candidate>& best) {
    if (!best || candidate.score != best->score) return !best || candidate.score > best->score;
    if (candidate.width != best->width) return candidate.width > best->width;
    return candidate.frequency < best->frequency;
}

std::size_t trainingInterval(const Samples& training, double frequency) {
    return static_cast<std::size_t>(std::upper_bound(training.begin(), training.end(), frequency,
        [](double f, const Point& point) { return f < point.frequencyHz; }) - training.begin());
}

std::optional<Candidate> widestGap(const std::set<double>& observed, const std::set<double>& reserved,
                                   const VfProbeSamplingConfig& config, bool useGapLimit,
                                   const Samples& training, std::optional<std::size_t> avoidInterval = std::nullopt) {
    std::optional<Candidate> best;
    for (auto right = std::next(observed.begin()); right != observed.end(); ++right) {
        const double leftHz = *std::prev(right);
        const double rightHz = *right;
        const double width = rightHz - leftHz;
        const double parts = useGapLimit ? std::ceil(width / config.maxGapHz) : 2.0;
        if (useGapLimit && width <= config.maxGapHz) continue;
        const double fraction = std::isfinite(parts) ? std::floor(parts / 2.0) / parts : 0.5;
        const auto f = availableNear(leftHz, rightHz, interpolate(leftHz, rightHz, fraction), reserved, config.highHz);
        if (!f || (avoidInterval && trainingInterval(training, *f) == *avoidInterval)) continue;
        const Candidate candidate{*f, width, width};
        if (better(candidate, best)) best = candidate;
    }
    return best;
}

std::optional<double> modelDifference(double f, const VfProbeModel& main, const VfProbeModel& auxiliary,
                                      const VfProbeSamplingConfig& config) {
    const auto primary = main.evaluate(f);
    std::vector<std::complex<double>> secondary;
    try {
        secondary = auxiliary.evaluate(f);
    } catch (const std::runtime_error&) {
        return std::nullopt;
    }
    if (primary.size() != config.matrixChannels || secondary.size() != primary.size()) return std::nullopt;
    double score = 0.0;
    for (std::size_t i = 0; i < primary.size(); ++i) {
        const double difference = std::abs(primary[i] - secondary[i]);
        const double magnitude = std::max(std::abs(primary[i]), std::abs(secondary[i]));
        if (!std::isfinite(difference) || !std::isfinite(magnitude)) return std::nullopt;
        const double floor = std::numeric_limits<double>::epsilon() * std::max(1.0, magnitude);
        const double scale = std::max(floor, config.absoluteTolerance + config.relativeTolerance * magnitude);
        score = std::max(score, difference / scale);
    }
    return score;
}

std::optional<Candidate> disagreementPoint(const std::set<double>& observed, const std::set<double>& reserved,
    const VfProbeModel& model, const VfProbeModel& auxiliary, const VfProbeSamplingConfig& config) {
    std::optional<Candidate> best;
    double refineLeft = 0.0;
    double refineRight = 0.0;
    const auto inspect = [&](double f, double width) {
        if (occupied(f, reserved, config.highHz)) return false;
        const auto error = modelDifference(f, model, auxiliary, config);
        if (!error) return false;
        const Candidate candidate{f, width, *error};
        if (!better(candidate, best)) return false;
        best = candidate;
        return true;
    };
    for (auto right = std::next(observed.begin()); right != observed.end(); ++right) {
        const double leftHz = *std::prev(right);
        const double rightHz = *right;
        const double width = rightHz - leftHz;
        for (int node = 1; node < 10; ++node) {
            const double f = interpolate(leftHz, rightHz, node / 10.0);
            if (inspect(f, width)) {
                refineLeft = interpolate(leftHz, rightHz, (node - 1) / 10.0);
                refineRight = interpolate(leftHz, rightHz, (node + 1) / 10.0);
            }
        }
    }
    if (best) {
        const double width = best->width;
        for (int node = 1; node < 10; ++node) inspect(interpolate(refineLeft, refineRight, node / 10.0), width);
    }
    return best;
}

struct Control {
    bool disagreement = false;
    bool promoted = false;
};

struct ControlAssessment {
    bool hasCoverage = false;
    bool hasDisagreement = false;
    bool separateIntervals = false;
    std::optional<std::size_t> coverageInterval;
    std::optional<std::size_t> failedIndex;
    Error worstFailure;
};

ControlAssessment assessControls(const std::vector<Control>& metadata, const VfProbeSamplingResult& result,
                                 const VfProbeSamplingConfig& config) {
    ControlAssessment assessment;
    std::optional<std::size_t> firstInterval;
    for (std::size_t i = 0; i < metadata.size(); ++i) {
        if (metadata[i].promoted) continue;
        const auto& probe = result.controls[i];
        const auto errors = testModel(*result.model, probe, config);
        if (!errors.pass) {
            if (!assessment.failedIndex || errors.ratio > assessment.worstFailure.ratio
                || (errors.ratio == assessment.worstFailure.ratio
                    && probe.frequencyHz < result.controls[*assessment.failedIndex].frequencyHz)) {
                assessment.failedIndex = i;
                assessment.worstFailure = errors;
            }
            continue;
        }
        const auto interval = trainingInterval(result.training, probe.frequencyHz);
        if (!firstInterval) firstInterval = interval;
        else if (interval != *firstInterval) assessment.separateIntervals = true;
        if (metadata[i].disagreement) {
            assessment.hasDisagreement = true;
        } else {
            assessment.hasCoverage = true;
            if (!assessment.coverageInterval) assessment.coverageInterval = interval;
        }
    }
    return assessment;
}

void validateConfiguration(const VfProbeSamplingConfig& config) {
    if (!(config.lowHz > 0.0 && config.highHz > config.lowHz) || !std::isfinite(config.highHz)
        || !std::isfinite(config.maxGapHz) || config.maxGapHz <= 0.0 || config.seedCount < 2
        || config.blindCount == 0 || config.solveBudget <= 0 || config.matrixChannels == 0
        || config.poleCount <= 0 || config.minimumTrainingCount < 2
        || !std::isfinite(config.absoluteTolerance) || config.absoluteTolerance < 0.0
        || !std::isfinite(config.relativeTolerance) || config.relativeTolerance < 0.0) {
        throw std::invalid_argument("Invalid VF adaptive-probe band, seed, gap, budget, model order or tolerance");
    }
    const auto budget = static_cast<std::size_t>(config.solveBudget);
    if (config.blindCount >= budget || budget - config.blindCount < std::max(config.seedCount, config.minimumTrainingCount)) {
        throw std::invalid_argument("VF adaptive-probe budget cannot cover the training minimum and reserved blind solves");
    }
}

}  // namespace

void runVfProbeSampling(const VfProbeSamplingConfig& config, const VfProbeCallbacks& callbacks,
                        VfProbeSamplingResult& result) {
    // The caller can inspect partial evidence if a callback throws. Never
    // count another sweep's solves or publish its frozen model in this run.
    result = {};
    validateConfiguration(config);
    const auto seeds = seedGrid(config);
    std::set<double> reserved;
    for (const double f : seeds) {
        if (occupied(f, reserved, config.highHz)) {
            throw std::invalid_argument("VF adaptive-probe cannot represent distinct seed frequencies");
        }
        reserved.insert(f);
    }
    const auto blindFrequencies = reserveBlindGrid(config, reserved);
    if (callbacks.validate) callbacks.validate({reserved.begin(), reserved.end()});

    auto& diagnostics = result.diagnostics;
    diagnostics.solveBudget = config.solveBudget;
    diagnostics.maxGapLimitHz = config.maxGapHz;
    const int workingBudget = config.solveBudget - static_cast<int>(config.blindCount);
    std::set<double> observed;
    const auto checked = [&](double f, SParameterMatrixPoint point) {
        ++diagnostics.fullSolveCount;
        if (point.frequencyHz != f || point.values.size() != config.matrixChannels
            || !std::all_of(point.values.begin(), point.values.end(), finite)) {
            throw std::runtime_error("Invalid VF adaptive-probe full-order sample");
        }
        return point;
    };
    const auto sample = [&](double f, bool blind = false) { return checked(f, callbacks.sample(f, blind)); };
    for (const double f : seeds) {
        result.training.push_back(sample(f));
        observed.insert(f);
        record(diagnostics, "seed", f);
    }

    std::vector<Control> controls;
    std::size_t fitAttemptTrainingCount = 0;
    bool auxiliaryAttempted = false;
    std::optional<VfProbeModel> auxiliary;
    while (true) {
        if (result.training.size() >= config.minimumTrainingCount && fitAttemptTrainingCount != result.training.size()) {
            fitAttemptTrainingCount = result.training.size();
            auto candidate = callbacks.fit(result.training, config.poleCount);
            if (candidate) {
                result.model = std::move(candidate);
                diagnostics.modelTrainingFrequenciesHz.clear();
                for (const auto& point : result.training) {
                    diagnostics.modelTrainingFrequenciesHz.push_back(point.frequencyHz);
                }
            }
            auxiliary.reset();
            auxiliaryAttempted = false;
        }
        assessCoverage(observed, config, diagnostics);
        diagnostics.rankSatisfied = result.model && result.model->fullRank
            && diagnostics.modelTrainingFrequenciesHz.size() == result.training.size();
        diagnostics.controlsSatisfied = false;

        if (!diagnostics.rankSatisfied) {
            if (diagnostics.fullSolveCount >= workingBudget) break;
            std::set<double> trainingFrequencies;
            for (const auto& point : result.training) trainingFrequencies.insert(point.frequencyHz);
            const auto candidate = widestGap(trainingFrequencies, reserved, config, false, result.training);
            if (!candidate) break;
            const double f = candidate->frequency;
            insertSorted(result.training, sample(f));
            observed.insert(f);
            reserved.insert(f);
            record(diagnostics, "rank_bootstrap", f);
            continue;
        }

        const auto control = assessControls(controls, result, config);
        if (control.failedIndex) {
            const auto i = *control.failedIndex;
            controls[i].promoted = true;
            const auto& point = result.controls[i];
            insertSorted(result.training, point);
            ++diagnostics.promotionCount;
            record(diagnostics, "promote", point.frequencyHz, &control.worstFailure);
            continue;
        }

        if (diagnostics.coverageSatisfied && control.hasCoverage && !auxiliaryAttempted && config.poleCount > 2) {
            auxiliaryAttempted = true;
            auto candidate = callbacks.fit(result.training, config.poleCount - 2);
            if (candidate && candidate->fullRank) auxiliary = std::move(candidate);
        }
        diagnostics.controlsSatisfied = control.hasCoverage && (control.hasDisagreement
            || ((!auxiliary && (auxiliaryAttempted || config.poleCount <= 2)) && control.separateIntervals));
        if (diagnostics.coverageSatisfied && diagnostics.controlsSatisfied) {
            result.stopReason = "tolerance_met";
            break;
        }
        const bool budgetSpent = diagnostics.fullSolveCount >= workingBudget;
        if (budgetSpent && !(diagnostics.coverageSatisfied && control.separateIntervals && auxiliary)) break;

        std::optional<Candidate> candidate;
        bool disagreement = false;
        if (!diagnostics.coverageSatisfied) {
            candidate = widestGap(observed, reserved, config, true, result.training);
        } else if (!control.hasCoverage) {
            candidate = widestGap(observed, reserved, config, false, result.training);
        } else if (auxiliary) {
            candidate = disagreementPoint(observed, reserved, *result.model, *auxiliary, config);
            disagreement = candidate.has_value();
            if (!candidate) {
                auxiliary.reset();
                if (control.separateIntervals) {
                    diagnostics.controlsSatisfied = true;
                    result.stopReason = "tolerance_met";
                    break;
                }
            }
        }
        if (!candidate && diagnostics.coverageSatisfied && control.hasCoverage && !auxiliary) {
            candidate = widestGap(observed, reserved, config, false, result.training, control.coverageInterval);
        }
        if (!candidate || budgetSpent) break;

        const double f = candidate->frequency;
        observed.insert(f);
        reserved.insert(f);
        auto point = [&] {
            if (!callbacks.sampleControl) return sample(f);
            std::optional<double> nextFrequency;
            fastsweep::VectorFitProbeDiagnostics coverageAfterSample;
            assessCoverage(observed, config, coverageAfterSample);
            if (diagnostics.fullSolveCount + 1 < workingBudget && coverageAfterSample.coverageSatisfied) {
                const auto next = widestGap(observed, reserved, config, false, result.training);
                if (next) nextFrequency = next->frequency;
            }
            const auto failed = [&](const SParameterMatrixPoint& candidatePoint) {
                // Validate the data before evaluating its fit error inside the callback.
                if (candidatePoint.frequencyHz != f || candidatePoint.values.size() != config.matrixChannels) {
                    throw std::runtime_error("Invalid VF adaptive-probe control matrix");
                }
                return !testModel(*result.model, candidatePoint, config).pass;
            };
            return checked(f, callbacks.sampleControl(f, *result.model, result.training, nextFrequency, failed));
        }();
        auto errors = testModel(*result.model, point, config);
        controls.push_back({disagreement, false});
        result.controls.push_back(std::move(point));
        diagnostics.controlFrequenciesHz.push_back(f);
        record(diagnostics, disagreement ? "disagreement" : "coverage", f, &errors);
    }

    if (result.stopReason.empty()) {
        result.stopReason = diagnostics.fullSolveCount >= workingBudget ? "solve_budget_exhausted" : "candidate_exhausted";
    }
    if (!result.model) return;
    record(diagnostics, "freeze");
    double errorNorm = 0.0;
    double referenceNorm = 0.0;
    double maxError = 0.0;
    for (const double f : blindFrequencies) {
        result.blind.push_back(sample(f, true));
        const auto error = testModel(*result.model, result.blind.back(), config);
        record(diagnostics, "blind", f, &error);
        if (!error.pass) result.blindAccuracy = "unmet";
        errorNorm = std::hypot(errorNorm, error.errorNorm);
        referenceNorm = std::hypot(referenceNorm, error.referenceNorm);
        maxError = std::max(maxError, error.maximumAbsolute);
    }
    if (result.blindAccuracy == "not_evaluated") result.blindAccuracy = "met";
    result.maximumBlindAbsoluteError = maxError;
    if (referenceNorm > 0.0) result.blindRelativeFrobenius = errorNorm / referenceNorm;
    if (diagnostics.rankSatisfied && diagnostics.coverageSatisfied && diagnostics.controlsSatisfied
        && result.blindAccuracy == "met") diagnostics.assessment = "met";
}

}  // namespace fem::sweep
