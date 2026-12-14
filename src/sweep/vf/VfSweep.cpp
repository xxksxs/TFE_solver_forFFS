#include "bpfem/sweep/vf/VfSweep.hpp"

#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/post/SweepOutput.hpp"
#include "bpfem/post/VfOutput.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"
#include "bpfem/sweep/vf/VfProbeSampling.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <iterator>
#include <limits>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>

namespace fem::sweep {
namespace {

using Clock = std::chrono::steady_clock;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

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

SParameterMatrixPoint sampleFrequency(
    const SweepContext& ctx, double frequency, fastsweep::VectorFitDiagnostics& fit) {
    auto sample = solveFullOrderMatrixSample(ctx, frequency);
    fit.maximumSampleRelativeResidual = std::max(fit.maximumSampleRelativeResidual, sample.worst.residual);
    fit.assemblySec += sample.assembleSec;
    fit.solveSec += sample.solveSec;
    return std::move(sample.point);
}

std::vector<SParameterMatrixPoint> sampleGrid(
    const SweepContext& ctx, const std::vector<double>& frequencies, fastsweep::VectorFitDiagnostics& fit) {
    std::vector<SParameterMatrixPoint> samples;
    samples.reserve(frequencies.size());
    for (const double f : frequencies) {
        samples.push_back(sampleFrequency(ctx, f, fit));
    }
    return samples;
}

SweepResult runFullOrderDiagnostic(const std::vector<double>& frequencies, const SweepContext& ctx,
                                   const std::string& mode) {
    constexpr std::array<double, 3> steps{20e6, 10e6, 5e6};
    const bool derivatives = mode == "derivative";
    std::map<double, bool> requested;
    for (const double f : frequencies) requested.emplace(f, derivatives);
    if (derivatives) {
        for (const double f : frequencies) {
            for (const double h : steps) {
                requested.try_emplace(f - h, false);
                requested.try_emplace(f + h, false);
            }
        }
    }
    std::vector<double> allFrequencies;
    for (const auto& entry : requested) allFrequencies.push_back(entry.first);
    ctx.extractor.validateMatrixPorts(allFrequencies);
    for (const double f : allFrequencies) {
        if (f < ctx.project.sweep.startHz || f > ctx.project.sweep.endHz
            || (derivatives && !fullOrderMatrixDerivativeEligible(ctx, f))) {
            throw std::invalid_argument("VF diagnostic sample is outside the sweep band or inside the cutoff guard");
        }
    }

    const auto start = Clock::now();
    std::map<double, FullOrderMatrixSample> samples;
    const auto ports = ctx.project.ports.size();
    for (const auto& [f, slope] : requested) {
        auto sample = solveFullOrderMatrixSample(ctx, f, {}, slope);
        if (slope && sample.dSdfPerHz.empty()) {
            throw std::runtime_error("VF diagnostic did not produce a finite frequency derivative");
        }
        samples.emplace(f, std::move(sample));
    }
    SweepResult result;
    result.offlineBuildSec = elapsed(start);
    result.lastFrequencyHz = frequencies.back();
    for (const double f : frequencies) {
        const auto& sample = samples.at(f);
        result.matrixPoints.push_back(sample.point);
        if (ctx.onFrequencyStat) ctx.onFrequencyStat(f, sample.assembleSec, sample.solveSec, sample.worst);
    }
    post::VfOutput::writeFullOrder(ctx.outputDirectory, samples, frequencies, steps, ports, derivatives);
    fastsweep::FastSweepDiagnostics diagnostics;
    diagnostics.algorithm = "vf";
    diagnostics.model = derivatives ? "full_order_frequency_derivative" : "full_order_frequency_reference";
    post::SweepOutput(ctx.outputDirectory).diagnostics(diagnostics);
    return result;
}

#ifdef BPFEM_USE_MKL
using post::SlopeObservation;

void keepRecentTiming(std::vector<double>& history, double seconds) {
    if (!std::isfinite(seconds) || seconds <= 0.0) return;
    if (history.size() == 3) history.erase(history.begin());
    history.push_back(seconds);
}

double recentMedian(std::vector<double> history) {
    if (history.empty()) return 0.0;
    std::sort(history.begin(), history.end());
    return 0.5 * (history[(history.size() - 1) / 2] + history[history.size() / 2]);
}

#endif

void checkAccuracy(const fastsweep::VectorFitModel& model,
                   const std::vector<SParameterMatrixPoint>& samples,
                   fastsweep::VectorFitDiagnostics& fit) {
    if (samples.empty()) return;
    double errorNorm = 0.0;
    double referenceNorm = 0.0;
    fit.accuracy = "met";
    fit.maximumAbsoluteError = 0.0;
    fit.relativeFrobenius.reset();
    for (const auto& sample : samples) {
        const auto prediction = model.evaluate(sample.frequencyHz);
        for (std::size_t i = 0; i < prediction.size(); ++i) {
            const double absoluteError = std::abs(prediction[i] - sample.values[i]);
            const double reference = std::abs(sample.values[i]);
            if (!std::isfinite(absoluteError) || !std::isfinite(reference)) {
                throw std::runtime_error("VF held-out complex S error is not finite");
            }
            const double tolerance = fit.absoluteTolerance + fit.relativeTolerance * reference;
            fit.maximumAbsoluteError = std::max(*fit.maximumAbsoluteError, absoluteError);
            errorNorm = std::hypot(errorNorm, absoluteError);
            referenceNorm = std::hypot(referenceNorm, reference);
            if (absoluteError > tolerance) fit.accuracy = "unmet";
        }
    }
    if (referenceNorm > 0.0) fit.relativeFrobenius = errorNorm / referenceNorm;
}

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

SweepResult runAdaptiveProbeSweep(const std::vector<double>& frequencies, const SweepContext& ctx,
                                  const VfOptions& options, const char* algorithm) {
#ifndef BPFEM_USE_MKL
    (void)frequencies;
    (void)ctx;
    (void)options;
    (void)algorithm;
    throw std::runtime_error("Vector fitting requires a build with BPFEM_USE_MKL.");
#else
    const auto start = Clock::now();
    const auto ports = ctx.project.ports.size();
    if (ports == 0 || ports > std::numeric_limits<std::size_t>::max() / ports) {
        throw std::invalid_argument("VF adaptive-probe requires a valid S-matrix port count");
    }
    if (options.probe.seedCount < 2 || options.validationPoints < 1 || options.fit.maxIterations < 1) {
        throw std::invalid_argument("Invalid VF adaptive-probe seed count, blind count or fit iteration limit");
    }
    const auto channels = ports * ports;
    const VfProbeSamplingConfig config{frequencies.front(), frequencies.back(),
        static_cast<std::size_t>(options.probe.seedCount), options.probe.chebyshev, options.probe.maxGapHz,
        options.probe.solveBudget, static_cast<std::size_t>(options.validationPoints),
        fastsweep::minimumVectorFitSamples(options.fit.poleCount, channels), channels, options.fit.poleCount,
        options.absoluteTolerance, options.relativeTolerance};
    ctx.log.info("VF adaptive-probe sampling: " + std::to_string(config.seedCount) + " seed frequencies, "
        + std::to_string(config.solveBudget) + " total distinct solves including " + std::to_string(config.blindCount)
        + " reserved blind frequencies");

    fastsweep::FastSweepDiagnostics diagnostics;
    diagnostics.algorithm = algorithm;
    diagnostics.model = "relaxed_shared_pole_vector_fitting";
    auto& fit = diagnostics.vectorFit.emplace();
    fit.samplingMode = "adaptive-probe";
    // These signed options were range checked above. Avoid overflow on rejected budgets.
    fit.trainingBudget = std::max(options.probe.solveBudget, 0) - options.validationPoints;
    fit.requestedPoleCount = options.fit.poleCount;
    fit.absoluteTolerance = options.absoluteTolerance;
    fit.relativeTolerance = options.relativeTolerance;
    fit.slopeMode = options.slopeMode;
    const bool useCost = options.slopeMode == "cost";
    const bool acquireSlopes = useCost || options.slopeMode == "all";
    if (acquireSlopes) {
        fit.slopeLengthHz = (frequencies.back() - frequencies.front()) / 20.0;
        fullOrderMatrixDerivativeEligible(ctx, frequencies.front());
    }

    VfProbeSamplingResult sampling;
    std::map<double, SlopeObservation> observations;
    std::vector<double> recentSlopeTime;
    std::vector<double> recentFullTime;
    const auto scoringHz = useCost ? trainingGrid(frequencies.front(), frequencies.back(), 101) : std::vector<double>{};
    VfProbeCallbacks callbacks;
    callbacks.validate = [&](const std::vector<double>& candidates) { ctx.extractor.validateMatrixPorts(candidates); };
    const auto samplePoint = [&](double f, bool blind, bool requestSlope, SlopeObservation& observation,
                                 const std::function<bool(const SParameterMatrixPoint&)>& decision) {
        const auto started = Clock::now();
        auto sample = solveFullOrderMatrixSample(ctx, f, {}, requestSlope, decision);
        fit.maximumSampleRelativeResidual = std::max(fit.maximumSampleRelativeResidual, sample.worst.residual);
        fit.assemblySec += sample.assembleSec;
        fit.solveSec += sample.solveSec;
        if (acquireSlopes && !blind) {
            if (!sample.dSdfPerHz.empty()) {
                ++fit.slopeCount;
                if (useCost) keepRecentTiming(recentSlopeTime, sample.derivativeSec);
            }
            if (useCost) keepRecentTiming(recentFullTime, sample.assembleSec + sample.solveSec);
            fit.slopeSec += sample.derivativeSec;
            observation.values = std::move(sample.dSdfPerHz);
            observation.status = sample.derivativeStatus.empty() ? "not_selected" : std::move(sample.derivativeStatus);
            observation.seconds = sample.derivativeSec;
            observations.emplace(f, std::move(observation));
        }
        (blind ? fit.validationSec : fit.trainingSamplingSec) += elapsed(started);
        return std::move(sample.point);
    };
    callbacks.sample = [&](double f, bool blind) {
        SlopeObservation observation;
        if (useCost && !blind) observation.decision = "initial_training";
        return samplePoint(f, blind, acquireSlopes && !blind, observation, {});
    };
    if (useCost) {
        callbacks.sampleControl = [&](double f, const VfProbeModel& model, const std::vector<SParameterMatrixPoint>& training,
                                      std::optional<double> nextHz,
                                      const std::function<bool(const SParameterMatrixPoint&)>& failed) {
            SlopeObservation observation;
            observation.nextValueHz = nextHz;
            observation.decision = nextHz ? "ineligible_slope" : "coverage_or_budget";
            const auto decision = [&](const SParameterMatrixPoint& point) {
                if (!failed(point)) {
                    observation.decision = "control_met";
                    return false;
                }
                if (!model.fitted) {
                    observation.decision = "no_fitted_model";
                    return false;
                }
                observation.slopeCost = recentMedian(recentSlopeTime);
                observation.newValueCost = recentMedian(recentFullTime);
                if (!(observation.slopeCost > 0.0 && observation.newValueCost > 0.0)) {
                    observation.decision = "no_cost_history";
                    return false;
                }
                const auto scoringStart = Clock::now();
                std::vector<double> valueHz{f}, slopeHz;
                for (const auto& sample : training) {
                    valueHz.push_back(sample.frequencyHz);
                    if (!observations.at(sample.frequencyHz).values.empty()) slopeHz.push_back(sample.frequencyHz);
                }
                const auto gains = fastsweep::estimateVfObservationGains(*model.fitted, valueHz, slopeHz, f,
                    *nextHz, scoringHz, fit.slopeLengthHz);
                observation.scoringSec = elapsed(scoringStart);
                if (!gains) {
                    observation.decision = "score_unavailable";
                    return false;
                }
                observation.slopeScore = gains->slope / observation.slopeCost;
                observation.newValueScore = gains->newValue / observation.newValueCost;
                const bool selected = observation.slopeScore > observation.newValueScore;
                observation.decision = selected ? "slope_by_score" : "new_value_by_score";
                return selected;
            };
            return samplePoint(f, false, nextHz.has_value(), observation, decision);
        };
    }
    std::string lastMainFitFailure;
    callbacks.fit = [&](const std::vector<SParameterMatrixPoint>& samples, int poles) -> std::optional<VfProbeModel> {
        const auto started = Clock::now();
        auto settings = options.fit;
        settings.poleCount = poles;
        ++fit.modelFits;
        try {
            std::vector<std::vector<std::complex<double>>> slopes;
            if (acquireSlopes) {
                slopes.reserve(samples.size());
                for (const auto& point : samples) slopes.push_back(observations.at(point.frequencyHz).values);
            }
            auto model = std::make_shared<const fastsweep::VectorFitModel>(
                fastsweep::fitVector(samples, settings, slopes, fit.slopeLengthHz));
            if (poles == options.fit.poleCount) {
                // Only a model that can supply the complete requested sweep is eligible for publication.
                for (const double f : frequencies) model->evaluate(f);
                lastMainFitFailure.clear();
            }
            fit.modelBuildSec += elapsed(started);
            return VfProbeModel{[model](double f) { return model->evaluate(f); }, model->hasFullNumericalRank(), model};
        } catch (const std::runtime_error& e) {
            fit.modelBuildSec += elapsed(started);
            if (poles == options.fit.poleCount) lastMainFitFailure = e.what();
            return std::nullopt;
        }
    };

    const auto preserveEvidence = [&] {
        fit.samplingStopReason = sampling.stopReason;
        fit.accuracy = sampling.blindAccuracy;
        fit.maximumAbsoluteError = sampling.maximumBlindAbsoluteError;
        fit.relativeFrobenius = sampling.blindRelativeFrobenius;
        auto& probe = fit.probe.emplace(std::move(sampling.diagnostics));
        const auto gather = [](const std::vector<SParameterMatrixPoint>& points) {
            std::vector<double> grid;
            grid.reserve(points.size());
            for (const auto& point : points) grid.push_back(point.frequencyHz);
            return grid;
        };
        std::sort(sampling.controls.begin(), sampling.controls.end(), [](const auto& left, const auto& right) {
            return left.frequencyHz < right.frequencyHz;
        });
        fit.trainingFrequenciesHz = gather(sampling.training);
        fit.validationFrequenciesHz = gather(sampling.blind);
        probe.controlFrequenciesHz = gather(sampling.controls);
        if (sampling.model) {
            const auto& model = *sampling.model->fitted;
            fit.poles = model.poles;
            fit.frequencyScaleHz = model.frequencyScaleHz();
            fit.iterations = model.iterations;
            fit.polesConverged = model.converged;
            probe.denominatorRank = model.denominatorRank.rank;
            probe.denominatorColumns = model.denominatorRank.columns;
            probe.residueRank = model.residueRank.rank;
            probe.residueColumns = model.residueRank.columns;
            diagnostics.stoppingReason = model.poles.empty() ? "constant_response"
                : model.converged ? "poles_converged" : "iteration_limit";
        } else {
            diagnostics.stoppingReason = "no_finite_model";
        }
        using Writer = post::VfOutput;
        Writer::writeSamples(ctx.outputDirectory, Writer::Samples::Training, sampling.training, ports);
        Writer::writeSamples(ctx.outputDirectory, Writer::Samples::Probe, sampling.controls, ports);
        Writer::writeSamples(ctx.outputDirectory, Writer::Samples::Validation, sampling.blind, ports);
        if (!fit.slopeMode.empty() && sampling.model) {
            Writer::writeFrozenModel(ctx.outputDirectory, *sampling.model->fitted, ctx.project);
        }
        if (acquireSlopes) Writer::writeSlopeObservations(ctx.outputDirectory, observations, ports);
        post::SweepOutput(ctx.outputDirectory).diagnostics(diagnostics);
    };

    try {
        runVfProbeSampling(config, callbacks, sampling);
        if (!sampling.model) {
            throw std::runtime_error("VF adaptive-probe did not obtain a finite requested-order model"
                + (lastMainFitFailure.empty() ? std::string{} : ": " + lastMainFitFailure));
        }
    } catch (...) {
        if (!sampling.training.empty()) {
            diagnostics.reducedSolveSucceeded = false;
            sampling.diagnostics.assessment = "unmet";
            try {
                preserveEvidence();
            } catch (const std::exception& e) {
                ctx.log.warn(std::string("VF adaptive-probe failure diagnostics: ") + e.what());
            }
        }
        throw;
    }

    SweepResult result;
    result.offlineBuildSec = elapsed(start);
    const auto onlineStart = Clock::now();
    result.matrixPoints.reserve(frequencies.size());
    for (const double f : frequencies) result.matrixPoints.push_back({f, sampling.model->evaluate(f)});
    result.lastFrequencyHz = frequencies.back();
    result.onlineSweepSec = elapsed(onlineStart);
    const auto actualSolves = sampling.diagnostics.fullSolveCount;
    preserveEvidence();
    if (fit.probe->assessment != "met") {
        ctx.log.warn("VF adaptive-probe assessment unmet (" + fit.samplingStopReason + ", blind " + fit.accuracy + ')');
    }
    ctx.log.info("VF adaptive-probe completed with " + std::to_string(actualSolves) + " distinct full-order frequencies");
    return result;
#endif
}

}  // namespace

SweepResult VfSweep::run(const std::vector<double>& frequencies, const SweepContext& ctx) {
    if (!ctx.fullSMatrix || ctx.onMatrixFieldSolved || ctx.onFieldSolved) {
        throw std::invalid_argument("VF requires S-matrix output without field output");
    }
    if (frequencies.empty() || !std::isfinite(frequencies.front())
        || !std::isfinite(frequencies.back()) || frequencies.front() <= 0.0) {
        throw std::invalid_argument("VF requires positive finite output frequencies");
    }
    requireDistinctFrequencies(frequencies);
    if (!options_.diagnostic.empty()) return runFullOrderDiagnostic(frequencies, ctx, options_.diagnostic);
    if (frequencies.size() < 2) throw std::invalid_argument("VF requires at least two positive output frequencies");
    if (options_.samplingMode == VfSamplingMode::AdaptiveProbe) {
        return runAdaptiveProbeSweep(frequencies, ctx, options_, name());
    }
    const bool adaptive = options_.samplingMode == VfSamplingMode::Adaptive;
    if (options_.fit.poleCount < 1 || options_.trainingPoints < 3
        || options_.fit.poleCount > options_.trainingPoints - 2 || options_.validationPoints < 0
        || options_.fit.maxIterations < 1 || !std::isfinite(options_.absoluteTolerance)
        || !std::isfinite(options_.relativeTolerance) || options_.absoluteTolerance < 0.0
        || options_.relativeTolerance < 0.0) {
        throw std::invalid_argument("Invalid VF order, sample counts, iteration limit or error tolerance");
    }
    if (adaptive && options_.validationPoints == 0) {
        throw std::invalid_argument("Adaptive VF requires at least one validation frequency");
    }

    const auto start = Clock::now();
    const double low = frequencies.front();
    const double high = frequencies.back();
    const auto seedCount = adaptive ? options_.fit.poleCount + 2 : options_.trainingPoints;
    auto training = trainingGrid(low, high, seedCount);
    auto validation = validationGrid(low, high, training.size() - 1, options_.validationPoints);
    std::vector<double> sampleFrequencies;
    sampleFrequencies.reserve(training.size() + validation.size());
    std::merge(training.begin(), training.end(), validation.begin(), validation.end(),
        std::back_inserter(sampleFrequencies));
    requireDistinctFrequencies(sampleFrequencies);
    ctx.extractor.validateMatrixPorts(sampleFrequencies);
    if (adaptive) {
        ctx.log.info("VF adaptive sampling: " + std::to_string(seedCount) + " seed, training budget "
            + std::to_string(options_.trainingPoints) + ", " + std::to_string(validation.size())
            + " frozen validation frequencies used for stopping");
    } else {
        ctx.log.info("VF full-order frequencies: " + std::to_string(training.size()) + " training, "
            + std::to_string(validation.size()) + " independent validation");
    }

    fastsweep::FastSweepDiagnostics diagnostics;
    diagnostics.algorithm = name();
    diagnostics.model = "relaxed_shared_pole_vector_fitting";
    auto& fit = diagnostics.vectorFit.emplace();
    fit.samplingMode = adaptive ? "adaptive" : "fixed";
    fit.trainingBudget = options_.trainingPoints;
    fit.trainingFrequenciesHz = std::move(training);
    fit.validationFrequenciesHz = std::move(validation);
    fit.requestedPoleCount = options_.fit.poleCount;
    fit.absoluteTolerance = options_.absoluteTolerance;
    fit.relativeTolerance = options_.relativeTolerance;
    const auto channels = ctx.project.ports.size();
    const auto samplingStart = Clock::now();
    auto trainSamples = sampleGrid(ctx, fit.trainingFrequenciesHz, fit);
    fit.trainingSamplingSec = elapsed(samplingStart);
    using Writer = post::VfOutput;
    Writer::writeSamples(ctx.outputDirectory, Writer::Samples::Training, trainSamples, channels);

    const auto fitModel = [&] {
        const auto fittingStart = Clock::now();
        auto fitted = fastsweep::fitVector(trainSamples, options_.fit);
        fit.modelBuildSec += elapsed(fittingStart);
        ++fit.modelFits;
        return fitted;
    };
    auto model = fitModel();

    const auto validationStart = Clock::now();
    const auto checkSamples = sampleGrid(ctx, fit.validationFrequenciesHz, fit);
    fit.validationSec = elapsed(validationStart);
    Writer::writeSamples(ctx.outputDirectory, Writer::Samples::Validation, checkSamples, channels);
    const auto checkModel = [&] {
        const auto accuracyStart = Clock::now();
        checkAccuracy(model, checkSamples, fit);
        fit.validationSec += elapsed(accuracyStart);
    };
    if (!checkSamples.empty()) checkModel();

    double selectionSec = 0.0;
    if (adaptive) {
        std::optional<fastsweep::VectorFitModel> previous;
        while (fit.accuracy != "met" && trainSamples.size() < static_cast<std::size_t>(options_.trainingPoints)) {
            const auto selectionStart = Clock::now();
            const double frequency = nextTrainingFrequency(fit, model, previous);
            selectionSec += elapsed(selectionStart);
            const auto sampleStart = Clock::now();
            auto sample = sampleFrequency(ctx, frequency, fit);
            fit.trainingSamplingSec += elapsed(sampleStart);
            const auto position = std::lower_bound(fit.trainingFrequenciesHz.begin(), fit.trainingFrequenciesHz.end(), frequency);
            const auto index = position - fit.trainingFrequenciesHz.begin();
            fit.trainingFrequenciesHz.insert(position, frequency);
            trainSamples.insert(trainSamples.begin() + index, std::move(sample));
            Writer::writeSamples(ctx.outputDirectory, Writer::Samples::Training, trainSamples, channels);
            previous = std::move(model);
            model = fitModel();
            checkModel();
        }
        fit.samplingStopReason = fit.accuracy == "met" ? "tolerance_met" : "training_budget_exhausted";
        ctx.log.info("VF adaptive completed with " + std::to_string(trainSamples.size()) + " training and "
            + std::to_string(checkSamples.size()) + " frozen validation frequencies, " + std::to_string(fit.modelFits)
            + " model fits (" + fit.samplingStopReason + ')');
    }

    fit.poles = model.poles;
    fit.frequencyScaleHz = model.frequencyScaleHz();
    fit.iterations = model.iterations;
    fit.polesConverged = model.converged;
    if (model.poles.empty()) {
        diagnostics.stoppingReason = "constant_response";
    } else {
        diagnostics.stoppingReason = model.converged ? "poles_converged" : "iteration_limit";
    }

    SweepResult result;
    result.offlineBuildSec = std::chrono::duration<double>(samplingStart - start).count()
        + fit.trainingSamplingSec + fit.modelBuildSec + fit.validationSec + selectionSec;
    const auto onlineStart = Clock::now();
    result.matrixPoints.reserve(frequencies.size());
    for (const double frequency : frequencies) {
        result.matrixPoints.push_back({frequency, model.evaluate(frequency)});
    }
    result.lastFrequencyHz = frequencies.back();
    result.onlineSweepSec = elapsed(onlineStart);

    post::SweepOutput(ctx.outputDirectory).diagnostics(diagnostics);
    if (fit.accuracy == "unmet") {
        ctx.log.warn("VF held-out complex S parameters exceeded the requested accuracy tolerance");
    } else {
        ctx.log.info(std::string(adaptive ? "VF frozen validation accuracy: " : "VF independent accuracy: ")
            + fit.accuracy);
    }
    return result;
}

}  // namespace fem::sweep
