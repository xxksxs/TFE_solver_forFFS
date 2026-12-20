#include "VfOperations.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"
#include "bpfem/sweep/vf/VfProbeSampling.hpp"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>

namespace fem::sweep::vf {

#ifdef BPFEM_USE_MKL
namespace {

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

void preserveEvidence(const SweepContext& ctx, fastsweep::FastSweepDiagnostics& diagnostics,
                      VfProbeSamplingResult& sampling, const std::map<double, SlopeObservation>& observations,
                      bool acquireSlopes) {
    auto& fit = *diagnostics.vectorFit;
    const auto ports = ctx.project.ports.size();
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
        recordModel(diagnostics, model);
        probe.denominatorRank = model.denominatorRank.rank;
        probe.denominatorColumns = model.denominatorRank.columns;
        probe.residueRank = model.residueRank.rank;
        probe.residueColumns = model.residueRank.columns;
    } else {
        diagnostics.stoppingReason = "no_finite_model";
    }
    const auto sink = ctx.output();
    sink->samples(VfSamples::Training, sampling.training, ports);
    sink->samples(VfSamples::Probe, sampling.controls, ports);
    sink->samples(VfSamples::Validation, sampling.blind, ports);
    if (!fit.slopeMode.empty() && sampling.model) {
        sink->frozenModel(*sampling.model->fitted, ctx.project);
    }
    if (acquireSlopes) sink->slopeObservations(observations, ports);
    sink->diagnostics(diagnostics);
}

}  // namespace
#endif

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
                preserveEvidence(ctx, diagnostics, sampling, observations, acquireSlopes);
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
    result.vfProbeSamples = sampling.controls.size();
    const auto actualSolves = sampling.diagnostics.fullSolveCount;
    const bool met = sampling.diagnostics.assessment == "met";
    preserveEvidence(ctx, diagnostics, sampling, observations, acquireSlopes);
    if (!met) {
        ctx.log.warn("VF adaptive-probe assessment unmet (" + fit.samplingStopReason + ", blind " + fit.accuracy + ')');
    }
    ctx.log.info("VF adaptive-probe completed with " + std::to_string(actualSolves) + " distinct full-order frequencies");
    return result;
#endif
}

}  // namespace fem::sweep::vf
