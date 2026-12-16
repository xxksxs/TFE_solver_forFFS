#include "VfOperations.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>
#include <utility>

namespace fem::sweep {
namespace {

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

}  // namespace

SweepResult VfSweep::run(const std::vector<double>& frequencies, const SweepContext& ctx) {
    if (!ctx.fullSMatrix || ctx.onMatrixFieldSolved || ctx.onFieldSolved) {
        throw std::invalid_argument("VF requires S-matrix output without field output");
    }
    if (frequencies.empty() || !std::isfinite(frequencies.front())
        || !std::isfinite(frequencies.back()) || frequencies.front() <= 0.0) {
        throw std::invalid_argument("VF requires positive finite output frequencies");
    }
    vf::requireDistinctFrequencies(frequencies);
    if (!options_.diagnostic.empty()) return vf::runFullOrderDiagnostic(frequencies, ctx, options_.diagnostic);
    if (frequencies.size() < 2) throw std::invalid_argument("VF requires at least two positive output frequencies");
    if (options_.samplingMode == VfSamplingMode::AdaptiveProbe) {
        return vf::runAdaptiveProbeSweep(frequencies, ctx, options_, name());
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

    const auto start = vf::Clock::now();
    const double low = frequencies.front();
    const double high = frequencies.back();
    const auto seedCount = adaptive ? options_.fit.poleCount + 2 : options_.trainingPoints;
    auto training = vf::trainingGrid(low, high, seedCount);
    auto validation = vf::validationGrid(low, high, training.size() - 1, options_.validationPoints);
    std::vector<double> sampleFrequencies;
    sampleFrequencies.reserve(training.size() + validation.size());
    std::merge(training.begin(), training.end(), validation.begin(), validation.end(),
        std::back_inserter(sampleFrequencies));
    vf::requireDistinctFrequencies(sampleFrequencies);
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
    const auto samplingStart = vf::Clock::now();
    auto trainSamples = sampleGrid(ctx, fit.trainingFrequenciesHz, fit);
    fit.trainingSamplingSec = vf::elapsed(samplingStart);
    const auto sink = ctx.output();
    sink->samples(VfSamples::Training, trainSamples, channels);

    const auto fitModel = [&] {
        const auto fittingStart = vf::Clock::now();
        auto fitted = fastsweep::fitVector(trainSamples, options_.fit);
        fit.modelBuildSec += vf::elapsed(fittingStart);
        ++fit.modelFits;
        return fitted;
    };
    auto model = fitModel();

    const auto validationStart = vf::Clock::now();
    const auto checkSamples = sampleGrid(ctx, fit.validationFrequenciesHz, fit);
    fit.validationSec = vf::elapsed(validationStart);
    sink->samples(VfSamples::Validation, checkSamples, channels);
    const auto checkModel = [&] {
        const auto accuracyStart = vf::Clock::now();
        vf::checkAccuracy(model, checkSamples, fit);
        fit.validationSec += vf::elapsed(accuracyStart);
    };
    if (!checkSamples.empty()) checkModel();

    double selectionSec = 0.0;
    if (adaptive) {
        std::optional<fastsweep::VectorFitModel> previous;
        while (fit.accuracy != "met" && trainSamples.size() < static_cast<std::size_t>(options_.trainingPoints)) {
            const auto selectionStart = vf::Clock::now();
            const double frequency = vf::nextTrainingFrequency(fit, model, previous);
            selectionSec += vf::elapsed(selectionStart);
            const auto sampleStart = vf::Clock::now();
            auto sample = sampleFrequency(ctx, frequency, fit);
            fit.trainingSamplingSec += vf::elapsed(sampleStart);
            const auto position = std::lower_bound(fit.trainingFrequenciesHz.begin(), fit.trainingFrequenciesHz.end(), frequency);
            const auto index = position - fit.trainingFrequenciesHz.begin();
            fit.trainingFrequenciesHz.insert(position, frequency);
            trainSamples.insert(trainSamples.begin() + index, std::move(sample));
            sink->samples(VfSamples::Training, trainSamples, channels);
            previous = std::move(model);
            model = fitModel();
            checkModel();
        }
        fit.samplingStopReason = fit.accuracy == "met" ? "tolerance_met" : "training_budget_exhausted";
        ctx.log.info("VF adaptive completed with " + std::to_string(trainSamples.size()) + " training and "
            + std::to_string(checkSamples.size()) + " frozen validation frequencies, " + std::to_string(fit.modelFits)
            + " model fits (" + fit.samplingStopReason + ')');
    }

    vf::recordModel(diagnostics, model);

    SweepResult result;
    result.offlineBuildSec = std::chrono::duration<double>(samplingStart - start).count()
        + fit.trainingSamplingSec + fit.modelBuildSec + fit.validationSec + selectionSec;
    const auto onlineStart = vf::Clock::now();
    result.matrixPoints.reserve(frequencies.size());
    for (const double frequency : frequencies) {
        result.matrixPoints.push_back({frequency, model.evaluate(frequency)});
    }
    result.lastFrequencyHz = frequencies.back();
    result.onlineSweepSec = vf::elapsed(onlineStart);

    sink->diagnostics(diagnostics);
    if (fit.accuracy == "unmet") {
        ctx.log.warn("VF held-out complex S parameters exceeded the requested accuracy tolerance");
    } else {
        ctx.log.info(std::string(adaptive ? "VF frozen validation accuracy: " : "VF independent accuracy: ")
            + fit.accuracy);
    }
    return result;
}

}  // namespace fem::sweep
