#include "bpfem/sweep/VfProbeSampling.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {

using namespace fem;
using namespace fem::sweep;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

VfProbeSamplingConfig base() {
    return {10.0, 20.0, 3, false, 5.0, 10, 1, 3, 1, 3, 1e-4, 1e-2};
}

std::vector<std::complex<double>> value(double magnitude) { return {{magnitude, 0.0}}; }

std::optional<VfProbeModel> constantFit(const std::vector<SParameterMatrixPoint>&, int) {
    return VfProbeModel{[](double) { return value(1.0); }, true, {}};
}

struct Fixture {
    std::vector<double> calls;
    std::function<double(double)> truth = [](double) { return 1.0; };
    decltype(VfProbeCallbacks::fit) fit = constantFit;

    VfProbeSamplingResult run(const VfProbeSamplingConfig& config) {
        VfProbeSamplingResult result;
        VfProbeCallbacks callbacks;
        callbacks.sample = [&](double f, bool) {
            require(std::find(calls.begin(), calls.end(), f) == calls.end(), "frequency solved twice");
            calls.push_back(f);
            return SParameterMatrixPoint{f, value(truth(f))};
        };
        callbacks.fit = fit;
        runVfProbeSampling(config, callbacks, result);
        return result;
    }
};

void budgetRejectsBeforeFirstSolve() {
    Fixture fixture;
    auto config = base();
    config.minimumTrainingCount = 6;
    config.solveBudget = 6;
    bool rejected = false;
    try {
        fixture.run(config);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected && fixture.calls.empty(), "impossible budget must be rejected before the first solve");
}

void exactModelStopsAfterTwoKindsOfControl() {
    Fixture fixture;
    const auto result = fixture.run(base());
    require(result.stopReason == "tolerance_met" && result.diagnostics.assessment == "met",
            "exact model should pass both stages");
    require(result.training.size() == 3 && result.controls.size() == 2 && result.blind.size() == 1,
            "exact model should stop after seed, two controls and one blind point");
    require(fixture.calls.size() == 6 && result.diagnostics.fullSolveCount == 6,
            "actual distinct solves must include blind and controls");
    const auto& events = result.diagnostics.events;
    require(events[3].kind == "coverage" && events[4].kind == "disagreement"
                && events[5].kind == "freeze" && events[6].kind == "blind",
            "expected both sources of control evidence before the frozen blind solve");
}

void reusedResultStartsWithAnEmptyBudgetAndNoModel() {
    Fixture fixture;
    auto result = fixture.run(base());
    auto config = base();
    config.lowHz = 30.;
    config.highHz = 40.;
    config.solveBudget = 5;
    VfProbeCallbacks callbacks;
    int calls = 0;
    callbacks.sample = [&](double f, bool) {
        require(++calls <= config.solveBudget, "reused VF output bypassed the full-order budget");
        return SParameterMatrixPoint{f, value(2.)};
    };
    callbacks.fit = [](const auto&, int) -> std::optional<VfProbeModel> { return std::nullopt; };
    runVfProbeSampling(config, callbacks, result);
    require(calls == 4 && result.diagnostics.fullSolveCount == calls && result.training.size() == 4,
            "reused VF output inherited earlier solve counts or training points");
    require(!result.model && result.blind.empty() && result.controls.empty() &&
                result.blindAccuracy == "not_evaluated" && result.diagnostics.assessment != "met" &&
                !result.maximumBlindAbsoluteError && !result.blindRelativeFrobenius,
            "failed VF fit published another band's model or blind test");
}

void gapPlanningUsesTwoPointsForAnAlmostTripleGap() {
    Fixture fixture;
    auto config = base();
    config.highHz = 12.8;
    config.seedCount = 2;
    config.minimumTrainingCount = 2;
    config.maxGapHz = 1.0;
    config.solveBudget = 5;
    const auto result = fixture.run(config);
    require(result.diagnostics.coverageSatisfied && result.diagnostics.maxGapHz < 1.0,
            "partitioning a 2.8 Hz gap must achieve 1 Hz coverage in two new points");
    require(result.controls.size() == 2 && result.diagnostics.fullSolveCount == 5,
            "coverage probes and final blind solve must exhaust exactly five slots");
    require(result.diagnostics.assessment == "unmet", "coverage alone cannot satisfy the control gate");
}

void bootstrapAndRankUseTheSameHardBudget() {
    Fixture fixture;
    auto config = base();
    config.seedCount = 2;
    config.minimumTrainingCount = 4;
    config.solveBudget = 8;
    std::vector<std::size_t> trainingCounts;
    fixture.fit = [&](const std::vector<SParameterMatrixPoint>& samples, int poles) {
        auto model = constantFit(samples, poles);
        if (poles == config.poleCount) trainingCounts.push_back(samples.size());
        model->fullRank = samples.size() >= 5;
        return model;
    };
    const auto result = fixture.run(config);
    require(trainingCounts == std::vector<std::size_t>{4, 5}, "fit must wait for row count and retry under numerical rank loss");
    require(result.training.size() == 5 && result.diagnostics.rankSatisfied && fixture.calls.size() == 8,
            "training, control and blind must share the hard budget");
}

void promotionsReuseSamplesAndRecheckEarlierControls() {
    Fixture fixture;
    auto config = base();
    config.solveBudget = 7;
    fixture.truth = [](double f) { return f > 15.0 && f < 20.0 ? 0.2 : 1.0; };
    fixture.fit = [](const std::vector<SParameterMatrixPoint>& samples, int) {
        return std::optional<VfProbeModel>{VfProbeModel{[samples](double f) {
            const auto found = std::find_if(samples.begin(), samples.end(),
                                            [f](const auto& point) { return point.frequencyHz == f; });
            if (found != samples.end()) return found->values;
            return value(samples.size() >= 4 && f < 15.0 ? 0.5 : 1.0);
        }, true, {}}};
    };
    const auto result = fixture.run(config);
    require(result.diagnostics.promotionCount >= 2 && result.training.size() >= 5,
            "a prior passing coverage control must be rechecked and promoted after refitting");
    require(result.diagnostics.fullSolveCount == static_cast<int>(fixture.calls.size())
                && fixture.calls.size() <= 7 && !result.diagnostics.controlsSatisfied,
            "promotions cannot consume solve budget or make an empty control set pass");
    const auto firstControl = result.controls.front().frequencyHz;
    require(std::any_of(result.training.begin(), result.training.end(), [firstControl](const auto& point) {
        return point.frequencyHz == firstControl;
    }), "the original control must be reused in the final training set");
}

void narrowBlindFailureKeepsTheModelFrozen() {
    Fixture clean;
    const auto baseline = clean.run(base());
    Fixture notch;
    notch.truth = [](double f) {
        const double offset = f - (10.0 + 10.0 / 3.0);
        return std::abs(offset) < 1e-6 ? 0.0 : 1.0;
    };
    const auto failed = notch.run(base());
    require(failed.stopReason == "tolerance_met" && failed.blindAccuracy == "unmet"
                && failed.diagnostics.assessment == "unmet", "blind notch must fail final assessment after freezing");
    require(clean.calls == notch.calls && failed.training.size() == baseline.training.size()
                && failed.model->evaluate(10.0 + 10.0 / 3.0) == value(1.0),
            "blind failure must leave deterministic frequency choices and frozen prediction unchanged");
}

void adjacentBandRejectsUnrepresentableInteriorPoints() {
    Fixture fixture;
    auto config = base();
    config.highHz = std::nextafter(config.lowHz, std::numeric_limits<double>::infinity());
    bool rejected = false;
    try {
        fixture.run(config);
    } catch (const std::invalid_argument&) {
        rejected = true;
    }
    require(rejected && fixture.calls.empty(), "a collapsed seed or blind grid must fail before sampling");
}

void brokenAuxiliaryUsesExistingIndependentCoverageControls() {
    Fixture fixture;
    auto config = base();
    config.seedCount = 4;
    config.maxGapHz = 2.0;
    config.solveBudget = 8;
    fixture.fit = [&](const std::vector<SParameterMatrixPoint>& samples, int poles) {
        if (poles == config.poleCount) return constantFit(samples, poles);
        return std::optional<VfProbeModel>{VfProbeModel{[](double) -> std::vector<std::complex<double>> {
            throw std::runtime_error("nonfinite auxiliary model");
        }, true, {}}};
    };
    const auto result = fixture.run(config);
    require(fixture.calls.size() == 8 && result.controls.size() == 3 && result.diagnostics.assessment == "met",
            "unusable auxiliary evaluation should accept existing passing probes from different training intervals");
}

void interruptedBlindDoesNotReportPassingAccuracy() {
    auto config = base();
    config.blindCount = 2;
    int blindSolves = 0;
    VfProbeCallbacks callbacks;
    callbacks.fit = constantFit;
    callbacks.sample = [&](double f, bool blind) {
        if (blind && ++blindSolves == 2) throw std::runtime_error("second blind solve failed");
        return SParameterMatrixPoint{f, value(1.0)};
    };
    VfProbeSamplingResult result;
    bool aborted = false;
    try {
        runVfProbeSampling(config, callbacks, result);
    } catch (const std::runtime_error&) {
        aborted = true;
    }
    require(aborted && result.blind.size() == 1 && result.blindAccuracy == "not_evaluated",
            "partial blind evaluation must not report a pass");
}

#ifdef BPFEM_USE_MKL
void rationalNotchAgainstIndependentReference(bool withSlopes) {
    const double low = 9e9;
    const double high = 10e9;
    const double center = 9.41375e9;
    const VfProbeSamplingConfig config{low, high, 8, false, 80e6, 24, 4,
        fastsweep::minimumVectorFitSamples(6, 4), 4, 6, 1e-4, 1e-2};
    const auto truth = [](double f, bool derivative = false) {
        const std::complex<double> s{0.0, f / 1e9};
        const auto factor = [s](double w, double g, double a) {
            const auto numerator = s * s + 2.0 * a * g * s + w * w;
            const auto denominator = s * s + 2.0 * g * s + w * w;
            const auto slope = std::complex<double>(0.0, 1e-9)
                * ((2.0 * s + 2.0 * a * g) * denominator - numerator * (2.0 * s + 2.0 * g))
                / (denominator * denominator);
            return std::make_pair(numerator / denominator, slope);
        };
        const auto a = factor(9.21, 0.07, 0.7);
        const auto b = factor(9.41375, 0.006, 0.0);
        const auto c = factor(9.73, 0.10, 0.85);
        if (derivative) {
            const auto slope = 0.9 * (a.second * b.first * c.first + a.first * b.second * c.first
                + a.first * b.first * c.second);
            return std::vector<std::complex<double>>{{}, slope, slope, {}};
        }
        const auto transmission = 0.9 * a.first * b.first * c.first;
        return std::vector<std::complex<double>>{{0.04, 0.0}, transmission, transmission, {-0.03, 0.0}};
    };
    // Freeze the independent 0.5 MHz analytic reference before making any sampling decisions.
    std::vector<double> reference;
    for (double f = low + 0.25e6; f < high; f += 0.5e6) reference.push_back(f);
    for (const auto offset : {-12e6, -6e6, -3e6, 0.0, 3e6, 6e6, 12e6}) reference.push_back(center + offset);
    std::sort(reference.begin(), reference.end());
    reference.erase(std::unique(reference.begin(), reference.end()), reference.end());

    std::vector<double> sampled;
    VfProbeCallbacks callbacks;
    callbacks.sample = [&](double f, bool) {
        require(std::find(sampled.begin(), sampled.end(), f) == sampled.end(), "notch fixture frequency solved twice");
        sampled.push_back(f);
        return SParameterMatrixPoint{f, truth(f)};
    };
    callbacks.fit = [&](const std::vector<SParameterMatrixPoint>& samples, int poles) {
        std::vector<std::vector<std::complex<double>>> slopes;
        if (withSlopes) {
            for (const auto& sample : samples) slopes.push_back(truth(sample.frequencyHz, true));
        }
        auto model = std::make_shared<const fastsweep::VectorFitModel>(
            fastsweep::fitVector(samples, {poles, 60}, slopes, withSlopes ? 50e6 : 0.0));
        return std::optional<VfProbeModel>{VfProbeModel{
            [model](double f) { return model->evaluate(f); }, model->hasFullNumericalRank(), model}};
    };
    VfProbeSamplingResult result;
    runVfProbeSampling(config, callbacks, result);
    require(result.model.has_value() && sampled.size() <= 24 && result.blind.size() == 4,
            "notch fixture must produce a frozen model and reserve the four blind solves");
    double oracleMaximumRatio = 0.0;
    std::size_t oracleCount = 0;
    for (const double f : reference) {
        if (std::find(sampled.begin(), sampled.end(), f) != sampled.end()) continue;
        ++oracleCount;
        const auto expected = truth(f);
        const auto estimated = result.model->evaluate(f);
        for (std::size_t i = 0; i < expected.size(); ++i) {
            oracleMaximumRatio = std::max(oracleMaximumRatio, std::abs(estimated[i] - expected[i])
                / (config.absoluteTolerance + config.relativeTolerance * std::abs(expected[i])));
        }
    }
    const double centerMagnitude = std::abs(result.model->evaluate(center)[1]);
    std::cout << "Analytic notch, slopes " << (withSlopes ? "on: " : "off: ") << sampled.size()
              << " solves, " << oracleCount << " independent test frequencies, max scaled error " << oracleMaximumRatio
              << ", center |S21| " << centerMagnitude << ", assessment " << result.diagnostics.assessment << '\n';
    require(result.diagnostics.assessment != "met" || (oracleMaximumRatio <= 1.0 && centerMagnitude <= 1e-4),
            "a passing analytic notch result must match the independent oracle, including the notch center");
    if (withSlopes) require(oracleMaximumRatio <= 1.0 && centerMagnitude <= 1e-4,
            "the derivative VF failed to recover the independent analytic notch");
}
#endif

}  // namespace

int main() {
    try {
        budgetRejectsBeforeFirstSolve();
        exactModelStopsAfterTwoKindsOfControl();
        reusedResultStartsWithAnEmptyBudgetAndNoModel();
        gapPlanningUsesTwoPointsForAnAlmostTripleGap();
        bootstrapAndRankUseTheSameHardBudget();
        promotionsReuseSamplesAndRecheckEarlierControls();
        narrowBlindFailureKeepsTheModelFrozen();
        adjacentBandRejectsUnrepresentableInteriorPoints();
        interruptedBlindDoesNotReportPassingAccuracy();
        brokenAuxiliaryUsesExistingIndependentCoverageControls();
#ifdef BPFEM_USE_MKL
        rationalNotchAgainstIndependentReference(false);
        rationalNotchAgainstIndependentReference(true);
#endif
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
    std::cout << "VF probe sampling tests passed\n";
    return 0;
}
