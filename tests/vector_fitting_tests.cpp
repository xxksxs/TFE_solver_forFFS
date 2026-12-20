#include "bpfem/fastsweep/VectorFitting.hpp"
#include "bpfem/sweep/vf/VfValidation.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

namespace {

using Complex = std::complex<double>;
using fem::SParameterMatrixPoint;
using fem::fastsweep::fitVector;
using fem::fastsweep::minimumVectorFitSamples;
using fem::fastsweep::VectorFittingOptions;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

template <typename Operation>
void requireError(Operation operation, std::string_view diagnostic) {
    try {
        operation();
    } catch (const std::exception& error) {
        require(std::string_view(error.what()).find(diagnostic) != std::string_view::npos,
                "Unexpected vector-fitting diagnostic");
        return;
    }
    throw std::runtime_error("Expected vector fitting to reject the input");
}

void testMinimumSampleCount() {
    require(minimumVectorFitSamples(22, 16) == 13, "Wrong sample floor for four ports and 22 poles");
    require(minimumVectorFitSamples(22, 1) == 23, "Wrong sample floor for one port and 22 poles");
    require(minimumVectorFitSamples(1, 1) == 2, "Wrong sample floor for one pole");
    const int maxPoles = std::numeric_limits<int>::max();
    require(minimumVectorFitSamples(maxPoles, 1) == static_cast<std::size_t>(maxPoles) + 1,
            "Sample floor overflowed for the largest pole count");
    require(minimumVectorFitSamples(maxPoles, std::numeric_limits<std::size_t>::max())
                == static_cast<std::size_t>(maxPoles) / 2 + 2,
            "Sample floor overflowed for the largest channel count");
    requireError([] { minimumVectorFitSamples(0, 16); }, "positive");
    requireError([] { minimumVectorFitSamples(-1, 16); }, "positive");
    requireError([] { minimumVectorFitSamples(22, 0); }, "positive");
}

#ifdef BPFEM_USE_MKL

constexpr double scaleHz = 100.0e9;
constexpr std::array<Complex, 2> positivePoles{{{-0.007, 0.923}, {-0.013, 0.976}}};

std::vector<Complex> referenceMatrix(double frequencyHz, bool derivative = false) {
    const Complex s(0.0, frequencyHz / scaleHz);
    // Exercise all four incident and receive indices, including asymmetric
    // couplings, two weak entries, and an identically zero entry.
    std::vector<Complex> values(16);
    for (std::size_t channel = 0; channel < values.size(); ++channel) {
        const double t = static_cast<double>(channel + 1) / values.size();
        double strength = 1.0;
        if (channel == 3 || channel == 6) strength = 1.0e-4;
        if (channel == 14) strength = 0.0;
        if (!derivative) values[channel] = strength * (0.02 + 0.10 * t);
        const std::array<Complex, 2> residues{{strength * Complex(0.002 * t, 0.001 * (1.0 - t)),
                                               strength * Complex(0.001 * (1.0 - t), -0.001 * t)}};
        for (std::size_t k = 0; k < positivePoles.size(); ++k) {
            const auto first = s - positivePoles[k];
            const auto second = s - std::conj(positivePoles[k]);
            if (derivative) {
                values[channel] -= Complex(0.0, 1.0 / scaleHz)
                    * (residues[k] / (first * first) + std::conj(residues[k]) / (second * second));
            } else {
                values[channel] += residues[k] / first + std::conj(residues[k]) / second;
            }
        }
    }
    return values;
}

void testPartialAnalyticFrequencyDerivatives() {
    std::vector<SParameterMatrixPoint> samples;
    std::vector<std::vector<Complex>> slopes;
    for (int i = 0; i < 5; ++i) {
        const double f = 90e9 + 2.5e9 * i;
        samples.push_back({f, referenceMatrix(f)});
        slopes.push_back(i % 2 == 0 ? referenceMatrix(f, true) : std::vector<Complex>{});
    }
    const auto model = fitVector(samples, {4, 12}, slopes, 0.5e9);
    require(model.poles.size() == 4 && model.hasFullNumericalRank(), "Mixed VF has the wrong rational order");
    // Re-express the same analytic problem in GHz. Both L and dS/df change units.
    auto samplesGHz = samples;
    auto slopesGHz = slopes;
    for (auto& sample : samplesGHz) sample.frequencyHz /= 1e9;
    for (auto& row : slopesGHz) {
        for (auto& slope : row) slope *= 1e9;
    }
    const auto modelGHz = fitVector(samplesGHz, {4, 12}, slopesGHz, 0.5);
    // The derivative rows refer to the original sample indices. A sorted
    // frequency copy for validation must not detach a slope from its value.
    std::rotate(samplesGHz.begin(), samplesGHz.begin() + 1, samplesGHz.end());
    std::rotate(slopesGHz.begin(), slopesGHz.begin() + 1, slopesGHz.end());
    const auto unsorted = fitVector(samplesGHz, {4, 12}, slopesGHz, 0.5);
    for (const double f : {91.125e9, 92.3e9, 96.75e9, 99.5e9}) {
        const auto expected = referenceMatrix(f);
        const auto actual = model.evaluate(f);
        const auto actualGHz = modelGHz.evaluate(f / 1e9);
        const auto rotated = unsorted.evaluate(f / 1e9);
        for (std::size_t i = 0; i < expected.size(); ++i) {
            require(std::abs(actual[i] - expected[i]) < 1e-9, "Mixed VF missed a known complex S entry");
            require(std::abs(actualGHz[i] - expected[i]) < 1e-9, "VF changed under a frequency unit conversion");
            require(std::abs(rotated[i] - expected[i]) < 1e-9, "VF detached slopes from unsorted samples");
        }
    }
    slopes.front().pop_back();
    requireError([&] { fitVector(samples, {4, 12}, slopes, 0.5e9); }, "derivative");
}

void testFixedPoleObservationGains() {
    std::vector<SParameterMatrixPoint> samples;
    const std::vector<double> training{90e9, 92.5e9, 95e9, 97.5e9, 100e9};
    for (double f : training) samples.push_back({f, referenceMatrix(f)});
    const auto model = fitVector(samples, {4, 12});
    const std::vector<double> scoring{90e9, 91e9, 93e9, 95e9, 97e9, 99e9, 100e9};
    const auto gains = fem::fastsweep::estimateVfObservationGains(model, training, {}, 95e9, 93e9, scoring, 0.5e9);
    require(gains && gains->slope > 0.0 && gains->newValue > 0.0,
            "Both finite observations should reduce fixed-pole predictive variance");
    const auto enriched = fem::fastsweep::estimateVfObservationGains(model, training, {95e9}, 95e9, 93e9, scoring, 0.5e9);
    require(enriched && enriched->slope >= 0.0 && enriched->slope < gains->slope,
            "A slope already in the observation design should have lower marginal gain");
    require(!fem::fastsweep::estimateVfObservationGains(
                model, training, {}, 95e9, std::numeric_limits<double>::infinity(), scoring, 0.5e9),
            "VF scored a nonfinite candidate frequency");
}

void testNormalizedDerivativeRange() {
    constexpr double scale = 1.e120;
    constexpr double length = 1.e-230;
    std::vector<SParameterMatrixPoint> samples;
    std::vector<std::vector<Complex>> slopes;
    std::vector<double> frequencies;
    for (double ratio : {.25, .5, .75, 1.}) {
        const Complex denominator(1., ratio);
        frequencies.push_back(ratio * scale);
        samples.push_back({ratio * scale, {1. / denominator}});
        slopes.push_back({Complex(0., -1. / scale) / (denominator * denominator)});
    }
    const auto model = fitVector(samples, {1, 8});
    require(length / model.frequencyScaleHz() == 0., "VF derivative underflow fixture is ineffective");
    require(model.hasFullNumericalRank(), "VF underflow fixture lost its one-pole reference");
    const auto gains = fem::fastsweep::estimateVfObservationGains(
        model, frequencies, {}, .5 * scale, .625 * scale, frequencies, length);
    const auto exact = 1. / Complex(1., .625);
    require(std::abs(model.evaluate(.625 * scale).at(0) - exact) < 1e-12,
            "VF value-only reference missed the held-out point");
    requireError([&] { fitVector(samples, {1, 8}, slopes, length); }, "normalized derivative");
    require(!gains, "VF interpreted a zero normalized derivative as an extra function value in gain scoring");

    auto unpaired = model;
    unpaired.poles.back() = Complex(-1., .25);
    requireError([&] { unpaired.evaluate(.625 * scale); }, "pole");
    require(!fem::fastsweep::estimateVfObservationGains(
                unpaired, frequencies, {}, .5 * scale, .625 * scale, frequencies, .1 * scale),
            "VF accepted a final complex pole with no conjugate partner");

    for (auto& sample : samples) sample.frequencyHz /= 1.e240;
    requireError([&] { fitVector(samples, {1, 8}, slopes, 1.e230); }, "normalized derivative");
    const std::vector<SParameterMatrixPoint> zeros{{1., {0.}}, {2., {0.}}, {3., {0.}}};
    requireError([&] { fitVector(zeros, {1, 8}, {{8.}, {}, {}}, 1.); }, "normalized response");

    // L/f_s fits in double, but -j(L/f_s)/(s-p)^2 overflows at the first sample.
    const std::vector<SParameterMatrixPoint> ordinary{{.1, {1.}}, {.5, {.2}}, {1., {.1}}};
    requireError([&] { fitVector(ordinary, {1, 8}, {{0.}, {}, {}}, 1.e308); }, "basis");
    // A finite slope can also overflow the product S dPhi + dS Phi.
    requireError([&] { fitVector(ordinary, {1, 8}, {{1.3e308}, {}, {}}, 1.); }, "channel product");
}

void testMalformedPolePair() {
    const std::vector<double> training{90e9, 92.5e9, 95e9, 97.5e9, 100e9};
    std::vector<SParameterMatrixPoint> samples;
    for (double f : training) samples.push_back({f, referenceMatrix(f)});
    auto model = fitVector(samples, {4, 12});
    require(model.poles.size() == 4 && model.poles[0].imag() != 0., "Missing VF complex-pair fixture");
    model.poles[1] -= .01;
    const auto gains = fem::fastsweep::estimateVfObservationGains(
        model, training, {}, 95e9, 93e9, training, .5e9);
    requireError([&] { model.evaluate(95.e9); }, "pole");
    require(!gains, "VF scored a nonconjugate pair as a real-rational basis");
}

void testCommonPoles() {
    std::vector<SParameterMatrixPoint> samples;
    for (int i = 0; i <= 20; ++i) {
        const double frequency = 90.0e9 + i * 0.5e9;
        samples.push_back({frequency, referenceMatrix(frequency)});
    }
    const auto model = fitVector(samples, VectorFittingOptions{4, 12});
    require(model.converged && model.iterations >= 1 && model.iterations <= 12,
            "VF did not converge on the exact two-pair rational matrix");
    require(model.poles.size() == 4, "VF returned the wrong common pole count");
    require(model.hasFullNumericalRank(), "The exact common-pole fixture should have full numerical rank");
    require(model.denominatorRank.rank == 5 && model.denominatorRank.columns == 5,
            "The relaxed denominator should count the constant column");
    require(model.residueRank.rank == 5 && model.residueRank.columns == 5,
            "The final residue fit should count the constant column");
    for (Complex pole : model.poles) {
        require(pole.real() < 0.0, "The fitted matrix contains an unstable pole");
        const Complex normalized = pole * (model.frequencyScaleHz() / scaleHz);
        const double error = std::min(std::min(std::abs(normalized - positivePoles[0]),
                                               std::abs(normalized - std::conj(positivePoles[0]))),
                                     std::min(std::abs(normalized - positivePoles[1]),
                                               std::abs(normalized - std::conj(positivePoles[1]))));
        require(error < 1e-7, "VF did not recover one of the known common poles");
    }
    for (double frequency : {90.25e9, 91.75e9, 92.25e9, 94.75e9, 97.75e9, 99.75e9}) {
        const auto expected = referenceMatrix(frequency);
        const auto actual = model.evaluate(frequency);
        const auto mirrored = model.evaluate(-frequency);
        require(actual.size() == expected.size(), "VF changed the channel count");
        for (std::size_t i = 0; i < actual.size(); ++i) {
            const double tolerance = std::max(1e-13, 2e-9 * std::abs(expected[i]));
            require(std::abs(actual[i] - expected[i]) < tolerance, "Wrong held-out complex S parameter");
            require(std::abs(std::conj(actual[i]) - mirrored[i]) < 1e-13,
                    "VF did not preserve frequency conjugation");
        }
    }
}

void testRealConstantMatrix() {
    const std::vector<Complex> values{0.2, -0.05, -0.05, 0.3};
    const auto model = fitVector({{90e9, values}, {100e9, values}}, {});
    require(model.converged && model.iterations == 0 && model.poles.empty(),
            "A real constant matrix should not require pole relocation");
    require(model.hasFullNumericalRank() && model.denominatorRank.columns == 0
                && model.residueRank.columns == 0,
            "The constant path should report success with no least-squares systems");
    require(model.evaluate(95e9) == values, "VF changed a real constant matrix");
}

void testCorrelatedChannelsAtSampleFloor() {
    std::vector<SParameterMatrixPoint> samples;
    for (int i = 0; i < 13; ++i) {
        const double frequency = 90e9 + (10e9 * i) / 12.0;
        const Complex response = 0.03 + 0.2 / (Complex(0.0, frequency / scaleHz) + 0.7);
        samples.push_back({frequency, std::vector<Complex>(16, response)});
    }
    const auto last = samples.back();
    samples.pop_back();
    const VectorFittingOptions options{22, 1};
    requireError([&] { fitVector(samples, options); }, "Too few");
    samples.push_back(last);

    const auto model = fitVector(samples, options);
    require(model.iterations == 1, "Thirteen four-port samples should permit the 22-pole fit");
    const auto denominator = model.denominatorRank;
    require((denominator.columns == 22 || denominator.columns == 23) && denominator.rank <= 4,
            "Identical responses can only provide three projected rows plus the relaxed constraint");
    require(!model.hasFullNumericalRank(), "Correlated channels should be reported as rank deficient");
    require(model.residueRank.columns == model.poles.size() + 1,
            "The final residue rank should use the relocated pole count");
    const auto heldOut = model.evaluate(95.5e9);
    require(heldOut.size() == 16 && std::isfinite(std::abs(heldOut.front())),
            "Rank diagnostics must retain the finite fit for legacy callers");
}

void testFixedDenominatorRank() {
    std::vector<SParameterMatrixPoint> samples;
    for (double frequency : {20e9, 40e9, 70e9, 100e9}) {
        // For F(s) = s, F(s)/(s - p) fits the numerator basis exactly.
        // The relaxed denominator thus has no constant, triggering the fixed-constant solve.
        samples.push_back({frequency, {Complex(0.0, frequency / scaleHz)}});
    }
    const auto model = fitVector(samples, VectorFittingOptions{1, 1});
    require(model.denominatorRank.rank == 1 && model.denominatorRank.columns == 1,
            "The fixed denominator should report the system without a constant column");
    require(model.residueRank.columns == 2, "The final residue fit should include its constant column");
    require(model.hasFullNumericalRank() == (model.residueRank.rank == model.residueRank.columns),
            "Model rank should also reflect the final residue fit");
}

void testRealPole() {
    const auto response = [](double frequencyHz) {
        return Complex(0.06) + 0.1 / (Complex(0.0, frequencyHz / scaleHz) + 0.25);
    };
    std::vector<SParameterMatrixPoint> samples;
    for (double frequency : {100e9, 20e9, 50e9, 80e9}) {
        samples.push_back({frequency, {response(frequency)}});
    }
    const auto model = fitVector(samples, VectorFittingOptions{1, 8});
    require(model.converged && model.poles.size() == 1, "VF did not converge to the known real pole");
    require(std::abs(model.poles.front() - Complex(-0.25)) < 1e-10, "Wrong real pole");
    require(std::abs(model.evaluate(60e9).front() - response(60e9)) < 1e-12,
            "Wrong response at the held-out point for the real pole");
}

void testInputValidation() {
    const std::vector<Complex> values{0.2};
    requireError([&] { fitVector({{90e9, values}, {90e9, values}}, {}); }, "Duplicate");
    requireError([&] { fitVector({{90e9, values}, {100e9, {0.1, 0.1}}}, {}); }, "size");
    requireError([&] { fitVector({{90e9, values}, {100e9, {std::numeric_limits<double>::infinity()}}}, {}); },
                 "finite");
    requireError([&] { fitVector({{90e9, values}, {100e9, {0.1}}}, VectorFittingOptions{2, 10}); },
                 "Too few");
}

void testHeldOutMatrixShape() {
    const auto model = fitVector({{1., {0.25}}, {2., {0.25}}, {3., {0.25}}}, {1, 8});
    fem::fastsweep::VectorFitDiagnostics fit;
    fit.absoluteTolerance = 1.e-6;
    fit.relativeTolerance = 0.;
    for (const auto& row : std::vector<std::vector<Complex>>{{0.25, 4.}, {}}) {
        fem::sweep::vf::checkAccuracy(model, {{1.5, {0.25}}}, fit);
        require(fit.accuracy == "met", "VF rejected a matching held-out response");
        requireError([&] { fem::sweep::vf::checkAccuracy(model, {{1.5, {0.25}}, {1.8, row}}, fit); },
                     "channel count");
        require(fit.accuracy == "not_evaluated" && !fit.maximumAbsoluteError && !fit.relativeFrobenius,
                "VF exposed a partial or stale accuracy assessment");
    }
    fem::sweep::vf::checkAccuracy(model, {{1.5, {Complex(0.25, 0.125)}}}, fit);
    require(fit.accuracy == "unmet" && fit.maximumAbsoluteError == 0.125,
            "VF validation dropped the imaginary part of a held-out response");
    fem::sweep::vf::checkAccuracy(model, {{1.5, {0.25}}}, fit);
    fem::sweep::vf::checkAccuracy(model, {}, fit);
    require(fit.accuracy == "not_evaluated" && !fit.maximumAbsoluteError && !fit.relativeFrobenius,
            "VF reported a stale assessment for an empty validation set");
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    requireError([&] { fem::sweep::vf::checkAccuracy(model, {{1.5, {Complex(0.25, nan)}}}, fit); },
                 "not finite");
    require(fit.accuracy == "not_evaluated" && !fit.maximumAbsoluteError && !fit.relativeFrobenius,
            "VF reported a partial assessment after nonfinite data");
}

#endif

}  // namespace

int main() {
    try {
        testMinimumSampleCount();
        require(!fem::fastsweep::VectorFitModel{}.hasFullNumericalRank(),
                "An uninitialized model must not report full numerical rank");
#ifdef BPFEM_USE_MKL
        testCommonPoles();
        testPartialAnalyticFrequencyDerivatives();
        testFixedPoleObservationGains();
        testNormalizedDerivativeRange();
        testMalformedPolePair();
        testRealConstantMatrix();
        testRealPole();
        testInputValidation();
        testHeldOutMatrixShape();
        testCorrelatedChannelsAtSampleFloor();
        testFixedDenominatorRank();
#else
        requireError([] { fitVector({}, {}); }, "BPFEM_USE_MKL");
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
