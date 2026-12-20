#include "bpfem/post/SMatrixCalibration.hpp"
#include "bpfem/core/Types.hpp"

#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;
using fem::post::calibrateSMatrixReferencePlanes;
using fem::post::renormalizeSMatrix;

void requireNear(Complex actual, Complex expected, const char* message) {
    if (!(std::abs(actual - expected) <= 2.0e-13)) {
        throw std::runtime_error(message);
    }
}

template<class Exception, class Callback>
void requireThrows(Callback callback, const char* message) {
    try {
        callback();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error(message);
}

void testIncidentColumnLayout() {
    auto point = fem::SParameterMatrixPoint::zeros(9.5e9, 3);
    // Distinct nonreciprocal entries. Arrival order is not port order.
    point.setColumn(2, {13., 23., 33.});
    point.setColumn(0, {11., 21., 31.});
    point.setColumn(1, {12., 22., 32.});
    const Matrix expected{11., 21., 31., 12., 22., 32., 13., 23., 33.};
    requireThrows<std::out_of_range>([&] { point.setColumn(3, {4., 5., 6.}); }, "Out-of-range incident");
    requireThrows<std::invalid_argument>([&] { point.setColumn(1, {1., 2.}); }, "Short incident column");
    requireThrows<std::invalid_argument>([&] { point.setColumn(1, {}); }, "Empty incident column");
    requireThrows<std::length_error>([] {
        fem::SParameterMatrixPoint::zeros(1., (std::numeric_limits<std::size_t>::max)());
    }, "Overflowing port count");
    if (point.frequencyHz != 9.5e9 || point.values != expected) {
        throw std::runtime_error("Incident S columns were transposed or overwritten");
    }
}

void testOnePortImpedance() {
    requireNear(renormalizeSMatrix({0.0}, {100.0}, {50.0}).at(0), 1.0 / 3.0,
                "Matched 100-ohm load renormalized to 50 ohms must give Gamma=1/3");
    requireNear(renormalizeSMatrix({1.0}, {100.0}, {50.0}).at(0), 1.0,
                "Open circuit must survive impedance conversion without impedance-matrix inversion");
    requireNear(renormalizeSMatrix({-1.0}, {100.0}, {50.0}).at(0), -1.0,
                "Short circuit must survive impedance conversion");
}

void testIdentityWithDifferentImpedancesOnEachPort() {
    const Matrix original = {{0.4, 0.1}, {0.2, 0.3}, {0.1, -0.1}, {0.5, 0.1}};
    if (renormalizeSMatrix(original, {25.0, 100.0}, {25.0, 100.0}) != original
        || calibrateSMatrixReferencePlanes(original, {{}, {}}) != original) {
        throw std::runtime_error("Equal references and zero shifts must preserve the original matrix");
    }
}

void testSignedReferencePlaneMoves() {
    const double pi = std::acos(-1.0);
    const Complex reflection(0.25, -0.125);
    const Complex transmission(0.5, -0.2);
    const Matrix original = {reflection, transmission, Complex(0.15, 0.1), {0.4, 0.1}};
    const auto shifted = calibrateSMatrixReferencePlanes(original, {{pi, 0.25, 1}, {2.0 * pi, -0.25, 1}});
    requireNear(shifted.at(0), Complex(0.0, 1.0) * reflection,
                "Moving the first plane inward must advance reflection by twice the electrical length");
    requireNear(shifted.at(1), Complex(1.0, -1.0) / std::sqrt(2.0) * transmission,
                "Transmission must use the sum of signed receiving and incident phase shifts");
    requireNear(shifted.at(3), -original.at(3), "Outward shift did not use the channel's own propagation constant");

    const auto returned = calibrateSMatrixReferencePlanes(shifted, {{pi, -0.25, 1}, {2.0 * pi, 0.25, 1}});
    for (std::size_t i = 0; i < original.size(); ++i) {
        requireNear(returned.at(i), original.at(i), "Positive and negative shifts must round-trip");
    }
}

void testPolarityChangesRowsAndColumns() {
    const Matrix original = {{0.4, 0.1}, {0.2, 0.3}, {0.1, -0.1}, {0.5, 0.1}};
    const auto flipped = calibrateSMatrixReferencePlanes(original, {{0.0, 0.0, -1}, {}});
    const Matrix expected = {original[0], -original[1], -original[2], original[3]};
    if (flipped != expected) {
        throw std::runtime_error("A polarity flip must change the respective off-diagonal row and column signs");
    }
}

void testPortDependentReferenceImpedances() {
    // Independent impedance fixture: Z11=Z22=100 ohms, Z12=Z21=10 ohms.
    const Matrix original = {149.0 / 249.0, 10.0 / 249.0, 10.0 / 249.0, -1.0 / 249.0};
    const Matrix expected = {-1.0 / 249.0, 10.0 / 249.0, 10.0 / 249.0, 149.0 / 249.0};
    const auto converted = renormalizeSMatrix(original, {25.0, 100.0}, {100.0, 25.0});
    for (std::size_t i = 0; i < expected.size(); ++i) {
        requireNear(converted.at(i), expected.at(i), "Two-port impedance conversion disagrees with the analytic Z fixture");
    }
}

void testMatchedJunctionWithOppositePlaneShifts() {
    // A through connection between 450 and 50 ohm references has reflection
    // coefficients -4/5 and +4/5 and transmission 3/5 by continuity of V,I.
    // Include phase delays (+pi/4, -pi/2) and reverse the second polarity.
    const double pi = std::acos(-1.0);
    const Complex transmission = Complex(-0.6, -0.6) / std::sqrt(2.0);
    const Matrix measured = {{0., 0.8}, transmission, transmission, -0.8};
    const auto junction = calibrateSMatrixReferencePlanes(measured, {{pi, 0.25, 1}, {pi, -0.5, -1}});
    const auto part = calibrateSMatrixReferencePlanes(measured, {{pi, 0.125, -1}, {pi, -0.125, 1}});
    const auto composed = calibrateSMatrixReferencePlanes(part, {{pi, 0.125, -1}, {pi, -0.375, -1}});
    // The incident system's first pivot is 3/5 vs 4/5 off-diagonal, so
    // partial pivoting must also permute the transformed right-hand sides.
    const auto matched = renormalizeSMatrix(junction, {450., 50.}, {50., 50.});
    const Matrix expected = {0., 1., 1., 0.};
    for (std::size_t k = 0; k < matched.size(); ++k) {
        requireNear(composed[k], junction[k], "Successive signed plane moves failed to compose");
        requireNear(matched[k], expected[k], "Lossless junction did not reduce to a matched through");
    }
    for (const auto* s : {&measured, &junction, &matched}) {
        for (std::size_t i = 0; i < 2; ++i) {
            for (std::size_t j = 0; j < 2; ++j) {
                requireNear(std::conj((*s)[2*i]) * (*s)[2*j] + std::conj((*s)[2*i+1]) * (*s)[2*j+1],
                            i == j ? 1. : 0., "Reference change broke power conservation for coherent inputs");
            }
        }
    }
}

void testNonreciprocalThreePortKeepsVoltagesAndCurrents() {
    const Matrix original = {{0.11, 0.03}, {0.12, 0.04}, {0.13, -0.01},
                             {0.14, -0.01}, {0.15, 0.02}, {0.16, 0.01},
                             {0.17, 0.05}, {0.18, 0.07}, {0.19, -0.02}};
    const std::vector<double> oldOhms = {25.0, 100.0, 64.0};
    const std::vector<double> newOhms = {144.0, 49.0, 36.0};
    const auto reference = renormalizeSMatrix(original, oldOhms, newOhms);
    const auto returned = renormalizeSMatrix(reference, newOhms, oldOhms);
    for (std::size_t i = 0; i < original.size(); ++i) {
        requireNear(returned.at(i), original.at(i), "Unequal impedance conversion must round-trip a nonreciprocal matrix");
    }

    const std::vector<Complex> originalIncident = {{0.2, 0.1}, {0.1, -0.2}, {-0.3, 0.2}};
    std::vector<Complex> newIncident(3), expectedOutgoing(3);
    for (std::size_t receive = 0; receive < 3; ++receive) {
        Complex outgoing;
        for (std::size_t incident = 0; incident < 3; ++incident) {
            outgoing += original[3 * incident + receive] * originalIncident[incident];
        }
        const Complex voltage = std::sqrt(oldOhms[receive]) * (originalIncident[receive] + outgoing);
        const Complex current = (originalIncident[receive] - outgoing) / std::sqrt(oldOhms[receive]);
        const double rootImpedance = std::sqrt(newOhms[receive]);
        newIncident[receive] = 0.5 * (voltage / rootImpedance + current * rootImpedance);
        expectedOutgoing[receive] = 0.5 * (voltage / rootImpedance - current * rootImpedance);
    }
    for (std::size_t receive = 0; receive < 3; ++receive) {
        Complex outgoing;
        for (std::size_t incident = 0; incident < 3; ++incident) {
            outgoing += reference[3 * incident + receive] * newIncident[incident];
        }
        requireNear(outgoing, expectedOutgoing[receive], "Power-wave basis change did not preserve terminal voltage and current");
    }
}

void testInvalidInputsAndSingularity() {
    const double infinity = std::numeric_limits<double>::infinity();
    const double nan = std::numeric_limits<double>::quiet_NaN();
    for (double value : {0.0, -50.0, infinity, nan}) {
        requireThrows<std::invalid_argument>([value] { renormalizeSMatrix({0.0}, {value}, {50.0}); },
                                             "Invalid native impedance accepted");
        requireThrows<std::invalid_argument>([value] { renormalizeSMatrix({0.0}, {50.0}, {value}); },
                                             "Invalid target impedance accepted");
    }
    requireThrows<std::invalid_argument>([nan] { renormalizeSMatrix({{nan, 0.0}}, {50.0}, {50.0}); },
                                         "Nonfinite S parameter accepted with identical impedances");
    requireThrows<std::invalid_argument>([infinity] { calibrateSMatrixReferencePlanes({0.0}, {{0.0, infinity, 1}}); },
                                         "Nonfinite reference plane accepted");
    requireThrows<std::invalid_argument>([infinity] { calibrateSMatrixReferencePlanes({{0.0, infinity}}, {{}}); },
                                         "Nonfinite S parameter accepted for reference-plane calibration");
    requireThrows<std::invalid_argument>([] { calibrateSMatrixReferencePlanes({0.0}, {{5.0, 1.0, 0}}); },
                                         "Invalid polarity accepted");
    requireThrows<std::invalid_argument>([] { calibrateSMatrixReferencePlanes({0.0}, {{0.0, 1.0, 1}}); },
                                         "Reference plane moved without a propagating phase constant");
    requireThrows<std::invalid_argument>([] { renormalizeSMatrix({0.0}, {50.0, 50.0}, {50.0}); },
                                         "Different native and target impedance counts accepted");
    requireThrows<std::invalid_argument>([] { calibrateSMatrixReferencePlanes({0.0}, {{}, {}}); },
                                         "Matrix/channel size mismatch accepted");
    requireThrows<std::runtime_error>([] { renormalizeSMatrix({-5.0 / 3.0}, {200.0}, {50.0}); },
                                      "Singular incident-wave basis change accepted");
    // Deliberately active algebraic fixture. P + QS has two nonzero
    // diagonal entries but vanishes along (1,1) after cancellation.
    requireThrows<std::runtime_error>([] {
        renormalizeSMatrix({0., -1.25, -1.25, 0.}, {450., 450.}, {50., 50.});
    }, "Rank-deficient two-channel incident transformation accepted");
}

}  // namespace

int main() {
    try {
        testIncidentColumnLayout();
        testOnePortImpedance();
        testIdentityWithDifferentImpedancesOnEachPort();
        testSignedReferencePlaneMoves();
        testPolarityChangesRowsAndColumns();
        testPortDependentReferenceImpedances();
        testMatchedJunctionWithOppositePlaneShifts();
        testNonreciprocalThreePortKeepsVoltagesAndCurrents();
        testInvalidInputsAndSingularity();
    } catch (const std::exception& error) {
        std::cerr << "S-matrix calibration test failed: " << error.what() << '\n';
        return 1;
    }
    std::cout << "S-matrix calibration tests passed\n";
}
