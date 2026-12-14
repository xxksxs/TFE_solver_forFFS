#pragma once

#include <complex>
#include <vector>

namespace fem::post {

struct SMatrixPortCalibration {
    double phaseConstantRadPerMeter = 0.0;
    double shiftTowardDeviceMeters = 0.0;
    int polarity = 1;
};

// Column-major S(receive, incident), with one entry in ports per channel.
// For exp(+j omega t), a positive distance moves the reference plane inward.
std::vector<std::complex<double>> calibrateSMatrixReferencePlanes(
    const std::vector<std::complex<double>>& columnMajor,
    const std::vector<SMatrixPortCalibration>& ports);

// Renormalize propagating power waves using positive real impedances in ohms.
// Use the native reference planes or apply calibrateSMatrixReferencePlanes first.
std::vector<std::complex<double>> renormalizeSMatrix(
    const std::vector<std::complex<double>>& columnMajor,
    const std::vector<double>& nativeOhms,
    const std::vector<double>& targetOhms);

}  // namespace fem::post
