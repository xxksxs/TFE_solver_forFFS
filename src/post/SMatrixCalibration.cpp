#include "bpfem/post/SMatrixCalibration.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fem::post {
namespace {

using Complex = std::complex<double>;
using Matrix = std::vector<Complex>;

bool finite(Complex value) {
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

void validateMatrix(const Matrix& matrix, std::size_t count) {
    if (count == 0 || matrix.size() / count != count || matrix.size() % count != 0) {
        throw std::invalid_argument("Expected a complete column-major S matrix with one entry per channel pair");
    }
    if (!std::all_of(matrix.begin(), matrix.end(), finite)) {
        throw std::invalid_argument("S matrix contains a non-finite coefficient");
    }
}

// Solve A^T X^T = B^T for all rows of X using the same pivoted elimination.
// A and B use column-major storage, so their transposes are row-major views.
void solveRight(Matrix& denominator, Matrix& numerator, std::size_t count, double scale) {
    const double pivotTolerance = 64.0 * std::numeric_limits<double>::epsilon() * scale;
    for (std::size_t pivot = 0; pivot < count; ++pivot) {
        std::size_t bestRow = pivot;
        for (std::size_t row = pivot + 1; row < count; ++row) {
            if (std::abs(denominator[row * count + pivot]) > std::abs(denominator[bestRow * count + pivot])) {
                bestRow = row;
            }
        }
        const double magnitude = std::abs(denominator[bestRow * count + pivot]);
        if (!std::isfinite(magnitude) || magnitude <= pivotTolerance) {
            throw std::runtime_error("S-matrix renormalization has a singular or ill-conditioned incident-wave transformation");
        }
        if (bestRow != pivot) {
            for (std::size_t col = 0; col < count; ++col) {
                std::swap(denominator[bestRow * count + col], denominator[pivot * count + col]);
                std::swap(numerator[bestRow * count + col], numerator[pivot * count + col]);
            }
        }
        for (std::size_t row = pivot + 1; row < count; ++row) {
            const Complex factor = denominator[row * count + pivot] / denominator[pivot * count + pivot];
            for (std::size_t col = pivot + 1; col < count; ++col) {
                denominator[row * count + col] -= factor * denominator[pivot * count + col];
            }
            for (std::size_t col = 0; col < count; ++col) {
                numerator[row * count + col] -= factor * numerator[pivot * count + col];
            }
        }
    }
    for (std::size_t row = count; row-- > 0;) {
        for (std::size_t col = 0; col < count; ++col) {
            Complex value = numerator[row * count + col];
            for (std::size_t k = row + 1; k < count; ++k) {
                value -= denominator[row * count + k] * numerator[k * count + col];
            }
            numerator[row * count + col] = value / denominator[row * count + row];
        }
    }
}

}  // namespace

std::vector<std::complex<double>> calibrateSMatrixReferencePlanes(
    const std::vector<std::complex<double>>& columnMajor,
    const std::vector<SMatrixPortCalibration>& ports) {
    validateMatrix(columnMajor, ports.size());
    std::vector<Complex> factors;
    factors.reserve(ports.size());
    for (const auto& port : ports) {
        if (!std::isfinite(port.phaseConstantRadPerMeter) || port.phaseConstantRadPerMeter < 0.0
            || !std::isfinite(port.shiftTowardDeviceMeters) || (port.polarity != 1 && port.polarity != -1)) {
            throw std::invalid_argument("Invalid S-matrix phase constant, reference-plane distance or polarity");
        }
        if (port.shiftTowardDeviceMeters != 0.0 && port.phaseConstantRadPerMeter == 0.0) {
            throw std::invalid_argument("A reference-plane shift requires a positive propagating phase constant");
        }
        const double phase = port.phaseConstantRadPerMeter * port.shiftTowardDeviceMeters;
        if (!std::isfinite(phase)) {
            throw std::invalid_argument("Reference-plane electrical length is not finite");
        }
        // Inward motion removes a section of line with exp(-j beta d) propagation.
        factors.push_back(static_cast<double>(port.polarity) * std::polar(1.0, phase));
    }
    Matrix shifted(columnMajor.size());
    const std::size_t count = ports.size();
    for (std::size_t incident = 0; incident < count; ++incident) {
        for (std::size_t receive = 0; receive < count; ++receive) {
            const auto index = incident * count + receive;
            shifted[index] = (factors[receive] * factors[incident]) * columnMajor[index];
            if (!finite(shifted[index])) {
                throw std::runtime_error("Reference-plane transformation produced a non-finite S-matrix coefficient");
            }
        }
    }
    return shifted;
}

std::vector<std::complex<double>> renormalizeSMatrix(
    const std::vector<std::complex<double>>& columnMajor,
    const std::vector<double>& nativeOhms,
    const std::vector<double>& targetOhms) {
    const std::size_t count = nativeOhms.size();
    validateMatrix(columnMajor, count);
    if (targetOhms.size() != count) {
        throw std::invalid_argument("Expected one native and one target impedance per S-matrix channel");
    }
    for (std::size_t port = 0; port < count; ++port) {
        if (!std::isfinite(nativeOhms[port]) || nativeOhms[port] <= 0.0
            || !std::isfinite(targetOhms[port]) || targetOhms[port] <= 0.0) {
            throw std::invalid_argument("Native and target reference impedances must be finite positive real values");
        }
    }
    if (nativeOhms == targetOhms) {
        return columnMajor;
    }

    // Preserve voltage and current under the power-wave basis change.
    // a' = (P + Q*S)*a and b' = (Q + P*S)*a, for diagonal P and Q.
    Matrix denominator(columnMajor.size()), numerator(columnMajor.size());
    double scale = 0.0;
    for (std::size_t receive = 0; receive < count; ++receive) {
        const double oldRoot = std::sqrt(nativeOhms[receive]);
        const double newRoot = std::sqrt(targetOhms[receive]);
        const double halfRatio = (0.5 * oldRoot) / newRoot;
        const double halfInverse = (0.5 * newRoot) / oldRoot;
        const double p = halfRatio + halfInverse;
        const double q = halfRatio - halfInverse;
        for (std::size_t incident = 0; incident < count; ++incident) {
            const auto index = incident * count + receive;
            const Complex mixed = q * columnMajor[index];
            denominator[index] = mixed;
            numerator[index] = p * columnMajor[index];
            if (receive == incident) {
                denominator[index] += p;
                numerator[index] += q;
            }
            // Count both terms before cancellation when setting the pivot scale.
            scale = std::max({scale, p, std::abs(mixed)});
            if (!finite(denominator[index]) || !finite(numerator[index]) || !std::isfinite(scale)) {
                throw std::runtime_error("Reference impedances produced an unrepresentable S-matrix transformation");
            }
        }
    }
    solveRight(denominator, numerator, count, scale);
    if (!std::all_of(numerator.begin(), numerator.end(), finite)) {
        throw std::runtime_error("S-matrix renormalization produced a non-finite coefficient");
    }
    return numerator;
}

}  // namespace fem::post
