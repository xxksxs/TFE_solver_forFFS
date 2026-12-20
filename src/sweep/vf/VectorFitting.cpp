#include "bpfem/sweep/vf/VectorFitting.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

#ifdef BPFEM_USE_MKL
#include <mkl_lapacke.h>
#endif

namespace fem::fastsweep {
namespace {

using Complex = std::complex<double>;

bool finite(Complex value) {
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

// Poles are public. Check the conjugate-pair layout before using two-column
// real blocks, including when the caller changed a previously fitted model.
bool validModelLayout(const VectorFitModel& model) {
    const auto channels = model.directTerms().size();
    const auto residues = model.residues().size();
    if (!channels || residues % channels != 0 || residues / channels != model.poles.size()) return false;
    for (std::size_t k = 0; k < model.poles.size(); ++k) {
        const auto pole = model.poles[k];
        if (!finite(pole) || pole.real() >= 0.0) return false;
        if (pole.imag() != 0.0) {
            if (k + 1 >= model.poles.size() || model.poles[k + 1] != std::conj(pole)) return false;
            ++k;
        }
    }
    return true;
}

#ifdef BPFEM_USE_MKL

constexpr double epsilon = std::numeric_limits<double>::epsilon();

lapack_int lapackSize(std::size_t size) {
    if (size > static_cast<std::size_t>(std::numeric_limits<lapack_int>::max())) {
        throw std::invalid_argument("Vector fitting matrix size exceeds the LAPACK index range");
    }
    return static_cast<lapack_int>(size);
}

struct RealMatrix {
    lapack_int rows;
    lapack_int columns;
    std::vector<double> values;

    RealMatrix(lapack_int rows_, lapack_int columns_)
        : rows(rows_), columns(columns_) {
        // ILP64 permits dimensions whose product does not fit in the host vector.
        if (rows < 0 || columns < 0 ||
            (columns != 0 && static_cast<std::size_t>(rows) > values.max_size() / static_cast<std::size_t>(columns))) {
            throw std::length_error("Vector fitting dense matrix exceeds the addressable range");
        }
        values.resize(static_cast<std::size_t>(rows) * static_cast<std::size_t>(columns));
    }

    double& operator()(lapack_int row, lapack_int column) {
        return values[static_cast<std::size_t>(column) * rows + row];
    }
    double operator()(lapack_int row, lapack_int column) const {
        return values[static_cast<std::size_t>(column) * rows + row];
    }
};

void checkLapack(lapack_int status, const char* operation) {
    if (status != 0) {
        throw std::runtime_error(std::string("Vector fitting ") + operation
                                 + " failed (LAPACK info " + std::to_string(status) + ")");
    }
}

// Scale the columns before SVD least squares and undo that normalization in the
// returned coefficients. Rank truncation handles overparameterized fits.
RealMatrix leastSquares(RealMatrix matrix, RealMatrix rhs, VectorFitRank& numericalRank) {
    std::vector<double> scales(static_cast<std::size_t>(matrix.columns));
    for (lapack_int column = 0; column < matrix.columns; ++column) {
        double norm = 0.0;
        for (lapack_int row = 0; row < matrix.rows; ++row) {
            const double magnitude = std::abs(matrix(row, column));
            if (!std::isfinite(magnitude)) throw std::runtime_error("Vector fitting nonfinite least-squares system");
            norm = std::max(norm, magnitude);
        }
        const double scale = norm == 0.0 ? 1.0 : norm;
        scales[static_cast<std::size_t>(column)] = scale;
        for (lapack_int row = 0; row < matrix.rows; ++row) matrix(row, column) /= scale;
    }
    std::vector<double> singularValues(static_cast<std::size_t>(matrix.columns));
    lapack_int rank = 0;
    checkLapack(LAPACKE_dgelss(LAPACK_COL_MAJOR, matrix.rows, matrix.columns, rhs.columns,
                              matrix.values.data(), matrix.rows, rhs.values.data(), rhs.rows,
                              singularValues.data(), 64.0 * epsilon, &rank), "least squares");
    numericalRank = {static_cast<std::size_t>(rank), static_cast<std::size_t>(matrix.columns)};
    for (lapack_int column = 0; column < rhs.columns; ++column) {
        for (lapack_int row = 0; row < matrix.columns; ++row) {
            rhs(row, column) /= scales[static_cast<std::size_t>(row)];
            if (!std::isfinite(rhs(row, column))) {
                throw std::runtime_error("Vector fitting produced nonfinite coefficients");
            }
        }
    }
    return rhs;
}

std::vector<Complex> startPoles(int count, double low, double high) {
    std::vector<Complex> poles;
    poles.reserve(static_cast<std::size_t>(count));
    const int pairs = count / 2;
    if (count % 2 != 0) poles.emplace_back(-0.5 * (low + high), 0.0);
    for (int i = 0; i < pairs; ++i) {
        const double ratio = pairs > 1 ? static_cast<double>(i) / (pairs - 1) : 0.5;
        const double omega = low + ratio * (high - low);
        const Complex pole(-0.01 * std::max(omega, 0.1), omega);
        poles.push_back(pole);
        poles.push_back(std::conj(pole));
    }
    return poles;
}

// Each conjugate pair uses two real unknowns, Re(r) and Im(r). Every column
// therefore represents a real-rational basis function over the entire s plane.
// For s=j f/f_s, L d/df[1/(s-p)] = -j(L/f_s)/(s-p)^2. Only a value
// observation has a nonzero direct term. Never use the weight as a row tag.
std::vector<Complex> basisAt(Complex s, const std::vector<Complex>& poles,
                             std::optional<double> derivativeScale) {
    std::vector<Complex> basis(poles.size() + 1);
    const auto term = [s, derivativeScale](Complex pole) {
        const auto inverse = 1.0 / (s - pole);
        return derivativeScale ? Complex(0.0, -*derivativeScale) * inverse * inverse : inverse;
    };
    for (std::size_t k = 0; k < poles.size(); ++k) {
        const Complex positive = term(poles[k]);
        if (poles[k].imag() == 0.0) {
            basis[k] = positive;
        } else {
            const Complex negative = term(poles[k + 1]);
            basis[k] = positive + negative;
            basis[k + 1] = Complex(0.0, 1.0) * (positive - negative);
            ++k;
        }
    }
    if (!derivativeScale) basis.back() = 1.0;
    return basis;
}

// Each complex observation occupies two real rows. Values come first and
// the optional derivatives follow in sample order. The numerator QR, the
// product rule in the denominator and the fixed-pole solve share this layout.
struct ObservationGrid {
    std::vector<double> frequencies;  // f / max(f), in input order
    std::vector<std::size_t> derivativeSamples;
    double frequencyScaleHz = 0.;
    double derivativeScale = 0.;
    double minimum = 0.;
    bool nonzeroDerivative = false;

    lapack_int valueRows() const { return lapackSize(2 * frequencies.size()); }
    lapack_int rows() const { return lapackSize(2 * (frequencies.size() + derivativeSamples.size())); }
};

ObservationGrid prepareGrid(const std::vector<SParameterMatrixPoint>& samples,
                            const std::vector<std::vector<Complex>>& dSdfPerHz,
                            double derivativeLengthHz) {
    ObservationGrid grid;
    const auto channels = samples.front().values.size();
    auto& derivativeSamples = grid.derivativeSamples;
    if (!dSdfPerHz.empty()) {
        if (dSdfPerHz.size() != samples.size() || !std::isfinite(derivativeLengthHz) || derivativeLengthHz <= 0.0) {
            throw std::invalid_argument("VF derivative observations require one entry per sample and a positive finite length");
        }
        for (std::size_t i = 0; i < dSdfPerHz.size(); ++i) {
            const auto& slope = dSdfPerHz[i];
            if (slope.empty()) continue;
            if (slope.size() != channels || !std::all_of(slope.begin(), slope.end(), [&](Complex value) {
                    return finite(value * derivativeLengthHz);
                })) {
                throw std::invalid_argument("VF derivative matrix must match the S matrix and have finite scaled entries");
            }
            derivativeSamples.push_back(i);
            grid.nonzeroDerivative = grid.nonzeroDerivative || std::any_of(slope.begin(), slope.end(), [](Complex value) {
                return value != Complex{};
            });
        }
    }

    auto& frequencies = grid.frequencies;
    frequencies.reserve(samples.size());
    for (const auto& sample : samples) {
        if (sample.values.size() != channels) throw std::invalid_argument("Vector fitting sample matrix size mismatch");
        if (!(sample.frequencyHz > 0.0) || !std::isfinite(sample.frequencyHz)
            || !std::all_of(sample.values.begin(), sample.values.end(), finite)) {
            throw std::invalid_argument("Vector fitting samples require positive finite frequencies and finite S values");
        }
        frequencies.push_back(sample.frequencyHz);
    }

    grid.frequencyScaleHz = *std::max_element(frequencies.begin(), frequencies.end());
    const double derivativeScale = derivativeSamples.empty() ? 0.0 : derivativeLengthHz / grid.frequencyScaleHz;
    if (!derivativeSamples.empty() && (!(derivativeScale > 0.0) || !std::isfinite(derivativeScale))) {
        throw std::invalid_argument("VF normalized derivative weight must be positive and finite");
    }
    for (double& frequency : frequencies) frequency /= grid.frequencyScaleHz;
    // Keep the sample order for the QR and derivative rows. Sorted sweeps need no scratch copy.
    std::vector<double> sorted;
    if (!std::is_sorted(frequencies.begin(), frequencies.end())) {
        sorted = frequencies;
        std::sort(sorted.begin(), sorted.end());
    }
    const auto& ordered = sorted.empty() ? frequencies : sorted;
    if (std::adjacent_find(ordered.begin(), ordered.end()) != ordered.end()) {
        throw std::invalid_argument("Duplicate vector fitting sample frequencies");
    }
    if (ordered.front() == 0.0) {
        throw std::invalid_argument("Vector fitting frequency scale is outside the representable range");
    }
    grid.derivativeScale = derivativeScale;
    grid.minimum = ordered.front();
    return grid;
}

std::pair<RealMatrix, std::vector<double>> scaledResponse(
    const ObservationGrid& grid, const std::vector<SParameterMatrixPoint>& samples,
    const std::vector<std::vector<Complex>>& dSdfPerHz, double derivativeLengthHz) {
    // Give weak channels a voice in the relocation without upweighting
    // numerical noise or dividing by the value at an individual notch.
    const auto channels = samples.front().values.size();
    const auto& derivativeSamples = grid.derivativeSamples;
    const auto valueRows = grid.valueRows();
    RealMatrix response(grid.rows(), lapackSize(channels));
    std::vector<double> channelScales(channels);
    for (std::size_t i = 0; i < samples.size(); ++i) {
        for (std::size_t channel = 0; channel < channels; ++channel) {
            const Complex value = samples[i].values[channel];
            response(lapackSize(2 * i), lapackSize(channel)) = value.real();
            response(lapackSize(2 * i + 1), lapackSize(channel)) = value.imag();
            channelScales[channel] = std::max({channelScales[channel], std::abs(value.real()), std::abs(value.imag())});
        }
    }
    for (std::size_t i = 0; i < derivativeSamples.size(); ++i) {
        for (std::size_t channel = 0; channel < channels; ++channel) {
            const auto value = derivativeLengthHz * dSdfPerHz[derivativeSamples[i]][channel];
            const auto row = valueRows + lapackSize(2 * i);
            response(row, lapackSize(channel)) = value.real();
            response(row + 1, lapackSize(channel)) = value.imag();
        }
    }
    const double floor = std::max(1e-3 * *std::max_element(channelScales.begin(), channelScales.end()),
                                  std::numeric_limits<double>::min());
    for (lapack_int channel = 0; channel < response.columns; ++channel) {
        auto& scale = channelScales[static_cast<std::size_t>(channel)];
        scale = std::max(scale, floor);
        for (lapack_int row = 0; row < response.rows; ++row) {
            response(row, channel) /= scale;
            if (!std::isfinite(response(row, channel))) {
                throw std::runtime_error("Vector fitting produced a nonfinite normalized response");
            }
        }
    }
    return {std::move(response), std::move(channelScales)};
}

RealMatrix numeratorBasis(const ObservationGrid& grid, const std::vector<Complex>& poles) {
    const auto& frequencies = grid.frequencies;
    const auto& derivativeSamples = grid.derivativeSamples;
    RealMatrix basis(grid.rows(), lapackSize(poles.size() + 1));
    const auto writeRow = [&](std::size_t i, double f, std::optional<double> scale) {
        const auto sampleBasis = basisAt(Complex(0.0, f), poles, scale);
        for (lapack_int k = 0; k < basis.columns; ++k) {
            const auto term = sampleBasis[static_cast<std::size_t>(k)];
            if (!finite(term)) throw std::runtime_error("Vector fitting produced a nonfinite basis");
            basis(lapackSize(2 * i), k) = term.real();
            basis(lapackSize(2 * i + 1), k) = term.imag();
        }
    };
    for (std::size_t i = 0; i < frequencies.size(); ++i) writeRow(i, frequencies[i], std::nullopt);
    for (std::size_t i = 0; i < derivativeSamples.size(); ++i) {
        writeRow(frequencies.size() + i, frequencies[derivativeSamples[i]], grid.derivativeScale);
    }
    return basis;
}

// Deschrijver et al. (2008), §III-A: eliminate each channel numerator by QR.
// The numerator design is identical for all channels, so compute its QR once.
RealMatrix reducedDenominatorSystem(const RealMatrix& basis, const RealMatrix& samples,
                                    const ObservationGrid& grid) {
    const auto& derivativeSamples = grid.derivativeSamples;
    const auto valueRows = grid.valueRows();
    RealMatrix qr = basis;
    std::vector<double> tau(static_cast<std::size_t>(basis.columns));
    checkLapack(LAPACKE_dgeqrf(LAPACK_COL_MAJOR, qr.rows, qr.columns, qr.values.data(),
                              qr.rows, tau.data()), "numerator QR");
    for (lapack_int k = 0; k < qr.columns; ++k) {
        if (!std::isfinite(qr(k, k)) || !std::isfinite(tau[static_cast<std::size_t>(k)])) {
            throw std::runtime_error("Vector fitting nonfinite QR factor");
        }
    }

    const lapack_int reducedRows = basis.rows - basis.columns;
    const auto blocks = static_cast<std::size_t>(samples.columns);
    if (reducedRows < 0 || blocks == 0 ||
        static_cast<std::size_t>(reducedRows) > (std::numeric_limits<std::size_t>::max() - 1) / blocks) {
        throw std::length_error("Vector fitting denominator row count exceeds the index range");
    }
    RealMatrix system(lapackSize(static_cast<std::size_t>(reducedRows) * blocks + 1), basis.columns);
    RealMatrix channelBlock(basis.rows, basis.columns);
    for (lapack_int channel = 0; channel < samples.columns; ++channel) {
        for (lapack_int k = 0; k < basis.columns; ++k) {
            for (lapack_int row = 0; row < valueRows; row += 2) {
                const Complex response(samples(row, channel), samples(row + 1, channel));
                const Complex phi(basis(row, k), basis(row + 1, k));
                const Complex value = response * phi;
                if (!finite(value)) throw std::runtime_error("Vector fitting nonfinite channel product");
                channelBlock(row, k) = value.real();
                channelBlock(row + 1, k) = value.imag();
            }
            for (std::size_t i = 0; i < derivativeSamples.size(); ++i) {
                const auto valueRow = lapackSize(2 * derivativeSamples[i]);
                const auto slopeRow = valueRows + lapackSize(2 * i);
                const Complex response(samples(valueRow, channel), samples(valueRow + 1, channel));
                const Complex slope(samples(slopeRow, channel), samples(slopeRow + 1, channel));
                const Complex phi(basis(valueRow, k), basis(valueRow + 1, k));
                const Complex dPhi(basis(slopeRow, k), basis(slopeRow + 1, k));
                const Complex value = response * dPhi + slope * phi;
                if (!finite(value)) throw std::runtime_error("Vector fitting nonfinite derivative channel product");
                channelBlock(slopeRow, k) = value.real();
                channelBlock(slopeRow + 1, k) = value.imag();
            }
        }
        checkLapack(LAPACKE_dormqr(LAPACK_COL_MAJOR, 'L', 'T', channelBlock.rows,
                                  channelBlock.columns, qr.columns, qr.values.data(), qr.rows,
                                  tau.data(), channelBlock.values.data(), channelBlock.rows),
                    "channel projection");
        for (lapack_int k = 0; k < basis.columns; ++k) {
            for (lapack_int row = 0; row < reducedRows; ++row) {
                system(channel * reducedRows + row, k) = channelBlock(basis.columns + row, k);
            }
        }
    }
    return system;
}

RealMatrix denominatorCoefficients(const RealMatrix& basis, const RealMatrix& samples,
                                   VectorFitRank& numericalRank, const ObservationGrid& grid) {
    const auto valueRows = grid.valueRows();
    auto system = reducedDenominatorSystem(basis, samples, grid);
    const lapack_int last = system.rows - 1;
    const lapack_int poles = system.columns - 1;

    // Relaxed VF (Gustavsen 2006, eqs. 7–9): the mean real value of sigma
    // at the samples is one. The last coefficient d of sigma is free.
    const double weight = LAPACKE_dlange(LAPACK_COL_MAJOR, 'F', samples.rows, samples.columns,
                                         samples.values.data(), samples.rows);
    if (!std::isfinite(weight)) throw std::runtime_error("Vector fitting nonfinite normalization weight");
    RealMatrix rhs(system.rows, 1);
    rhs(last, 0) = weight;
    // Real and imaginary rows come in pairs. Slope rows do not enter this mean.
    const double sampleCount = 0.5 * static_cast<double>(valueRows);
    for (lapack_int k = 0; k < basis.columns; ++k) {
        double sum = 0.0;
        for (lapack_int row = 0; row < valueRows; row += 2) sum += basis(row, k);
        system(last, k) = weight * (sum / sampleCount);
    }
    auto coefficients = leastSquares(system, std::move(rhs), numericalRank);
    if (std::abs(coefficients(poles, 0)) >= 1.0e-8) return coefficients;

    // Fix d = 1 when the rank-one eigenvalue update would divide by a small d.
    // The normalization of the auxiliary denominator leaves its zeros unchanged.
    RealMatrix fixed(last, poles);
    RealMatrix fixedRhs(last, 1);
    for (lapack_int row = 0; row < last; ++row) {
        fixedRhs(row, 0) = -system(row, poles);
        for (lapack_int k = 0; k < poles; ++k) fixed(row, k) = system(row, k);
    }
    const auto fixedCoefficients = leastSquares(std::move(fixed), std::move(fixedRhs), numericalRank);
    for (lapack_int k = 0; k < poles; ++k) coefficients(k, 0) = fixedCoefficients(k, 0);
    coefficients(poles, 0) = 1.0;
    return coefficients;
}

std::vector<Complex> relocatePoles(const std::vector<Complex>& poles,
                                   const RealMatrix& coefficients) {
    const auto count = lapackSize(poles.size());
    const double direct = coefficients(count, 0);
    RealMatrix eigenproblem(count, count);
    for (lapack_int k = 0; k < count; ++k) {
        const Complex pole = poles[static_cast<std::size_t>(k)];
        eigenproblem(k, k) = pole.real();
        const bool isPair = pole.imag() != 0.0;
        if (isPair) {
            eigenproblem(k + 1, k + 1) = pole.real();
            eigenproblem(k, k + 1) = pole.imag();
            eigenproblem(k + 1, k) = -pole.imag();
        }
        // Zeros of sigma are eig(A - b*c^T/d), using real 2x2 pole blocks.
        for (lapack_int j = 0; j < count; ++j) {
            eigenproblem(k, j) -= (isPair ? 2.0 : 1.0) * coefficients(j, 0) / direct;
            if (!std::isfinite(eigenproblem(k, j))) {
                throw std::runtime_error("Vector fitting nonfinite pole relocation matrix");
            }
        }
        if (isPair) ++k;
    }

    std::vector<double> real(static_cast<std::size_t>(count));
    std::vector<double> imag(static_cast<std::size_t>(count));
    double unused = 0.0;
    checkLapack(LAPACKE_dgeev(LAPACK_COL_MAJOR, 'N', 'N', count, eigenproblem.values.data(),
                             count, real.data(), imag.data(), &unused, 1, &unused, 1),
                "pole relocation");

    std::vector<Complex> distinct;
    for (std::size_t k = 0; k < real.size(); ++k) {
        if (imag[k] < 0.0) continue;
        const Complex pole(-std::max(std::abs(real[k]), 64.0 * epsilon), imag[k]);
        if (!finite(pole)) throw std::runtime_error("Vector fitting produced a nonfinite pole");
        if (std::none_of(distinct.begin(), distinct.end(), [&](Complex other) {
                return (pole.imag() == 0.0) == (other.imag() == 0.0)
                    && std::abs(pole - other) <= 64.0 * epsilon * std::max(1.0, std::abs(pole));
            })) {
            distinct.push_back(pole);
        }
    }
    std::sort(distinct.begin(), distinct.end(), [](Complex a, Complex b) {
        return a.imag() == b.imag() ? a.real() < b.real() : a.imag() < b.imag();
    });
    std::vector<Complex> relocated;
    for (Complex pole : distinct) {
        relocated.push_back(pole);
        if (pole.imag() != 0.0) relocated.push_back(std::conj(pole));
    }
    return relocated;
}

bool samePoles(const std::vector<Complex>& old, const std::vector<Complex>& relocated) {
    return old.size() == relocated.size()
        && std::equal(old.begin(), old.end(), relocated.begin(), [](Complex a, Complex b) {
            return std::abs(a - b) <= 1.0e-7 * std::max({1.0, std::abs(a), std::abs(b)});
        });
}

#endif  // BPFEM_USE_MKL

}  // namespace

std::optional<VfObservationGains> estimateVfObservationGains(
    const VectorFitModel& model, const std::vector<double>& trainingHz, const std::vector<double>& slopesHz,
    double slopeHz, double newHz, const std::vector<double>& scoringHz, double derivativeLengthHz) {
#ifndef BPFEM_USE_MKL
    (void)model; (void)trainingHz; (void)slopesHz; (void)slopeHz; (void)newHz; (void)scoringHz; (void)derivativeLengthHz;
    return std::nullopt;
#else
    const auto scale = model.frequencyScaleHz();
    if (!model.hasFullNumericalRank() || !validModelLayout(model) || !(scale > 0.0)
        || trainingHz.empty() || scoringHz.empty()) return std::nullopt;
    const double derivativeScale = derivativeLengthHz / scale;
    if (!(derivativeScale > 0.0) || !std::isfinite(derivativeScale)) return std::nullopt;
    const auto validFrequency = [scale](double f) { return std::isfinite(f / scale); };
    if (!validFrequency(slopeHz) || !validFrequency(newHz)
        || !std::all_of(trainingHz.begin(), trainingHz.end(), validFrequency)
        || !std::all_of(slopesHz.begin(), slopesHz.end(), validFrequency)
        || !std::all_of(scoringHz.begin(), scoringHz.end(), validFrequency)) return std::nullopt;
    const auto columns = lapackSize(model.poles.size() + 1);
    RealMatrix gram(columns, columns);
    const auto row = [&](double f, bool slope) {
        return basisAt({0.0, f / scale}, model.poles, slope ? std::optional<double>(derivativeScale) : std::nullopt);
    };
    const auto add = [&](const auto& basis) {
        for (lapack_int j = 0; j < columns; ++j) {
            for (lapack_int i = j; i < columns; ++i) {
                gram(i, j) += (std::conj(basis[i]) * basis[j]).real();
            }
        }
    };
    for (double f : trainingHz) add(row(f, false));
    for (double f : slopesHz) add(row(f, true));
    std::vector<double> columnScales(static_cast<std::size_t>(columns));
    for (lapack_int i = 0; i < columns; ++i) {
        columnScales[i] = std::sqrt(gram(i, i));
        if (!std::isfinite(columnScales[i]) || columnScales[i] == 0.0) return std::nullopt;
    }
    double trace = 0.0;
    for (lapack_int j = 0; j < columns; ++j) {
        for (lapack_int i = j; i < columns; ++i) {
            gram(i, j) /= columnScales[i] * columnScales[j];
            if (!std::isfinite(gram(i, j))) return std::nullopt;
        }
        trace += gram(j, j);
    }
    const double ridge = 1e-8 * std::max(1.0, trace / static_cast<double>(columns));
    for (lapack_int i = 0; i < columns; ++i) gram(i, i) += ridge;
    if (LAPACKE_dpotrf(LAPACK_COL_MAJOR, 'L', columns, gram.values.data(), columns) != 0) return std::nullopt;

    const auto gain = [&](const auto& basis) -> std::optional<double> {
        RealMatrix h(columns, 2);
        for (lapack_int i = 0; i < columns; ++i) {
            h(i, 0) = basis[i].real() / columnScales[i];
            h(i, 1) = basis[i].imag() / columnScales[i];
            if (!std::isfinite(h(i, 0)) || !std::isfinite(h(i, 1))) return std::nullopt;
        }
        RealMatrix z = h;
        if (LAPACKE_dpotrs(LAPACK_COL_MAJOR, 'L', columns, 2, gram.values.data(), columns,
                          z.values.data(), columns) != 0) return std::nullopt;
        // Woodbury: subtract Z (I + H Z)^-1 Z^T from the inverse information matrix.
        double k00 = 1.0, k01 = 0.0, k11 = 1.0;
        for (lapack_int i = 0; i < columns; ++i) {
            k00 += h(i, 0) * z(i, 0);
            k01 += h(i, 0) * z(i, 1);
            k11 += h(i, 1) * z(i, 1);
        }
        const double q00 = std::sqrt(k00);
        const double q01 = k01 / q00;
        const double q11 = std::sqrt(k11 - q01 * q01);
        if (!(q00 > 0.0 && q11 > 0.0) || !std::isfinite(q00) || !std::isfinite(q11)) return std::nullopt;
        double total = 0.0;
        for (double f : scoringHz) {
            const auto output = row(f, false);
            Complex x{}, y{};
            for (lapack_int i = 0; i < columns; ++i) {
                x += output[i] * (z(i, 0) / columnScales[i]);
                y += output[i] * (z(i, 1) / columnScales[i]);
            }
            x /= q00;
            y = (y - q01 * x) / q11;
            total += std::norm(x) + std::norm(y);
        }
        if (!std::isfinite(total)) return std::nullopt;
        return total / static_cast<double>(scoringHz.size());
    };
    const auto slope = gain(row(slopeHz, true));
    const auto value = gain(row(newHz, false));
    if (!slope || !value) return std::nullopt;
    return VfObservationGains{*slope, *value};
#endif
}

std::size_t minimumVectorFitSamples(int poleCount, std::size_t responseChannels) {
    if (poleCount <= 0 || responseChannels == 0) {
        throw std::invalid_argument("Vector fitting requires positive pole and response channel counts");
    }
    const auto poles = static_cast<std::uintmax_t>(poleCount);
    const auto projectedRows = (poles - 1) / responseChannels + 1;
    // At most 2 * INT_MAX + 1, which fits in uintmax_t. Avoid rounding by adding before dividing.
    const auto rows = poles + 1 + projectedRows;
    const auto samples = rows / 2 + rows % 2;
    if (samples > std::numeric_limits<std::size_t>::max()) {
        throw std::overflow_error("Vector fitting minimum sample count exceeds the index range");
    }
    return static_cast<std::size_t>(samples);
}

bool VectorFitModel::hasFullNumericalRank() const {
    return !direct_.empty() && denominatorRank.rank == denominatorRank.columns
        && residueRank.rank == residueRank.columns;
}

std::vector<Complex> VectorFitModel::evaluate(double frequencyHz) const {
    if (!validModelLayout(*this)) {
        throw std::logic_error("Vector fitting model is incomplete or has invalid poles");
    }
    const Complex s(0.0, frequencyHz / frequencyScaleHz_);
    if (!finite(s)) throw std::invalid_argument("Vector fitting evaluation frequency must be finite");
    std::vector<Complex> result(direct_.begin(), direct_.end());
    for (std::size_t k = 0; k < poles.size(); ++k) {
        const auto denominator = s - poles[k];
        for (std::size_t channel = 0; channel < result.size(); ++channel) {
            result[channel] += residues_[k * result.size() + channel] / denominator;
        }
    }
    if (!std::all_of(result.begin(), result.end(), finite)) {
        throw std::runtime_error("Vector fitting evaluation produced nonfinite values");
    }
    return result;
}

VectorFitModel fitVector(const std::vector<SParameterMatrixPoint>& samples,
                         const VectorFittingOptions& options,
                         const std::vector<std::vector<Complex>>& dSdfPerHz, double derivativeLengthHz) {
#ifndef BPFEM_USE_MKL
    (void)samples;
    (void)options;
    (void)dSdfPerHz;
    (void)derivativeLengthHz;
    throw std::runtime_error("Vector fitting requires a build with BPFEM_USE_MKL.");
#else
    if (options.poleCount < 1 || options.maxIterations < 1 || samples.empty()) {
        throw std::invalid_argument("Vector fitting requires samples, a positive pole count and positive iteration limit");
    }
    const auto channels = samples.front().values.size();
    const auto ports = static_cast<std::size_t>(std::sqrt(static_cast<double>(channels)));
    if (ports == 0 || ports * ports != channels) {
        throw std::invalid_argument("Vector fitting requires a nonempty square S matrix");
    }
    const auto grid = prepareGrid(samples, dSdfPerHz, derivativeLengthHz);
    VectorFitModel model;
    model.frequencyScaleHz_ = grid.frequencyScaleHz;
    const auto& first = samples.front().values;
    model.direct_.resize(channels);
    if (!grid.nonzeroDerivative && std::all_of(first.begin(), first.end(), [](Complex value) { return value.imag() == 0.0; })
        && std::all_of(samples.begin(), samples.end(), [&](const auto& sample) { return sample.values == first; })) {
        std::transform(first.begin(), first.end(), model.direct_.begin(), [](Complex value) { return value.real(); });
        model.converged = true;
        return model;
    }

    if (samples.size() < minimumVectorFitSamples(options.poleCount, channels)) {
        throw std::invalid_argument("Too few vector fitting sample frequencies for the requested number of poles");
    }

    auto [response, channelScales] = scaledResponse(grid, samples, dSdfPerHz, derivativeLengthHz);
    model.poles = startPoles(options.poleCount, grid.minimum, 1.0);
    for (int iteration = 0; iteration < options.maxIterations; ++iteration) {
        const auto basis = numeratorBasis(grid, model.poles);
        auto relocated = relocatePoles(model.poles,
            denominatorCoefficients(basis, response, model.denominatorRank, grid));
        model.converged = samePoles(model.poles, relocated);
        model.poles = std::move(relocated);
        ++model.iterations;
        if (model.converged) break;
    }

    const auto coefficients = leastSquares(numeratorBasis(grid, model.poles),
                                           std::move(response), model.residueRank);
    model.residues_.resize(model.poles.size() * channels);
    for (std::size_t channel = 0; channel < channels; ++channel) {
        const auto column = lapackSize(channel);
        const double scale = channelScales[channel];
        model.direct_[channel] = scale * coefficients(lapackSize(model.poles.size()), column);
        for (std::size_t k = 0; k < model.poles.size(); ++k) {
            const double real = scale * coefficients(lapackSize(k), column);
            if (model.poles[k].imag() == 0.0) {
                model.residues_[k * channels + channel] = real;
            } else {
                const Complex residue(real, scale * coefficients(lapackSize(k + 1), column));
                model.residues_[k * channels + channel] = residue;
                model.residues_[(k + 1) * channels + channel] = std::conj(residue);
                ++k;
            }
        }
    }
    if (!std::all_of(model.direct_.begin(), model.direct_.end(), [](double value) { return std::isfinite(value); })
        || !std::all_of(model.residues_.begin(), model.residues_.end(), finite)) {
        throw std::runtime_error("Vector fitting produced nonfinite model coefficients");
    }
    return model;
#endif
}

}  // namespace fem::fastsweep
