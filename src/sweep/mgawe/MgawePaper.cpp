#include "MgawePaper.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"
#include "bpfem/fastsweep/PortModeUtilities.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>

namespace fem::sweep::mgawe {
namespace {

using Complex = std::complex<double>;
using Builder = fastsweep::PolynomialPortMomentBuilder;

// DCT-I on a common Chebyshev-Lobatto grid. If p != d the shorter
// expansion truncates its Chebyshev coefficients BEFORE converting to powers.
// The substitution s=j*xi of (3-1) cancels the inverse powers of j in C_i:
// real xi and complex s are equivalent coordinates, including for the RHS.
template<class T>
std::vector<T> interpolate(const std::vector<T>& samples, int degree) {
    const int n = static_cast<int>(samples.size()) - 1;
    std::vector<T> power(degree + 1);
    std::vector<double> previous(degree + 1), current(degree + 1);
    current[0] = 1.0;
    for (int k = 0; k <= degree; ++k) {
        T coefficient = 0.5 * (samples[0] + (k % 2 ? -samples[n] : samples[n]));
        for (int i = 1; i < n; ++i) coefficient += std::cos(pi * k * i / n) * samples[i];
        coefficient *= (k == 0 || k == n ? 1.0 : 2.0) / n;
        for (int j = 0; j <= k; ++j) power[j] += coefficient * current[j];
        if (k == degree) break;
        // T_(k+1) = 2 xi T_k - T_(k-1), with T_1 = xi.
        for (int j = k + 1; j > 0; --j) previous[j] = (k ? 2.0 : 1.0) * current[j-1] - previous[j];
        previous[0] = -previous[0];
        previous.swap(current);
    }
    return power;
}

// Horner composition P(xi0 + z), z=(f-f_expansion)/halfBandwidth.
// This is the binomial shift in §7.3.1, with missing coefficients set to zero.
template<class T>
std::vector<T> shift(const std::vector<T>& coefficients, double xi0, int order) {
    std::vector<T> result(order);
    for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it) {
        for (int k = order - 1; k > 0; --k) result[k] = xi0 * result[k] + result[k-1];
        result[0] = xi0 * result[0] + *it;
    }
    return result;
}

}  // namespace

std::vector<double> lobattoPowers(const std::vector<double>& samples, int degree) {
    return interpolate(samples, degree);
}

std::vector<double> shiftPowers(const std::vector<double>& powers, double xi, int count) {
    return shift(powers, xi, count);
}

Series interpolateBand(const ProjectDefinition& project, const PortModeSolver& modes,
                       const Affine& affine, const std::vector<double>& grid,
                       const std::vector<double>& expansions, const MgaweOptions& options,
                       std::optional<std::size_t> unitIncident) {
    int unitMode = -1;
    if (unitIncident) {
        unitMode = fastsweep::dominantVirtualPortsByProject(
            modes, affine, static_cast<int>(project.ports.size())).at(*unitIncident);
        if (unitMode < 0 || affine.portCoupling.size() != project.ports.size()) {
            throw std::invalid_argument("MGAWE paper matrix requires one signal mode per wave port");
        }
    } else if (project.ports.size() != 2 || affine.portCoupling.size() != 2 ||
               !project.ports[0].excited || !(project.ports[0].magnitudeW > 0) || project.ports[1].excited) {
        throw std::invalid_argument("MGAWE Chebyshev requires two single-mode wave ports with port 1 driven");
    }
    const auto& band = grid.empty() ? expansions : grid;
    const auto [left, right] = std::minmax_element(band.begin(), band.end());
    const auto positive = [](double f) { return f > 0.0 && std::isfinite(f); };
    if (!std::all_of(band.begin(), band.end(), positive) || !(*right > *left)) {
        throw std::invalid_argument("MGAWE Chebyshev requires a finite positive nonzero bandwidth");
    }
    if (!std::all_of(expansions.begin(), expansions.end(),
            [&](double f) { return *left <= f && f <= *right; })) {
        throw std::invalid_argument("MGAWE Chebyshev expansion outside interpolation band");
    }
    Series result;
    result.variable = Builder::Variable::WavenumberShift;
    const double half = 0.5 * (*right - *left);
    result.expansionHz = *left + half;
    result.scale = half;
    const double k = 2.0 * pi * result.expansionHz / c0;
    const double dk = 2.0 * pi * half / c0;
    result.lambda0 = k * k;
    // The degree-two volume law is reproduced exactly for any p >= 2.
    result.lambda = {result.lambda0, 2.0 * k * dk, dk * dk};
    const int n = std::max(options.matrixDegree, options.rhsDegree);
    for (int v = 0; v < static_cast<int>(affine.portCoupling.size()); ++v) {
        const auto& mode = fastsweep::virtualPortMode(modes, affine, v);
        if (mode.lumpedResistanceOhm || !(*left > mode.cutoffFrequencyHz())) {
            throw std::invalid_argument("MGAWE Chebyshev requires propagating wave ports throughout the band");
        }
        const auto& port = project.ports.at(affine.projectPortIndex[v]);
        const Complex drive = unitIncident ? Complex(v == unitMode ? 1. : 0.) : affine.isExcitationMode[v]
            ? std::polar(std::sqrt(port.magnitudeW), port.phaseDeg * pi / 180.0) : Complex{};
        std::vector<double> y(n+1);
        Vector b(n+1);
        for (int i = 0; i <= n; ++i) {
            const double f = i == 0 ? *right : i == n ? *left : result.expansionHz + half * std::cos(pi * i / n);
            const double k0 = 2.0 * pi * f / c0;
            y[i] = bc::wavePortAdmittance(k0 * k0, affine.portCutoffSquared[v], mode);
            b[i] = drive * bc::unitPowerWavePortCoefficient(mode, f);
        }
        result.admittance.push_back(interpolate(y, options.matrixDegree));
        result.excitation.push_back(interpolate(b, options.rhsDegree));
    }
    return result;
}

Series localPolynomial(const Series& band, double expansionHz, int order) {
    Series local;
    local.expansionHz = expansionHz;
    const double xi0 = (expansionHz - band.expansionHz) / band.scale;
    local.lambda = shift(band.lambda, xi0, order);
    local.lambda0 = local.lambda.front();
    for (const auto& y : band.admittance) local.admittance.push_back(shift(y, xi0, order));
    for (const auto& b : band.excitation) local.excitation.push_back(shift(b, xi0, order));
    return local;
}

void correctConstant(SparseMatrix& matrix, Vector& rhs, const Series& local,
                     const Affine& affine, const PortModeSolver& modes, const fastsweep::SparsePortVectors& ports) {
    // Replace the exact expansion-point port term by the interpolant's A0.
    // At a non-node these differ, even though the volume part is identical.
    const double k = 2.0 * pi * local.expansionHz / c0;
    for (std::size_t v = 0; v < ports.size(); ++v) {
        const auto& mode = fastsweep::virtualPortMode(modes, affine, static_cast<int>(v));
        const double exact = bc::wavePortAdmittance(k*k, affine.portCutoffSquared[v], mode);
        const Complex delta(0.0, local.admittance[v][0] - exact);
        if (delta == Complex{}) continue;
        const auto& coupling = affine.portCoupling[v];
        for (std::size_t i = 0; i < coupling.size(); ++i) {
            const auto [row, wi] = coupling[i];
            for (std::size_t j = i; j < coupling.size(); ++j) {
                const auto [col, wj] = coupling[j];
                matrix.add(row, col, delta * wi * wj);
            }
        }
    }
    rhs = Builder::rhsCoefficient(local, ports, 0);
}

namespace {

// Local residual recurrence (3-6). Cache the projected K, M and port rows
// incrementally. All previously solved g_k must be recomputed on the enlarged
// basis, including when a dependent column is skipped.
struct ResidualProjection {
    Basis stiffness, mass, trace;

    explicit ResidualProjection(std::size_t count) : trace(count) {}

    void append(const Affine& affine, const Basis& basis, Vector& image) {
        const std::size_t j = basis.size() - 1;
        const auto& x = basis.back();
        for (std::size_t v = 0; v < trace.size(); ++v) {
            Complex p{};
            for (const auto& [row, weight] : affine.portCoupling[v]) p += weight * x[row];
            trace[v].push_back(p);
        }
        auto project = [&](const SparseMatrix& matrix, Basis& reduced) {
            matrix.multiply(x, image);
            reduced.emplace_back(j + 1);
            for (std::size_t i = 0; i <= j; ++i) {
                const auto c = fastsweep::vectors::hermitian(basis[i], image);
                if (i < j) reduced[i].push_back(c);
                reduced[j][i] = std::conj(c);
            }
        };
        project(affine.K, stiffness);
        project(affine.M, mass);
    }

    Basis coefficients(const Series& series, int n) const {
        const auto q = stiffness.size();
        Vector reduced(q * q);
        for (std::size_t i = 0; i < q; ++i) {
            for (std::size_t j = 0; j < q; ++j) {
                Complex a = stiffness[i][j] - series.lambda[0] * mass[i][j];
                for (std::size_t v = 0; v < trace.size(); ++v) {
                    a += Complex(0, series.admittance[v][0]) * std::conj(trace[v][i]) * trace[v][j];
                }
                reduced[i*q+j] = a;
            }
        }
        Basis g;
        for (int m = 0; m <= n; ++m) {
            Vector rhs(q);
            for (int r = 1; r <= std::min(m, 2); ++r) {
                for (std::size_t i = 0; i < q; ++i) {
                    rhs[i] += series.lambda[r] * fastsweep::bilinear(mass[i], g[m-r]);
                }
            }
            for (std::size_t v = 0; v < trace.size(); ++v) {
                Complex d = series.excitation[v][m];
                for (int r = 1; r <= m; ++r) {
                    d -= Complex(0, series.admittance[v][r]) * fastsweep::bilinear(trace[v], g[m-r]);
                }
                for (std::size_t i = 0; i < q; ++i) rhs[i] += std::conj(trace[v][i]) * d;
            }
            auto matrix = reduced;
            if (!fastsweep::denseSolve(matrix, rhs, static_cast<int>(q))) {
                throw std::runtime_error("MGAWE: singular residual-moment projection");
            }
            g.push_back(std::move(rhs));
        }
        return g;
    }
};

void lift(const Basis& basis, const Vector& coefficients, Vector& x) {
    x.assign(basis.front().size(), Complex{});
    for (std::size_t j = 0; j < basis.size(); ++j) {
        fastsweep::vectors::accumulate<false>(x, coefficients[j], basis[j]);
    }
}

}  // namespace

Basis residualBasis(const Affine& affine, const Series& local, const fastsweep::SparsePortVectors& ports,
                    const SparseMatrix& a0, const Vector& b0, int order,
                    linalg::FactorizedSolveSession& session, double tolerance,
                    double& orthogonalizationSec) {
    Basis basis;
    ResidualProjection reduced(ports.size());
    Vector rhs, lifted, image;
    for (int n = 0; n < order; ++n) {
        double scale = 0;
        if (n == 0) {
            rhs = b0;
        } else {
            const auto g = reduced.coefficients(local, n);
            scale = fastsweep::norm2(g[n]);
            // r_n = A0 Vg_n - M V(sum lambda_i g_(n-i))
            //       + sum_v p_v [sum_i j Y_vi (p_v^T V)g_(n-i) - b_vn].
            lift(basis, g[n], lifted);
            a0.multiply(lifted, rhs);
            Vector action(basis.size());
            for (int r = 1; r <= std::min(n, 2); ++r) {
                for (std::size_t i = 0; i < basis.size(); ++i) action[i] += local.lambda[r] * g[n-r][i];
            }
            lift(basis, action, lifted);
            affine.M.multiply(lifted, image);
            for (std::size_t i = 0; i < rhs.size(); ++i) rhs[i] -= image[i];
            for (std::size_t v = 0; v < ports.size(); ++v) {
                Complex d = -local.excitation[v][n];
                for (int r = 1; r <= n; ++r) {
                    d += Complex(0, local.admittance[v][r]) * fastsweep::bilinear(reduced.trace[v], g[n-r]);
                }
                for (const auto& [row, weight] : affine.portCoupling[v]) rhs[row] += weight * d;
            }
        }
        auto result = session.solve(rhs);
        linalg::requireConverged(result, "MGAWE residual moment");
        const auto start = std::chrono::steady_clock::now();
        auto& x = result.field;
        scale = std::max(scale, fastsweep::norm2(x));
        const double remainder = fastsweep::vectors::modifiedGramSchmidt(x, basis);
        if (!std::isfinite(remainder) || !std::isfinite(scale)) {
            throw std::runtime_error("MGAWE: nonfinite residual direction");
        }
        if (remainder > tolerance * scale) {
            for (auto& c : x) c /= remainder;
            basis.push_back(std::move(x));
        }
        orthogonalizationSec += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        if (basis.empty()) throw std::runtime_error("MGAWE: zero initial direction");
        if (reduced.mass.size() < basis.size() && n + 1 < order) reduced.append(affine, basis, image);
    }
    return basis;
}

}  // namespace fem::sweep::mgawe
