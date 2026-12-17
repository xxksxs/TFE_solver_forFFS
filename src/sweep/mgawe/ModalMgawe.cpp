#include "bpfem/sweep/mgawe/ModalMgawe.hpp"

#include "MgawePaper.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"
#include "bpfem/tfe/ModalSystem.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <numeric>
#include <stdexcept>

namespace fem::sweep::mgawe {
namespace {

using Complex = std::complex<double>;
using Clock = std::chrono::steady_clock;
using System = tfe::ModalSystem;
using Diagnostics = fastsweep::FastSweepDiagnostics;
using Powers = std::vector<double>;

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

Complex iwmu(double f) { return {0., 2. * pi * f * mu0}; }
double lambda(double f) { const double k = 2. * pi * f / c0; return k*k; }

// A(f) = K - lambda M + real symmetric trace corrections
//        + j omega mu0 D_signal + omega mu0 D_evanescent for exp(+j omega t).
// Only upper entries touching a modal unknown need interpolation. For an IP
// entry use s_p-1 and for a PP entry s_p*s_q-1. Interpolate the entire entry
// INCLUDING its mass factor, since truncation and multiplication do not commute.
struct Correction {
    int row, col;
    std::size_t slot;
    Powers terms;
};

struct Polynomial {
    double center, half;
    int degree;
    std::vector<Correction> corrections;
    double xi(double f) const { return (f - center) / half; }

    Polynomial shifted(double f) const {
        Polynomial local{f, half, degree, {}};
        local.corrections.reserve(corrections.size());
        for (const auto& e : corrections) {
            local.corrections.push_back({e.row, e.col, e.slot, shiftPowers(e.terms, xi(f), degree + 1)});
        }
        return local;
    }

    // Coefficients of -k0², j omega mu0 and the incident RHS are exact
    // degree-two / degree-one polynomials, including after translation.
    double mass(int r) const {
        if (!r) return -lambda(center);
        if (r == 1) return -2. * lambda(center) * (half / center);
        return r == 2 ? -lambda(half) : 0.;
    }
    Complex radiation(int r) const {
        return !r ? iwmu(center) : r == 1 ? iwmu(half) : Complex{};
    }
    // Additional TE traces use a real positive reactive diagonal, never
    // a source or a propagating power-wave normalization.
    double evanescent(int r) const { return radiation(r).imag(); }
};

double correction(const System& system, const Powers& scales, double f, int row, int col,
                  std::size_t slot) {
    const auto interior = system.interiorSize();
    const auto magnitude = [&](std::size_t i) { return i < interior ? 1. : scales[i - interior]; };
    return (magnitude(row) * magnitude(col) - 1.) *
        (system.stiffness().values()[slot].real() - lambda(f) * system.mass().values()[slot].real());
}

Polynomial interpolateSystem(const System& system, double first, double last, const MgaweOptions& options) {
    Polynomial band{first + (last - first) / 2., (last - first) / 2., options.matrixDegree, {}};
    const int n = std::max(options.matrixDegree, options.rhsDegree);
    Powers nodes(n+1), samples(n+1);
    std::vector<Powers> scales;
    for (int j = 0; j <= n; ++j) {
        nodes[j] = j == 0 ? last : j == n ? first : band.center + band.half * std::cos(pi*j/n);
        scales.push_back(system.scales(nodes[j]));
    }
    const auto& k = system.stiffness();
    for (int i = 0; i < static_cast<int>(k.size()); ++i) {
        for (int z = k.rowOffsets()[i]; z < k.rowOffsets()[i+1]; ++z) {
            const int j = k.columnIndices()[z];
            if (j < static_cast<int>(system.interiorSize())) continue;
            for (int r = 0; r <= n; ++r) samples[r] = correction(system, scales[r], nodes[r], i, j, z);
            band.corrections.push_back({i, j, static_cast<std::size_t>(z), lobattoPowers(samples, band.degree)});
        }
    }
    return band;
}

SparseMatrix constantMatrix(const System& system, const Polynomial& local) {
    auto a = system.matrix(local.center);
    const auto s = system.scales(local.center);
    // K, M and each evaluated A share the same fixed upper-triangle pattern.
    for (const auto& e : local.corrections) {
        a.addAt(e.slot, e.terms[0] - correction(system, s, local.center, e.row, e.col, e.slot));
    }
    return a;
}

void lift(const Basis& basis, const Vector& coefficients, Vector& x) {
    x.assign(basis.front().size(), Complex{});
    for (std::size_t j = 0; j < basis.size(); ++j) {
        fastsweep::vectors::accumulate<false>(x, coefficients[j], basis[j]);
    }
}

// Incremental V^H A_r V. Store each trace correction as B_r E^T+E B_r^T,
// E selecting modal rows, and cache B_r^T V. The imaginary radiation term
// is added separately, since V^H A_r V need not be Hermitian.
struct Projection {
    const System& system;
    const Polynomial& law;
    std::vector<Basis> reduced;
    std::vector<Basis> trace;
    const std::size_t offset;

    Projection(const System& systemIn, const Polynomial& lawIn)
        : system(systemIn), law(lawIn), reduced(law.degree + 1), offset(system.interiorSize()) {}

    void append(const Basis& basis, Vector& image) {
        const auto j = trace.size();
        const auto& v = basis[j];
        // Preserve the Hermitian contractions, retaining only a small
        // reduced stiffness column while computing the full mass action.
        system.stiffness().multiply(v, image);
        Vector stiffness(j + 1);
        for (std::size_t i = 0; i <= j; ++i) stiffness[i] = fastsweep::vectors::hermitian(basis[i], image);
        system.mass().multiply(v, image);
        trace.emplace_back(law.degree + 1, Vector(system.modeCount()));
        for (const auto& e : law.corrections) {
            const Complex u = e.row == e.col ? 0.5 * v[e.row] : v[e.row];
            for (int r = 0; r <= law.degree; ++r) trace[j][r][e.col - offset] += e.terms[r] * u;
        }
        for (auto& a : reduced) a.emplace_back(j+1);
        for (std::size_t i = 0; i <= j; ++i) {
            const auto kij = stiffness[i];
            const auto mij = fastsweep::vectors::hermitian(basis[i], image);
            Complex signals{}, evanescent{};
            for (std::size_t p = 0; p < system.modeCount(); ++p) {
                auto& sum = p < system.portCount() ? signals : evanescent;
                sum += std::conj(basis[i][offset+p]) * v[offset+p];
            }
            for (int r = 0; r <= law.degree; ++r) {
                Complex a = (r ? Complex{} : kij) + law.mass(r) * mij + law.evanescent(r) * evanescent;
                for (std::size_t p = 0; p < system.modeCount(); ++p) {
                    a += std::conj(trace[i][r][p]) * v[offset+p]
                       + std::conj(basis[i][offset+p]) * trace[j][r][p];
                }
                if (i < j) reduced[r][i].push_back(a + law.radiation(r) * signals);
                reduced[r][j][i] = std::conj(a) + law.radiation(r) * std::conj(signals);
            }
        }
    }

    Vector solve(const Basis& basis, std::size_t incident, Complex amplitude,
                 double xi, int moment = -1, const Basis& previous = {}) const {
        const auto q = basis.size();
        Vector matrix(q*q), rhs(q);
        const auto source = moment < 0 ? law.radiation(0) + xi * law.radiation(1) : law.radiation(moment);
        for (std::size_t i = 0; i < q; ++i) {
            rhs[i] = 2. * source * amplitude * std::conj(basis[i][offset + incident]);
            for (int r = 1; r <= std::min(law.degree, moment); ++r) {
                rhs[i] -= fastsweep::bilinear(reduced[r][i], previous[moment-r]);
            }
            for (std::size_t j = 0; j < q; ++j) {
                auto& a = matrix[i*q+j];
                for (int r = moment < 0 ? law.degree : 0; r >= 0; --r) a = a * xi + reduced[r][i][j];
            }
        }
        if (!fastsweep::denseSolve(matrix, rhs, static_cast<int>(q))) {
            throw std::runtime_error("Modal MGAWE: singular Galerkin matrix");
        }
        return rhs;
    }
};

// Compute r_n = sum A_r V g_(n-r) - b_n on the *current* local space.
// Only r <= 2 require a volume multiply. Boundary terms touch sparse traces.
void residual(const Projection& projection, const Basis& basis, const SparseMatrix& a0,
              std::size_t incident, Complex drive, int n, double& scale,
              Vector& r, Vector& lifted, Vector& image) {
    const auto& local = projection.law;
    Basis g;
    for (int m = 0; m <= n; ++m) g.push_back(projection.solve(basis, incident, drive, 0., m, g));
    scale = fastsweep::norm2(g[n]);
    lift(basis, g[n], lifted);
    a0.multiply(lifted, r);
    Vector weight(basis.size());
    for (int k = 1; k <= std::min(n, 2); ++k) {
        for (std::size_t j = 0; j < basis.size(); ++j) weight[j] += local.mass(k) * g[n-k][j];
    }
    lift(basis, weight, lifted);
    projection.system.mass().multiply(lifted, image);
    for (std::size_t i = 0; i < r.size(); ++i) r[i] += image[i];
    const auto traceValue = [&](int m, std::size_t i) {
        Complex value{};
        for (std::size_t j = 0; j < basis.size(); ++j) value += basis[j][i] * g[m][j];
        return value;
    };
    for (std::size_t p = projection.offset; p < r.size(); ++p) {
        const auto diagonal = (p - projection.offset < projection.system.portCount())
            ? local.radiation(1) : Complex(local.evanescent(1), 0.);
        r[p] += diagonal * traceValue(n-1, p);
    }
    r[projection.offset + incident] -= 2. * local.radiation(n) * drive;
    for (const auto& e : local.corrections) {
        for (int k = 1; k <= std::min(n, local.degree); ++k) {
            r[e.row] += e.terms[k] * traceValue(n-k, e.col);
            if (e.row != e.col) r[e.col] += e.terms[k] * traceValue(n-k, e.row);
        }
    }
}

bool append(Basis& basis, Vector&& x, double scale, double tolerance, double& timer) {
    const auto start = Clock::now();
    scale = std::max(scale, fastsweep::norm2(x));
    const double norm = fastsweep::vectors::modifiedGramSchmidt(x, basis);
    if (!std::isfinite(scale) || !std::isfinite(norm)) throw std::runtime_error("Modal MGAWE: nonfinite moment");
    const bool keep = norm > tolerance * scale;
    if (keep) {
        for (auto& c : x) c /= norm;
        basis.push_back(std::move(x));
    }
    timer += elapsed(start);
    return keep;
}

struct Column {
    Basis basis;
    Diagnostics info;
};

void buildColumn(const System& system, const Polynomial& local, const SparseMatrix& a0,
                 linalg::FactorizedSolveSession& session, std::size_t incident,
                 Complex drive, int order, double tolerance, Column& column) {
    Basis basis;
    Projection projection(system, local);
    auto& info = column.info;
    Vector rhs, lifted, image;
    for (int n = 0; n < order; ++n) {
        double scale = 0.;
        if (n == 0) system.rhs(local.center, incident, drive, rhs);
        else residual(projection, basis, a0, incident, drive, n, scale, rhs, lifted, image);
        auto solution = session.solve(rhs);
        linalg::requireConverged(solution, "modal MGAWE");
        const bool kept = append(basis, std::move(solution.field), scale, tolerance, info.orthogonalizationSec);
        if (basis.empty()) throw std::runtime_error("Modal MGAWE: zero initial direction");
        if (kept && n+1 < order) projection.append(basis, image);
    }
    for (auto& x : basis) append(column.basis, std::move(x), 0., tolerance, info.orthogonalizationSec);
    info.localOrders.push_back(order);
    if (session.reusesFactorization()) {
        info.factorizedRhsSolveCount += order;
        info.factorizedSolveCallCount += order;
        info.batchRhsMax = 1;
    }
}

fastsweep::SweepResidualSample trueResidual(const System& system, double f, std::size_t incident,
                                            Complex drive, const Vector& x, Vector& ax, Vector& b) {
    system.apply(f, x, ax);
    system.rhs(f, incident, drive, b);
    double error = 0., source = 0.;
    for (std::size_t i = 0; i < b.size(); ++i) {
        const auto d = std::abs(ax[i] - b[i]);
        if (!std::isfinite(d)) throw std::runtime_error("Modal MGAWE: nonfinite true residual");
        error = std::max(error, d);
        source = std::max(source, std::abs(b[i]));
    }
    fastsweep::SweepResidualSample sample;
    sample.frequencyHz = f;
    sample.trueAbsolute = error;
    sample.zeroRhs = source == 0.;
    if (!sample.zeroRhs) sample.trueRelative = error / source;
    return sample;
}

std::vector<std::pair<double,int>> expansionPlan(const std::vector<double>& frequencies,
                                                  const MgaweOptions& options) {
    if (!options.chebyshev || !options.residualMoments || !options.hermitianProjection ||
        options.adaptive || options.adaptiveTrueResidual || options.useLastPolynomial ||
        options.matrixDegree < 2 || options.matrixDegree > 24 ||
        options.rhsDegree < 1 || options.rhsDegree > 24) {
        throw std::invalid_argument("Modal MGAWE requires fixed --mgawe-model paper and valid degrees");
    }
    if (!std::is_sorted(frequencies.begin(), frequencies.end()) ||
        !std::all_of(frequencies.begin(), frequencies.end(), [](double f){ return f > 0. && std::isfinite(f); })
        || frequencies.front() == frequencies.back()) {
        throw std::invalid_argument("Modal MGAWE requires a positive sorted nonzero band");
    }
    const auto first = frequencies.front();
    const auto last = frequencies.back();
    auto plan = options.expansions;
    if (plan.empty()) {
        for (int i = 0; i < options.expansionPointCount; ++i) {
            const double t = options.expansionPointCount == 1 ? 0.5 : double(i) / (options.expansionPointCount - 1);
            plan.emplace_back(t == 1. ? last : first + (last - first) * t, options.localOrder);
        }
    }
    if (plan.empty()) throw std::invalid_argument("Modal MGAWE needs an expansion");
    std::vector<double> seen;
    for (auto [f,q] : plan) {
        if (!(f >= first && f <= last && q > 0) || std::find(seen.begin(), seen.end(), f) != seen.end()) {
            throw std::invalid_argument("Modal MGAWE needs distinct in-band expansions with positive orders");
        }
        seen.push_back(f);
    }
    return plan;
}

}  // namespace

SweepResult runModalMgawe(const std::vector<double>& frequencies, const SweepContext& ctx,
                          const MgaweOptions& options) {
    if (frequencies.empty()) return {};
    const auto start = Clock::now();
    const auto plan = expansionPlan(frequencies, options);
    const auto ports = ctx.project.ports.size();
    const auto count = ctx.fullSMatrix ? ports : 1;
    ctx.extractor.validateMatrixPorts(frequencies, true);
    Complex drive = 1.;
    if (!ctx.fullSMatrix) {
        if (ports != 2) throw std::invalid_argument("Modal MGAWE legacy output requires two ports");
        ResultExtractor::validatePortExcitation(ctx.project);
        const auto& p = ctx.project.ports.front();
        drive = std::polar(std::sqrt(p.magnitudeW), p.phaseDeg * pi / 180.);
    }
    const System system(ctx.assembler, ctx.project, ctx.portModeSolver);
    ctx.log.info("Modal MGAWE: interior=" + std::to_string(system.interiorSize()) +
                 ", modes=" + std::to_string(system.modeCount()) + ", signals=" + std::to_string(ports) +
                 ", Chebyshev-Lobatto degrees=" +
                 std::to_string(options.matrixDegree) + "/" + std::to_string(options.rhsDegree) +
                 ", residual moments, V^H");
    const auto band = interpolateSystem(system, frequencies.front(), frequencies.back(), options);
    linalg::SolverConfig config;
    config.tolerance = ctx.linearTolerance;
    config.maxIterations = ctx.linearMaxIterations;
    Diagnostics summary;
    summary.algorithm = "mgawe";
    summary.model = "tfe_modal_6_139_chebyshev_lobatto_residual_hermitian";
    summary.requestedOrder = options.localOrder;
    summary.stoppingReason = "fixed_expansion_points";
    for (auto [f, order] : plan) summary.expansionFrequenciesHz.push_back(f);
    std::vector<Column> columns(count);
    for (auto& column : columns) column.info = summary;
    for (auto [f, order] : plan) {
        ctx.log.info("Modal MGAWE expansion Hz=" + std::to_string(f) + ", q=" + std::to_string(order));
        const auto local = band.shifted(f);
        const auto a0 = constantMatrix(system, local);
        linalg::FactorizedSolveSession session(ctx.solver, a0, config);
        for (std::size_t p = 0; p < count; ++p) {
            buildColumn(system, local, a0, session, p, drive, order, options.dropTolerance, columns[p]);
        }
        summary.localOrders.push_back(order * static_cast<int>(count));
    }
    SweepResult out;
    out.lastFrequencyHz = frequencies.back();
    if (ctx.fullSMatrix) {
        for (double f : frequencies) out.matrixPoints.push_back({f, Vector(ports * ports)});
    }
    const auto sink = ctx.output();
    double excluded = 0.;
    for (std::size_t p = 0; p < count; ++p) {
        auto& basis = columns[p].basis;
        auto& info = columns[p].info;
        if (basis.empty()) throw std::runtime_error("Modal MGAWE: empty projection basis");
        const auto projectionStart = Clock::now();
        Projection projection(system, band);
        Vector image, rhs, x;
        for (std::size_t j = 0; j < basis.size(); ++j) projection.append(basis, image);
        out.romProjectionSec += elapsed(projectionStart);
        info.romDimension = info.retainedColumns = static_cast<int>(basis.size());
        info.deflatedColumns = std::accumulate(info.localOrders.begin(), info.localOrders.end(), 0) - info.retainedColumns;
        ctx.log.info("Modal MGAWE incident=" + std::to_string(p + 1) + ", ROM dimension=" + std::to_string(basis.size()));
        out.orthogonalizationSec += info.orthogonalizationSec;
        for (std::size_t index = 0; index < frequencies.size(); ++index) {
            const auto online = Clock::now();
            const double f = frequencies[index];
            const auto g = projection.solve(basis, p, drive, band.xi(f));
            Vector s(ports);
            for (std::size_t i = 0; i < ports; ++i) {
                Complex total{};
                for (std::size_t j = 0; j < basis.size(); ++j) total += basis[j][system.interiorSize()+i] * g[j];
                s[i] = total / drive - (i == p ? 1. : 0.);
                if (!std::isfinite(std::abs(s[i]))) throw std::runtime_error("Nonfinite modal MGAWE output");
            }
            if (ctx.fullSMatrix) {
                std::copy(s.begin(), s.end(), out.matrixPoints[index].values.begin() + p * ports);
            } else {
                out.points.push_back({f, s[0], s[1]});
            }
            info.observeColumnPower(s, ports);
            const bool field = ctx.fullSMatrix
                ? ctx.onMatrixFieldSolved && ctx.wantsMatrixField && ctx.wantsMatrixField(p, f)
                : ctx.onFieldSolved || index + 1 == frequencies.size();
            Vector lifted;
            if (field) {
                lift(basis, g, x);
                lifted = system.lift(f, x);
            }
            out.onlineSweepSec += elapsed(online);
            const auto nonSolve = Clock::now();
            if (field && ctx.fullSMatrix) ctx.onMatrixFieldSolved(p, f, lifted);
            if (field && !ctx.fullSMatrix) {
                if (ctx.onFieldSolved) ctx.onFieldSolved(f, lifted);
                if (index + 1 == frequencies.size()) out.lastEdgeDofs = std::move(lifted);
            }
            if (options.reportedTrueResidualTolerance) {
                if (!field) lift(basis, g, x);
                info.residualSamples.push_back(trueResidual(system, f, p, drive, x, image, rhs));
            }
            excluded += elapsed(nonSolve);
        }
        const auto report = Clock::now();
        if (ctx.hasOutput()) info.basisOrthogonalityError = fastsweep::orthogonalityError(basis);
        if (const auto tolerance = options.reportedTrueResidualTolerance) {
            fastsweep::assessTrueResidual(info, frequencies, *tolerance);
            if (info.trueResidualWithinTolerance == false) {
                ctx.log.warn("Modal MGAWE true residual unmet for incident " + std::to_string(p+1) + ". Outputs retained.");
            }
        }
        if (ctx.fullSMatrix) {
            summary.mergeColumn(info);
            summary.factorizedRhsSolveCount += info.factorizedRhsSolveCount;
            summary.factorizedSolveCallCount += info.factorizedSolveCallCount;
            summary.batchRhsMax = std::max(summary.batchRhsMax, info.batchRhsMax);
            if (ctx.hasOutput()) sink->diagnostics(info, p, &ctx.log);
        } else if (ctx.hasOutput()) {
            sink->legacyDiagnostics(info, ctx.log);
        }
        excluded += elapsed(report);
        columns[p] = {};
    }
    out.offlineBuildSec = std::max(0., elapsed(start) - out.onlineSweepSec - excluded);
    if (ctx.fullSMatrix && ctx.hasOutput()) {
        summary.orthogonalizationSec = out.orthogonalizationSec;
        if (const auto tolerance = options.reportedTrueResidualTolerance) {
            fastsweep::assessTrueResidual(summary, frequencies, *tolerance);
        }
        sink->diagnostics(summary, {}, &ctx.log);
    }
    return out;
}

}  // namespace fem::sweep::mgawe
