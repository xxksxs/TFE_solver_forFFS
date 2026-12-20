#include "bpfem/sweep/alps/BlockLanczos.hpp"
#include "bpfem/sweep/alps/AlpsBandSelector.hpp"
#include "AlpsSupport.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"

#ifdef BPFEM_USE_MKL
#include <mkl_lapacke.h>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace fem::fastsweep {
#ifdef BPFEM_USE_MKL
namespace {
using Clock = std::chrono::steady_clock;

void addMultiple(AlpsVector& y, Complex alpha, const AlpsVector& x) {
    if (x.size() != y.size()) throw std::runtime_error("ALPS invalid pencil dimension");
    for (std::size_t i = 0; i < x.size(); ++i) y[i] += alpha * x[i];
}

// The self-adjoint product is x^T A0 y, without conjugation. The current
// and preceding blocks give the three-term recurrence. Correct against the
// entire prefix in a second pass to suppress roundoff and repeated Ritz roots.
bool appendDirection(AlpsVector& x, AlpsBlock& q, std::size_t recurrenceStart,
                     const AlpsMultiply& A0, double tolerance) {
    const double startNorm = norm2(x);
    if (!std::isfinite(startNorm)) throw std::runtime_error("ALPS non-finite Lanczos vector");
    if (startNorm == 0.) return false;
    auto ax = A0(x);
    for (int pass = 0; pass < 2 && !q.empty(); ++pass) {
        for (std::size_t i = pass == 0 ? recurrenceStart : 0; i < q.size(); ++i) {
            addMultiple(x, -bilinear(q[i], ax), q[i]);
        }
        if (norm2(x) <= tolerance * startNorm) return false;
        ax = A0(x);
    }
    const Complex square = bilinear(x, ax);
    if (!std::isfinite(std::abs(square))
        || std::abs(square) <= tolerance * norm2(x) * norm2(ax)) {
        throw std::runtime_error("ALPS isotropic Lanczos direction in the A0 metric");
    }
    const auto scale = std::sqrt(square);
    for (auto& v : x) v /= scale;
    q.push_back(std::move(x));
    return true;
}

// Anderson et al. (2004), (26)-(28). Test the generalized eigen-residual
// on the original sparse pencil, not on the already diagonalized small one.
bool inspectRitz(BlockLanczosResult& out, const AlpsBlock& h, const AlpsMultiply& A0,
                 const AlpsMultiply& A1, const BlockLanczosOptions& options) {
    const auto start = Clock::now();
    const auto n = static_cast<lapack_int>(h.size());
    std::vector<MKL_Complex16> a(h.size() * h.size()), eigen(n), vectors(a.size());
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) a[i*n+j] = {h[i][j].real(), h[i][j].imag()};
    }
    if (LAPACKE_zgeev(LAPACK_ROW_MAJOR, 'N', 'V', n, a.data(), n, eigen.data(),
                      nullptr, n, vectors.data(), n) != 0) {
        throw std::runtime_error("ALPS projected pencil eigensolve failed");
    }
    std::vector<std::pair<double, double>> pairs;
    AlpsBlock selected;
    AlpsVector u;
    constexpr double eigenTolerance = 1.e-8;
    for (int j = 0; j < n; ++j) {
        const Complex lambda(eigen[j].real, eigen[j].imag);
        if (lambda == Complex{}) continue; // Infinite mapped frequency.
        // Positive branch. For open systems use the real part of the
        // complex resonance for the band check, never its magnitude.
        const double f = options.expansionHz * std::sqrt(1. + 2. / lambda).real();
        if (!std::isfinite(f)) throw std::runtime_error("ALPS invalid mapped Ritz frequency");
        // Reuse the Ritz workspace unless the previous vector was retained.
        u.assign(out.basis.front().size(), Complex{});
        for (int i = 0; i < n; ++i) {
            const auto z = vectors[i*n+j];
            addMultiple(u, Complex(z.real, z.imag), out.basis[i]);
        }
        auto residual = A1(u);
        const auto au = A0(u);
        sweep::alps::requirePencilImages(u, au, residual);
        const double a1Norm = norm2(residual);
        addMultiple(residual, -lambda, au);
        const double error = sweep::alps::relativeRitzResidual(norm2(residual), a1Norm, std::abs(lambda), norm2(au));
        if (!std::isfinite(error)) throw std::runtime_error("ALPS invalid Ritz residual");
        pairs.emplace_back(f, error);
        if (options.selectedRitz && options.lowerHz <= f && f <= options.upperHz &&
            error <= eigenTolerance) selected.push_back(std::move(u));
    }
    std::sort(pairs.begin(), pairs.end());
    out.frequenciesHz.clear();
    out.residuals.clear();
    out.converged = 0;
    bool below = false, above = false, unresolved = false;
    // Engineering safeguard for complex poles: require a converged pole on
    // each side and no unresolved in-band Ritz value. A step cap is distinct.
    for (const auto& [f, error] : pairs) {
        out.frequenciesHz.push_back(f);
        out.residuals.push_back(error);
        if (error <= eigenTolerance) {
            ++out.converged;
            below |= f > 0. && f < options.lowerHz;
            above |= f > options.upperHz;
        } else if (options.lowerHz <= f && f <= options.upperHz) {
            unresolved = true;
        }
    }
    out.eigenSeconds += std::chrono::duration<double>(Clock::now() - start).count();
    const bool covered = below && above && !unresolved;
    if (options.selectedRitz && covered) {
        if (selected.empty()) {
            throw std::runtime_error("ALPS Ritz selection: bracketed band has no converged in-band direction");
        }
        out.basis = std::move(selected);
    }
    return covered;
}
}  // namespace
#endif

BlockLanczosResult buildBlockLanczos(const AlpsBlock& ports, const AlpsMultiply& A0,
                                    const AlpsMultiply& A1, const AlpsSolve& solve,
                                    const BlockLanczosOptions& options) {
#ifndef BPFEM_USE_MKL
    (void)ports; (void)A0; (void)A1; (void)solve; (void)options;
    throw std::runtime_error("ALPS block Ritz analysis requires a oneMKL build");
#else
    if (options.band) options.band->beginBuild();
    sweep::alps::requireBand(options.expansionHz, options.lowerHz, options.upperHz);
    if (ports.empty() || ports.front().empty() || options.maxSteps < 1 || !A0 || !A1 || !solve
        || !std::isfinite(options.dropTolerance) || options.dropTolerance <= 0.) {
        throw std::invalid_argument("ALPS invalid block Lanczos options or starts");
    }
    if (ports.size() > static_cast<std::size_t>((std::numeric_limits<int>::max)()))
        throw std::overflow_error("ALPS starting block exceeds the index range");
    for (const auto& column : ports) {
        if (column.size() != ports.front().size())
            throw std::invalid_argument("ALPS starting block has inconsistent column dimensions");
    }
    BlockLanczosResult out;
    out.initialBlockWidth = static_cast<int>(ports.size());
    auto& q = out.basis;
    std::size_t previous = 0;
    AlpsBlock h, rhs;
    bool covered = false;
    for (int index = 0; index < options.maxSteps; ++index) {
        const int step = index + 1;
        const auto first = q.size();
        auto candidates = solve(step == 1 ? ports : rhs);
        if (candidates.size() != (step == 1 ? ports.size() : rhs.size())) {
            throw std::runtime_error("ALPS block solve returned wrong column count");
        }
        rhs.clear();
        const auto start = Clock::now();
        for (auto& x : candidates) {
            if (x.size() != ports.front().size()) throw std::runtime_error("ALPS bad block solve size");
            if (!appendDirection(x, q, previous, A0, options.dropTolerance)) ++out.deflated;
        }
        candidates.clear(); // Free any deflated full-order vectors before Ritz analysis.
        out.retainedBlockWidths.push_back(static_cast<int>(q.size() - first));
        out.orthogonalizationSeconds += std::chrono::duration<double>(Clock::now() - start).count();
        if (q.empty()) throw std::runtime_error("ALPS empty starting block");
        if (q.size() == first) {
            out.reason = "invariant_subspace";
            if (!options.adaptive && !options.band) covered = inspectRitz(out, h, A0, A1, options);
            break;
        }
        out.steps = step;
        previous = first;
        h.resize(q.size());
        for (auto& row : h) row.resize(q.size());
        // Q^T A0 Q = I, so H = Q^T A1 Q. Store only the current RHS block.
        for (std::size_t j = first; j < q.size(); ++j) {
            auto image = A1(q[j]);
            for (std::size_t i = 0; i <= j; ++i) h[i][j] = h[j][i] = bilinear(q[i], image);
            if (step < options.maxSteps) rhs.push_back(std::move(image));
        }
        if (options.band) {
            const auto check = Clock::now();
            const auto accepted = options.band->inspect(out, h, A0, A1, options);
            out.eigenSeconds += std::chrono::duration<double>(Clock::now()-check).count();
            if (accepted) {
                out.reason = options.band->report.status=="response_only" ? "band_response_only" : "band_selected";
                break;
            }
            if (step == options.maxSteps) out.reason = "band_limit_full_basis";
            continue;
        }
        if (options.adaptive || step == options.maxSteps) covered = inspectRitz(out, h, A0, A1, options);
        if (covered && options.adaptive) {
            out.reason = "converged_frequency_bracket";
            break;
        }
    }
    if (out.reason.empty()) out.reason = options.adaptive ? "block_limit" : "fixed_block_steps";
    if (options.selectedRitz && !covered) {
        throw std::runtime_error("ALPS Ritz selection: cannot certify both band edges and in-band residuals "
            "at tolerance 1e-8 after " + std::to_string(out.steps) + " block steps ("
            + std::to_string(out.converged) + " converged of " + std::to_string(out.residuals.size())
            + "). Use the block model for unfiltered diagnostics.");
    }
    return out;
#endif
}
}  // namespace fem::fastsweep
