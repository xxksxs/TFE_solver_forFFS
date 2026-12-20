#include "ModalAlps.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem::sweep::alps {

using fastsweep::Complex;

ModalAlps::ModalAlps(const SweepContext& ctx, double expansionHz)
    : system_(std::in_place, ctx.assembler, ctx.project, ctx.portModeSolver),
      scaling_(system_->portScaling()), expansionHz_(expansionHz), scales0_(scaling_.scales(expansionHz)) {}

const tfe::ModalSystem& ModalAlps::fullSystem() const {
    if (!system_) throw std::logic_error("Modal ALPS full-order storage released");
    return *system_;
}

void ModalAlps::fitPorts(double low, double high, const AlpsAdaptivity& adapt) {
    if (scaling_.modeCount() != scaling_.portCount())
        throw std::invalid_argument("ALPS port fit requires one propagating mode per port");
    fit_.emplace().build(low, high, adapt, [&](double f) { return scaling_.scales(f); });
    scales0_ = fit_->evaluate(expansionHz_);
}

SparseMatrix ModalAlps::expansionMatrix() const {
    auto a = fullSystem().matrix(expansionHz_);
    if (!fit_) return a;
    // Rescale only the volume part D(K-k^2 M)D. The power-wave load
    // and the unit incident RHS in modal coordinates are independent of D.
    const auto exact = scaling_.scales(expansionHz_);
    const auto ni = fullSystem().interiorSize();
    const auto ratio = [&](std::size_t i) { return i < ni ? 1. : scales0_[i-ni]/exact[i-ni]; };
    const Complex load(0., 2.*pi*expansionHz_*mu0);
    for (std::size_t i=0; i<a.size(); ++i) {
        for (int t=a.rowOffsets()[i]; t<a.rowOffsets()[i+1]; ++t) {
            const auto j = static_cast<std::size_t>(a.columnIndices()[t]);
            if (j < ni) continue;
            const auto volume = a.values()[t] - (i==j ? load : Complex{});
            a.addAt(t, volume * (ratio(i)*ratio(j)-1.));
        }
    }
    return a;
}

ModalAlps::Block ModalAlps::starts() const {
    Block b;
    b.reserve(scaling_.portCount());
    for (std::size_t j = 0; j < scaling_.portCount(); ++j) b.push_back(fullSystem().rhs(expansionHz_, j));
    return b;
}

// Eq. (4-2) in compact unknowns. Freeze D only in the approximate pencil:
// A1 = 2 k0^2 D0 M D0. The online solve uses D(f) on BOTH sides.
ModalAlps::Vector ModalAlps::applyA1(const Vector& x) const {
    const auto& system = fullSystem();
    const auto ni = system.interiorSize();
    if (x.size() != system.mass().size()) throw std::invalid_argument("Invalid modal ALPS pencil vector");
    const double k = 2. * pi * expansionHz_ / c0;
    auto y = x;
    for (std::size_t p = 0; p < scales0_.size(); ++p) y[ni+p] *= scales0_[p];
    system.mass().multiply(y, y);
    for (std::size_t p = 0; p < scales0_.size(); ++p) y[ni+p] *= scales0_[p];
    for (auto& z : y) z *= 2. * k * k;
    return y;
}

ModalAlps::Projected ModalAlps::project(const SparseMatrix& x) const {
    const auto ni = fullSystem().interiorSize(), m = scaling_.modeCount(), q = basis_.size();
    Projected out{Vector(q*q), Vector(m*q), Vector(m*m)};
    // Compact upper triangle. The last m rows contain the pure port block.
    const auto& offsets = x.rowOffsets();
    const auto& indices = x.columnIndices();
    const auto& values = x.values();
    for (std::size_t p = 0; p < m; ++p) {
        for (int t = offsets[ni+p]; t < offsets[ni+p+1]; ++t) {
            const auto s = static_cast<std::size_t>(indices[t]) - ni;
            out.pp[p*m+s] = out.pp[s*m+p] = values[t];
        }
    }

    Vector interior(x.size()), image;
    for (std::size_t j = 0; j < q; ++j) {
        std::copy_n(basis_[j].begin(), ni, interior.begin());
        x.multiply(interior, image);
        for (std::size_t p = 0; p < m; ++p) {
            out.pi[p*q+j] = image[ni+p];
            image[ni+p] = {};
        }
        for (std::size_t i = 0; i <= j; ++i) {
            out.ii[i*q+j] = out.ii[j*q+i] = fastsweep::vectors::project(basis_[i], image);
        }
    }
    return out;
}

void ModalAlps::build(Block basis) {
    const auto& system = fullSystem();
    if (basis.empty() || basis.size() > system.mass().size())
        throw std::invalid_argument("Invalid modal ALPS basis size");
    for (const auto& v : basis) {
        if (v.size() != system.mass().size()) throw std::invalid_argument("Invalid modal ALPS basis vector");
    }
    basis_ = std::move(basis);
    k_ = project(system.stiffness());
    m_ = project(system.mass());
    trace_.clear();
    trace_.reserve(basis_.size());
    for (const auto& v : basis_) trace_.emplace_back(v.begin()+system.interiorSize(), v.end());
}

void ModalAlps::releaseFullOrderStorage() {
    if (trace_.empty()) throw std::logic_error("Modal ALPS projection not built");
    Block{}.swap(basis_);
    system_.reset();
}

// Preserve the physical trace of the expansion basis in compact coordinates:
// W_I = V_I, W_P(f) = D_P(f)^-1 D_P(f0) V_P, including evanescent rows.
std::vector<double> ModalAlps::portRatios(double f) const {
    auto ratios = fit_ ? fit_->evaluate(f) : scaling_.scales(f);
    for (std::size_t p = 0; p < ratios.size(); ++p) ratios[p] = scales0_[p] / ratios[p];
    return ratios;
}

// Eq. (4-7), projected with W(f)^T and W(f). With X=K-k²M, C=X_PI V_I
// and U=D_P(f)W_P(f)=D_P(f0)V_P, the volume term is
// V_I^T X_II V_I + U^T C + C^T U + U^T X_PP U. Loads and drives use W_P.
ModalAlps::Block ModalAlps::solveReducedBatch(double f) const {
    if (trace_.empty()) throw std::logic_error("Modal ALPS projection not built");
    const auto ratios = portRatios(f);
    const auto n = scaling_.portCount(), m = scaling_.modeCount(), q = trace_.size();
    const double omega = 2. * pi * f;
    const double k2 = (omega/c0)*(omega/c0);
    Vector a(q*q), w(m*q), u(m*q), c(m*q), ppU(m*q);
    Block rhs(n, Vector(q));
    for (std::size_t p = 0; p < m; ++p) {
        for (std::size_t j = 0; j < q; ++j) {
            w[p*q+j] = ratios[p] * trace_[j][p];
            u[p*q+j] = scales0_[p] * trace_[j][p];
            c[p*q+j] = k_.pi[p*q+j] - k2 * m_.pi[p*q+j];
            if (p < n) rhs[p][j] = Complex(0., 2. * omega * mu0) * w[p*q+j];
        }
    }
    for (std::size_t p = 0; p < m; ++p) {
        for (std::size_t s = 0; s < m; ++s) {
            const auto pp = k_.pp[p*m+s] - k2 * m_.pp[p*m+s];
            for (std::size_t j = 0; j < q; ++j) ppU[p*q+j] += pp * u[s*q+j];
        }
    }
    for (std::size_t i = 0; i < q; ++i) {
        for (std::size_t j = i; j < q; ++j) {
            auto z = k_.ii[i*q+j] - k2 * m_.ii[i*q+j];
            for (std::size_t p = 0; p < m; ++p) {
                const auto load = p < n ? Complex(0., omega * mu0) : Complex(omega * mu0, 0.);
                z += u[p*q+i] * (c[p*q+j] + ppU[p*q+j]) + c[p*q+i] * u[p*q+j]
                   + load * w[p*q+i] * w[p*q+j];
            }
            a[i*q+j] = a[j*q+i] = z;
        }
    }
    if (!fastsweep::denseSolveBatch(a, rhs, static_cast<int>(q)))
        throw std::runtime_error("Modal ALPS: reduced solve failed at " + std::to_string(f) + " Hz");
    return rhs;
}

// The compact signal coordinate is the total wave amplitude for unit incidence.
// No second impedance normalization is applied (same convention as Modal Direct).
ModalAlps::Vector ModalAlps::matrixColumn(double f, std::size_t incident, const Vector& coords) const {
    const auto n = scaling_.portCount();
    if (incident >= n || coords.empty() || coords.size() != trace_.size())
        throw std::invalid_argument("Invalid modal ALPS matrix column");
    const auto ratios = portRatios(f);
    Vector s(n);
    for (std::size_t p = 0; p < n; ++p) {
        for (std::size_t k = 0; k < coords.size(); ++k) s[p] += ratios[p] * trace_[k][p] * coords[k];
        if (!std::isfinite(s[p].real()) || !std::isfinite(s[p].imag()))
            throw std::runtime_error("Nonfinite modal ALPS response");
    }
    s[incident] -= 1.;
    return s;
}

ModalAlps::Vector ModalAlps::compactField(double f, const Vector& coords) const {
    if (coords.empty() || coords.size() != basis_.size())
        throw std::invalid_argument("Invalid modal ALPS coordinates");
    const auto ni = fullSystem().interiorSize();
    const auto ratios = portRatios(f);
    Vector x(fullSystem().mass().size());
    for (std::size_t k = 0; k < coords.size(); ++k)
        fastsweep::vectors::accumulate<false>(x, coords[k], basis_[k]);
    for (std::size_t p = 0; p < ratios.size(); ++p) x[ni+p] *= ratios[p];
    return x;
}

ModalAlps::Vector ModalAlps::liftField(double f, const Vector& coords) const {
    auto x = compactField(f, coords);
    if (fit_) {
        const auto fit = fit_->evaluate(f), exact = scaling_.scales(f);
        for (std::size_t p=0; p<fit.size(); ++p) x[fullSystem().interiorSize()+p] *= fit[p]/exact[p];
    }
    return fullSystem().lift(f, x);
}

fastsweep::SweepResidualSample ModalAlps::residual(double f, std::size_t incident, const Vector& coords) const {
    const auto& system = fullSystem();
    const auto b = system.rhs(f, incident);
    Vector image;
    // Evaluate the actual reported modal amplitudes against the original exact system.
    system.apply(f, compactField(f, coords), image);
    double error = 0., source = 0.;
    for (std::size_t i = 0; i < b.size(); ++i) {
        const auto d = std::abs(image[i] - b[i]);
        if (!std::isfinite(d)) throw std::runtime_error("Nonfinite modal ALPS residual");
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

}  // namespace fem::sweep::alps
