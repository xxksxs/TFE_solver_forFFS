#pragma once

#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/sweep/wcawe/PolynomialWcaweRecurrence.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace fem::fastsweep {

// One scratch slot per coupled DOF, reused for every coefficient. The matrix
// retains all original entries, whereas the excitation uses the last weight
// at each repeated DOF. Both sum ports before scaling into the corrected RHS.
class WcawePortCorrection {
    using Vector = std::vector<Complex>;
    using Series = PolynomialPortMomentBuilder::PortTaylorSeries;
    using Affine = FEMAssembler::AffineSystem;

public:
    WcawePortCorrection(const Affine& affine, const SparsePortVectors& ports, const Series& series)
        : affine_(affine), ports_(ports), series_(series) {
        if (ports_.size() != affine_.portCoupling.size() ||
            ports_.size() != series_.admittance.size() || ports_.size() != series_.excitation.size()) {
            throw std::invalid_argument("WCAWE sparse coefficient count does not match the port map");
        }
        for (const auto& port : ports_.ports_) {
            for (const auto& entry : port) dofs_.push_back(entry.first);
        }
        std::sort(dofs_.begin(), dofs_.end());
        dofs_.erase(std::unique(dofs_.begin(), dofs_.end()), dofs_.end());
        values_.resize(dofs_.size());
        const auto index = [&](const auto& coupling, auto& slots) {
            for (const auto& port : coupling) {
                auto& indices = slots.emplace_back();
                indices.reserve(port.size());
                for (const auto& entry : port) {
                    const auto it = std::lower_bound(dofs_.begin(), dofs_.end(), entry.first);
                    if (it == dofs_.end() || *it != entry.first) {
                        throw std::invalid_argument("WCAWE port DOF outside sparse support");
                    }
                    indices.push_back(static_cast<std::size_t>(it - dofs_.begin()));
                }
            }
        };
        index(ports_.ports_, rhsSlots_);
        index(affine_.portCoupling, matrixSlots_);
    }

    // The model borrows this column's workspace for the recurrence only.
    void bind(PolynomialWcaweModel& model) & {
        if (ports_.dimension_ != model.fullDimension) {
            throw std::invalid_argument("WCAWE port dimension mismatch");
        }
        model.addSparseRhs = [this](std::size_t m, Complex scale, Vector& rhs) {
            if (rhs.size() != ports_.dimension_) throw std::invalid_argument("WCAWE sparse RHS dimension mismatch");
            std::fill(values_.begin(), values_.end(), Complex{});
            for (std::size_t v = 0; v < ports_.size(); ++v) {
                const auto coefficient = series_.excitation.at(v).at(m);
                if (coefficient == Complex{}) continue;
                const auto& port = ports_.ports_[v];
                for (std::size_t i = 0; i < port.size(); ++i) {
                    values_[rhsSlots_[v][i]] += coefficient * Complex(port[i].second, 0.);
                }
            }
            accumulate(rhs, scale, "WCAWE RHS coefficient returned NaN or Inf");
        };
        model.subtractSparseCombination = [this](std::size_t m, const std::vector<Vector>& basis,
                                                  const Vector& action, Vector& rhs) {
            if (m == 0 || series_.lambda.at(m) != 0.) return false;
            if (rhs.size() != ports_.dimension_) throw std::invalid_argument("WCAWE sparse combination dimension mismatch");
            if (action.empty() || action.size() > basis.size()) {
                throw std::invalid_argument("Invalid port combination size");
            }
            for (std::size_t j = 0; j < action.size(); ++j) {
                if (basis[j].size() != rhs.size()) {
                    throw std::invalid_argument("Inconsistent port combination basis dimensions");
                }
            }
            std::fill(values_.begin(), values_.end(), Complex{});
            for (std::size_t v = 0; v < affine_.portCoupling.size(); ++v) {
                const auto& port = affine_.portCoupling[v];
                const Complex coefficient(0., series_.admittance.at(v).at(m));
                Complex projection{};
                for (const auto& [dof, weight] : port) {
                    Complex value{};
                    for (std::size_t j = 0; j < action.size(); ++j) value += action[j] * basis[j][dof];
                    projection += weight * value;
                }
                for (std::size_t i = 0; i < port.size(); ++i) {
                    values_[matrixSlots_[v][i]] += coefficient * projection * port[i].second;
                }
            }
            accumulate(rhs, Complex(-1., 0.), "WCAWE higher-order operator returned NaN or Inf");
            return true;
        };
    }

private:
    void accumulate(Vector& rhs, Complex scale, const char* error) const {
        for (std::size_t i = 0; i < values_.size(); ++i) {
            const auto value = values_[i];
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) throw std::runtime_error(error);
            rhs[dofs_[i]] += scale * value;
        }
    }

    const Affine& affine_;
    const SparsePortVectors& ports_;
    const Series& series_;
    std::vector<int> dofs_;
    std::vector<std::vector<std::size_t>> rhsSlots_, matrixSlots_;
    Vector values_;
};

}  // namespace fem::fastsweep
