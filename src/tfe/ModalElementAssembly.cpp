#include "bpfem/tfe/ModalSystem.hpp"
#include "bpfem/core/RunProfile.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fem::tfe {

void ModalSystem::assembleElements(const ElementAssemblyView& view) {
    const StageTimer timer(&RunProfile::modalElementAssembly);
    const auto& elements = *view.elements;
    const auto& refs = view.topology.elementDofs();
    const auto size = interiorSize() + modeCount();
    struct Active {
        int local;
        int compact;
        double weight;
    };
    // Scatter T_e^T K_e T_e and T_e^T M_e T_e using only the upper
    // triangles. One active entry per unconstrained local DOF in the common
    // single-mode case. Additional entries occur only on a retained trace.
    std::vector<Active> active;
    active.reserve(view.topology.localDofCount());
    auto visitElements = [&](auto&& apply) {
        for (std::size_t e = 0; e < elements.size(); ++e) {
            const auto element = elements[e];
            active.clear();
            for (int a = 0; a < element.dof; ++a) {
                const int dof = refs[e][a].globalIndex;
                if (dof < 0) continue;
                visitRow(dof, [&](int col, double u) { active.push_back({a, col, u}); });
            }
            for (std::size_t i = 0; i < active.size(); ++i) {
                for (std::size_t j = i; j < active.size(); ++j) {
                    const auto& left = active[i];
                    const auto& right = active[j];
                    const auto [r, c] = std::minmax(left.compact, right.compact);
                    apply(r, c, element, left, right);
                }
            }
        }
    };
    {
        std::vector<std::vector<int>> columns(size);
        visitElements([&](int r, int c, const auto&, const Active&, const Active&) {
            columns[r].push_back(c);
        });
        std::size_t nnz = 0;
        for (std::size_t r = 0; r < size; ++r) {
            auto& row = columns[r];
            row.push_back(static_cast<int>(r));
            std::sort(row.begin(), row.end());
            row.erase(std::unique(row.begin(), row.end()), row.end());
            nnz += row.size();
        }
        if (nnz > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
            throw std::invalid_argument("Modal TFE sparsity exceeds 32-bit indexing");
        }
        pattern_ = SparseMatrix::createPattern(size, columns);
    }
    stiffness_ = SparseMatrix(pattern_);
    mass_ = SparseMatrix(pattern_);
    visitElements([&](int r, int c, const auto& element, const Active& left, const Active& right) {
        const auto idx = detail::upperTriIndex(left.local, right.local, element.dof);
        // When an off-diagonal element entry collapses onto a modal diagonal,
        // both symmetric halves contribute. All other pairs are counted once.
        const double factor = left.weight * right.weight *
                              (r == c && left.local != right.local ? 2. : 1.);
        const double k = factor * element.material.invMu.real() * element.curlCurlGeo[idx];
        const double m = factor * element.material.epsR.real() * element.massGeo[idx];
        if (!std::isfinite(k) || !std::isfinite(m)) {
            throw std::invalid_argument("Nonfinite modal TFE element contribution");
        }
        const auto slot = pattern_->slot(r, c);
        stiffness_.addAt(slot, k);
        mass_.addAt(slot, m);
    });
}

}  // namespace fem::tfe
