#include "bpfem/fem/FEMAssembler.hpp"
#include "bpfem/core/RunProfile.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace fem {

void FEMAssembler::applyLosslessVolumeMass(const std::vector<std::complex<double>>& field,
                                           std::vector<std::complex<double>>& result) const {
    const auto elements = elementData();
    if (!elements->lossless() || field.size() != topology_.edgeCount() || &field == &result) {
        throw std::invalid_argument("Lossless mass action requires a full field and a distinct output buffer");
    }
    result.assign(field.size(), {});
    const auto& constrained = cachedConstrainedDofs();
    const auto& elementDofs = topology_.elementDofs();
    std::vector<int> active;
    for (std::size_t e = 0; e < elements->size(); ++e) {
        const auto entry = (*elements)[e];
        active.clear();
        for (const auto& ref : elementDofs[e]) {
            active.push_back(ref.globalIndex >= 0 && constrained.count(ref.globalIndex) == 0
                ? ref.globalIndex : -1);
        }
        for (int a = 0; a < entry.dof; ++a) {
            if (active[a] < 0) continue;
            const auto row = static_cast<std::size_t>(active[a]);
            result[row] += entry.material.epsR.real() * entry.massGeo[detail::upperTriIndex(a, a, entry.dof)] * field[row];
            for (int b = a + 1; b < entry.dof; ++b) {
                if (active[b] < 0) continue;
                const auto col = static_cast<std::size_t>(active[b]);
                const double weight = entry.material.epsR.real() * entry.massGeo[detail::upperTriIndex(a, b, entry.dof)];
                result[row] += weight * field[col];
                result[col] += weight * field[row];
            }
        }
    }
}

FEMAssembler::AffineSystem FEMAssembler::buildAffineSystem() const {
    return assembleAffine(true);
}

FEMAssembler::AffineSystem FEMAssembler::buildMassAndPorts() const {
    return assembleAffine(false);
}

FEMAssembler::AffineSystem FEMAssembler::assembleAffine(bool includeStiffness) const {
    const StageTimer timer(&RunProfile::affineAssembly);
    const auto elements = elementData();
    AffineSystem out;
    out.constrainedDofs = cachedConstrainedDofs();
    const auto pattern = volumePatternFor(out.constrainedDofs);
    if (includeStiffness) out.K = assembleVolumePiece(*elements, pattern, out.constrainedDofs, true);
    out.M = assembleVolumePiece(*elements, pattern, out.constrainedDofs, false);

    // Loss tangents or conductivity put the model outside the lossless affine path.
    out.lossless = elements->lossless();

    // Port coupling vectors and cutoff k_{c,p}^2 are now gathered through
    // the registered IBoundaryCondition instances. Each BC may emit zero or
    // more AffinePortContribution entries, in BC registration order. For TFE
    // multi-mode ports each (face, analytic mode) yields one entry; only the
    // excitation mode of an excited project port has isExcitationMode = true.
    bc::AssemblyContext ctx{
        0.0,
        mesh_,
        project_,
        topology_,
        portModeSolver_,
        out.constrainedDofs
    };
    std::size_t reserveHint = project_.ports.size();
    out.portFaceIds.reserve(reserveHint);
    out.portCoupling.reserve(reserveHint);
    out.portCutoffSquared.reserve(reserveHint);
    out.projectPortIndex.reserve(reserveHint);
    out.isExcitationMode.reserve(reserveHint);
    for (const auto& cond : bcs_) {
        if (!cond) continue;
        for (auto& contrib : cond->affineContributions(ctx)) {
            out.portFaceIds.push_back(contrib.faceId);
            out.portCutoffSquared.push_back(contrib.cutoffSquared);
            out.portCoupling.push_back(std::move(contrib.coupling));
            out.projectPortIndex.push_back(contrib.projectPortIndex);
            out.isExcitationMode.push_back(contrib.isExcitationMode);
        }
    }

    return out;
}

std::shared_ptr<const SparsePattern> FEMAssembler::volumePatternFor(const std::unordered_set<int>& constrainedDofs) const {
    // Rebuild a sparsity pattern that contains only volume-element couplings,
    // without the rank-1 port outer products. ALPS K and M never touch the
    // port term, so this pattern is strictly smaller (or equal) to the one
    // used by the per-frequency direct path.
    const auto isConstrained = [&constrainedDofs](int dof) {
        return constrainedDofs.count(dof) != 0;
    };
    const auto n = topology_.edgeCount();
    std::vector<std::unordered_set<int>> columnsByRowSet(n);
    for (const auto& refs : topology_.elementDofs()) {
        for (std::size_t a = 0; a < refs.size(); ++a) {
            for (std::size_t b = a; b < refs.size(); ++b) {
                int row = refs[a].globalIndex;
                int col = refs[b].globalIndex;
                if (row < 0 || col < 0 || static_cast<std::size_t>(row) >= n
                    || static_cast<std::size_t>(col) >= n
                    || isConstrained(row) || isConstrained(col)) {
                    continue;
                }
                if (col < row) {
                    std::swap(row, col);
                }
                columnsByRowSet[static_cast<std::size_t>(row)].insert(col);
            }
        }
    }
    for (int dof : constrainedDofs) {
        if (dof >= 0 && static_cast<std::size_t>(dof) < n) {
            columnsByRowSet[static_cast<std::size_t>(dof)].insert(dof);
        }
    }
    std::vector<std::vector<int>> columnsByRow(n);
    for (std::size_t row = 0; row < n; ++row) {
        columnsByRow[row].assign(columnsByRowSet[row].begin(), columnsByRowSet[row].end());
        std::sort(columnsByRow[row].begin(), columnsByRow[row].end());
    }
    return SparseMatrix::createPattern(n, columnsByRow);
}

SparseMatrix FEMAssembler::assembleVolumePiece(const ElementData& elements,
                                               const std::shared_ptr<const SparsePattern>& pattern,
                                               const std::unordered_set<int>& constrainedDofs,
                                               bool useCurlCurl) const {
    SparseMatrix matrix(pattern);
    const auto& elementDofs = topology_.elementDofs();
    const auto isConstrained = [&constrainedDofs](int dof) {
        return constrainedDofs.count(dof) != 0;
    };
    for (std::size_t elementIndex = 0; elementIndex < mesh_.tetrahedra.size(); ++elementIndex) {
        const auto entry = elements[elementIndex];
        const double scale = useCurlCurl ? entry.material.invMu.real() : entry.material.epsR.real();
        const auto* src = useCurlCurl ? entry.curlCurlGeo : entry.massGeo;
        const auto& refs = elementDofs[elementIndex];
        const int dof = entry.dof;
        for (int a = 0; a < dof; ++a) {
            const auto& row = refs[static_cast<std::size_t>(a)];
            if (row.globalIndex < 0 || isConstrained(row.globalIndex)) {
                continue;
            }
            for (int b = a; b < dof; ++b) {
                const auto& col = refs[static_cast<std::size_t>(b)];
                if (col.globalIndex < 0 || isConstrained(col.globalIndex)) {
                    continue;
                }
                const std::size_t idx = detail::upperTriIndex(a, b, dof);
                matrix.add(row.globalIndex, col.globalIndex, std::complex<double>(scale * src[idx], 0.0));
            }
        }
    }
    return matrix;
}

}  // namespace fem
