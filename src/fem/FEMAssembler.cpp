#include "bpfem/fem/FEMAssembler.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace fem {
namespace {

// Modal substitution and analytic frequency derivatives cannot silently omit
// unrelated boundary terms or additional, non-signal termination modes.
bool signalWavePortsOnly(const std::vector<std::shared_ptr<bc::IBoundaryCondition>>& boundaries) {
    if (boundaries.size() != 1) return false;
    const auto* wave = dynamic_cast<const bc::WavePortBC*>(boundaries.front().get());
    return wave && !wave->hasTerminationModes();
}

}  // namespace

FEMAssembler::FEMAssembler(const Mesh& mesh, const ProjectDefinition& project, const EdgeTopology& topology, const PortModeSolver& portModeSolver)
    : mesh_(mesh), project_(project), topology_(topology), portModeSolver_(portModeSolver) {}

std::shared_ptr<const ElementData> FEMAssembler::elementData() const {
    auto current = std::atomic_load(&elementCache_);
    if (current) return current;
    auto built = std::make_shared<const ElementData>(mesh_, project_, topology_);
    if (std::atomic_compare_exchange_strong(&elementCache_, &current, built)) return built;
    return current;
}

void FEMAssembler::setBoundaryConditions(std::vector<std::shared_ptr<bc::IBoundaryCondition>> bcs) {
    bcs_ = std::move(bcs);
    // A new set can introduce a port drive after the PEC mask was cached.
    // Recheck that each nonzero drive survives elimination on the next use.
    constrainedDofsCached_ = false;
    sparsityPattern_.reset();
    sparsityPatternConstrainedDofs_.clear();
}

SparseMatrix FEMAssembler::assemble(double frequencyHz, std::vector<std::complex<double>>& rhs,
                                    std::optional<std::size_t> incidentPort) const {
    return assembleFrequency(frequencyHz, rhs, incidentPort, false);
}

SparseMatrix FEMAssembler::assembleAndReleaseElements(double frequencyHz, std::vector<std::complex<double>>& rhs,
                                                     std::optional<std::size_t> incidentPort) const {
    return assembleFrequency(frequencyHz, rhs, incidentPort, true);
}

SparseMatrix FEMAssembler::assembleFrequency(double frequencyHz, std::vector<std::complex<double>>& rhs,
                                             std::optional<std::size_t> incidentPort, bool releaseElements) const {
    const StageTimer timer(&RunProfile::frequencyAssembly);
    if (incidentPort && *incidentPort >= project_.ports.size()) {
        throw std::out_of_range("Incident port index is outside the project port list");
    }
    const auto elements = elementData();
    const auto& constrainedDofs = cachedConstrainedDofs();
    SparseMatrix matrix(sparsityPattern(constrainedDofs));
    rhs.assign(topology_.edgeCount(), 0.0);
    const double k0 = 2.0 * pi * frequencyHz / c0;
    const double k0Sq = k0 * k0;
    const double omegaEps0 = 2.0 * pi * frequencyHz * epsilon0;
    const auto& elementDofs = topology_.elementDofs();
    const auto isConstrained = [&constrainedDofs](int dof) {
        return constrainedDofs.count(dof) != 0;
    };
    // ElementData validates the local width against the topology. Preserve
    // local positions for the packed integrals, including constrained slots.
    std::vector<int> active(topology_.localDofCount());

    for (std::size_t elementIndex = 0; elementIndex < mesh_.tetrahedra.size(); ++elementIndex) {
        const auto entry = (*elements)[elementIndex];
        // Frequency-dependent material scalars; geometry-only K_e and M_e were
        // integrated once in ElementData.
        const auto epsC = entry.material.epsR - std::complex<double>(0.0, entry.material.conductivity / std::max(omegaEps0, 1.0e-300));
        const auto curlScale = entry.material.invMu;
        const std::complex<double> massScale = -k0Sq * epsC;
        const auto& refs = elementDofs[elementIndex];
        const int dof = entry.dof;
        for (int a = 0; a < dof; ++a) {
            const int index = refs[a].globalIndex;
            active[a] = index >= 0 && !isConstrained(index) ? index : -1;
        }
        for (int a = 0; a < dof; ++a) {
            const int row = active[a];
            if (row < 0) {
                continue;
            }
            for (int b = a; b < dof; ++b) {
                const int col = active[b];
                if (col < 0) {
                    continue;
                }
                const std::size_t idx = detail::upperTriIndex(a, b, dof);
                const std::complex<double> contribution =
                    curlScale * entry.curlCurlGeo[idx] + massScale * entry.massGeo[idx];
                matrix.add(row, col, contribution);
            }
        }
    }

    applyBoundaryConditions(matrix, rhs, frequencyHz, constrainedDofs, incidentPort);
    matrix.imposeZeroDirichlet(constrainedDofs, rhs);
    if (releaseElements) detachElements(elements);
    return matrix;
}

std::vector<std::complex<double>> FEMAssembler::buildUnitPortRhs(
    double frequencyHz, std::size_t incidentPort) const {
    const auto& port = project_.ports.at(incidentPort);
    const auto& mode = portModeSolver_.solve(port.faceId);
    const auto coefficient = bc::unitPowerWavePortCoefficient(mode, frequencyHz);
    const auto& constrained = cachedConstrainedDofs();
    std::vector<std::complex<double>> rhs(topology_.edgeCount());
    for (const auto& [dof, weight] : mode.couplingWeights) {
        if (constrained.count(dof) == 0) rhs.at(static_cast<std::size_t>(dof)) += coefficient * weight;
    }
    return rhs;
}

void FEMAssembler::validateModalTfe() const {
    (void)validatedModalElements();
}

void FEMAssembler::detachElements(std::shared_ptr<const ElementData> expected) const {
    // Detach only this generation. Concurrent readers own their snapshots,
    // and a later ordinary assembly may have already populated a new cache.
    std::atomic_compare_exchange_strong(&elementCache_, &expected, std::shared_ptr<const ElementData>{});
}

ElementAssemblyView FEMAssembler::takeModalElements() const {
    auto elements = validatedModalElements();
    const auto& constrained = cachedConstrainedDofs();
    detachElements(elements);
    return {topology_, constrained, std::move(elements)};
}

std::shared_ptr<const ElementData> FEMAssembler::validatedModalElements() const {
    // Never silently discard other registered BCs or additional termination modes.
    if (!signalWavePortsOnly(bcs_)) {
        throw std::invalid_argument("Modal TFE requires only signal wave ports and PEC boundaries");
    }
    for (const auto& port : project_.ports) {
        if (port.parameters.lumpedResistanceOhm || port.parameters.targetReferenceOhm ||
            port.parameters.deembedDistanceMeters != 0.) {
            throw std::invalid_argument("Modal TFE requires native modal wave ports");
        }
    }
    auto elements = elementData();
    if (!elements->lossless()) throw std::invalid_argument("Modal TFE requires lossless materials");
    return elements;
}

void FEMAssembler::validateWavePortFrequencyDerivative() const {
    const auto elements = elementData();
    if (!elements->lossless() || !signalWavePortsOnly(bcs_)) {
        throw std::invalid_argument("S-matrix frequency derivatives require lossless volume and only signal wave-port operators");
    }
}

// Walk the registered IBoundaryCondition list and let each BC add its own
// contribution to the matrix and RHS. With the empty default registration
// nothing happens; FEMAssembler is therefore neutral with respect to
// boundary types and any new BC (waveports, ABC, SIBC, ...) is added in
// PortSetup via setBoundaryConditions().
//
// The PEC zero-Dirichlet projection runs *after* this method returns
// (assemble() calls SparseMatrix::imposeZeroDirichlet); BCs must skip
// (row, col) pairs that are in `constrainedDofs` themselves to avoid
// fighting with that projection.
void FEMAssembler::applyBoundaryConditions(SparseMatrix& matrix, std::vector<std::complex<double>>& rhs,
                                            double frequencyHz, const std::unordered_set<int>& constrainedDofs,
                                            std::optional<std::size_t> incidentPort) const {
    if (bcs_.empty()) {
        return;
    }
    bc::AssemblyContext ctx{
        frequencyHz,
        mesh_,
        project_,
        topology_,
        portModeSolver_,
        constrainedDofs,
        incidentPort
    };
    for (const auto& cond : bcs_) {
        if (cond) {
            cond->apply(matrix, rhs, ctx);
        }
    }
}

std::shared_ptr<const SparsePattern> FEMAssembler::sparsityPattern(const std::unordered_set<int>& constrainedDofs) const {
    if (sparsityPattern_ && sparsityPatternConstrainedDofs_ == constrainedDofs) {
        return sparsityPattern_;
    }

    const auto isConstrained = [&constrainedDofs](int dof) {
        return constrainedDofs.count(dof) != 0;
    };
    const auto n = topology_.edgeCount();
    std::vector<std::unordered_set<int>> columnsByRowSet(n);
    auto addPatternEntry = [&](int row, int col) {
        if (row < 0 || col < 0 || static_cast<std::size_t>(row) >= n || static_cast<std::size_t>(col) >= n) {
            return;
        }
        if (isConstrained(row) || isConstrained(col)) {
            return;
        }
        if (col < row) {
            std::swap(row, col);
        }
        columnsByRowSet[static_cast<std::size_t>(row)].insert(col);
    };

    for (const auto& refs : topology_.elementDofs()) {
        for (std::size_t a = 0; a < refs.size(); ++a) {
            for (std::size_t b = a; b < refs.size(); ++b) {
                addPatternEntry(refs[a].globalIndex, refs[b].globalIndex);
            }
        }
    }

    if (!bcs_.empty()) {
        bc::AssemblyContext ctx{
            0.0,
            mesh_,
            project_,
            topology_,
            portModeSolver_,
            constrainedDofs
        };
        bc::SparsePatternBuilder builder(n, columnsByRowSet, constrainedDofs);
        for (const auto& cond : bcs_) {
            if (cond) {
                cond->declareSparsity(builder, ctx);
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

    sparsityPattern_ = SparseMatrix::createPattern(n, columnsByRow);
    sparsityPatternConstrainedDofs_ = constrainedDofs;
    return sparsityPattern_;
}

}  // namespace fem
