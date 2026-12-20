#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/core/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <unordered_set>
#include <utility>

namespace fem {

bool nearModeCutoff(double frequencyHz, double effectiveCutoffSquared) {
    const double k = 2.0 * pi * frequencyHz / c0;
    const double lambda = k * k;
    constexpr double relativeMargin = 1.e-8;
    return std::abs(lambda - effectiveCutoffSquared)
        <= relativeMargin * std::max(lambda, effectiveCutoffSquared);
}

void PortMode::validateSparseTrace(std::optional<std::size_t> dimension) const {
    std::unordered_set<int> seen;
    const auto check = [&](int dof, double value) {
        if (dof < 0 || (dimension && static_cast<std::size_t>(dof) >= *dimension)
            || !std::isfinite(value) || !seen.insert(dof).second) {
            throw std::invalid_argument("Port face " + std::to_string(faceId)
                + " has an invalid or repeated trace entry at DOF " + std::to_string(dof));
        }
    };
    // A duplicate index would undercount cross terms on a diagonal in
    // upper-triangular assembly of the rank-one operator m m^T.
    for (const auto& [dof, weight] : couplingWeights) check(dof, weight);
    seen.clear();
    for (const auto& [dof, value] : edgeDofs) check(dof, value);
    seen.clear();
    for (int dof : traceDofs) check(dof, 1.);
}

namespace {

// Cached signals and complete mode groups are committed by moving only
// after all required copies and map allocations have succeeded.
static_assert(std::is_nothrow_move_assignable_v<PortMode>);
static_assert(std::is_nothrow_move_assignable_v<MultiPortMode>);

void checkInjectedMode(int faceId, const PortMode& mode, const EdgeTopology& topology) {
    if (faceId < 0 || mode.faceId != faceId) {
        throw std::invalid_argument("Port mode does not belong to face " + std::to_string(faceId));
    }
    if (topology.edgeCount()) mode.validateSparseTrace(topology.edgeCount());
    else mode.validateSparseTrace();  // Standalone algebraic ROM without a volume mesh.
}

}  // namespace

PortModeSolver::PortModeSolver(const Mesh& mesh, const EdgeTopology& topology)
    : mesh_(mesh), topology_(topology) {}

const PortMode& PortModeSolver::solve(int faceId) const {
    const auto it = cache_.find(faceId);
    if (it != cache_.end()) {
        return it->second;
    }
    auto inserted = cache_.emplace(faceId, computeMode(faceId));
    applyUniformMaterial(faceId, inserted.first->second);
    return inserted.first->second;
}

void PortModeSolver::setLumpedPort(int faceId, const std::vector<std::pair<int, double>>& weights,
                                   double resistanceOhm) const {
    if (!std::isfinite(resistanceOhm) || resistanceOhm <= 0.0 ||
        std::none_of(weights.begin(), weights.end(), [](const auto& term) { return term.second != 0.; })) {
        throw std::runtime_error("Lumped port requires a positive real impedance and a nonzero voltage trace");
    }
    PortMode mode;
    mode.faceId = faceId;
    mode.couplingWeights = weights;
    mode.lumpedResistanceOhm = resistanceOhm;
    checkInjectedMode(faceId, mode, topology_);
    cache_.insert_or_assign(faceId, std::move(mode));
    multiCache_.erase(faceId);
    ++couplingRevision_;
}

void PortModeSolver::setUniformMaterial(int faceId, double epsR, double muR) const {
    const double indexSquared = epsR * muR;
    const double scale = std::sqrt(epsR) / std::sqrt(muR);
    if (!(epsR > 0.0 && muR > 0.0 && indexSquared > 0.0 && scale > 0.0
            && std::isfinite(indexSquared) && std::isfinite(scale))) {
        throw std::invalid_argument("Port face " + std::to_string(faceId)
            + " requires finite positive uniform relative permittivity and permeability");
    }
    uniformMaterials_[faceId] = {epsR, muR};
    if (auto existing = cache_.find(faceId); existing != cache_.end()) {
        applyUniformMaterial(faceId, existing->second);
    }
    if (auto existing = multiCache_.find(faceId); existing != multiCache_.end()) {
        for (auto& mode : existing->second.modes) applyUniformMaterial(faceId, mode);
    }
}

void PortModeSolver::applyUniformMaterial(int faceId, PortMode& mode) const {
    if (const auto it = uniformMaterials_.find(faceId); it != uniformMaterials_.end()) {
        mode.relativePermittivity = it->second.first;
        mode.relativePermeability = it->second.second;
    }
}

void PortModeSolver::setPrecomputed(int faceId, PortMode mode) const {
    checkInjectedMode(faceId, mode, topology_);
    applyUniformMaterial(faceId, mode);
    cache_.insert_or_assign(faceId, std::move(mode));
    multiCache_.erase(faceId);
    ++couplingRevision_;
}

void PortModeSolver::setMultiMode(int faceId, MultiPortMode multi) const {
    if (multi.modes.empty()) {
        throw std::runtime_error("PortModeSolver::setMultiMode: empty mode list for face " + std::to_string(faceId));
    }
    const int excIdx = multi.excitationModeIndex;
    if (multi.faceId != faceId || excIdx < 0 || static_cast<std::size_t>(excIdx) >= multi.modes.size()) {
        throw std::invalid_argument("Invalid mode set or excitation index for face " + std::to_string(faceId));
    }
    for (auto& mode : multi.modes) {
        checkInjectedMode(faceId, mode, topology_);
        applyUniformMaterial(faceId, mode);
    }
    // Copy just the signal. A failed copy into the live cache could change
    // its cutoff or weights without invalidating the assembler's old graph.
    auto signal = multi.modes[static_cast<std::size_t>(excIdx)];
    const auto [entry, inserted] = cache_.try_emplace(faceId);
    try {
        multiCache_.insert_or_assign(faceId, std::move(multi));
    } catch (...) {
        if (inserted) cache_.erase(entry);
        throw;
    }
    entry->second = std::move(signal);
    ++couplingRevision_;
}

const MultiPortMode* PortModeSolver::multiMode(int faceId) const {
    const auto it = multiCache_.find(faceId);
    return (it == multiCache_.end()) ? nullptr : &it->second;
}

std::uint64_t PortModeSolver::edgeKey(int aNode, int bNode) {
    const int lo = std::min(aNode, bNode);
    const int hi = std::max(aNode, bNode);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(lo)) << 32U) | static_cast<std::uint32_t>(hi);
}

}  // namespace fem
