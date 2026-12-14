#include "bpfem/fem/PortModeSolver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem {

PortModeSolver::PortModeSolver(const Mesh& mesh, const EdgeTopology& topology)
    : mesh_(mesh), topology_(topology) {
    const auto& edges = topology_.edges();
    for (std::size_t i = 0; i < edges.size(); ++i) {
        edgeDofsByNodePair_[edgeKey(edges[i].v0, edges[i].v1)] = {edges[i].zeroDof, edges[i].firstDof};
    }
}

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
    if (!std::isfinite(resistanceOhm) || resistanceOhm <= 0.0 || weights.empty()) {
        throw std::runtime_error("Lumped port requires a positive real impedance and a nonzero voltage trace");
    }
    PortMode mode;
    mode.faceId = faceId;
    mode.couplingWeights = weights;
    mode.lumpedResistanceOhm = resistanceOhm;
    multiCache_.erase(faceId);
    cache_[faceId] = std::move(mode);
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
    applyUniformMaterial(faceId, mode);
    cache_[faceId] = std::move(mode);
}

void PortModeSolver::setMultiMode(int faceId, MultiPortMode multi) const {
    if (multi.modes.empty()) {
        throw std::runtime_error("PortModeSolver::setMultiMode: empty mode list for face " + std::to_string(faceId));
    }
    const int excIdx = std::clamp(multi.excitationModeIndex, 0, static_cast<int>(multi.modes.size()) - 1);
    multi.excitationModeIndex = excIdx;
    for (auto& mode : multi.modes) applyUniformMaterial(faceId, mode);
    cache_[faceId] = multi.modes[static_cast<std::size_t>(excIdx)];
    multiCache_[faceId] = std::move(multi);
}

const MultiPortMode* PortModeSolver::multiMode(int faceId) const {
    const auto it = multiCache_.find(faceId);
    return (it == multiCache_.end()) ? nullptr : &it->second;
}

std::pair<int, int> PortModeSolver::edgeDofsForNodes(int aNode, int bNode) const {
    const auto it = edgeDofsByNodePair_.find(edgeKey(aNode, bNode));
    if (it == edgeDofsByNodePair_.end()) {
        return {-1, -1};
    }
    return it->second;
}

std::uint64_t PortModeSolver::edgeKey(int aNode, int bNode) {
    const int lo = std::min(aNode, bNode);
    const int hi = std::max(aNode, bNode);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(lo)) << 32U) | static_cast<std::uint32_t>(hi);
}

}  // namespace fem
