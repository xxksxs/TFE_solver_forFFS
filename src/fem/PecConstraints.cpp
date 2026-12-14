#include "bpfem/fem/FEMAssembler.hpp"

#include <algorithm>
#include <array>
#include <map>
#include <set>
#include <stdexcept>
#include <string>

namespace fem {

std::unordered_set<int> FEMAssembler::collectPecConstrainedDofs() const {
    std::unordered_set<int> portFaces;
    std::unordered_set<int> constrainedEdges;
    for (const auto& port : project_.ports) {
        portFaces.insert(port.faceId);
    }
    const std::unordered_set<int> explicitPec(project_.explicitPecFaces.begin(), project_.explicitPecFaces.end());
    const auto rejectPerfectE = [](int faceId, const char* reason) {
        throw std::runtime_error("AEDT Perfect E face " + std::to_string(faceId) + ": " + reason);
    };
    for (const int faceId : project_.explicitPecFaces) {
        if (portFaces.count(faceId)) rejectPerfectE(faceId, "overlaps a port");
    }

    const auto rejectPerfectH = [](const PerfectHBoundary& boundary, int faceId, const char* reason) {
        const std::string id = boundary.id.empty() ? "" : " (ID=" + boundary.id + ')';
        throw std::runtime_error("AEDT Perfect H boundary '" + boundary.name + "'" + id
                                 + ", face " + std::to_string(faceId) + ": " + reason);
    };
    std::map<int, const PerfectHBoundary*> perfectHByFace;
    for (const auto& boundary : project_.perfectHBoundaries) {
        for (const int faceId : boundary.faceIds) {
            if (explicitPec.count(faceId)) rejectPerfectH(boundary, faceId, "overlaps a Perfect E boundary");
            if (portFaces.count(faceId)) rejectPerfectH(boundary, faceId, "overlaps a wave port");
            const bool inserted = perfectHByFace.emplace(faceId, &boundary).second;
            if (!inserted) rejectPerfectH(boundary, faceId, "duplicate Perfect H assignment");
        }
    }

    using Triangle = std::array<int, 3>;
    using TriangleEdge = std::array<int, 2>;
    // The triangle node IDs are sorted before their edges are keyed.
    const auto triangleEdges = [](const Triangle& nodes) {
        return std::array<TriangleEdge, 3>{{{nodes[0], nodes[1]}, {nodes[0], nodes[2]}, {nodes[1], nodes[2]}}};
    };
    std::set<TriangleEdge> portEdges;
    std::set<Triangle> portTriangles;
    auto unmatchedPec = explicitPec;
    std::unordered_set<int> matchedPerfectHFaces;
    // NGMesh also lists interfaces shared by two meshed dielectric bodies.
    // Only an explicit Perfect E assignment makes an interior face a wall.
    struct BoundaryFace {
        unsigned adjacentTets = 0;
        int perfectEFaceId = -1;
        int perfectHFaceId = -1;
    };
    std::map<Triangle, BoundaryFace> faces;
    for (const auto& triangle : mesh_.surfaceTriangles) {
        const auto facet = mesh_.facets.find(triangle.facetId);
        if (facet == mesh_.facets.end()) continue;
        const int faceId = facet->second.faceId;
        const bool isPort = portFaces.count(faceId) != 0;
        if (isPort && perfectHByFace.empty() && explicitPec.empty()) continue;
        auto key = triangle.vertexIds;
        std::sort(key.begin(), key.end());
        if (isPort) {
            // A PEC wall may meet a port along an edge but not cover the port itself.
            if (!explicitPec.empty()) portTriangles.insert(key);
            if (!perfectHByFace.empty()) {
                const auto edges = triangleEdges(key);
                portEdges.insert(edges.begin(), edges.end());
            }
            continue;
        }
        auto& face = faces[key];
        if (explicitPec.count(faceId)) {
            face.perfectEFaceId = faceId;
            unmatchedPec.erase(faceId);
        }
        const auto pmc = perfectHByFace.find(faceId);
        if (pmc != perfectHByFace.end()) {
            if (face.perfectHFaceId >= 0 && face.perfectHFaceId != faceId) {
                rejectPerfectH(*pmc->second, faceId, "overlapping NGMesh Perfect H face assignments");
            }
            face.perfectHFaceId = faceId;
            matchedPerfectHFaces.insert(faceId);
        }
    }
    for (const int faceId : project_.explicitPecFaces) {
        if (unmatchedPec.count(faceId)) rejectPerfectE(faceId, "no retained NGMesh surface triangles");
    }
    for (const auto& [faceId, boundary] : perfectHByFace) {
        if (!matchedPerfectHFaces.count(faceId)) rejectPerfectH(*boundary, faceId, "no retained NGMesh surface triangles");
    }
    for (const auto& tet : mesh_.tetrahedra) {
        for (const auto& local : EdgeTopology::localFaces) {
            Triangle key{tet.vertexIds[local[0]], tet.vertexIds[local[1]], tet.vertexIds[local[2]]};
            std::sort(key.begin(), key.end());
            const auto entry = faces.find(key);
            if (entry != faces.end()) ++entry->second.adjacentTets;
        }
    }
    for (const auto& [nodes, face] : faces) {
        if (face.perfectHFaceId >= 0) {
            const auto& boundary = *perfectHByFace.at(face.perfectHFaceId);
            if (face.perfectEFaceId >= 0) rejectPerfectH(boundary, face.perfectHFaceId, "overlaps a Perfect E boundary");
            if (face.adjacentTets != 1) {
                rejectPerfectH(boundary, face.perfectHFaceId, "only single-sided exterior faces are supported");
            }
            const auto edges = triangleEdges(nodes);
            if (std::any_of(edges.begin(), edges.end(), [&](const auto& edge) { return portEdges.count(edge) != 0; })) {
                rejectPerfectH(boundary, face.perfectHFaceId, "shares an edge with a wave port");
            }
            continue; // A natural magnetic wall adds no terms or constraints to the weak form.
        }
        if (face.perfectEFaceId >= 0) {
            if (portTriangles.count(nodes)) rejectPerfectE(face.perfectEFaceId, "overlaps a port triangle");
            if (face.adjacentTets == 0 || face.adjacentTets > 2) {
                rejectPerfectE(face.perfectEFaceId, "expected one or two adjacent tetrahedra");
            }
        } else if (face.adjacentTets != 1) {
            continue;
        }
        for (std::size_t i = 0; i < nodes.size(); ++i) {
            const auto [edge, higher] = topology_.edgeDofsForNodes(nodes[i], nodes[(i + 1) % nodes.size()]);
            if (edge >= 0) constrainedEdges.insert(edge);
            if (higher >= 0) constrainedEdges.insert(higher);
        }
        for (const int dof : topology_.faceFirstDofsForNodes(nodes[0], nodes[1], nodes[2])) {
            if (dof >= 0) constrainedEdges.insert(dof);
        }
    }
    return constrainedEdges;
}

const std::unordered_set<int>& FEMAssembler::cachedConstrainedDofs() const {
    if (!constrainedDofsCached_) {
        constrainedDofsCache_ = collectPecConstrainedDofs();
        for (const auto& port : project_.ports) {
            if (!port.parameters.lumpedResistanceOhm) continue;
            const auto& trace = portModeSolver_.solve(port.faceId).couplingWeights;
            if (std::none_of(trace.begin(), trace.end(), [this](const auto& term) {
                return term.second != 0.0 && constrainedDofsCache_.count(term.first) == 0;
            })) {
                throw std::runtime_error("Lumped port AEDT ID " + std::to_string(port.id)
                    + " integration line is fully constrained by PEC");
            }
        }
        constrainedDofsCached_ = true;
    }
    return constrainedDofsCache_;
}

}  // namespace fem
