#include "bpfem/io/PortFaceResolver.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <vector>

namespace fem {

namespace {

struct Bounds {
    Vec3 min;
    Vec3 max;
    bool initialized = false;
};

// 把一个节点并入包围盒。
void includePoint(Bounds& bounds, const Vec3& point) {
    if (!bounds.initialized) {
        bounds.min = point;
        bounds.max = point;
        bounds.initialized = true;
        return;
    }
    bounds.min.x = std::min(bounds.min.x, point.x);
    bounds.min.y = std::min(bounds.min.y, point.y);
    bounds.min.z = std::min(bounds.min.z, point.z);
    bounds.max.x = std::max(bounds.max.x, point.x);
    bounds.max.y = std::max(bounds.max.y, point.y);
    bounds.max.z = std::max(bounds.max.z, point.z);
}

// 返回两个三维包围盒六个边界坐标中的最大绝对差。
double boundsError(const Bounds& candidate, const BodyInfo& body) {
    return std::max({
        std::abs(candidate.min.x - body.boundsMin.x),
        std::abs(candidate.min.y - body.boundsMin.y),
        std::abs(candidate.min.z - body.boundsMin.z),
        std::abs(candidate.max.x - body.boundsMax.x),
        std::abs(candidate.max.y - body.boundsMax.y),
        std::abs(candidate.max.z - body.boundsMax.z)
    });
}

// 从保留下来的表面三角形计算每个 AEDT faceId 的几何包围盒。
std::map<int, Bounds> buildFaceBounds(const Mesh& mesh) {
    std::map<int, Bounds> result;
    for (const auto& triangle : mesh.surfaceTriangles) {
        const auto facetIt = mesh.facets.find(triangle.facetId);
        if (facetIt == mesh.facets.end()) {
            continue;
        }
        Bounds& bounds = result[facetIt->second.faceId];
        for (int vertexId : triangle.vertexIds) {
            const auto pointIt = mesh.pointsById.find(vertexId);
            if (pointIt != mesh.pointsById.end()) {
                includePoint(bounds, pointIt->second);
            }
        }
    }
    return result;
}

// 根据模型整体尺寸生成严格但可容纳文本舍入误差的几何比较容差。
double matchingTolerance(const std::map<int, Bounds>& faceBounds) {
    Bounds global;
    for (const auto& [faceId, bounds] : faceBounds) {
        (void)faceId;
        if (!bounds.initialized) {
            continue;
        }
        includePoint(global, bounds.min);
        includePoint(global, bounds.max);
    }
    if (!global.initialized) {
        return 1.0e-12;
    }
    const double dx = global.max.x - global.min.x;
    const double dy = global.max.y - global.min.y;
    const double dz = global.max.z - global.min.z;
    const double scale = std::sqrt(dx * dx + dy * dy + dz * dz);
    return std::max(1.0e-12, scale * 1.0e-8);
}

// 构造包含最近候选面的诊断信息，避免端口匹配失败时只能看到 faceId=-1。
std::string nearestFaceMessage(const std::map<int, Bounds>& faceBounds, const BodyInfo& body) {
    int nearestFaceId = -1;
    double nearestError = std::numeric_limits<double>::infinity();
    for (const auto& [faceId, bounds] : faceBounds) {
        if (!bounds.initialized) {
            continue;
        }
        const double error = boundsError(bounds, body);
        if (error < nearestError) {
            nearestError = error;
            nearestFaceId = faceId;
        }
    }

    std::ostringstream out;
    if (nearestFaceId >= 0) {
        out << "; nearest face=" << nearestFaceId << ", bounds error=" << nearestError;
    }
    return out.str();
}

}  // namespace

void PortFaceResolver::resolve(ProjectDefinition& project, const Mesh& mesh) {
    const auto faceBounds = buildFaceBounds(mesh);
    const double tolerance = matchingTolerance(faceBounds);

    for (auto& port : project.ports) {
        if (port.faceId >= 0) {
            if (faceBounds.find(port.faceId) == faceBounds.end()) {
                throw std::runtime_error(
                    "PortFaceResolver: AEDT port " + std::to_string(port.id)
                    + " references face " + std::to_string(port.faceId)
                    + ", but that face has no retained NGMesh surface triangles");
            }
            continue;
        }
        if (port.objectId < 0) {
            throw std::runtime_error(
                "PortFaceResolver: AEDT port " + std::to_string(port.id)
                + " contains neither Faces(...) nor Objects(...)");
        }

        const auto bodyIt = mesh.bodies.find(port.objectId);
        if (bodyIt == mesh.bodies.end() || !bodyIt->second.hasBounds) {
            throw std::runtime_error(
                "PortFaceResolver: sheet object " + std::to_string(port.objectId)
                + " for AEDT port " + std::to_string(port.id)
                + " has no NGMesh body bounds");
        }

        std::vector<int> matches;
        for (const auto& [faceId, bounds] : faceBounds) {
            if (bounds.initialized && boundsError(bounds, bodyIt->second) <= tolerance) {
                matches.push_back(faceId);
            }
        }
        if (matches.size() != 1) {
            throw std::runtime_error(
                "PortFaceResolver: sheet object " + std::to_string(port.objectId)
                + " for AEDT port " + std::to_string(port.id)
                + " matched " + std::to_string(matches.size())
                + " NGMesh faces; expected exactly one"
                + nearestFaceMessage(faceBounds, bodyIt->second));
        }
        port.faceId = matches.front();
    }

    std::map<int, int> portIdsByFace;
    for (const auto& port : project.ports) {
        const auto [existing, inserted] = portIdsByFace.emplace(port.faceId, port.id);
        if (!inserted) {
            throw std::runtime_error("PortFaceResolver: AEDT ports " + std::to_string(existing->second)
                + " and " + std::to_string(port.id) + " resolve to the same NGMesh face "
                + std::to_string(port.faceId));
        }
    }
}

std::vector<std::set<int>> PortFaceResolver::adjacentVolumeBodies(
    const ProjectDefinition& project, const Mesh& mesh) {
    using Triangle = std::array<int, 3>;
    struct PortTriangle {
        std::size_t port;
        std::vector<int> adjacentBodies;
    };

    std::vector<std::set<int>> result(project.ports.size());
    if (result.empty()) return result;
    std::map<int, std::size_t> portByFace;
    for (std::size_t index = 0; index < project.ports.size(); ++index) {
        portByFace.emplace(project.ports[index].faceId, index);
    }
    std::map<Triangle, PortTriangle> portTriangles;
    std::unordered_set<int> portNodes;
    for (const auto& triangle : mesh.surfaceTriangles) {
        const auto facet = mesh.facets.find(triangle.facetId);
        if (facet == mesh.facets.end()) continue;
        const auto port = portByFace.find(facet->second.faceId);
        if (port == portByFace.end()) continue;
        auto key = triangle.vertexIds;
        std::sort(key.begin(), key.end());
        const auto [entry, inserted] = portTriangles.emplace(key, PortTriangle{port->second, {}});
        if (!inserted) {
            if (entry->second.port != port->second) {
                throw std::runtime_error("A mesh triangle is shared by different ports");
            }
            throw std::runtime_error("Duplicate surface triangle on AEDT port "
                + std::to_string(project.ports[port->second].id) + " (nodes "
                + std::to_string(key[0]) + ", " + std::to_string(key[1]) + ", "
                + std::to_string(key[2]) + ")");
        }
        portNodes.insert(key.begin(), key.end());
    }
    constexpr std::array<std::array<std::size_t, 3>, 4> tetFaces{
        {{{0, 1, 2}}, {{0, 1, 3}}, {{0, 2, 3}}, {{1, 2, 3}}}};
    for (const auto& tet : mesh.tetrahedra) {
        if (std::count_if(tet.vertexIds.begin(), tet.vertexIds.end(),
                [&](int node) { return portNodes.count(node) != 0; }) < 3) continue;
        for (const auto& face : tetFaces) {
            Triangle key{tet.vertexIds[face[0]], tet.vertexIds[face[1]], tet.vertexIds[face[2]]};
            std::sort(key.begin(), key.end());
            const auto triangle = portTriangles.find(key);
            if (triangle != portTriangles.end()) triangle->second.adjacentBodies.push_back(tet.bodyId);
        }
    }
    for (const auto& [key, triangle] : portTriangles) {
        const auto& port = project.ports[triangle.port];
        const bool lumped = port.parameters.lumpedResistanceOhm.has_value();
        const auto count = triangle.adjacentBodies.size();
        if (count == 0 || count > (lumped ? 2 : 1)) {
            throw std::runtime_error(std::string(lumped ? "Lumped port" : "Wave port") + " AEDT ID "
                + std::to_string(port.id) + " must have "
                + (lumped ? "one or two adjacent volume tetrahedra" : "exactly one adjacent volume tetrahedron")
                + " at each port triangle (node " + std::to_string(key.front()) + ")");
        }
        result[triangle.port].insert(triangle.adjacentBodies.begin(), triangle.adjacentBodies.end());
    }
    for (std::size_t port = 0; port < result.size(); ++port) {
        if (result[port].empty()) {
            throw std::runtime_error("Port AEDT ID " + std::to_string(project.ports[port].id)
                + " has no material adjacency");
        }
    }
    return result;
}

}  // namespace fem
