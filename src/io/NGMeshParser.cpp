#include "bpfem/io/NGMeshParser.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "bpfem/core/MeshValidation.hpp"
#include "bpfem/core/Utilities.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace fem {

namespace {

std::string lowercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return value;
}

bool isBackgroundBody(const BodyInfo& body) {
    return lowercase(body.name) == "background";
}

void removeBackgroundMesh(Mesh& mesh) {
    std::unordered_set<int> backgroundBodyIds;
    std::unordered_set<int> backgroundFaceIds;
    for (const auto& [bodyId, body] : mesh.bodies) {
        if (!isBackgroundBody(body)) {
            continue;
        }
        backgroundBodyIds.insert(bodyId);
        backgroundFaceIds.insert(body.faceIds.begin(), body.faceIds.end());
    }
    if (backgroundBodyIds.empty()) {
        return;
    }

    // Retain evidence of the discarded neighbor, before removing its cells.
    const auto outsideBackground = unsupportedTraces(mesh, [&](const Tetrahedron& tet) {
        return backgroundBodyIds.count(tet.bodyId) != 0;
    });
    for (auto& tri : mesh.surfaceTriangles) {
        tri.touchedBackground = !outsideBackground.count(triangleKey(tri.vertexIds));
    }

    mesh.tetrahedra.erase(std::remove_if(mesh.tetrahedra.begin(), mesh.tetrahedra.end(), [&](const Tetrahedron& tet) {
        return backgroundBodyIds.count(tet.bodyId) != 0;
    }), mesh.tetrahedra.end());

    mesh.surfaceTriangles.erase(std::remove_if(mesh.surfaceTriangles.begin(), mesh.surfaceTriangles.end(), [&](const SurfaceTriangle& tri) {
        const auto fit = mesh.facets.find(tri.facetId);
        return fit != mesh.facets.end() && backgroundFaceIds.count(fit->second.faceId) != 0;
    }), mesh.surfaceTriangles.end());

    for (auto it = mesh.facets.begin(); it != mesh.facets.end();) {
        if (backgroundFaceIds.count(it->second.faceId) != 0) {
            it = mesh.facets.erase(it);
        } else {
            it->second.surfaceTriangleIds.clear();
            ++it;
        }
    }
    for (const auto& tri : mesh.surfaceTriangles) {
        const auto fit = mesh.facets.find(tri.facetId);
        if (fit != mesh.facets.end()) {
            fit->second.surfaceTriangleIds.push_back(tri.id);
        }
    }

    for (auto it = mesh.bodies.begin(); it != mesh.bodies.end();) {
        if (backgroundBodyIds.count(it->first) != 0) {
            it = mesh.bodies.erase(it);
        } else {
            ++it;
        }
    }

    std::unordered_set<int> usedPointIds;
    for (const auto& tet : mesh.tetrahedra) {
        usedPointIds.insert(tet.vertexIds.begin(), tet.vertexIds.end());
    }
    for (const auto& tri : mesh.surfaceTriangles) {
        usedPointIds.insert(tri.vertexIds.begin(), tri.vertexIds.end());
    }

    mesh.pointIds.erase(std::remove_if(mesh.pointIds.begin(), mesh.pointIds.end(), [&](int pointId) {
        return usedPointIds.count(pointId) == 0;
    }), mesh.pointIds.end());
    for (auto it = mesh.pointsById.begin(); it != mesh.pointsById.end();) {
        if (usedPointIds.count(it->first) == 0) {
            it = mesh.pointsById.erase(it);
        } else {
            ++it;
        }
    }
}

}  // namespace

std::size_t NGMeshParser::retainVolumeSurfaces(Mesh& mesh, const ProjectDefinition& project) {
    // Check even without excluded PEC objects: an unexplained orphan must be rejected.
    const auto missing = unsupportedTraces(mesh, [](const Tetrahedron&) { return true; });
    if (missing.empty()) return 0;

    std::unordered_set<int> protectedFaces(project.explicitPecFaces.begin(), project.explicitPecFaces.end());
    for (const auto& port : project.ports) protectedFaces.insert(port.faceId);
    for (const auto& wall : project.perfectHBoundaries) {
        protectedFaces.insert(wall.faceIds.begin(), wall.faceIds.end());
    }
    std::unordered_set<int> activeBodies;
    for (const auto& tet : mesh.tetrahedra) activeBodies.insert(tet.bodyId);
    std::unordered_set<int> excludedFaces;
    const auto& excluded = project.excludedPecObjects;
    for (const auto& [id, body] : mesh.bodies) {
        if (body.volumeElementCount == 0 && !activeBodies.count(id)
            && std::find(excluded.begin(), excluded.end(), body.name) != excluded.end()) {
            excludedFaces.insert(body.faceIds.begin(), body.faceIds.end());
        }
    }

    // Validate every orphan before mutating the mesh. A single facet can
    // contain both real interfaces and caps between two excluded bodies.
    for (const auto& tri : mesh.surfaceTriangles) {
        if (!missing.count(triangleKey(tri.vertexIds))) continue;
        const auto& facet = mesh.facets.at(tri.facetId);
        const auto hasFace = [&](const auto& ids) {
            return ids.count(facet.faceId) || std::any_of(facet.additionalFaceIds.begin(),
                facet.additionalFaceIds.end(), [&](int face) { return ids.count(face); });
        };
        if (!tri.touchedBackground || !hasFace(excludedFaces) || hasFace(protectedFaces)) {
            throw std::runtime_error("Surface triangle " + std::to_string(tri.id) + ", facet "
                + std::to_string(tri.facetId) + ", face " + std::to_string(facet.faceId)
                + " has no adjacent volume cell and is assigned or lacks excluded-body evidence");
        }
    }
    auto& triangles = mesh.surfaceTriangles;
    const auto before = triangles.size();
    triangles.erase(std::remove_if(triangles.begin(), triangles.end(), [&](const auto& tri) {
        return missing.count(triangleKey(tri.vertexIds)) != 0;
    }), triangles.end());
    for (auto& item : mesh.facets) item.second.surfaceTriangleIds.clear();
    for (const auto& tri : triangles) mesh.facets.at(tri.facetId).surfaceTriangleIds.push_back(tri.id);
    return before - triangles.size();
}

Mesh NGMeshParser::parse(const std::filesystem::path& path) const {
    const StageTimer timer(&RunProfile::meshImport);
    std::ifstream in(path);
    if (!in) {
        throw std::runtime_error("Cannot open mesh file: " + path.string());
    }

    Mesh mesh;
    std::string line;
    int currentBodyId = -1;
    unsigned currentBodyBoundsMask = 0;
    int currentFacetId = -1;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty()) {
            continue;
        }

        if (line.rfind("user_unit_name", 0) == 0) {
            std::istringstream ss(line);
            std::string key;
            ss >> key >> mesh.unitName;
        } else if (line.rfind("user_units_per_one_meter", 0) == 0) {
            std::istringstream ss(line);
            std::string key;
            ss >> key >> mesh.userUnitsPerMeter;
        } else if (line.rfind("body_id", 0) == 0) {
            parseBody(line, mesh);
            std::istringstream ss(line);
            std::string key;
            ss >> key >> currentBodyId;
            currentBodyBoundsMask = 0;
        } else if (line.rfind("face_ids", 0) == 0 && currentBodyId >= 0) {
            parseBodyFaceIds(line, currentBodyId, mesh);
        } else if (line.rfind("bbox_", 0) == 0 && currentBodyId >= 0) {
            currentBodyBoundsMask |= parseBodyBound(line, currentBodyId, mesh);
            if (currentBodyBoundsMask == 0x3FU) {
                mesh.bodies[currentBodyId].hasBounds = true;
            }
        } else if (line.rfind("pid", 0) == 0) {
            currentBodyId = -1;
            parsePoint(line, mesh);
        } else if (line.rfind("facet_id", 0) == 0) {
            currentFacetId = parseFacet(line, mesh);
        } else if (line.rfind("seid", 0) == 0) {
            parseSurfaceTriangle(line, currentFacetId, mesh);
        } else if (line.rfind("veid", 0) == 0) {
            parseTetrahedron(line, mesh);
        }
    }
    std::sort(mesh.pointIds.begin(), mesh.pointIds.end());
    removeBackgroundMesh(mesh);
    for (const auto& tet : mesh.tetrahedra) checkedTetrahedron(mesh, tet);
    for (const auto& tri : mesh.surfaceTriangles) {
        checkedElementPoints(mesh, tri.vertexIds, "triangle", tri.id);
    }
    return mesh;
}

void NGMeshParser::parseBody(const std::string& line, Mesh& mesh) {
    std::istringstream ss(line);
    BodyInfo body;
    std::string token;
    ss >> token >> body.id;
    while (ss >> token) {
        if (token == "body_name") {
            ss >> body.name;
        } else if (token == "nvelems_on_body") {
            ss >> body.volumeElementCount;
        } else if (token == "face_ids") {
            int faceId = 0;
            while (ss >> faceId) {
                body.faceIds.push_back(faceId);
            }
        }
    }
    if (body.id >= 0) {
        const int id = body.id;
        if (!mesh.bodies.emplace(id, std::move(body)).second) {
            throw std::runtime_error("Duplicate NGMesh body ID " + std::to_string(id));
        }
    }
}

void NGMeshParser::parseBodyFaceIds(const std::string& line, int bodyId, Mesh& mesh) {
    const auto bodyIt = mesh.bodies.find(bodyId);
    if (bodyIt == mesh.bodies.end()) {
        return;
    }

    std::istringstream ss(line);
    std::string key;
    ss >> key;
    int faceId = -1;
    while (ss >> faceId) {
        bodyIt->second.faceIds.push_back(faceId);
    }
}

unsigned NGMeshParser::parseBodyBound(const std::string& line, int bodyId, Mesh& mesh) {
    const auto bodyIt = mesh.bodies.find(bodyId);
    if (bodyIt == mesh.bodies.end()) {
        return 0;
    }

    std::istringstream ss(line);
    std::string key;
    double value = 0.0;
    ss >> key >> value;
    if (key == "bbox_xmin") {
        bodyIt->second.boundsMin.x = value;
        return 1U << 0U;
    }
    if (key == "bbox_ymin") {
        bodyIt->second.boundsMin.y = value;
        return 1U << 1U;
    }
    if (key == "bbox_zmin") {
        bodyIt->second.boundsMin.z = value;
        return 1U << 2U;
    }
    if (key == "bbox_xmax") {
        bodyIt->second.boundsMax.x = value;
        return 1U << 3U;
    }
    if (key == "bbox_ymax") {
        bodyIt->second.boundsMax.y = value;
        return 1U << 4U;
    }
    if (key == "bbox_zmax") {
        bodyIt->second.boundsMax.z = value;
        return 1U << 5U;
    }
    return 0;
}

void NGMeshParser::parsePoint(const std::string& line, Mesh& mesh) {
    std::istringstream ss(line);
    std::string token;
    int id = -1;
    Vec3 p;
    if (!(ss >> token >> id) || id <= 0) {
        throw std::runtime_error("Invalid NGMesh point ID in " + line);
    }
    if (!(ss >> token) || token != "coords" || !(ss >> p.x >> p.y >> p.z)
        || !std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z)) {
        throw std::runtime_error("Invalid NGMesh coordinates for point ID " + std::to_string(id));
    }
    if (!mesh.pointsById.emplace(id, p).second) {
        throw std::runtime_error("Duplicate NGMesh point ID " + std::to_string(id));
    }
    mesh.pointIds.push_back(id);
}

int NGMeshParser::parseFacet(const std::string& line, Mesh& mesh) {
    std::istringstream ss(line);
    std::string token;
    FacetInfo facet;
    ss >> token >> facet.id;
    while (ss >> token) {
        if (token == "face_ids") {
            ss >> facet.faceId;
            int alias;
            while (ss >> alias) facet.additionalFaceIds.push_back(alias);
            break;
        }
    }
    if (facet.id >= 0) {
        mesh.facets[facet.id] = facet;
    }
    return facet.id;
}

void NGMeshParser::parseSurfaceTriangle(const std::string& line, int currentFacetId, Mesh& mesh) {
    std::istringstream ss(line);
    std::string token;
    SurfaceTriangle tri;
    tri.facetId = currentFacetId;
    ss >> token >> tri.id;
    while (ss >> token) {
        if (token == "facet_id") {
            ss >> tri.facetId;
        } else if (token == "vert_ids") {
            ss >> tri.vertexIds[0] >> tri.vertexIds[1] >> tri.vertexIds[2];
            break;
        }
    }
    mesh.surfaceTriangles.push_back(tri);
    mesh.facets[tri.facetId].surfaceTriangleIds.push_back(tri.id);
}

void NGMeshParser::parseTetrahedron(const std::string& line, Mesh& mesh) {
    std::istringstream ss(line);
    std::string token;
    Tetrahedron tet;
    ss >> token >> tet.id;
    while (ss >> token) {
        if (token == "body_id") {
            ss >> tet.bodyId;
        } else if (token == "vert_ids") {
            ss >> tet.vertexIds[0] >> tet.vertexIds[1] >> tet.vertexIds[2] >> tet.vertexIds[3];
            break;
        }
    }
    mesh.tetrahedra.push_back(tet);
}

}  // namespace fem
