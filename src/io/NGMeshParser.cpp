#include "bpfem/io/NGMeshParser.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "bpfem/core/MeshValidation.hpp"
#include "bpfem/core/Utilities.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <string_view>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

namespace fem {

namespace {

std::string lowercase(std::string value) {
    std::transform(value.begin(), value.end(), value.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return value;
}

// Formatted extraction accepts a numeric prefix (e.g. "4broken" as 4).
// NGMesh separates fields by whitespace and may append named attributes.
bool endsToken(std::istringstream& input) {
    if (input.eof()) return true;
    const auto next = input.peek();
    return next == std::char_traits<char>::eof() || std::isspace(static_cast<unsigned char>(next));
}

// Point/element records dominate NGMesh imports. Parse the original line
// directly, without an allocated stream or temporary strings for each cell.
class MeshFields {
public:
    explicit MeshFields(std::string_view line)
        : cursor_(line.data()), end_(cursor_ + line.size()) {}

    std::string_view next() {
        skipSpaces();
        const char* start = cursor_;
        while (cursor_ != end_ && !space(*cursor_)) ++cursor_;
        return {start, static_cast<std::size_t>(cursor_ - start)};
    }

    template<class Number>
    bool number(Number& value) {
        skipSpaces();
        // from_chars accepts '-' but does not consume a leading plus.
        if (cursor_ != end_ && *cursor_ == '+') {
            ++cursor_;
            if (cursor_ == end_ || *cursor_ == '-') return false;
        }
        const auto result = std::from_chars(cursor_, end_, value);
        cursor_ = result.ptr;
        return result.ec == std::errc{} && (cursor_ == end_ || space(*cursor_));
    }

private:
    static bool space(char c) { return c == ' ' || (c >= '\t' && c <= '\r'); }
    void skipSpaces() { while (cursor_ != end_ && space(*cursor_)) ++cursor_; }
    const char* cursor_;
    const char* end_;
};

template<std::size_t N>
void readElement(const std::string& line, int& id, int& owner, std::array<int, N>& vertices) {
    static_assert(N == 3 || N == 4);
    constexpr auto kind = N == 3 ? "triangle" : "tetrahedron";
    constexpr auto ownerKey = N == 3 ? "facet_id" : "body_id";
    MeshFields fields(line);
    fields.next();
    if (!fields.number(id) || id < 0)
        throw std::runtime_error(std::string("Invalid NGMesh ") + kind + " ID in " + line);
    const auto fail = [&](const char* field) {
        throw std::runtime_error(std::string("Invalid ") + field + " for " + kind + " " + std::to_string(id));
    };
    bool found = false;
    for (;;) {
        const auto key = fields.next();
        if (key.empty()) break;
        if (key == ownerKey) {
            if (!fields.number(owner) || owner < 0) fail(ownerKey);
        } else if (key == "nv") {
            int count;
            if (!fields.number(count) || count != static_cast<int>(N)) fail("vertex count");
        } else if (key == "vert_ids") {
            if (found) fail("duplicate vert_ids");
            for (auto& vertex : vertices) {
                if (!fields.number(vertex)) fail("vertices");
            }
            found = true;
        } else if (found) {
            // A trailing named attribute (e.g. "locked 0") is permitted.
            if (key.find_first_of("+-0123456789") == 0) fail("extra vertices");
            break;
        }
    }
    if (owner < 0) fail(ownerKey);
    if (!found) fail("missing vertices");
}

bool isBackgroundBody(const BodyInfo& body) {
    return lowercase(body.name) == "background";
}

void validateActiveTetrahedra(const Mesh& mesh) {
    // A second copy contributes the same volume again, even if its ID,
    // body or winding differs. Sort only temporary keys, never the mesh.
    std::vector<std::array<int, 4>> cells;
    cells.reserve(mesh.tetrahedra.size());
    for (const auto& tet : mesh.tetrahedra) {
        checkedTetrahedron(mesh, tet);
        auto& key = cells.emplace_back(tet.vertexIds);
        std::sort(key.begin(), key.end());
    }
    std::sort(cells.begin(), cells.end());
    const auto repeated = std::adjacent_find(cells.begin(), cells.end());
    if (repeated != cells.end()) {
        const auto& v = *repeated;
        throw std::runtime_error("Duplicate active NGMesh tetrahedron at nodes "
            + std::to_string(v[0]) + ", " + std::to_string(v[1]) + ", "
            + std::to_string(v[2]) + ", " + std::to_string(v[3]));
    }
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
        throw std::runtime_error("Cannot open mesh file: " + path.u8string());
    }

    Mesh mesh;
    std::string line;
    int currentBodyId = -1;
    unsigned currentBodyBoundsMask = 0;
    int currentFacetId = -1;
    while (std::getline(in, line)) {
        line = trim(std::move(line));
        if (line.empty()) {
            continue;
        }

        if (line.rfind("user_unit_name", 0) == 0) {
            std::istringstream ss(line);
            ss.exceptions(std::ios::badbit);
            std::string key;
            ss >> key >> mesh.unitName;
        } else if (line.rfind("user_units_per_one_meter", 0) == 0) {
            std::istringstream ss(line);
            std::string key;
            if (!(ss >> key >> mesh.userUnitsPerMeter) || !endsToken(ss) || !(mesh.userUnitsPerMeter > 0.)
                || !std::isfinite(mesh.userUnitsPerMeter) || !std::isfinite(1. / mesh.userUnitsPerMeter)) {
                throw std::runtime_error("Invalid NGMesh user_units_per_one_meter in " + line);
            }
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
    if (in.bad() || !in.eof()) throw std::runtime_error("I/O error while reading NGMesh: " + path.u8string());
    std::sort(mesh.pointIds.begin(), mesh.pointIds.end());
    removeBackgroundMesh(mesh);
    validateActiveTetrahedra(mesh);
    for (const auto& tri : mesh.surfaceTriangles) {
        checkedElementPoints(mesh, tri.vertexIds, "triangle", tri.id);
    }
    return mesh;
}

void NGMeshParser::parseBody(const std::string& line, Mesh& mesh) {
    std::istringstream ss(line);
    ss.exceptions(std::ios::badbit);
    BodyInfo body;
    std::string token;
    if (!(ss >> token >> body.id) || !endsToken(ss) || body.id < 0)
        throw std::runtime_error("Invalid NGMesh body ID in " + line);
    while (ss >> token) {
        if (token == "body_name") {
            if (!(ss >> body.name)) throw std::runtime_error("Missing NGMesh body_name in " + line);
        } else if (token == "nvelems_on_body") {
            if (!(ss >> body.volumeElementCount) || !endsToken(ss) || body.volumeElementCount < 0)
                throw std::runtime_error("Invalid nvelems_on_body for body " + std::to_string(body.id));
        } else if (token == "face_ids") {
            int faceId = 0;
            while (ss >> faceId) {
                body.faceIds.push_back(faceId);
            }
        }
    }
    const int id = body.id;
    if (!mesh.bodies.emplace(id, std::move(body)).second) {
        throw std::runtime_error("Duplicate NGMesh body ID " + std::to_string(id));
    }
}

void NGMeshParser::parseBodyFaceIds(const std::string& line, int bodyId, Mesh& mesh) {
    const auto bodyIt = mesh.bodies.find(bodyId);
    if (bodyIt == mesh.bodies.end()) {
        return;
    }

    std::istringstream ss(line);
    ss.exceptions(std::ios::badbit);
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
    if (!(ss >> key >> value) || !endsToken(ss) || !std::isfinite(value))
        throw std::runtime_error("Invalid NGMesh bound for body " + std::to_string(bodyId) + " in " + line);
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
    MeshFields fields(line);
    fields.next();
    int id = -1;
    Vec3 p;
    if (!fields.number(id) || id <= 0) {
        throw std::runtime_error("Invalid NGMesh point ID in " + line);
    }
    if (fields.next() != "coords" || !fields.number(p.x) || !fields.number(p.y) || !fields.number(p.z)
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
    ss.exceptions(std::ios::badbit);
    std::string token;
    FacetInfo facet;
    if (!(ss >> token >> facet.id) || !endsToken(ss) || facet.id < 0)
        throw std::runtime_error("Invalid NGMesh facet ID in " + line);
    while (ss >> token) {
        if (token == "face_ids") {
            if (!(ss >> facet.faceId) || !endsToken(ss))
                throw std::runtime_error("Invalid face_ids on facet " + std::to_string(facet.id));
            int alias;
            while (ss >> alias) facet.additionalFaceIds.push_back(alias);
            break;
        }
    }
    const int id = facet.id;
    if (!mesh.facets.emplace(id, std::move(facet)).second)
        throw std::runtime_error("Duplicate NGMesh facet ID " + std::to_string(id));
    return id;
}

void NGMeshParser::parseSurfaceTriangle(const std::string& line, int currentFacetId, Mesh& mesh) {
    SurfaceTriangle tri;
    tri.facetId = currentFacetId;
    readElement(line, tri.id, tri.facetId, tri.vertexIds);
    const auto facet = mesh.facets.find(tri.facetId);
    if (facet == mesh.facets.end())
        throw std::runtime_error("NGMesh triangle " + std::to_string(tri.id)
            + " refers to unknown facet " + std::to_string(tri.facetId));
    mesh.surfaceTriangles.push_back(tri);
    facet->second.surfaceTriangleIds.push_back(tri.id);
}

void NGMeshParser::parseTetrahedron(const std::string& line, Mesh& mesh) {
    Tetrahedron tet;
    readElement(line, tet.id, tet.bodyId, tet.vertexIds);
    mesh.tetrahedra.push_back(tet);
}

}  // namespace fem
