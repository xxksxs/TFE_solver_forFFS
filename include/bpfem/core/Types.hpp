#pragma once

#include <array>
#include <complex>
#include <cstddef>
#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

namespace fem {

struct Vec3 {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
};

struct Material {
    std::string name;
    double relativePermittivity = 1.0;
    double relativePermeability = 1.0;
    double conductivity = 0.0;
    double dielectricLossTangent = 0.0;
    double magneticLossTangent = 0.0;
};

struct PortParameters {
    std::optional<double> lumpedResistanceOhm;
    std::optional<double> targetReferenceOhm;
    double deembedDistanceMeters = 0.0;
    std::string characteristicImpedance;
    bool usesIntegrationLine = false;
    std::array<int, 2> integrationEdgeIds{{-1, -1}};
    std::array<std::string, 6> integrationCoordinates;
};

struct PortDefinition {
    int id = -1;
    int faceId = -1;
    int modes = 1;
    bool excited = false;
    double magnitudeW = 0.0;
    double phaseDeg = 0.0;
    // HFSS 允许把波端口绑定到 sheet object；解析网格后再由其几何范围解析 faceId。
    int objectId = -1;
    std::string name;
    PortParameters parameters;
};

struct SweepDefinition {
    double setupFrequencyHz = 0.0;
    double startHz = 0.0;
    double endHz = 0.0;
    int count = 1;
};

struct PerfectHBoundary {
    std::string name;
    std::string id;
    std::vector<int> faceIds;
};

struct ProjectDefinition {
    std::map<std::string, Material> materials;
    std::map<std::string, double> variablesSI;
    SweepDefinition sweep;
    std::vector<PortDefinition> ports;
    std::string backgroundMaterial = "vacuum";
    std::map<std::string, std::string> bodyMaterials;
    std::vector<int> explicitPecFaces;
    std::vector<PerfectHBoundary> perfectHBoundaries;
    bool hasScopedBodyAssignments = false;
    // Explicit AEDT PEC objects with SolveInside=false, never inferred from a name.
    std::vector<std::string> excludedPecObjects;
};

struct BodyInfo {
    int id = -1;
    std::string name;
    int volumeElementCount = 0;
    std::vector<int> faceIds;
    Vec3 boundsMin;
    Vec3 boundsMax;
    bool hasBounds = false;
};

struct SurfaceTriangle {
    int id = -1;
    int facetId = -1;
    std::array<int, 3> vertexIds{};
    bool touchedBackground = false;
};

struct FacetInfo {
    int id = -1;
    int faceId = -1;
    std::vector<int> surfaceTriangleIds;
    std::vector<int> additionalFaceIds;
};

struct Tetrahedron {
    int id = -1;
    int bodyId = -1;
    std::array<int, 4> vertexIds{};
};

struct Mesh {
    std::string unitName;
    double userUnitsPerMeter = 1.0;
    std::map<int, BodyInfo> bodies;
    std::map<int, Vec3> pointsById;
    std::vector<int> pointIds;
    std::map<int, FacetInfo> facets;
    std::vector<SurfaceTriangle> surfaceTriangles;
    std::vector<Tetrahedron> tetrahedra;

    std::unordered_map<int, std::size_t> pointIndex() const;
};

enum class SolveStatus {
    Unchecked,
    Converged,
    IterationLimit,
    Breakdown,
    NonFinite,
    ResidualTooLarge
};

struct SolveResult {
    std::vector<std::complex<double>> field;
    int iterations = 0;
    double residual = 0.0;
    double absoluteResidual = 0.0;
    SolveStatus status = SolveStatus::Unchecked;
};

struct SParameterPoint {
    double frequencyHz = 0.0;
    std::complex<double> s11;
    std::complex<double> s21;
};

struct SParameterMatrixPoint {
    double frequencyHz = 0.0;
    // Entry (receive, incident) is values[incident * portCount + receive].
    std::vector<std::complex<double>> values;

    static SParameterMatrixPoint zeros(double frequencyHz, std::size_t ports);
    void setColumn(std::size_t incident, const std::vector<std::complex<double>>& column);
};

}  // namespace fem
