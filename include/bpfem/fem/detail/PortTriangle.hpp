#pragma once

#include "bpfem/core/Math.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace fem::port_basis {

inline constexpr std::array<std::array<int, 2>, 3> localEdges{{{0, 1}, {1, 2}, {2, 0}}};

// Keep surface order and winding. The two mode builders decide independently
// how to validate the face and assign oriented trace degrees of freedom.
inline std::vector<SurfaceTriangle> trianglesOnFace(const Mesh& mesh, int faceId) {
    std::vector<SurfaceTriangle> triangles;
    for (const auto& tri : mesh.surfaceTriangles) {
        const auto fit = mesh.facets.find(tri.facetId);
        if (fit == mesh.facets.end() || fit->second.faceId != faceId) {
            continue;
        }
        triangles.push_back(tri);
    }
    return triangles;
}

inline std::array<Vec3, 3> trianglePoints(const Mesh& mesh, const SurfaceTriangle& tri) {
    std::array<Vec3, 3> p{};
    for (std::size_t i = 0; i < p.size(); ++i) p[i] = mesh.pointsById.at(tri.vertexIds[i]);
    return p;
}

struct TriangleQuadraturePoint {
    std::array<double, 3> lambda;
    double weight = 0.0;  // normalized so that sum_i weight_i = 1
};

// Exact through total degree five. The first-order H(curl) trace mass
// includes quartics, so a three-point (degree two) rule can lose rank.
// Multiply the normalized weights by the physical area exactly once.
constexpr std::array<TriangleQuadraturePoint, 7> triangleQuadraturePoints() {
    constexpr double a1 = 0.0597158717897698;
    constexpr double b1 = 0.4701420641051151;
    constexpr double a2 = 0.7974269853530873;
    constexpr double b2 = 0.1012865073234563;
    constexpr double w0 = 0.225;
    constexpr double w1 = 0.13239415278850618;
    constexpr double w2 = 0.12593918054482716;
    return {{{{{1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}}, w0},
             {{{a1, b1, b1}}, w1},
             {{{b1, a1, b1}}, w1},
             {{{b1, b1, a1}}, w1},
             {{{a2, b2, b2}}, w2},
             {{{b2, a2, b2}}, w2},
             {{{b2, b2, a2}}, w2}}};
}

inline std::array<Vec3, 3> surfaceGradients(const std::array<Vec3, 3>& p, double& area, Vec3& normal) {
    const Vec3 e01 = p[1] - p[0];
    const Vec3 e02 = p[2] - p[0];
    normal = cross(e01, e02);
    const double normalLength = norm(normal);
    const double edgeLength = norm(e01);
    if (!(normalLength > 1.0e-30) || !(edgeLength > 1.0e-30)
        || !std::isfinite(normalLength) || !std::isfinite(edgeLength)) {
        area = 0.;
        return {};
    }
    normal = normal / normalLength;
    const Vec3 u = e01 / edgeLength;
    const Vec3 v = cross(normal, u);
    const std::array<double, 3> x{0.0, edgeLength, dot(e02, u)};
    const std::array<double, 3> y{0.0, 0.0, dot(e02, v)};
    const double twoArea = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]);
    if (std::abs(twoArea) <= 1.0e-30) {
        area = 0.0;
        return {};
    }
    std::array<Vec3, 3> grad{};
    const std::array<double, 3> gx{(y[1] - y[2]) / twoArea, (y[2] - y[0]) / twoArea, (y[0] - y[1]) / twoArea};
    const std::array<double, 3> gy{(x[2] - x[1]) / twoArea, (x[0] - x[2]) / twoArea, (x[1] - x[0]) / twoArea};
    for (std::size_t i = 0; i < 3; ++i) {
        grad[i] = gx[i] * u + gy[i] * v;
    }
    area = std::abs(twoArea) * 0.5;
    return grad;
}

inline Vec3 edgeBasisValue(int a, int b, const std::array<double, 3>& lambda, const std::array<Vec3, 3>& grad) {
    return lambda[static_cast<std::size_t>(a)] * grad[static_cast<std::size_t>(b)]
         - lambda[static_cast<std::size_t>(b)] * grad[static_cast<std::size_t>(a)];
}

// Only the local geometric data survive from assembly to field recovery.
struct TriangleGeometry {
    double area = 0.;
    Vec3 normal{};
    std::array<Vec3, 3> grad{};

    explicit TriangleGeometry(const std::array<Vec3, 3>& points) {
        grad = surfaceGradients(points, area, normal);
    }

    bool valid() const { return area > 1.0e-30 && std::isfinite(area); }
};

}  // namespace fem::port_basis
