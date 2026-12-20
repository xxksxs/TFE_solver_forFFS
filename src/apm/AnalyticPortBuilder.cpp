#include "bpfem/apm/AnalyticPortBuilder.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/fem/detail/PortTriangle.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fem::apm {

namespace {

struct PortDofRef {
    int globalIndex = -1;
    LocalDofKind kind = LocalDofKind::EdgeZero;
    std::array<int, 3> localNodes{{-1, -1, -1}};
};

Vec3 evaluatePortBasis(const PortDofRef& ref,
                      const std::array<double, 3>& lambda,
                      const std::array<Vec3, 3>& grad) {
    const int a = ref.localNodes[0];
    const int b = ref.localNodes[1];
    const int c = ref.localNodes[2];
    if (a < 0 || b < 0) {
        return {};
    }
    const Vec3 zeroValue = port_basis::edgeBasisValue(a, b, lambda, grad);
    if (ref.kind == LocalDofKind::EdgeZero) {
        return zeroValue;
    }
    if (ref.kind == LocalDofKind::EdgeFirst) {
        const double factor = lambda[static_cast<std::size_t>(a)] - lambda[static_cast<std::size_t>(b)];
        return factor * zeroValue;
    }
    if (c < 0) {
        return {};
    }
    if (ref.kind == LocalDofKind::FaceFirst0) {
        return lambda[static_cast<std::size_t>(c)] * zeroValue;
    }
    const Vec3 bcValue = port_basis::edgeBasisValue(b, c, lambda, grad);
    return lambda[static_cast<std::size_t>(a)] * bcValue;
}

std::uint64_t edgeKey(int aNode, int bNode) {
    const int lo = std::min(aNode, bNode);
    const int hi = std::max(aNode, bNode);
    return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(lo)) << 32U) | static_cast<std::uint32_t>(hi);
}

std::pair<double, double> toUV(const RectPortGeometry& g, const Vec3& p) {
    const Vec3 d = p - g.origin;
    return {dot(d, g.axisU), dot(d, g.axisV)};
}

// TE10 analytic mode in port-local UV coordinates with a >= b:
//   e_t(u, v) = sqrt(2 / (a*b)) * sin(pi * u / a) * v_hat
Vec3 analyticTE10(const RectPortGeometry& g, double u, double v) {
    (void)v;
    const double amp = std::sqrt(2.0 / (g.a * g.b)) * std::sin(pi * u / g.a);
    return amp * g.axisV;
}

}  // namespace

AnalyticPortBuilder::AnalyticPortBuilder(const Mesh& mesh, const EdgeTopology& topology)
    : mesh_(mesh), topology_(topology) {}

RectPortGeometry AnalyticPortBuilder::detectRectangular(int faceId) const {
    // Only boundary edges define a rectangle's axes. A covariance fit to
    // all vertices rotates TE10 and changes its cutoff on nonuniform meshes.
    std::map<std::pair<int, int>, int> uses;
    std::map<int, Vec3> vertices;
    Vec3 normalSum{};
    double area = 0.;
    for (const auto& tri : mesh_.surfaceTriangles) {
        const auto facet = mesh_.facets.find(tri.facetId);
        if (facet == mesh_.facets.end() || facet->second.faceId != faceId) continue;
        std::array<Vec3, 3> p{};
        for (std::size_t i = 0; i < 3; ++i) {
            const int node = tri.vertexIds[i];
            const auto point = mesh_.pointsById.find(node);
            if (point == mesh_.pointsById.end()) return {};
            p[i] = point->second;
            vertices.emplace(node, p[i]);
            if (++uses[std::minmax(node, tri.vertexIds[(i + 1) % 3])] > 2) return {};
        }
        const Vec3 n = cross(p[1] - p[0], p[2] - p[0]);
        const double triangleArea = 0.5 * norm(n);
        if (!(triangleArea > 1.e-30) || !std::isfinite(triangleArea)) return {};
        // NGMesh does not require consistent surface winding.
        normalSum = dot(normalSum, n) < 0. ? normalSum - n : normalSum + n;
        area += triangleArea;
    }
    const double normalLength = norm(normalSum);
    if (vertices.size() < 4 || !(normalLength > 0.) || !std::isfinite(normalLength)) return {};
    RectPortGeometry geo;
    geo.normal = normalSum / normalLength;

    // The longest exposed segment is less sensitive to coordinate roundoff.
    Vec3 axis{};
    double longest = 0.;
    for (const auto& [edge, count] : uses) {
        if (count != 1) continue;
        const Vec3 d = vertices.at(edge.second) - vertices.at(edge.first);
        const Vec3 tangent = d - dot(d, geo.normal) * geo.normal;
        const double length = norm(tangent);
        if (length > longest) {
            axis = tangent;
            longest = length;
        }
    }
    if (!(longest > 0.)) return {};
    const Vec3 u = axis / longest;
    const Vec3 v = cross(geo.normal, u);
    const Vec3 anchor = vertices.begin()->second;
    double uMin = 0., uMax = 0., vMin = 0., vMax = 0., warp = 0.;
    for (const auto& entry : vertices) {
        const auto d = entry.second - anchor;
        uMin = std::min(uMin, dot(d, u));
        uMax = std::max(uMax, dot(d, u));
        vMin = std::min(vMin, dot(d, v));
        vMax = std::max(vMax, dot(d, v));
        warp = std::max(warp, std::abs(dot(d, geo.normal)));
    }
    const double width = uMax - uMin;
    const double height = vMax - vMin;
    // Length tolerance for a planar CAD rectangle, including subtraction
    // of translated world coordinates. Convert to area via its perimeter.
    const double tol = 1.e-10 * std::max(width, height)
        + 64. * std::numeric_limits<double>::epsilon() * norm(anchor);
    if (!(std::min(width, height) > tol) || warp > tol ||
        std::abs(area - width * height) > 2. * (width + height) * tol) return {};

    // Every boundary segment must lie on ONE side, including split edges.
    // This also rejects holes and cuts whose area alone is inconclusive.
    for (const auto& [edge, count] : uses) {
        if (count != 1) continue;
        const Vec3 p = vertices.at(edge.first) - anchor;
        const Vec3 q = vertices.at(edge.second) - anchor;
        const auto onSide = [&](const Vec3& direction, double bound) {
            return std::abs(dot(p, direction) - bound) <= tol &&
                   std::abs(dot(q, direction) - bound) <= tol;
        };
        if (!onSide(u, uMin) && !onSide(u, uMax) &&
            !onSide(v, vMin) && !onSide(v, vMax)) return {};
    }

    geo.a = std::max(width, height);
    geo.b = std::min(width, height);
    geo.axisU = width >= height ? u : v;
    // Retain the original in-plane reference direction for the broad wall.
    // An explicit integration line, when supplied, sets final mode polarity.
    const Vec3 ref = std::abs(geo.normal.x) < 0.9 ? Vec3{1., 0., 0.} : Vec3{0., 1., 0.};
    const double alignment = dot(geo.axisU, ref);
    const double eps = 64. * std::numeric_limits<double>::epsilon();
    if (alignment < -eps || (std::abs(alignment) <= eps && dot(geo.axisU, cross(geo.normal, ref)) < 0.)) {
        geo.axisU = -1. * geo.axisU;
    }
    geo.axisV = cross(geo.normal, geo.axisU);
    const Vec3 center = anchor + (0.5 * (uMin + uMax)) * u + (0.5 * (vMin + vMax)) * v;
    geo.origin = center - (0.5 * geo.a) * geo.axisU - (0.5 * geo.b) * geo.axisV;
    geo.valid = true;
    return geo;
}

PortMode AnalyticPortBuilder::build(int faceId) const {
    PortMode mode;
    mode.faceId = faceId;

    const RectPortGeometry geo = detectRectangular(faceId);
    if (!geo.valid) {
        throw std::runtime_error("AnalyticPortBuilder: failed to detect rectangular geometry on face " + std::to_string(faceId));
    }
    mode.cutoffWavenumberSquared = (pi / geo.a) * (pi / geo.a);

    const auto triangles = port_basis::trianglesOnFace(mesh_, faceId);

    std::unordered_map<std::uint64_t, int> portEdgeUseCounts;
    for (const auto& tri : triangles) {
        for (const auto& [a, b] : port_basis::localEdges) {
            ++portEdgeUseCounts[edgeKey(tri.vertexIds[a], tri.vertexIds[b])];
        }
    }

    std::map<int, int> portIndexByGlobal;
    std::vector<int> globalByPortIndex;
    auto portIndexOf = [&](int globalIndex) {
        const auto it = portIndexByGlobal.find(globalIndex);
        if (it != portIndexByGlobal.end()) {
            return it->second;
        }
        const int idx = static_cast<int>(globalByPortIndex.size());
        portIndexByGlobal[globalIndex] = idx;
        globalByPortIndex.push_back(globalIndex);
        return idx;
    };
    struct LocalRef {
        PortDofRef ref;
        int portIndex = -1;
    };
    std::vector<std::vector<LocalRef>> triangleLocalRefs;
    triangleLocalRefs.reserve(triangles.size());

    for (const auto& tri : triangles) {
        std::vector<LocalRef> refs;
        for (const auto& localPair : port_basis::localEdges) {
            const int aLocal = localPair[0];
            const int bLocal = localPair[1];
            const int aNode = tri.vertexIds[static_cast<std::size_t>(aLocal)];
            const int bNode = tri.vertexIds[static_cast<std::size_t>(bLocal)];
            if (portEdgeUseCounts[edgeKey(aNode, bNode)] == 1) {
                continue;
            }
            const auto [zeroDof, firstDof] = topology_.edgeDofsForNodes(aNode, bNode);
            const int orientedA = aNode < bNode ? aLocal : bLocal;
            const int orientedB = aNode < bNode ? bLocal : aLocal;
            if (zeroDof >= 0) {
                refs.push_back({{zeroDof, LocalDofKind::EdgeZero, {{orientedA, orientedB, -1}}}, portIndexOf(zeroDof)});
            }
            if (topology_.basisOrder() >= 1 && firstDof >= 0) {
                refs.push_back({{firstDof, LocalDofKind::EdgeFirst, {{orientedA, orientedB, -1}}}, portIndexOf(firstDof)});
            }
        }
        if (topology_.basisOrder() >= 1) {
            std::array<std::pair<int, int>, 3> sortedNodes{{{tri.vertexIds[0], 0}, {tri.vertexIds[1], 1}, {tri.vertexIds[2], 2}}};
            std::sort(sortedNodes.begin(), sortedNodes.end(), [](const auto& lhs, const auto& rhs) { return lhs.first < rhs.first; });
            const std::array<int, 3> sortedLocal{{sortedNodes[0].second, sortedNodes[1].second, sortedNodes[2].second}};
            const auto faceDofs = topology_.faceFirstDofsForNodes(tri.vertexIds[0], tri.vertexIds[1], tri.vertexIds[2]);
            for (int i = 0; i < 2; ++i) {
                const int dof = faceDofs[static_cast<std::size_t>(i)];
                if (dof >= 0) {
                    refs.push_back({{dof, i == 0 ? LocalDofKind::FaceFirst0 : LocalDofKind::FaceFirst1, sortedLocal}, portIndexOf(dof)});
                }
            }
        }
        triangleLocalRefs.push_back(std::move(refs));
    }

    const int n = static_cast<int>(globalByPortIndex.size());
    if (n == 0) {
        return mode;
    }

    std::vector<std::vector<double>> M(static_cast<std::size_t>(n), std::vector<double>(static_cast<std::size_t>(n), 0.0));
    std::vector<double> b(static_cast<std::size_t>(n), 0.0);

    constexpr auto quadrature = port_basis::triangleQuadraturePoints();
    std::vector<port_basis::TriangleGeometry> triCache;
    triCache.reserve(triangles.size());
    for (std::size_t tIndex = 0; tIndex < triangles.size(); ++tIndex) {
        const auto p = port_basis::trianglePoints(mesh_, triangles[tIndex]);
        const auto& cache = triCache.emplace_back(p);
        if (!cache.valid()) {
            throw std::runtime_error("Degenerate surface triangle on analytic port face "
                + std::to_string(faceId));
        }
        const auto& refs = triangleLocalRefs[tIndex];

        for (const auto& qp : quadrature) {
            const double w = cache.area * qp.weight;
            const Vec3 xyz = qp.lambda[0] * p[0] + qp.lambda[1] * p[1] + qp.lambda[2] * p[2];
            const auto [u, v] = toUV(geo, xyz);
            const Vec3 et = analyticTE10(geo, u, v);
            std::vector<Vec3> N(refs.size());
            for (std::size_t i = 0; i < refs.size(); ++i) {
                N[i] = evaluatePortBasis(refs[i].ref, qp.lambda, cache.grad);
            }
            for (std::size_t i = 0; i < refs.size(); ++i) {
                b[static_cast<std::size_t>(refs[i].portIndex)] += w * dot(et, N[i]);
                for (std::size_t j = 0; j < refs.size(); ++j) {
                    M[static_cast<std::size_t>(refs[i].portIndex)][static_cast<std::size_t>(refs[j].portIndex)] += w * dot(N[i], N[j]);
                }
            }
        }
    }

    {
        std::vector<std::vector<double>> L(static_cast<std::size_t>(n), std::vector<double>(static_cast<std::size_t>(n), 0.0));
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j <= i; ++j) {
                double sum = M[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)];
                for (int k = 0; k < j; ++k) {
                    sum -= L[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] * L[static_cast<std::size_t>(j)][static_cast<std::size_t>(k)];
                }
                if (i == j) {
                    if (sum < 1.0e-30) {
                        throw std::runtime_error("AnalyticPortBuilder: port-face mass matrix not SPD on face " + std::to_string(faceId));
                    }
                    L[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)] = std::sqrt(sum);
                } else {
                    L[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] = sum / L[static_cast<std::size_t>(j)][static_cast<std::size_t>(j)];
                }
            }
        }
        std::vector<double> y(static_cast<std::size_t>(n), 0.0);
        for (int i = 0; i < n; ++i) {
            double sum = b[static_cast<std::size_t>(i)];
            for (int k = 0; k < i; ++k) {
                sum -= L[static_cast<std::size_t>(i)][static_cast<std::size_t>(k)] * y[static_cast<std::size_t>(k)];
            }
            y[static_cast<std::size_t>(i)] = sum / L[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)];
        }
        std::vector<double> dofs(static_cast<std::size_t>(n), 0.0);
        for (int i = n - 1; i >= 0; --i) {
            double sum = y[static_cast<std::size_t>(i)];
            for (int k = i + 1; k < n; ++k) {
                sum -= L[static_cast<std::size_t>(k)][static_cast<std::size_t>(i)] * dofs[static_cast<std::size_t>(k)];
            }
            dofs[static_cast<std::size_t>(i)] = sum / L[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)];
        }

        double l2sq = 0.0;
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                l2sq += dofs[static_cast<std::size_t>(i)] * M[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] * dofs[static_cast<std::size_t>(j)];
            }
        }
        const double alpha = std::sqrt(std::max(l2sq, 1.0e-300));
        for (auto& d : dofs) {
            d /= alpha;
        }
        for (auto& bi : b) {
            bi /= alpha;
        }

        for (int i = 0; i < n; ++i) {
            const double w = b[static_cast<std::size_t>(i)];
            if (std::abs(w) > 1.0e-18) {
                mode.couplingWeights.emplace_back(globalByPortIndex[static_cast<std::size_t>(i)], w);
            }
            const double d = dofs[static_cast<std::size_t>(i)];
            if (std::abs(d) > 1.0e-18) {
                mode.edgeDofs.emplace_back(globalByPortIndex[static_cast<std::size_t>(i)], d);
            }
        }

        for (std::size_t tIndex = 0; tIndex < triangles.size(); ++tIndex) {
            const auto& cache = triCache[tIndex];
            const auto& refs = triangleLocalRefs[tIndex];
            for (const auto& qp : quadrature) {
                Vec3 fieldValue{0.0, 0.0, 0.0};
                for (const auto& lr : refs) {
                    const Vec3 N = evaluatePortBasis(lr.ref, qp.lambda, cache.grad);
                    fieldValue = fieldValue + dofs[static_cast<std::size_t>(lr.portIndex)] * N;
                }
                mode.quadrature.push_back(PortQuadraturePoint{fieldValue, cache.normal, cache.area * qp.weight});
            }
        }
    }

    return mode;
}

}  // namespace fem::apm
