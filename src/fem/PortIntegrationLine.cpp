#include "bpfem/fem/PortModeSolver.hpp"

#include "PortBasis.hpp"
#include "bpfem/core/Math.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

namespace fem {

std::vector<std::pair<int, double>> PortModeSolver::integrationLineWeights(
    int faceId, const Vec3& start, const Vec3& end) const {
    const Vec3 direction = end - start;
    const double length = norm(direction);
    const auto error = [faceId](const std::string& message) {
        return std::invalid_argument("Port face " + std::to_string(faceId) + " integration line: " + message);
    };
    if (!std::isfinite(length) || length <= 0.0) throw error("requires two distinct finite points");
    struct Span {
        double lo = 0.0;
        double hi = 1.0;
        Vec3 normal;
        std::array<double, 3> lambda{}, slope{};
        std::array<Vec3, 3> gradient;
        std::array<int, 3> nodes;
    };
    std::vector<Span> spans;
    std::vector<double> cuts{0.0, 1.0};
    constexpr double parameterTolerance = 1.0e-9;
    for (const auto& triangle : mesh_.surfaceTriangles) {
        const auto facet = mesh_.facets.find(triangle.facetId);
        if (facet == mesh_.facets.end() || facet->second.faceId != faceId) continue;
        Span span;
        span.nodes = triangle.vertexIds;
        std::array<Vec3, 3> xyz;
        for (std::size_t i = 0; i < xyz.size(); ++i) xyz[i] = mesh_.pointsById.at(span.nodes[i]);
        double area = 0.0;
        span.gradient = port_basis::surfaceGradients(xyz, area, span.normal);
        if (area <= 1.0e-30) continue;
        const double planeTolerance = 1.0e-8 * std::max(length, std::sqrt(area));
        if (std::abs(dot(span.normal, start - xyz[0])) > planeTolerance
            || std::abs(dot(span.normal, end - xyz[0])) > planeTolerance) continue;
        for (std::size_t i = 0; i < xyz.size(); ++i) {
            span.lambda[i] = (i == 0 ? 1.0 : 0.0) + dot(span.gradient[i], start - xyz[0]);
            span.slope[i] = dot(span.gradient[i], direction);
            if (span.slope[i] > parameterTolerance) {
                span.lo = std::max(span.lo, -span.lambda[i] / span.slope[i]);
            } else if (span.slope[i] < -parameterTolerance) {
                span.hi = std::min(span.hi, -span.lambda[i] / span.slope[i]);
            } else if (span.lambda[i] < -parameterTolerance) {
                span.hi = span.lo;
                break;
            }
        }
        if (span.hi - span.lo <= parameterTolerance) continue;
        cuts.push_back(span.lo);
        cuts.push_back(span.hi);
        spans.push_back(span);
    }
    std::sort(cuts.begin(), cuts.end());
    std::map<int, double> integrated;
    constexpr double gauss = 0.57735026918962576451;
    const std::array<std::array<int, 2>, 3> edges{{{0, 1}, {1, 2}, {2, 0}}};
    for (std::size_t i = 1; i < cuts.size(); ++i) {
        const double half = 0.5 * (cuts[i] - cuts[i - 1]);
        if (half <= parameterTolerance) continue;
        const double midpoint = cuts[i - 1] + half;
        const auto span = std::find_if(spans.begin(), spans.end(), [&](const Span& candidate) {
            return candidate.lo <= midpoint && midpoint <= candidate.hi;
        });
        if (span == spans.end()) throw error("is not covered by the port mesh");
        std::vector<port_basis::PortDofRef> refs;
        for (const auto& edge : edges) {
            const int a = edge[0], b = edge[1];
            const int u = span->nodes[a], v = span->nodes[b];
            const auto [zero, first] = topology_.edgeDofsForNodes(u, v);
            const std::array<int, 3> local{u < v ? a : b, u < v ? b : a, -1};
            if (zero >= 0) refs.push_back({-1, zero, LocalDofKind::EdgeZero, local, 1.0});
            if (first >= 0) refs.push_back({-1, first, LocalDofKind::EdgeFirst, local, 1.0});
        }
        const auto firstDofs = topology_.faceFirstDofsForNodes(span->nodes[0], span->nodes[1], span->nodes[2]);
        std::array<int, 3> sorted{0, 1, 2};
        std::sort(sorted.begin(), sorted.end(), [&](int a, int b) { return span->nodes[a] < span->nodes[b]; });
        if (firstDofs[0] >= 0) refs.push_back({-1, firstDofs[0], LocalDofKind::FaceFirst0, sorted, 1.0});
        if (firstDofs[1] >= 0) refs.push_back({-1, firstDofs[1], LocalDofKind::FaceFirst1, sorted, 1.0});
        for (const double t : {midpoint - gauss * half, midpoint + gauss * half}) {
            std::array<double, 3> lambda;
            for (std::size_t k = 0; k < lambda.size(); ++k) {
                lambda[k] = span->lambda[k] + t * span->slope[k];
            }
            for (const auto& ref : refs) {
                const auto basis = port_basis::evaluateBasis(ref, lambda, span->gradient, span->normal);
                integrated[ref.globalIndex] += half * dot(basis.value, direction);
            }
        }
    }
    std::vector<std::pair<int, double>> weights;
    for (const auto& term : integrated) {
        if (std::abs(term.second) > 1.0e-14) weights.push_back(term);
    }
    if (weights.empty()) throw error("has zero trace on the discretized space");
    return weights;
}

double PortModeSolver::modeVoltage(int faceId, const std::vector<std::pair<int, double>>& weights) const {
    const auto& mode = solve(faceId);
    std::map<int, double> byDof(weights.begin(), weights.end());
    double voltage = 0.0, scale = 0.0;
    for (const auto& [dof, field] : mode.edgeDofs) {
        const auto weight = byDof.find(dof);
        if (weight == byDof.end()) continue;
        const double contribution = field * weight->second;
        voltage += contribution;
        scale += std::abs(contribution);
    }
    if (!std::isfinite(voltage) || std::abs(voltage) <= 1.0e-12 * scale) {
        throw std::invalid_argument("Port face " + std::to_string(faceId)
            + " integration line has degenerate modal voltage");
    }
    return voltage;
}

void PortModeSolver::orientSingleMode(int faceId, const std::vector<std::pair<int, double>>& weights,
                                      bool allowEvanescentTfe) const {
    const auto multi = multiCache_.find(faceId);
    if (multi != multiCache_.end() && multi->second.modes.size() != 1 &&
        (!allowEvanescentTfe || multi->second.excitationModeIndex != 0)) {
        throw std::runtime_error("An integration line can only orient a single retained wave mode");
    }
    if (modeVoltage(faceId, weights) > 0.0) return;
    auto& mode = cache_.at(faceId);
    for (auto& term : mode.edgeDofs) term.second = -term.second;
    for (auto& term : mode.couplingWeights) term.second = -term.second;
    for (auto& point : mode.quadrature) point.modeFieldValue = -1.0 * point.modeFieldValue;
    if (multi != multiCache_.end()) multi->second.modes.front() = mode;
}

}  // namespace fem
