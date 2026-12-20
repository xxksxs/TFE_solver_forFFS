#pragma once

#include "WaveguideFixture.hpp"
#include "FemPortChecks.hpp"
#include "../../src/fem/PortEigenAlgebra.hpp"
#include "bpfem/core/Math.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>

namespace fastsweep_tests {
namespace port_eigen_reference {

// Rectangle of dimensions 2h by h, with one unconstrained diagonal 2->3.
// Reverse the second triangle's winding to exercise canonical node ordering.
inline fem::Mesh rectangle(double h, fem::Vec3 origin, bool rotated) {
    const fem::Vec3 u = rotated ? fem::Vec3{0.6, 0.8, 0.} : fem::Vec3{1., 0., 0.};
    const fem::Vec3 v = rotated ? fem::Vec3{0., 0., 1.} : fem::Vec3{0., 1., 0.};
    fem::Mesh mesh;
    mesh.pointsById = {{1, origin}, {2, origin + (2.*h)*u}, {3, origin + h*v},
                       {4, origin + (2.*h)*u + h*v}, {5, origin + h*cross(u,v)}};
    mesh.tetrahedra = {{1, 1, {1, 2, 3, 5}}, {2, 1, {2, 3, 4, 5}}};
    mesh.surfaceTriangles = {{1, 1, {1, 2, 3}}, {2, 1, {2, 3, 4}}};
    mesh.facets[1] = {1, 10, {1, 2}};
    return mesh;
}

inline void checkTransformedRectangle(double h, fem::Vec3 origin, bool rotated, int order) {
    const auto mesh = rectangle(h, origin, rotated);
    const fem::EdgeTopology topology(mesh, order);
    const fem::PortModeSolver modes(mesh, topology);
    const auto diagonal = topology.edgeDofsForNodes(2, 3);
    require(diagonal.first >= 0 && (diagonal.second >= 0) == (order == 1) &&
            topology.edgeDofsForNodes(3, 2) == diagonal &&
            topology.edgeDofsForNodes(1, 4) == std::pair<int,int>{-1, -1},
            "Canonical edge lookup changed for reversed or absent edges");
    const auto& begin = mesh.pointsById.at(2);
    const auto mid = begin + 0.5 * (mesh.pointsById.at(3) - begin);
    for (const int sign : {-1, 1}) {
        const auto line = sign == 1 ? modes.integrationLineWeights(10, begin, mid)
                                    : modes.integrationLineWeights(10, mid, begin);
        const std::map<int, double> weights(line.begin(), line.end());
        require(std::abs(weights.at(diagonal.first) - sign*0.5) < 1.e-11,
                "Oriented half-edge integral of W23");
        if (order) require(std::abs(weights.at(diagonal.second) - sign*0.25) < 1.e-11,
                           "Oriented half-edge integral of (lambda2-lambda3) W23");
    }
    const auto result = modes.computeMultiMode(10, 7);
    // For the six first-order traces, one gradient has zero curl.
    require(result.modes.size() == (order ? 5u : 1u), "Wrong rank of the rectangular port curl operator");
    const auto left = topology.faceFirstDofsForNodes(1, 2, 3);
    const auto right = topology.faceFirstDofsForNodes(2, 3, 4);
    const int indices[]{diagonal.first, diagonal.second, left[0], left[1], right[0], right[1]};
    // Independent polynomial integrals on (2x,y), (2-2x,1-y), x+y <= 1:
    // int x^i y^j = 2 i! j!/(i+j+2)! including the mapping Jacobian.
    // Trace order: two diagonal functions followed by each face's two bubbles.
    constexpr int k[6][6] = {{32,0,0,0,0,0}, {0,12,-3,0,0,3}, {0,-3,2,-1,0,0},
                              {0,0,-1,2,0,0}, {0,0,0,0,2,-1}, {0,3,0,0,-1,2}};
    constexpr int m[6][6] = {{300,0,12,30,30,12}, {0,80,7,6,-6,-7}, {12,7,14,1,0,0},
                              {30,6,1,10,0,0}, {30,-6,0,0,10,1}, {12,-7,0,0,1,14}};
    const int n = order ? 6 : 1;
    std::vector<std::array<double,6>> previous;
    double last = 0.;
    for (const auto& mode : result.modes) {
        const double eigen = h*h*mode.cutoffWavenumberSquared;
        require(std::isfinite(eigen) && eigen > 0. && eigen >= last, "Unsorted or invalid port eigenvalues");
        last = eigen;
        if (!order) require(std::abs(eigen - 24./5.) < 1.e-11, "Incorrect diagonal-only FE cutoff");
        std::map<int, double> values(mode.edgeDofs.begin(), mode.edgeDofs.end());
        std::map<int, double> coupling(mode.couplingWeights.begin(), mode.couplingWeights.end());
        std::array<double,6> u{}, mu{};
        for (int i = 0; i < n; ++i) u[i] = values[indices[i]];
        double error = 0., scale = 0., energy = 0.;
        for (int i = 0; i < n; ++i) {
            double ku = 0.;
            for (int j = 0; j < n; ++j) {
                ku += k[i][j]*u[j]/16.;
                mu[i] += m[i][j]*u[j]/720.;
            }
            require(std::abs(mu[i]-coupling[indices[i]]) < 1.e-11, "Numerical trace differs from M u");
            energy += u[i]*mu[i];
            error = std::max(error, std::abs(ku-eigen*mu[i]));
            scale = std::max(scale, std::abs(ku)+std::abs(eigen*mu[i]));
        }
        require(std::abs(energy-1.) < 1.e-10, "Numerical trace is not mass normalized");
        require(error < 1.e-9*scale, "Independent generalized port eigenpair residual too large");
        for (const auto& other : previous) {
            double overlap = 0.;
            for (int i = 0; i < n; ++i) overlap += other[i]*mu[i];
            require(std::abs(overlap) < 1.e-10, "Numerical TE modes are not mass orthogonal");
        }
        previous.push_back(u);
    }
}

}  // namespace port_eigen_reference

inline void checkPortEigenReference() {
    using namespace port_eigen_reference;
    using namespace fem::port_eigen;
    fem_port_checks::Checks checks;
    // Check the budget arithmetic without allocating a 6554 by 6554 matrix.
    checks.expect(jacobiRotationLimit(6554) == 2147745800LL, "Jacobi limit truncated to a signed 32-bit integer");
    checks.reject([] { (void)jacobiRotationLimit(std::numeric_limits<std::size_t>::max()); },
                  "Jacobi limit arithmetic wrapped");
    const Matrix coupled{{2.,1.},{1.,2.}};
    checks.reject([&] { (void)jacobiEigen(coupled, 0); }, "Jacobi accepted unconverged diagonal entries");
    const double nan = std::numeric_limits<double>::quiet_NaN();
    checks.reject([&] { (void)jacobiEigen({{1.,nan},{nan,2.}}, 1); },
                  "Jacobi treated a non-finite off-diagonal as zero");
    checks.reject([&] { (void)jacobiEigen({{nan}}, 1); }, "Jacobi accepted an invalid eigenvalue");
    const auto solved = jacobiEigen(coupled, 1);
    checks.expect(std::abs(solved.first.at(0)-1.) < 1.e-14 && std::abs(solved.first.at(1)-3.) < 1.e-14,
                  "Jacobi discarded a converged final rotation");
    checks.reject([] { (void)cholesky({{1.,1.},{1.,1.}}); }, "Singular mass acquired a fictitious pivot");
    checks.reject([] { (void)cholesky({{1.,2.},{2.,1.}}); }, "Indefinite mass acquired a fictitious pivot");
    checks.reject([&] { (void)cholesky({{nan}}); }, "Non-finite mass acquired a fictitious pivot");
    checks.expect(std::abs(cholesky({{1.e-32}}).at(0).at(0) / 1.e-16 - 1.) < 1.e-14,
                  "A small positive mass pivot was silently shifted");
    for (int order : {0,1}) {
        checkTransformedRectangle(1./64., {1.e6, -2.e6, 4.e6}, false, order);
        for (double h : {1.e-5, 0.01, 1.}) checkTransformedRectangle(h, {}, true, order);
        auto mesh = rectangle(1., {}, false);
        mesh.pointsById[3] = {1., 0., 0.};  // one singular triangle, one valid triangle
        const fem::EdgeTopology topology(mesh, order);
        const fem::PortModeSolver modes(mesh, topology);
        checks.reject([&] { (void)modes.computeMultiMode(10, 1); },
                      order ? "First-order port accepted a degenerate triangle"
                            : "Lowest-order port accepted a degenerate triangle");
    }
    if (!checks.failures.empty()) throw std::runtime_error("Port spectrum checks:" + checks.failures);
}

}  // namespace fastsweep_tests
