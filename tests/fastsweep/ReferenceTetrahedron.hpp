#pragma once

#include "Checks.hpp"
#include "bpfem/fem/ElementData.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace fastsweep_tests {

// Reference tetrahedron (0, e_x, e_y, e_z). The entries below use exact
// integrals of barycentric monomials, int lambda^a = prod(a_i!)/(3+sum a_i)!.
// They do not reuse the solver quadrature or its basis and curl evaluators.
inline void checkReferenceTetrahedron() {
    for (const double h : {1., 0.003}) {
        fem::Mesh mesh;
        mesh.pointsById = {{1, {}}, {2, {h, 0., 0.}}, {3, {0., h, 0.}}, {4, {0., 0., h}}};
        mesh.tetrahedra = {{1, 1, {1, 2, 3, 4}}};
        auto& ids = mesh.tetrahedra.front().vertexIds;
        do {
            for (const int order : {0, 1}) {
                const fem::EdgeTopology topology(mesh, order);
                const fem::ElementData data(mesh, {}, topology);
                const auto local = data[0];
                const auto& refs = topology.elementDofs().front();
                const auto position = [&](int dof) {
                    const auto it = std::find_if(refs.begin(), refs.end(), [dof](const auto& ref) {
                        return ref.globalIndex == dof;
                    });
                    require(dof >= 0 && it != refs.end(), "Missing reference tetrahedron DOF");
                    return static_cast<int>(it - refs.begin());
                };
                const auto check = [&](int a, int b, double k, double m) {
                    const int i = position(a);
                    const int j = position(b);
                    int offset = std::abs(i - j);
                    for (int row = 0; row < std::min(i, j); ++row) offset += local.dof - row;
                    // Affine scaling: curl-curl entries scale by 1/h, mass by h.
                    require(std::abs(h * local.curlCurlGeo[offset] - k) < 1.e-13,
                            "Tetrahedral curl-curl integral or orientation disagrees with exact value");
                    require(std::abs(local.massGeo[offset] / h - m) < 1.e-14,
                            "Tetrahedral mass integral or orientation disagrees with exact value");
                };
                const auto [w01, first] = topology.edgeDofsForNodes(1, 2);
                const int w02 = topology.edgeZeroDofForNodes(1, 3);
                check(w01, w01, 4./3., 1./12.);
                check(w01, w02, -2./3., 1./24.);
                if (order) {
                    // (lambda0-lambda1) W01, lambda2 W01 and lambda0 W12.
                    const auto face = topology.faceFirstDofsForNodes(1, 2, 3);
                    // (a-b)^2 ((a+b)^2 + 2 b^2) = a^4 - 4ab^3 + 3b^4.
                    check(first, first, 3./10., 1./70.);
                    check(face[0], face[0], 2./15., 1./252.);
                    check(face[1], face[1], 1./12., 1./630.);
                    check(face[0], face[1], -1./24., -1./1260.);
                }
            }
        } while (std::next_permutation(ids.begin(), ids.end()));
    }
}

}  // namespace fastsweep_tests
