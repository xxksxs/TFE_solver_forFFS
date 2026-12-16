#pragma once

#include "Checks.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fem/EdgeTopology.hpp"
#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <map>
#include <utility>
#include <vector>

namespace fastsweep_tests {

inline fem::PortMode makePortMode(int faceId, int dof) {
    fem::PortMode mode;
    mode.faceId = faceId;
    mode.cutoffWavenumberSquared = 0.0;
    mode.couplingWeights.push_back({dof, 1.0});
    fem::PortQuadraturePoint qp;
    qp.modeFieldValue = {1.0, 0.0, 0.0};
    qp.normal = {0.0, 0.0, 1.0};
    qp.weight = 1.0;
    mode.quadrature.push_back(qp);
    return mode;
}

class DenseReferenceSolver final : public fem::linalg::ISparseSolver {
public:
    fem::SolveResult solve(const fem::SparseMatrix& matrix, const std::vector<Complex>& rhs,
                           const fem::linalg::SolverConfig&) override {
        ++solveCount;
        const auto size = matrix.size();
        std::vector<Complex> dense(size * size);
        for (std::size_t col = 0; col < size; ++col) {
            std::vector<Complex> unitVector(size);
            unitVector[col] = 1.0;
            const auto column = matrix.multiply(unitVector);
            for (std::size_t row = 0; row < size; ++row) {
                dense[row * size + col] = column[row];
            }
        }
        auto field = rhs;
        require(fem::fastsweep::denseSolve(dense, field, static_cast<int>(size)),
                "Dense reference full system is singular");
        return {std::move(field), 1};
    }

    const char* name() const override { return "dense-reference"; }

    std::size_t solveCount = 0;
};

inline fem::Mesh makeWavePortTestMesh() {
    fem::Mesh mesh;
    mesh.pointsById = {{1, {}}, {2, {0.01, 0, 0}}, {3, {0, 0.01, 0}}, {4, {0, 0, 0.01}}};
    mesh.tetrahedra.push_back({1, 1, {1, 2, 3, 4}});
    return mesh;
}

// Two bricks split into six tetrahedra each. Every port has three free
// edge traces. Retaining one mode leaves two other trace directions.
inline fem::Mesh makeTfeGuide() {
    fem::Mesh mesh;
    const double x[] = {0., 0.009, 0.023};
    for (int i = 0; i < 12; ++i) {
        mesh.pointsById[i + 1] = {x[i % 3], 0.010 * ((i / 3) % 2), 0.008 * (i / 6)};
    }
    std::map<std::array<int, 3>, int> faces;
    for (int left : {1, 2}) {
        std::array<int, 3> strides{1, 3, 6};
        do {
            const std::array<int, 4> nodes{left, left + strides[0],
                                           left + strides[0] + strides[1], left + 10};
            mesh.tetrahedra.push_back({static_cast<int>(mesh.tetrahedra.size()) + 1, 1, nodes});
            for (const auto& f : fem::EdgeTopology::localFaces) {
                ++faces[{nodes[f[0]], nodes[f[1]], nodes[f[2]]}];
            }
        } while (std::next_permutation(strides.begin(), strides.end()));
    }
    for (const auto& [nodes, uses] : faces) {
        if (uses != 1) continue;
        const int face = nodes.back() <= 6 ? 10 : nodes.front() > 6 ? 20 : 30;
        const int id = static_cast<int>(mesh.surfaceTriangles.size()) + 1;
        mesh.facets[id] = {id, face, {id}};
        mesh.surfaceTriangles.push_back({id, id, nodes});
    }
    return mesh;
}

}  // namespace fastsweep_tests
