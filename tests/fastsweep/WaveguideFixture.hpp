#pragma once

#include "Checks.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fem/EdgeTopology.hpp"
#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#include <cstddef>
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

}  // namespace fastsweep_tests
