#include "VtuGrid.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/core/MeshValidation.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"
#include "bpfem/fem/TetraBasis.hpp"

#include <cmath>
#include <stdexcept>
#include <string>

namespace fem::vtu {
namespace {

bool finite(std::complex<double> z) {
    return std::isfinite(z.real()) && std::isfinite(z.imag());
}

std::complex<double> magneticScale(const Mesh& mesh, const ProjectDefinition& project,
                                   const Tetrahedron& tet, double omega) {
    const auto muR = complexRelativePermeability(resolveBodyMaterial(mesh, project, tet.bodyId));
    // e^{+j omega t}: -j omega mu H = curl(E). Apply each cell's own
    // complex permeability before averaging any values at shared points.
    const auto denominator = omega * muR * mu0;
    if (finite(denominator) && denominator != 0.) {
        const auto scale = std::complex<double>{0., 1.} / denominator;
        if (finite(scale)) return scale;
    }
    throw std::runtime_error("writeVTU: invalid magnetic scale in tetrahedron " + std::to_string(tet.id));
}

void average(Grid& grid, const std::vector<std::size_t>& incidence) {
    // H(curl) enforces the tangential trace of E. Normal E and H may jump.
    // These arithmetic means are for visualization, not one-sided traces.
    for (std::size_t i = 0; i < grid.points.size(); ++i) {
        const auto count = incidence[i];
        const double inverse = count > 1 ? 1. / static_cast<double>(count) : 1.;
        const auto& p = grid.points[i];
        if (!std::isfinite(p.x) || !std::isfinite(p.y) || !std::isfinite(p.z))
            throw std::runtime_error("writeVTU: non-finite coordinates at output point " + std::to_string(i));
        for (std::size_t j = 0; j < 3; ++j) {
            auto& e = grid.electric[i][j];
            auto& h = grid.magnetic[i][j];
            if (!finite(e) || !finite(h))
                throw std::runtime_error("writeVTU: non-finite E or H at output point " + std::to_string(i));
            if (count > 1) {
                e *= inverse;
                h *= inverse;
            }
        }
    }
}

}  // namespace

void reconstruct(Grid& grid, const Mesh& mesh, const ProjectDefinition& project,
                 const EdgeTopology& topology, const std::vector<std::complex<double>>& edgeDofs,
                 double omega) {
    grid.electric.resize(grid.points.size());
    grid.magnetic.resize(grid.points.size());
    std::vector<std::size_t> incidence(grid.points.size());
    const auto& elementDofs = topology.elementDofs();
    for (std::size_t cell = 0; cell < mesh.tetrahedra.size(); ++cell) {
        const auto& tet = mesh.tetrahedra[cell];
        const auto p = checkedTetrahedron(mesh, tet).points;
        const auto grad = tetraGradients(p);
        const auto hScale = magneticScale(mesh, project, tet, omega);
        for (std::size_t n = 0; n < grid.lambda.size(); ++n) {
            const auto& lambda = grid.lambda[n];
            const auto g = grid.connectivity[cell * grid.lambda.size() + n];
            grid.points[g] = lambda[0] * p[0] + lambda[1] * p[1] + lambda[2] * p[2] + lambda[3] * p[3];

            // Keep the original local summation order. Only two complex
            // vectors are live per sample, instead of two full cell arrays.
            ComplexVec3 electric{}, curl{};
            for (const auto& ref : elementDofs[cell]) {
                const auto basis = detail::evaluateTetraBasis(ref, lambda, grad);
                const auto coeff = edgeDofs[static_cast<std::size_t>(ref.globalIndex)];
                electric[0] += coeff * basis.value.x;
                electric[1] += coeff * basis.value.y;
                electric[2] += coeff * basis.value.z;
                curl[0] += coeff * basis.curl.x;
                curl[1] += coeff * basis.curl.y;
                curl[2] += coeff * basis.curl.z;
            }
            for (std::size_t j = 0; j < 3; ++j) {
                grid.electric[g][j] += electric[j];
                grid.magnetic[g][j] += hScale * curl[j];
            }
            ++incidence[g];
        }
    }
    average(grid, incidence);
}

}  // namespace fem::vtu
