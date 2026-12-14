#include "bpfem/fem/FEMAssembler.hpp"

#include "ElementIndex.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/core/MeshValidation.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"

#include <array>
#include <utility>
#include <vector>

namespace fem {

namespace {

struct BasisValue {
    Vec3 value;
    Vec3 curl;
};

struct QuadraturePoint {
    std::array<double, 4> lambda;
    double weight = 0.0;
};

std::array<QuadraturePoint, 11> tetraQuadraturePoints() {
    constexpr double a = 0.7857142857142857;
    constexpr double b = 0.0714285714285714;
    constexpr double c = 0.3994035761667992;
    constexpr double d = 0.1005964238332008;
    return {{{{{0.25, 0.25, 0.25, 0.25}}, -0.0789333333333333},
             {{{a, b, b, b}}, 0.0457333333333333},
             {{{b, a, b, b}}, 0.0457333333333333},
             {{{b, b, a, b}}, 0.0457333333333333},
             {{{b, b, b, a}}, 0.0457333333333333},
             {{{c, c, d, d}}, 0.1493333333333333},
             {{{c, d, c, d}}, 0.1493333333333333},
             {{{c, d, d, c}}, 0.1493333333333333},
             {{{d, c, c, d}}, 0.1493333333333333},
             {{{d, c, d, c}}, 0.1493333333333333},
             {{{d, d, c, c}}, 0.1493333333333333}}};
}

BasisValue evaluateBasis(const LocalDofRef& ref, const std::array<double, 4>& lambda, const std::array<Vec3, 4>& grad) {
    const int a = ref.localNodes[0];
    const int b = ref.localNodes[1];
    const int c = ref.localNodes[2];
    if (a < 0 || b < 0) {
        return {};
    }

    const Vec3 zeroValue = lambda[static_cast<std::size_t>(a)] * grad[static_cast<std::size_t>(b)]
                         - lambda[static_cast<std::size_t>(b)] * grad[static_cast<std::size_t>(a)];
    const Vec3 zeroCurl = 2.0 * cross(grad[static_cast<std::size_t>(a)], grad[static_cast<std::size_t>(b)]);

    if (ref.kind == LocalDofKind::EdgeZero) {
        return {ref.sign * zeroValue, ref.sign * zeroCurl};
    }
    if (ref.kind == LocalDofKind::EdgeFirst) {
        const double factor = lambda[static_cast<std::size_t>(a)] - lambda[static_cast<std::size_t>(b)];
        const Vec3 factorGrad = grad[static_cast<std::size_t>(a)] - grad[static_cast<std::size_t>(b)];
        return {factor * zeroValue, cross(factorGrad, zeroValue) + factor * zeroCurl};
    }
    if (c < 0) {
        return {};
    }

    const Vec3 bcValue = lambda[static_cast<std::size_t>(b)] * grad[static_cast<std::size_t>(c)]
                       - lambda[static_cast<std::size_t>(c)] * grad[static_cast<std::size_t>(b)];
    const Vec3 bcCurl = 2.0 * cross(grad[static_cast<std::size_t>(b)], grad[static_cast<std::size_t>(c)]);
    if (ref.kind == LocalDofKind::FaceFirst0) {
        const double factor = lambda[static_cast<std::size_t>(c)];
        const Vec3 factorGrad = grad[static_cast<std::size_t>(c)];
        return {factor * zeroValue, cross(factorGrad, zeroValue) + factor * zeroCurl};
    }

    // FaceFirst1: lambda_a * N_bc, linearly independent from FaceFirst0
    // (lambda_c * N_ab). The previous form lambda_a*N_bc - lambda_b*N_ac
    // collapses to -lambda_c * N_ab = -FaceFirst0, leaving the local face
    // bubble pair rank-deficient. PortModeSolver carried the same mistake.
    const double factor = lambda[static_cast<std::size_t>(a)];
    const Vec3 factorGrad = grad[static_cast<std::size_t>(a)];
    return {factor * bcValue, cross(factorGrad, bcValue) + factor * bcCurl};
}

}  // namespace

void FEMAssembler::ensureElementCache() const {
    if (elementCacheBuilt_) {
        return;
    }
    const auto& elementDofs = topology_.elementDofs();
    const auto quadraturePoints = tetraQuadraturePoints();
    std::vector<BasisValue> basis(topology_.localDofCount());
    elementCache_.assign(mesh_.tetrahedra.size(), ElementMatrices{});

    for (std::size_t elementIndex = 0; elementIndex < mesh_.tetrahedra.size(); ++elementIndex) {
        const auto& tet = mesh_.tetrahedra[elementIndex];
        const auto [p, volume] = checkedTetrahedron(mesh_, tet);

        const auto grad = tetraGradients(p);
        const auto& refs = elementDofs[elementIndex];
        const int dof = static_cast<int>(refs.size());
        const std::size_t packedSize = static_cast<std::size_t>(dof) * static_cast<std::size_t>(dof + 1) / 2u;
        ElementMatrices entry;
        entry.valid = true;
        entry.dof = dof;
        entry.curlCurlGeo.assign(packedSize, 0.0);
        entry.massGeo.assign(packedSize, 0.0);
        const Material material = resolveBodyMaterial(mesh_, project_, tet.bodyId);
        entry.invMu = 1.0 / complexRelativePermeability(material);
        entry.epsR = {material.relativePermittivity, -material.relativePermittivity * material.dielectricLossTangent};
        entry.conductivity = material.conductivity;
        entry.hasMaterialLoss = material.conductivity != 0.0 || material.dielectricLossTangent != 0.0
            || material.magneticLossTangent != 0.0;

        // Reuse traces and curls within one quadrature point. Each matrix
        // entry still receives its contributions in the same quadrature order.
        for (const auto& qp : quadraturePoints) {
            for (std::size_t a = 0; a < refs.size(); ++a) {
                basis[a] = evaluateBasis(refs[a], qp.lambda, grad);
            }
            const double weight = qp.weight * volume;
            for (int a = 0; a < dof; ++a) {
                const auto& row = basis[static_cast<std::size_t>(a)];
                for (int b = a; b < dof; ++b) {
                    const auto& col = basis[static_cast<std::size_t>(b)];
                    const std::size_t idx = detail::upperTriIndex(a, b, dof);
                    entry.curlCurlGeo[idx] += weight * dot(row.curl, col.curl);
                    entry.massGeo[idx] += weight * dot(row.value, col.value);
                }
            }
        }
        elementCacheLossless_ = elementCacheLossless_ && !entry.hasMaterialLoss;
        elementCache_[elementIndex] = std::move(entry);
    }
    elementCacheBuilt_ = true;
}

}  // namespace fem
