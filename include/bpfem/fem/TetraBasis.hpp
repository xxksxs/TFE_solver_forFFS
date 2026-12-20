#pragma once

#include "bpfem/core/Math.hpp"
#include "bpfem/fem/EdgeTopology.hpp"

#include <array>
#include <cstddef>

namespace fem::detail {

struct TetraBasisValue {
    Vec3 value;
    Vec3 curl;
};

// The volume integrals and sampled E/H use the same hierarchical functions.
// EdgeTopology has oriented localNodes by global vertex ID.
inline TetraBasisValue evaluateTetraBasis(const LocalDofRef& ref,
                                          const std::array<double, 4>& lambda,
                                          const std::array<Vec3, 4>& grad) {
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

}  // namespace fem::detail
