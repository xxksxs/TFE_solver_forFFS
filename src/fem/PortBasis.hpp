#pragma once

#include "bpfem/fem/EdgeTopology.hpp"
#include "bpfem/fem/detail/PortTriangle.hpp"

#include <array>

namespace fem::port_basis {

struct PortDofRef {
    int portIndex = -1;
    int globalIndex = -1;
    LocalDofKind kind = LocalDofKind::EdgeZero;
    std::array<int, 3> localNodes{{-1, -1, -1}};
    double sign = 1.0;
};

struct BasisValue {
    Vec3 value;
    double curl = 0.0;
};

inline BasisValue evaluateBasis(const PortDofRef& ref, const std::array<double, 3>& lambda, const std::array<Vec3, 3>& grad, const Vec3& normal) {
    const int a = ref.localNodes[0];
    const int b = ref.localNodes[1];
    const int c = ref.localNodes[2];
    if (a < 0 || b < 0) {
        return {};
    }
    const Vec3 zeroValue = edgeBasisValue(a, b, lambda, grad);
    const double zeroCurl = 2.0 * dot(normal, cross(grad[static_cast<std::size_t>(a)], grad[static_cast<std::size_t>(b)]));
    if (ref.kind == LocalDofKind::EdgeZero) {
        return {ref.sign * zeroValue, ref.sign * zeroCurl};
    }
    if (ref.kind == LocalDofKind::EdgeFirst) {
        const double factor = lambda[static_cast<std::size_t>(a)] - lambda[static_cast<std::size_t>(b)];
        const Vec3 factorGrad = grad[static_cast<std::size_t>(a)] - grad[static_cast<std::size_t>(b)];
        return {factor * zeroValue, dot(normal, cross(factorGrad, zeroValue)) + factor * zeroCurl};
    }
    if (c < 0) {
        return {};
    }
    const Vec3 bcValue = edgeBasisValue(b, c, lambda, grad);
    const double bcCurl = 2.0 * dot(normal, cross(grad[static_cast<std::size_t>(b)], grad[static_cast<std::size_t>(c)]));
    if (ref.kind == LocalDofKind::FaceFirst0) {
        const double factor = lambda[static_cast<std::size_t>(c)];
        const Vec3 factorGrad = grad[static_cast<std::size_t>(c)];
        return {factor * zeroValue, dot(normal, cross(factorGrad, zeroValue)) + factor * zeroCurl};
    }
    // FaceFirst1: lambda_a * N_bc. Linearly independent from FaceFirst0
    // (lambda_c * N_ab); the previous form lambda_a*N_bc - lambda_b*N_ac
    // collapses algebraically to -lambda_c * N_ab = -FaceFirst0, which made
    // the port-face mass matrix rank-deficient and broke LAPACKE_dsygv on
    // basis-order 1 runs.
    const double factor = lambda[static_cast<std::size_t>(a)];
    const Vec3 factorGrad = grad[static_cast<std::size_t>(a)];
    return {factor * bcValue, dot(normal, cross(factorGrad, bcValue)) + factor * bcCurl};
}

}  // namespace fem::port_basis
