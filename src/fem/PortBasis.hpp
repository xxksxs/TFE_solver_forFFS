#pragma once

#include "bpfem/core/Math.hpp"
#include "bpfem/fem/EdgeTopology.hpp"

#include <array>
#include <cmath>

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

inline std::array<Vec3, 3> surfaceGradients(const std::array<Vec3, 3>& p, double& area, Vec3& normal) {
    const Vec3 e01 = p[1] - p[0];
    const Vec3 e02 = p[2] - p[0];
    normal = cross(e01, e02);
    const double normalLength = norm(normal);
    area = 0.5 * normalLength;
    if (normalLength <= 1.0e-30 || norm(e01) <= 1.0e-30) {
        return {};
    }
    normal = normal / normalLength;
    const Vec3 u = e01 / norm(e01);
    const Vec3 v = cross(normal, u);
    const std::array<double, 3> x{0.0, norm(e01), dot(e02, u)};
    const std::array<double, 3> y{0.0, 0.0, dot(e02, v)};
    const double twoArea = (x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]);
    if (std::abs(twoArea) <= 1.0e-30) {
        area = 0.0;
        return {};
    }
    std::array<Vec3, 3> grad{};
    const std::array<double, 3> gx{(y[1] - y[2]) / twoArea, (y[2] - y[0]) / twoArea, (y[0] - y[1]) / twoArea};
    const std::array<double, 3> gy{(x[2] - x[1]) / twoArea, (x[0] - x[2]) / twoArea, (x[1] - x[0]) / twoArea};
    for (std::size_t i = 0; i < 3; ++i) {
        grad[i] = gx[i] * u + gy[i] * v;
    }
    area = std::abs(twoArea) * 0.5;
    return grad;
}

inline Vec3 edgeBasisValue(int a, int b, const std::array<double, 3>& lambda, const std::array<Vec3, 3>& grad) {
    return lambda[static_cast<std::size_t>(a)] * grad[static_cast<std::size_t>(b)]
         - lambda[static_cast<std::size_t>(b)] * grad[static_cast<std::size_t>(a)];
}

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
