#include "bpfem/core/Math.hpp"

#include <cmath>

namespace fem {

Vec3 operator+(const Vec3& a, const Vec3& b) {
    return {a.x + b.x, a.y + b.y, a.z + b.z};
}

Vec3 operator-(const Vec3& a, const Vec3& b) {
    return {a.x - b.x, a.y - b.y, a.z - b.z};
}

Vec3 operator*(double s, const Vec3& a) {
    return {s * a.x, s * a.y, s * a.z};
}

Vec3 operator/(const Vec3& a, double s) {
    return {a.x / s, a.y / s, a.z / s};
}

double dot(const Vec3& a, const Vec3& b) {
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};
}

double norm(const Vec3& a) {
    return std::sqrt(dot(a, a));
}

double component(const Vec3& a, int axis) {
    if (axis == 0) return a.x;
    if (axis == 1) return a.y;
    return a.z;
}

double tetraVolume(const Vec3& a, const Vec3& b, const Vec3& c, const Vec3& d) {
    const double ax = b.x - a.x;
    const double ay = b.y - a.y;
    const double az = b.z - a.z;
    const double bx = c.x - a.x;
    const double by = c.y - a.y;
    const double bz = c.z - a.z;
    const double cx = d.x - a.x;
    const double cy = d.y - a.y;
    const double cz = d.z - a.z;
    const double det = ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) + az * (bx * cy - by * cx);
    return std::abs(det) / 6.0;
}

std::array<Vec3, 4> tetraGradients(const std::array<Vec3, 4>& p) {
    // The columns of J are local edges. Its signed determinant preserves
    // orientation under odd vertex permutations. The last three gradients
    // are the rows of J^{-1}, and the four barycentric coordinates sum to 1.
    const Vec3 a = p[1] - p[0];
    const Vec3 b = p[2] - p[0];
    const Vec3 c = p[3] - p[0];
    const Vec3 bc = cross(b, c);
    const double sixV = dot(a, bc);
    if (std::abs(sixV) < 1.0e-30) {
        return {};
    }

    const Vec3 g1 = bc / sixV;
    const Vec3 g2 = cross(c, a) / sixV;
    const Vec3 g3 = cross(a, b) / sixV;
    return {{-1.0 * (g1 + g2 + g3), g1, g2, g3}};
}

}  // namespace fem
