#pragma once

#include "bpfem/core/Math.hpp"

#include <array>
#include <cmath>
#include <stdexcept>
#include <string>

namespace fem {

// File imports and in-memory models must reject the same invalid volume cells.
template<std::size_t N>
std::array<Vec3, N> checkedElementPoints(const Mesh& mesh, const std::array<int, N>& vertices,
                                        const char* kind, int id) {
    std::array<Vec3, N> points{};
    const auto label = [&] { return std::string(kind) + " " + std::to_string(id); };
    for (std::size_t i = 0; i < N; ++i) {
        const int node = vertices[i];
        if (node <= 0) throw std::runtime_error(label() + " has an invalid or incomplete vertex list");
        for (std::size_t j = 0; j < i; ++j) {
            if (vertices[j] == node) {
                throw std::runtime_error(label() + " repeats vertex " + std::to_string(node));
            }
        }
        const auto point = mesh.pointsById.find(node);
        if (point == mesh.pointsById.end()) {
            throw std::runtime_error(label() + " references missing point ID " + std::to_string(node));
        }
        points[i] = point->second;
    }
    return points;
}

struct CheckedTetrahedron {
    std::array<Vec3, 4> points;
    double volume;
};

inline CheckedTetrahedron checkedTetrahedron(const Mesh& mesh, const Tetrahedron& tet) {
    const auto p = checkedElementPoints(mesh, tet.vertexIds, "tetrahedron", tet.id);
    const double volume = tetraVolume(p[0], p[1], p[2], p[3]);
    if (!std::isfinite(volume) || volume <= 1.0e-24) {
        throw std::runtime_error("tetrahedron " + std::to_string(tet.id)
            + " has non-finite or degenerate volume (must exceed 1e-24)");
    }
    return {p, volume};
}

}  // namespace fem
