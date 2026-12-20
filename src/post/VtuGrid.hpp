#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/fem/EdgeTopology.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <vector>

namespace fem::vtu {

using ComplexVec3 = std::array<std::complex<double>, 3>;

// Connectivity and lambda use identical cell-local VTK order. Global point
// slots are contiguous even when the input vertex IDs have large gaps.
struct Grid {
    std::vector<std::array<double, 4>> lambda;
    std::vector<std::size_t> connectivity;
    std::vector<Vec3> points;
    std::vector<ComplexVec3> electric;
    std::vector<ComplexVec3> magnetic;
};

void reconstruct(Grid& grid, const Mesh& mesh, const ProjectDefinition& project,
                 const EdgeTopology& topology, const std::vector<std::complex<double>>& edgeDofs,
                 double omega);

}  // namespace fem::vtu
