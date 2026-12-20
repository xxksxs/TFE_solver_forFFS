#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/fem/EdgeTopology.hpp"

#include <complex>
#include <filesystem>
#include <vector>

namespace fem {

class OutputWriter {
public:
    // VTK Lagrange tetrahedron output order. Solver basis order is independent
    // of visualization order; pick the latter to faithfully render the chosen
    // hierarchical basis:
    //   order=1 -> 4 nodes per tet (legacy linear VTK_TETRA-equivalent)
    //   order=2 -> 10 nodes (corners + edge midpoints), captures EdgeFirst bubbles
    //   order=3 -> 20 nodes (edge thirds and face centers), ParaView build only
    static constexpr int kMinFieldOutputOrder = 1;
    static constexpr int kMaxFieldOutputOrder = 3;

    static void writeSParameters(const std::filesystem::path& path, const std::vector<SParameterPoint>& data);
    static void writeSMatrix(const std::filesystem::path& path,
                             const std::vector<SParameterMatrixPoint>& data, std::size_t channelCount);

    // Writes a VTU containing only the electric field (E_real, E_imag) and the
    // reconstructed magnetic field (H_real, H_imag). Magnitudes / dB / PEC
    // tangential diagnostics are no longer emitted; ParaView's Calculator filter
    // can derive any scalar from these four vector arrays. The frequency is
    // required to map curl(E) -> H via H = j curl(E) / (omega * mu_r * mu_0).
    // Samples shared by multiple cells are averaged for visualization. Supply
    // one coefficient per topology DOF, including the first-order face DOFs.
    static void writeVTU(const std::filesystem::path& path,
                         const Mesh& mesh,
                         const ProjectDefinition& project,
                         const EdgeTopology& topology,
                         const std::vector<std::complex<double>>& edgeDofs,
                         double frequencyHz,
                         int fieldOutputOrder = 1);
};

}  // namespace fem
