#include "bpfem/post/OutputWriter.hpp"

#include "VtuGrid.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/core/MeshValidation.hpp"

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <locale>
#include <stdexcept>
#include <unordered_map>

namespace fem {
namespace {

// VTK_TETRA, VTK_QUADRATIC_TETRA and VTK_LAGRANGE_TETRAHEDRON share
// corner and edge order. The last four samples of a cubic are face centers.
constexpr std::array<std::array<int, 2>, 6> vtkEdges{{
    {0, 1}, {1, 2}, {2, 0}, {0, 3}, {1, 3}, {2, 3}
}};
constexpr std::array<TriangleKey, 4> vtkFaces{{
    {0, 1, 3}, {1, 2, 3}, {2, 0, 3}, {0, 2, 1}
}};

double validateFieldAndGetOmega(const EdgeTopology& topology,
                                const std::vector<std::complex<double>>& edgeDofs,
                                double frequencyHz) {
    const double omega = 2.0 * pi * frequencyHz;
    if (!(omega > 0.) || !std::isfinite(omega))
        throw std::invalid_argument("writeVTU: frequency must give a finite positive angular frequency");
    if (edgeDofs.size() != topology.edgeCount())
        throw std::invalid_argument("writeVTU: expected " + std::to_string(topology.edgeCount())
            + " field DOFs, got " + std::to_string(edgeDofs.size()));
    for (std::size_t i = 0; i < edgeDofs.size(); ++i) {
        if (!std::isfinite(edgeDofs[i].real()) || !std::isfinite(edgeDofs[i].imag()))
            throw std::invalid_argument("writeVTU: non-finite field coefficient at DOF " + std::to_string(i));
    }
    return omega;
}

std::vector<std::array<double, 4>> sampleCoordinates(int order) {
    std::vector<std::array<double, 4>> lambda(4);
    for (std::size_t i = 0; i < 4; ++i) lambda[i][i] = 1.;
    for (const auto& edge : vtkEdges) {
        for (int k = 1; k < order; ++k) {
            auto& point = lambda.emplace_back();
            point[edge[1]] = static_cast<double>(k) / order;
            point[edge[0]] = 1. - point[edge[1]];
        }
    }
    if (order == 3) {
        for (const auto& face : vtkFaces) {
            auto& point = lambda.emplace_back();
            for (const auto i : face) point[i] = 1. / 3.;
        }
    }
    return lambda;
}

std::unordered_map<int, std::size_t> indexVertices(const Mesh& mesh, std::vector<Vec3>& points) {
    auto slots = mesh.pointIndex();
    if (mesh.pointIds.empty()) {
        // In-memory meshes need not carry the importer's point-order cache.
        slots.reserve(mesh.pointsById.size());
        for (const auto& point : mesh.pointsById) slots.emplace(point.first, slots.size());
    } else if (slots.size() != mesh.pointIds.size() || slots.size() != mesh.pointsById.size()) {
        throw std::invalid_argument("writeVTU: incomplete or duplicate vertex index");
    }
    points.resize(slots.size());
    for (const auto& [id, p] : mesh.pointsById) {
        const auto slot = slots.find(id);
        if (id <= 0 || slot == slots.end())
            throw std::invalid_argument("writeVTU: invalid point ID " + std::to_string(id));
        points[slot->second] = p; // Also preserve coordinates of any unused vertices.
    }
    return slots;
}

// Use the topology's oriented local references instead of rebuilding a
// global hash of edge endpoints. First-order face DOFs may be interleaved
// with edge DOFs, so a field index is not itself a geometric edge index.
using LocalEdges = std::array<std::array<std::size_t, 4>, 4>;

LocalEdges localEdges(const EdgeTopology& topology, const std::vector<std::size_t>& edgesByDof,
                      const Tetrahedron& tet, std::size_t cell) {
    LocalEdges slots{};
    const auto& refs = topology.elementDofs()[cell];
    if (refs.size() != topology.localDofCount())
        throw std::invalid_argument("writeVTU: inconsistent local DOF count");
    for (const auto& ref : refs) {
        if (ref.kind != LocalDofKind::EdgeZero) continue;
        const auto a = ref.localNodes[0], b = ref.localNodes[1];
        const auto dof = static_cast<std::size_t>(ref.globalIndex);
        const auto index = edgesByDof.empty() ? dof : edgesByDof.at(dof);
        const auto& edge = topology.edges().at(index);
        if (tet.vertexIds[a] != edge.v0 || tet.vertexIds[b] != edge.v1)
            throw std::invalid_argument("writeVTU: mismatched topology for tetrahedron " + std::to_string(tet.id));
        slots[a][b] = slots[b][a] = index;
    }
    return slots;
}

vtu::Grid buildGrid(const Mesh& mesh, const EdgeTopology& topology, int order) {
    vtu::Grid grid;
    grid.lambda = sampleCoordinates(order);
    const auto cells = mesh.tetrahedra.size();
    const auto vertices = mesh.pointsById.size();
    const auto edges = topology.geometricEdgeCount();
    const auto perEdge = static_cast<std::size_t>(order - 1);
    if (cells == 0 || topology.elementDofs().size() != cells)
        throw std::invalid_argument("writeVTU: empty mesh or inconsistent element count");
    // Bounds on vector element counts also keep the XML Int64 offsets and
    // IDs representable on both 32- and 64-bit platforms. Check before multiplying.
    const auto limit = grid.electric.max_size();
    if (cells > grid.connectivity.max_size() / grid.lambda.size() || vertices > limit
        || (perEdge && edges > (limit - vertices) / perEdge))
        throw std::length_error("writeVTU: grid exceeds the point or connectivity limit");
    const auto faceBase = vertices + edges * perEdge;
    if (order == 3 && cells > (limit - faceBase) / vtkFaces.size())
        throw std::length_error("writeVTU: face samples exceed the point limit");

    const auto vertexSlots = indexVertices(mesh, grid.points);
    // In the lowest-order space EdgeTopology numbers one DOF per edge
    // in insertion order. Only higher order needs an inverse numbering.
    std::vector<std::size_t> edgesByDof;
    if (topology.basisOrder() != 0) {
        edgesByDof.resize(topology.edgeCount());
        for (std::size_t i = 0; i < edges; ++i)
            edgesByDof[static_cast<std::size_t>(topology.edges()[i].zeroDof)] = i;
    }
    std::unordered_map<TriangleKey, std::size_t, TriangleKeyHash> faceSlots;
    grid.connectivity.reserve(cells * grid.lambda.size());
    for (std::size_t i = 0; i < cells; ++i) {
        const auto& tet = mesh.tetrahedra[i];
        const auto& v = tet.vertexIds;
        const auto edgeSlots = localEdges(topology, edgesByDof, tet, i);
        for (const auto id : v) {
            const auto slot = vertexSlots.find(id);
            if (slot == vertexSlots.end())
                throw std::invalid_argument("writeVTU: tetrahedron " + std::to_string(tet.id)
                    + " references missing vertex " + std::to_string(id));
            grid.connectivity.push_back(slot->second);
        }
        if (order == 1) continue;
        for (const auto& edge : vtkEdges) {
            const auto a = edge[0], b = edge[1];
            const auto base = vertices + edgeSlots[a][b] * perEdge;
            for (std::size_t k = 0; k < perEdge; ++k) {
                // Slots are numbered from the lower global vertex ID.
                grid.connectivity.push_back(base + (v[a] < v[b] ? k : perEdge - 1 - k));
            }
        }
        if (order == 3) {
            for (const auto& face : vtkFaces) {
                const auto key = triangleKey({v[face[0]], v[face[1]], v[face[2]]});
                const auto slot = faceSlots.try_emplace(key, faceBase + faceSlots.size()).first;
                grid.connectivity.push_back(slot->second);
            }
        }
    }
    grid.points.resize(faceBase + faceSlots.size());
    return grid;
}

template <typename Func>
void writeVectorDataArray(std::ofstream& out, const char* name,
                          const std::vector<vtu::ComplexVec3>& field, Func func) {
    out << "        <DataArray type=\"Float64\" Name=\"" << name << "\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (const auto& v : field)
        out << "          " << func(v[0]) << ' ' << func(v[1]) << ' ' << func(v[2]) << '\n';
    out << "        </DataArray>\n";
}

void writeGrid(std::ofstream& out, const vtu::Grid& grid, int order) {
    const auto nodesPerCell = grid.lambda.size();
    const auto totalCells = grid.connectivity.size() / nodesPerCell;
    out.imbue(std::locale::classic());
    out << std::setprecision(15);
    out << "<?xml version=\"1.0\"?>\n";
    out << "<VTKFile type=\"UnstructuredGrid\" version=\"2.2\" byte_order=\"LittleEndian\">\n";
    out << "  <UnstructuredGrid>\n";
    out << "    <Piece NumberOfPoints=\"" << grid.points.size() << "\" NumberOfCells=\"" << totalCells << "\">\n";
    out << "      <PointData Vectors=\"E_real\">\n";
    writeVectorDataArray(out, "E_real", grid.electric, [](const auto& z) { return z.real(); });
    writeVectorDataArray(out, "E_imag", grid.electric, [](const auto& z) { return z.imag(); });
    writeVectorDataArray(out, "H_real", grid.magnetic, [](const auto& z) { return z.real(); });
    writeVectorDataArray(out, "H_imag", grid.magnetic, [](const auto& z) { return z.imag(); });
    out << "      </PointData>\n";
    out << "      <CellData>\n";
    out << "      </CellData>\n";
    out << "      <Points>\n";
    out << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (const auto& xyz : grid.points)
        out << "          " << xyz.x << ' ' << xyz.y << ' ' << xyz.z << '\n';
    out << "        </DataArray>\n";
    out << "      </Points>\n";
    out << "      <Cells>\n";
    out << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    for (std::size_t cell = 0; cell < totalCells; ++cell) {
        out << "         ";
        for (std::size_t n = 0; n < nodesPerCell; ++n)
            out << ' ' << grid.connectivity[cell * nodesPerCell + n];
        out << '\n';
    }
    out << "        </DataArray>\n";
    out << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    for (std::size_t i = 1; i <= totalCells; ++i)
        out << "          " << i * nodesPerCell << '\n';
    out << "        </DataArray>\n";
    out << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
#ifdef BPFEM_OUTPUT_PARAVIEW
    const unsigned int cellType = order == 1 ? 10U : 71U;
#else
    const unsigned int cellType = order == 1 ? 10U : 24U;
#endif
    for (std::size_t i = 0; i < totalCells; ++i)
        out << "          " << cellType << '\n';
    out << "        </DataArray>\n";
    if (cellType == 71U) {
        out << "        <DataArray type=\"Int32\" Name=\"HigherOrderDegrees\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (std::size_t i = 0; i < totalCells; ++i)
            out << "          " << order << ' ' << order << ' ' << order << '\n';
        out << "        </DataArray>\n";
    }
    out << "      </Cells>\n";
    out << "    </Piece>\n";
    out << "  </UnstructuredGrid>\n";
    out << "</VTKFile>\n";
}

}  // namespace

void OutputWriter::writeVTU(const std::filesystem::path& path,
                            const Mesh& mesh,
                            const ProjectDefinition& project,
                            const EdgeTopology& topology,
                            const std::vector<std::complex<double>>& edgeDofs,
                            double frequencyHz,
                            int fieldOutputOrder) {
    if (fieldOutputOrder < kMinFieldOutputOrder || fieldOutputOrder > kMaxFieldOutputOrder) {
        throw std::runtime_error("writeVTU: fieldOutputOrder must be in [1, 3]");
    }
#ifndef BPFEM_OUTPUT_PARAVIEW
    if (fieldOutputOrder > 2) {
        throw std::runtime_error(
            "writeVTU: --field-output-order 3 requires the ParaView VTK Lagrange writer. "
            "Rebuild with -DBPFEM_OUTPUT_PARAVIEW=ON or pass --field-output-order 2.");
    }
#endif
    const double omega = validateFieldAndGetOmega(topology, edgeDofs, frequencyHz);
    auto grid = buildGrid(mesh, topology, fieldOutputOrder);
    vtu::reconstruct(grid, mesh, project, topology, edgeDofs, omega);

    // Do not truncate an existing file on a bad mesh, field, or material.
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write VTU file: " + path.u8string());
    writeGrid(out, grid, fieldOutputOrder);
    out.close();
    if (!out) throw std::runtime_error("Incomplete VTU write: " + path.u8string());
}

}  // namespace fem
