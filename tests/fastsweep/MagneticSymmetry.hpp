#pragma once

#include "WaveguideFixture.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/sweep/direct/DirectSweep.hpp"

#include <array>
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fastsweep_tests::magnetic_symmetry {

// Reflect the original tetrahedra, not just the outline. Both halves
// must have exactly the same discretization at the symmetry plane.
inline fem::Mesh reflectGuide(const fem::Mesh& half) {
    fem::Mesh full;
    full.pointsById = half.pointsById;
    full.tetrahedra = half.tetrahedra;
    const auto mirror = [](int node) { return node <= 6 ? node + 12 : node; };
    for (int node = 1; node <= 6; ++node) {
        auto point = half.pointsById.at(node);
        point.z = 2. * half.pointsById.at(node + 6).z - point.z;
        full.pointsById[mirror(node)] = point;
    }
    for (auto tet : half.tetrahedra) {
        for (auto& node : tet.vertexIds) node = mirror(node);
        tet.id = static_cast<int>(full.tetrahedra.size()) + 1;
        full.tetrahedra.push_back(tet);
    }
    for (const auto& triangle : half.surfaceTriangles) {
        const int face = half.facets.at(triangle.facetId).faceId;
        if (face == 20) continue;  // The cut is internal to the full guide.
        auto nodes = triangle.vertexIds;
        for (bool reflected : {false, true}) {
            if (reflected) {
                for (auto& node : nodes) node = mirror(node);
            }
            const int id = static_cast<int>(full.surfaceTriangles.size()) + 1;
            full.facets[id] = {id, reflected && face == 10 ? 20 : face, {id}};
            full.surfaceTriangles.push_back({id, id, nodes});
        }
    }
    return full;
}

struct Response {
    std::vector<Complex> scattering;
    std::vector<Complex> cutVoltage;
};

inline Response solve(const fem::Mesh& mesh, const fem::ProjectDefinition& project, int order, bool modal) {
    const fem::EdgeTopology topology(mesh, order);
    const fem::PortModeSolver modes(mesh, topology);
    for (const auto& port : project.ports) {
        const int face = port.faceId;
        if (modal) modes.setMultiMode(face, modes.computeMultiMode(face, 1));
        // Fix the same positive y voltage on both ports, regardless of outward normal.
        const int node = face == 10 ? 2 : 14;
        modes.orientSingleMode(face, modes.integrationLineWeights(
            face, mesh.pointsById.at(node), mesh.pointsById.at(node + 3)));
    }
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const fem::ResultExtractor extractor(project, modes);
    DenseReferenceSolver solver;
    std::ostringstream console;
    fem::Logger log(console);
    fem::sweep::SweepContext ctx{project, assembler, modes, extractor, solver, log, {}};
    ctx.fullSMatrix = true;
    ctx.modalTfe = modal;
    ctx.linearTolerance = 1.e-10;
    Response result;
    ctx.wantsMatrixField = [](std::size_t, double) { return true; };
    ctx.onMatrixFieldSolved = [&](std::size_t incident, double, const auto& field) {
        require(result.cutVoltage.size() == incident, "Missing or reordered symmetry-test column");
        // Integral of E along 8 -> 11. Higher-order edge functions integrate to zero.
        result.cutVoltage.push_back(field.at(topology.edgeZeroDofForNodes(8, 11)));
    };
    const auto sample = fem::sweep::DirectSweep{}.run({9.5e9}, ctx);
    result.scattering = sample.matrixPoints.at(0).values;
    const auto n = project.ports.size();
    require(result.scattering.size() == n*n && result.cutVoltage.size() == n,
            "Incomplete S matrix or field at symmetry plane");
    return result;
}

// A wall touching the port at a vertex must not be diagnosed as a shared
// edge. Extend it across one more triangle to exercise the unsupported case.
inline void checkPortJunction(fem::Mesh mesh, fem::ProjectDefinition project, int order) {
    const auto assign = [&](std::array<int, 3> nodes) {
        for (auto& triangle : mesh.surfaceTriangles) {
            if (triangle.vertexIds != nodes) continue;
            mesh.facets.at(triangle.facetId).faceId = 40;
            std::swap(triangle.vertexIds[0], triangle.vertexIds[2]);
            return;
        }
        throw std::logic_error("Missing side triangle on symmetry fixture");
    };
    project.perfectHBoundaries.front().faceIds.push_back(40);
    assign({1, 7, 8});  // Only vertex 1 is on the port.
    {
        const fem::EdgeTopology topology(mesh, order);
        const fem::PortModeSolver modes(mesh, topology);
        const auto mask = fem::FEMAssembler(mesh, project, topology, modes).buildMassAndPorts().constrainedDofs;
        const auto checkEdge = [&](int a, int b, bool pec) {
            const auto [zero, first] = topology.edgeDofsForNodes(a, b);
            require(zero >= 0 && (mask.count(zero) != 0) == pec, "Incorrect PMC junction edge constraint");
            if (order) {
                require(first >= 0 && (mask.count(first) != 0) == pec, "Incorrect first-order PMC edge constraint");
            }
        };
        checkEdge(7, 8, false);  // Both adjacent surface triangles are PMC.
        checkEdge(1, 8, true);   // PMC meets the PEC side wall.
        checkEdge(1, 2, true);   // PEC meets the wave-port perimeter.
    }
    const auto corner = solve(mesh, project, order, false);
    requireNear(std::abs(corner.scattering[0]), 1., 1.e-10, "PMC vertex contact changed one-port power");
    assign({1, 2, 8});  // Edge 1 -> 2, with reversed triangle winding.
    try {
        (void)solve(mesh, project, order, false);
    } catch (const std::runtime_error& error) {
        const std::string message(error.what());
        if (message.find("edge") != std::string::npos && message.find("port") != std::string::npos) return;
        throw;
    }
    throw std::runtime_error("Reversed triangle concealed a shared PMC and wave-port edge");
}

inline void check() {
    const auto half = makeTfeGuide();
    const auto full = reflectGuide(half);
    fem::ProjectDefinition electric;
    electric.ports = {{1, 10, 1, true, 1., 0.}};
    auto magnetic = electric;
    magnetic.perfectHBoundaries = {{"symmetry", "42", {20}}};
    auto both = electric;
    both.ports.push_back({2, 20, 1});
    for (int order : {0, 1}) {
        checkPortJunction(half, magnetic, order);
        for (bool modal : {false, true}) {
            const auto ref = solve(full, both, order, modal);
            const auto pmc = solve(half, magnetic, order, modal);
            const auto pec = solve(half, electric, order, modal);
            // Equal and opposite incident waves give even and odd tangential E.
            // The complete guide has no wall at the cut and supplies both columns.
            const auto& s = ref.scattering;
            require(std::abs(s[2]) > .1, "Symmetry fixture cannot distinguish the two walls");
            requireNear(pmc.scattering[0], s[0] + s[2], 1.e-10, "Perfect H broke even reflection");
            requireNear(pec.scattering[0], s[0] - s[2], 1.e-10, "Default PEC broke odd reflection");
            requireNear(pmc.scattering[0], s[3] + s[1], 1.e-10, "Even reflection differs at the far port");
            requireNear(pec.scattering[0], s[3] - s[1], 1.e-10, "Odd reflection differs at the far port");
            requireNear(std::abs(pmc.scattering[0]), 1., 1.e-10, "Lossless Perfect H absorbed power");
            requireNear(std::abs(pec.scattering[0]), 1., 1.e-10, "Lossless PEC absorbed power");
            const auto& v = ref.cutVoltage;
            require(std::abs(v[0]) > 1.e-3, "Symmetry fixture has no tangential field at the cut");
            requireNear(pmc.cutVoltage[0], v[0] + v[1], 1.e-10, "Perfect H lost tangential E");
            requireNear(v[0] - v[1], 0., 1.e-10, "Odd excitation has nonzero voltage at the cut");
            requireNear(pec.cutVoltage[0], 0., 1.e-12, "PEC failed to eliminate tangential E");
        }
    }
}

}  // namespace fastsweep_tests::magnetic_symmetry
