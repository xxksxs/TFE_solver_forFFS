#pragma once

#include "WaveguideFixture.hpp"
#include "bpfem/apm/AnalyticPortBuilder.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/fem/FEMAssembler.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"
#include "bpfem/fem/detail/PortTriangle.hpp"
#include "bpfem/io/PortFaceResolver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <unordered_set>

namespace fastsweep_tests {
namespace fem_port_checks {

// A set of independent invalid inputs should all be diagnosed in one run.
struct Checks {
    std::string failures;
    void expect(bool ok, const char* message) {
        if (!ok) failures += std::string("\n  ") + message;
    }
    template<class F>
    void reject(F action, const char* message) {
        try {
            action();
        } catch (const std::invalid_argument&) {
            return;
        } catch (const std::runtime_error&) {
            return;
        }
        expect(false, message);
    }
};

inline void checkPortTriangle(Checks& checks) {
    using namespace fem::port_basis;
    // Normalized integral of lambda_0^a lambda_1^b lambda_2^c over a triangle.
    constexpr double factorial[]{1., 1., 2., 6., 24., 120., 720., 5040.};
    constexpr auto rule = triangleQuadraturePoints();
    for (int a = 0; a <= 5; ++a) {
        for (int b = 0; b <= 5 - a; ++b) {
            for (int c = 0; c <= 5 - a - b; ++c) {
                const double exact = 2. * factorial[a] * factorial[b] * factorial[c] / factorial[a+b+c+2];
                double sum = 0.;
                for (const auto& q : rule) {
                    sum += q.weight * std::pow(q.lambda[0], a) * std::pow(q.lambda[1], b)
                         * std::pow(q.lambda[2], c);
                }
                checks.expect(std::abs(sum - exact) < 1.e-13 * exact,
                              "Port triangle rule missed a barycentric moment of degree at most five");
            }
        }
    }

    // A unit-area triangle in the xz plane. W_01 at (x,z)=(2,1/4)
    // is (3/8,0,1/2). Reversing winding must only reverse the normal.
    std::array<fem::Vec3, 3> points{{{1., 0., 0.}, {3., 0., 0.}, {1., 0., 1.}}};
    std::array<double, 3> lambda{0.25, 0.5, 0.25};
    const fem::Vec3 expected{0.375, 0., 0.5};
    fem::Vec3 normal{};
    double area = 0.;
    for (int end : {1, 2}) {
        const auto gradient = surfaceGradients(points, area, normal);
        const double y = end == 1 ? -1. : 1.;
        checks.expect(std::abs(area - 1.) < 1.e-14 && norm(normal - fem::Vec3{0., y, 0.}) < 1.e-14,
                      "Triangle area or oriented normal changed");
        checks.expect(norm(edgeBasisValue(0, end, lambda, gradient) - expected) < 1.e-14 &&
                      norm(edgeBasisValue(end, 0, lambda, gradient) + expected) < 1.e-14,
                      "Reversing the directed edge did not negate its basis value");
        std::swap(points[1], points[2]);
        std::swap(lambda[1], lambda[2]);
    }
    points[2] = {5., 0., 0.};
    (void)surfaceGradients(points, area, normal);
    checks.expect(area == 0., "Collinear port triangle retained positive area");
}

inline void checkInjectedModes(Checks& checks) {
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh);
    const auto n = topology.edgeCount();
    const auto input = makePortMode(10, 0);
    const fem::PortModeSolver modes(mesh, topology);
    for (int dof : {-1, static_cast<int>(n)}) {
        auto bad = makePortMode(10, dof);
        checks.reject([&] { modes.setLumpedPort(10, bad.couplingWeights, 50.); },
                      "Out-of-range lumped-port DOF accepted");
        checks.reject([&] { modes.setPrecomputed(10, bad); }, "Out-of-range precomputed DOF accepted");
        auto badField = input;
        badField.edgeDofs = {{dof, 1.}};
        checks.reject([&] { modes.setPrecomputed(10, badField); }, "Out-of-range modal field DOF accepted");
        auto badTrace = input;
        badTrace.traceDofs = {dof};
        checks.reject([&] { modes.setPrecomputed(10, badTrace); }, "Out-of-range trace DOF accepted");
        checks.reject([&] { modes.setMultiMode(10, {10, {input, bad}, 0}); },
                      "Out-of-range undriven mode DOF accepted");
        const fem::ProjectDefinition noPorts;
        const std::unordered_set<int> constrained;
        const fem::bc::AssemblyContext ctx{1.e9, mesh, noPorts, topology, modes, constrained};
        std::vector<std::unordered_set<int>> rows(n);
        fem::bc::SparsePatternBuilder pattern(n, rows, constrained);
        checks.reject([&] { fem::bc::WavePortBC({bad}, true).declareSparsity(pattern, ctx); },
                      "Out-of-range termination mode accepted during sparsity construction");
    }
    checks.reject([&] { modes.setLumpedPort(10, {{0, 0.}}, 50.); }, "Zero lumped voltage trace accepted");
    checks.reject([&] { modes.setLumpedPort(10, {{0, 1.}, {0, 2.}}, 50.); }, "Repeated port DOF accepted");
    checks.reject([&] { modes.setLumpedPort(10, {{1, std::numeric_limits<double>::infinity()}}, 50.); },
                  "Infinite port coupling accepted");
    for (int excitation : {-1, 1}) {
        checks.reject([&] { modes.setMultiMode(10, {10, {input}, excitation}); },
                      "Out-of-range excitation mode was silently changed");
    }
    checks.reject([&] { modes.setPrecomputed(20, input); }, "A mode was registered against the wrong port face");
    checks.reject([&] { modes.setMultiMode(10, {10, {input, makePortMode(20, 1)}, 0}); },
                  "Retained modes belonging to different faces were mixed");
    modes.setMultiMode(10, {10, {input, makePortMode(10, 1)}, 1});
    checks.reject([&] { modes.setMultiMode(10, {10, {input, makePortMode(10, -1)}, 0}); },
                  "Invalid replacement accepted");
    checks.expect(modes.multiMode(10) && modes.multiMode(10)->excitationModeIndex == 1 &&
                  modes.solve(10).couplingWeights.front().first == 1,
                  "Failed replacement partially overwrote valid port data");
    modes.setPrecomputed(10, input);
    checks.expect(!modes.multiMode(10) && modes.solve(10).couplingWeights == input.couplingWeights,
                  "Single-mode replacement left a stale multi-mode assembly");
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}};
    const std::unordered_set<int> constrained;
    const fem::bc::AssemblyContext ctx{1.e9, mesh, project, topology, modes, constrained, 0};
    fem::SparseMatrix matrix(n);
    std::vector<Complex> rhs(n + 1);
    checks.reject([&] { fem::bc::WavePortBC{}.apply(matrix, rhs, ctx); },
                  "Wave-port assembly accepted inconsistent matrix and RHS dimensions");
    rhs.resize(n);
    const fem::bc::AssemblyContext badIncident{1.e9, mesh, project, topology, modes, constrained, 1};
    checks.reject([&] { fem::bc::WavePortBC{}.apply(matrix, rhs, badIncident); },
                  "Wave-port assembly accepted an out-of-range incident port");
    // No upper bound is available until a standalone algebraic mode is
    // attached to a concrete matrix. It must still fail before an RHS write.
    const fem::Mesh empty;
    const fem::EdgeTopology algebraic(empty);
    const fem::PortModeSolver standalone(empty, algebraic);
    standalone.setPrecomputed(10, makePortMode(10, static_cast<int>(n)));
    const fem::bc::AssemblyContext isolated{1.e9, empty, project, algebraic, standalone, constrained, 0};
    checks.reject([&] { fem::bc::WavePortBC{}.apply(matrix, rhs, isolated); },
                  "Algebraic coupling bypassed the operator dimension check");
}

inline void checkReplacedLumpedPort(Checks& checks) {
    auto mesh = makeWavePortTestMesh();
    mesh.surfaceTriangles = {{1, 1, {1, 2, 3}}};
    mesh.facets[1] = {1, 20, {1}};
    const fem::EdgeTopology topology(mesh);
    const fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}};
    project.ports.front().parameters.lumpedResistanceOhm = 50.;
    modes.setLumpedPort(10, {{topology.edgeZeroDofForNodes(1, 4), 1.}}, 50.);
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    (void)assembler.buildUnitPortRhs(1.e9, 0);
    modes.setLumpedPort(10, {{topology.edgeZeroDofForNodes(1, 2), 1.}}, 50.);
    checks.reject([&] { (void)assembler.buildUnitPortRhs(1.e9, 0); },
                  "Changed lumped trace bypassed the PEC check");
}

inline void checkReplacedPortPattern(Checks& checks) {
    // Two disconnected tetrahedra have no volume entry coupling these DOFs.
    auto mesh = makeWavePortTestMesh();
    for (int i = 1; i <= 4; ++i) mesh.pointsById[i + 4] = mesh.pointsById.at(i) + fem::Vec3{1., 0., 0.};
    mesh.tetrahedra.push_back({2, 1, {5, 6, 7, 8}});
    const fem::EdgeTopology topology(mesh);
    const fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}};
    auto mode = makePortMode(10, topology.edgeZeroDofForNodes(1, 2));
    modes.setPrecomputed(10, mode);
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    std::vector<Complex> rhs;
    (void)assembler.assemble(1.e9, rhs);
    const int second = topology.edgeZeroDofForNodes(5, 6);
    mode.couplingWeights.emplace_back(second, 0.5);
    modes.setPrecomputed(10, mode);
    try {
        const auto matrix = assembler.assemble(1.e9, rhs);
        std::vector<Complex> unit(rhs.size());
        unit[second] = 1.;
        const auto first = mode.couplingWeights.front().first;
        checks.expect(std::abs(matrix.multiply(unit)[first] - Complex(0., fem::pi * 1.e9 / fem::c0)) < 1.e-12,
                      "Replacement mode lost its off-diagonal coupling");
    } catch (const std::exception& e) {
        checks.failures += std::string("\n  Replacement reused an incompatible sparse pattern: ") + e.what();
    }
}

// A tilted 2 x 1 rectangle. The off-centre interior vertex and split bottom
// edge deliberately make the principal axes of the vertex cloud incorrect.
inline fem::Mesh makeFan() {
    fem::Mesh mesh;
    const fem::Vec3 origin{0.12, -0.14, 0.25};
    const fem::Vec3 u{0.6, 0.8, 0.}, v{0., 0., 1.};
    const auto point = [&](double x, double y) { return origin + (x * 0.01) * u + (y * 0.01) * v; };
    mesh.pointsById = {{1, origin}, {2, point(0.3, 0.)}, {3, point(2., 0.)}, {4, point(2., 1.)},
                       {5, point(0., 1.)}, {6, point(0.45, 0.3)}, {7, point(1., 0.5) + 0.01 * cross(u, v)}};
    mesh.facets[1] = {1, 10, {1, 2, 3, 4, 5}};
    for (int i = 1; i <= 5; ++i) {
        const int next = i % 5 + 1;
        mesh.surfaceTriangles.push_back({i, 1, {i, next, 6}});
        mesh.tetrahedra.push_back({i, 1, {i, next, 6, 7}});
    }
    std::swap(mesh.surfaceTriangles.front().vertexIds[0], mesh.surfaceTriangles.front().vertexIds[1]);
    return mesh;
}

inline void checkAnalyticCrossSection(Checks& checks) {
    auto mesh = makeFan();
    for (const int order : {0, 1}) {
        const fem::EdgeTopology topology(mesh, order);
        const fem::apm::AnalyticPortBuilder builder(mesh, topology);
        const auto geo = builder.detectRectangular(10);
        checks.expect(geo.valid && std::abs(geo.a - 0.02) < 1.e-14 && std::abs(geo.b - 0.01) < 1.e-14,
                      "Interior and split-edge vertices rotated the rectangular port");
        const auto mode = builder.build(10);
        checks.expect(std::abs(mode.cutoffFrequencyHz() / (fem::c0 / 0.04) - 1.) < 1.e-12,
                      "Analytic TE10 cutoff changed with triangulation");
        double area = 0., energy = 0., polarization = 0.;
        for (const auto& q : mode.quadrature) {
            area += q.weight;
            energy += q.weight * dot(q.modeFieldValue, q.modeFieldValue);
            polarization += q.weight * dot(q.modeFieldValue, geo.axisV);
        }
        checks.expect(std::abs(area - 0.0002) < 1.e-16 && std::abs(energy - 1.) < 1.e-12 &&
                      polarization > 0., "Analytic trace lost area, mass normalization or TE10 polarity");
    }
    // Build topology before corrupting coordinates so its length lookup
    // cannot mask a missing-point failure in the analytic builder itself.
    auto missing = mesh;
    const fem::EdgeTopology original(missing);
    missing.pointsById.erase(6);
    checks.reject([&] { (void)fem::apm::AnalyticPortBuilder(missing, original).build(10); },
                  "Analytic projection replaced a missing vertex with the origin");
    const auto checkInvalidFace = [&](const fem::Mesh& input, const char* message) {
        const fem::EdgeTopology topology(input);
        checks.reject([&] { (void)fem::apm::AnalyticPortBuilder(input, topology).build(10); }, message);
    };
    auto collapsed = mesh;
    collapsed.pointsById.at(6) = collapsed.pointsById.at(1);
    checkInvalidFace(collapsed, "Analytic projection accepted a collapsed triangle");
    // The split edge is below the existing gradient guard even though its
    // triangle has area 2e-30. A zero gradient must not carry positive weight.
    auto sliver = mesh;
    sliver.pointsById = {{1, {}}, {2, {1.e-30, 0., 0.}}, {3, {10., 0., 0.}}, {4, {10., 8., 0.}},
                         {5, {0., 8., 0.}}, {6, {3., 4., 0.}}, {7, {5., 4., 2.}}};
    checkInvalidFace(sliver, "Analytic projection accepted an undefined local gradient");
    const auto rectangle = [](const fem::Mesh& input) {
        const fem::EdgeTopology topology(input);
        return fem::apm::AnalyticPortBuilder(input, topology).detectRectangular(10).valid;
    };
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1}};
    checks.expect(fem::PortFaceResolver::adjacentVolumeBodies(project, mesh).front() == std::set<int>{1},
                  "Valid wave port lost material adjacency");
    auto duplicate = mesh;
    duplicate.surfaceTriangles.push_back({6, 1, {1, 2, 6}});
    checks.reject([&] { (void)fem::PortFaceResolver::adjacentVolumeBodies(project, duplicate); },
                  "Same port accepted a second copy of a triangle");
    const fem::EdgeTopology duplicateTopology(duplicate);
    const fem::PortModeSolver modes(duplicate, duplicateTopology);
    checks.reject([&] { (void)modes.computeMultiMode(10, 1); },
                  "Numerical port integrated a duplicate triangle without preflight");
    checks.expect(!rectangle(duplicate), "Overlapping triangles accepted as a rectangular port");
    auto warped = mesh;
    warped.pointsById.at(6).x += 0.0005;
    checks.expect(!rectangle(warped), "Nonplanar port accepted as a rectangle");
    mesh.surfaceTriangles.pop_back();
    checks.expect(!rectangle(mesh), "Notched port accepted as a rectangle");
    mesh.surfaceTriangles.resize(1);
    checks.expect(!rectangle(mesh), "Single triangle accepted as a rectangle");
}

inline void checkPortWallOverlap(Checks& checks) {
    auto guide = makeTfeGuide();
    // Port 10 contains (1,2,5). A second tag on just that triangle would
    // ground part of the drive while leaving other nonzero traces intact.
    guide.facets[100] = {100, 30, {100}};
    guide.surfaceTriangles.push_back({100, 100, {5, 2, 1}});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}, {2, 20, 1}};
    for (const int order : {0, 1}) {
        if (order == 1) std::reverse(guide.surfaceTriangles.begin(), guide.surfaceTriangles.end());
        const fem::EdgeTopology topology(guide, order);
        const fem::PortModeSolver modes(guide, topology);
        fem::FEMAssembler assembler(guide, project, topology, modes);
        assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
        try {
            (void)assembler.buildMassAndPorts();
            checks.expect(false, "Default exterior PEC silently covered part of a wave port");
        } catch (const std::runtime_error& error) {
            const std::string diagnostic = error.what();
            if (diagnostic.find("PEC") == std::string::npos || diagnostic.find("port") == std::string::npos) throw;
        }
    }

    // A two-sided interface can carry an internal lumped sheet. Its other
    // face label does not imply an exterior wall.
    auto sheet = makeWavePortTestMesh();
    sheet.pointsById[5] = {0., 0., -0.01};
    sheet.tetrahedra.push_back({2, 2, {2, 1, 3, 5}});
    sheet.facets[1] = {1, 10, {1}};
    sheet.facets[2] = {2, 30, {2}};
    sheet.surfaceTriangles = {{1, 1, {1, 2, 3}}, {2, 2, {3, 2, 1}}};
    project.ports.resize(1);
    project.ports.front().parameters.lumpedResistanceOhm = 50.;
    const fem::EdgeTopology topology(sheet);
    const fem::PortModeSolver modes(sheet, topology);
    const int dof = topology.edgeZeroDofForNodes(1, 2);
    modes.setLumpedPort(10, {{dof, 1.}}, 50.);
    const fem::FEMAssembler assembler(sheet, project, topology, modes);
    checks.expect(std::abs(assembler.buildUnitPortRhs(1.e9, 0).at(dof)) > 0.,
                  "A two-sided interface grounded the internal lumped drive");
}

inline void checkPermeability(Checks& checks) {
    const auto mesh = makeWavePortTestMesh();
    const fem::EdgeTopology topology(mesh);
    fem::ProjectDefinition project;
    project.backgroundMaterial = "sample";
    auto& material = project.materials["sample"];
    material.name = "sample";
    for (double mu : {0., -1., std::numeric_limits<double>::infinity(),
                      std::numeric_limits<double>::quiet_NaN()}) {
        material.relativePermeability = mu;
        checks.reject([&] { fem::verifyBodyMaterialAssignments(mesh, project); },
                      "Invalid relative permeability passed material preflight");
        checks.reject([&] { const fem::ElementData invalid(mesh, project, topology); },
                      "Invalid relative permeability reached volume integration");
    }
    material.relativePermeability = 1.e-32;
    const fem::ElementData small(mesh, project, topology);
    checks.expect(std::abs(small[0].material.invMu * 1.e-32 - 1.) < 1.e-14,
                  "Finite representable permeability was silently clamped");
    material.relativePermeability = std::numeric_limits<double>::denorm_min();
    checks.reject([&] { fem::verifyBodyMaterialAssignments(mesh, project); },
                  "Material preflight accepted an overflowing inverse permeability");
    checks.reject([&] { const fem::ElementData invalid(mesh, project, topology); },
                  "Volume integration accepted an overflowing inverse permeability");
}

}  // namespace fem_port_checks

inline void checkFemPortInputs() {
    using namespace fem_port_checks;
    Checks checks;
    checkPortTriangle(checks);
    checkInjectedModes(checks);
    checkReplacedLumpedPort(checks);
    checkReplacedPortPattern(checks);
    checkAnalyticCrossSection(checks);
    checkPortWallOverlap(checks);
    checkPermeability(checks);
    if (!checks.failures.empty()) throw std::runtime_error("FEM input checks:" + checks.failures);
}

}  // namespace fastsweep_tests
