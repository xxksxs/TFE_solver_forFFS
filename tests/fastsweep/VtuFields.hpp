#pragma once

#include "Checks.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fem/ElementData.hpp"
#include "bpfem/post/OutputWriter.hpp"

#include <algorithm>
#include <array>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <limits>
#include <locale>
#include <sstream>
#include <string>
#include <vector>

namespace fastsweep_tests::vtu {

// Unit tetrahedron, deliberately sparse, non-contiguous IDs and a separate
// point order. Odd permutations change the Jacobian sign, not the physical field.
constexpr int a = 19, b = 301, c = 70'003, d = 2'147'483'646;
constexpr double frequency = 1.0 / (2.0 * fem::pi * fem::mu0); // omega * mu0 = 1
#ifdef BPFEM_OUTPUT_PARAVIEW
constexpr int lastOrder = 3;
#else
constexpr int lastOrder = 2;
#endif

inline fem::Mesh unitTet() {
    fem::Mesh mesh;
    mesh.pointIds = {c, a, d, b};
    mesh.pointsById = {{a, {}}, {b, {1, 0, 0}}, {c, {0, 1, 0}}, {d, {0, 0, 1}}};
    mesh.tetrahedra = {{11, 1, {a, b, c, d}}};
    return mesh;
}

inline std::string read(const std::filesystem::path& path) {
    std::ifstream input(path);
    require(input.good(), "Missing VTU file");
    return {std::istreambuf_iterator<char>(input), {}};
}

inline std::vector<double> values(const std::string& xml, const std::string& name) {
    const auto tag = name == "points" ? xml.find("<DataArray", xml.find("<Points>"))
                                     : xml.find("Name=\"" + name + "\"");
    const auto start = xml.find('>', tag);
    const auto end = xml.find("</DataArray>", start);
    require(start < end && end != std::string::npos, "Missing VTU array");
    std::istringstream stream(xml.substr(start + 1, end - start - 1));
    stream.imbue(std::locale::classic());
    std::vector<double> data;
    for (double x; stream >> x;) data.push_back(x);
    require(stream.eof(), "Malformed VTU number");
    return data;
}

inline void checkSamples(const std::string& xml, int basisOrder, int order) {
    const auto xyz = values(xml, "points");
    const auto er = values(xml, "E_real"), ei = values(xml, "E_imag");
    const auto hr = values(xml, "H_real"), hi = values(xml, "H_imag");
    const std::size_t count = order == 1 ? 4u : order == 2 ? 10u : 20u;
    require(xyz.size() == count * 3 && er.size() == xyz.size() && ei.size() == xyz.size()
            && hr.size() == xyz.size() && hi.size() == xyz.size(), "VTU sample count changed");
    require(values(xml, "offsets") == std::vector<double>{static_cast<double>(count)},
            "VTU connectivity offset mismatch");
    const double cellType = order == 1 ? 10. : lastOrder == 2 ? 24. : 71.;
    require(values(xml, "types") == std::vector<double>{cellType}, "Wrong VTU cell type");
    if (cellType == 71.) {
        require(values(xml, "HigherOrderDegrees") == std::vector<double>(3, order), "Wrong VTU degree");
    } else {
        require(xml.find("HigherOrderDegrees") == std::string::npos, "Unexpected VTU degree array");
    }
    const auto ids = values(xml, "connectivity");
    require(ids.size() == count, "Wrong VTU connectivity length");
    for (const auto id : ids) {
        require(id >= 0 && id < static_cast<double>(count) && std::count(ids.begin(), ids.end(), id) == 1,
                "Invalid or repeated vertex in VTU cell");
    }

    // Cartesian polynomials obtained independently by differentiating
    // N_bc = (-y,x,0), (x-y)N_bc, y*N_ab and (1-x-y-z)N_bc.
    for (std::size_t k = 0; k < xyz.size(); k += 3) {
        const double x = xyz[k], y = xyz[k+1], z = xyz[k+2];
        const Complex zero{2, -3}, first = basisOrder ? Complex{-3, 1} : Complex{};
        const Complex f0 = basisOrder ? Complex{1, 2} : Complex{};
        const Complex f1 = basisOrder ? Complex{2, 1} : Complex{};
        const Complex scale = zero + first * (x-y) + f1 * (1-x-y-z);
        const Complex electric[] = {-scale*y + f0*y*(1-y-z), scale*x + f0*x*y, f0*x*y};
        const Complex curl[] = {(f0+f1)*x, (f1-2.*f0)*y,
            2.*zero + 3.*first*(x-y) + f0*(3*y+z-1) + f1*(2-3*x-3*y-2*z)};
        for (std::size_t i = 0; i < 3; ++i) {
            requireNear(Complex{er[k+i], ei[k+i]}, electric[i], 1e-13, "VTU electric phase or shape");
            // j / (2-j) = (-1+2j)/5 for mu_r=2 and tan(delta_m)=1/2.
            requireNear(Complex{hr[k+i], hi[k+i]}, Complex{-.2, .4} * curl[i], 1e-13,
                        "VTU magnetic phase, curl or material");
        }
    }
}

inline void testPolynomialFields(const std::filesystem::path& path) {
    fem::ProjectDefinition project;
    project.backgroundMaterial = "magnetic";
    project.materials["magnetic"] = {"magnetic", 1., 2., 0., 0., .5};
    for (int order : {0, 1}) for (bool reverse : {false, true}) {
        auto mesh = unitTet();
        if (reverse) std::swap(mesh.tetrahedra[0].vertexIds[1], mesh.tetrahedra[0].vertexIds[2]);
        const fem::EdgeTopology topology(mesh, order);
        const fem::ElementData elements(mesh, project, topology);
        const auto elem = elements[0];
        const auto& refs = topology.elementDofs()[0];
        std::vector<Complex> coefficients(topology.edgeCount());

        // Diagonals from integrating the Cartesian polynomials exactly over
        // the unit simplex: integral x^i y^j z^k = i! j! k! / (i+j+k+3)!.
        auto excite = [&](int dof, Complex value, double mass, double stiffness) {
            const auto it = std::find_if(refs.begin(), refs.end(), [=](auto r) { return r.globalIndex == dof; });
            require(it != refs.end(), "Missing VTU test DOF");
            const int row = static_cast<int>(it - refs.begin());
            const auto index = fem::detail::upperTriIndex(row, row, elem.dof);
            requireNear(elem.massGeo[index], mass, 1e-14, "Inconsistent tetrahedral mass integral");
            requireNear(elem.curlCurlGeo[index], stiffness, 1e-14, "Inconsistent tetrahedral curl integral");
            coefficients.at(dof) = value;
        };
        const auto edge = topology.edgeDofsForNodes(b, c);
        excite(edge.first, {2, -3}, 1./30, 2./3);
        if (order) {
            excite(edge.second, {-3, 1}, 2./315, 3./20);
            const auto face = topology.faceFirstDofsForNodes(a, b, c);
            excite(face[0], {1, 2}, 1./252, 2./15);
            excite(face[1], {2, 1}, 1./630, 1./12);
        }
        for (int sampling = 1; sampling <= lastOrder; ++sampling) {
            fem::OutputWriter::writeVTU(path, mesh, project, topology, coefficients, frequency, sampling);
            const auto xml = read(path);
            const auto ids = values(xml, "connectivity");
            checkSamples(xml, order, sampling);
            const std::array<double, 4> corners{{1., reverse ? 0. : 3., reverse ? 3. : 0., 2.}};
            require(std::equal(corners.begin(), corners.end(), ids.begin()), "VTU renumbered sparse corners");
        }
    }
}

inline void testSharedFace(const std::filesystem::path& path) {
    auto mesh = unitTet();
    constexpr int e = 800'000;
    mesh.pointIds.push_back(e);
    mesh.pointsById[e] = {0, 0, -1};
    mesh.tetrahedra.push_back({22, 2, {a, c, b, e}});
    mesh.bodies[2].name = "lower";
    fem::ProjectDefinition project;
    project.materials["lower"] = {"lower", 1., 2.};
    const fem::EdgeTopology topology(mesh, 1);
    std::vector<Complex> field(topology.edgeCount());
    field.at(topology.edgeZeroDofForNodes(b, c)) = {1, -1};

    for (int p = 1; p <= lastOrder; ++p) {
        fem::OutputWriter::writeVTU(path, mesh, project, topology, field, frequency, p);
        const auto xml = read(path);
        const auto xyz = values(xml, "points");
        const auto hr = values(xml, "H_real"), hi = values(xml, "H_imag");
        const std::size_t nodes = p == 1 ? 5 : p == 2 ? 14 : 30;
        require(xyz.size() == 3*nodes && hr.size() == xyz.size() && hi.size() == xyz.size(),
                "Shared VTU face or edge was duplicated");
        for (std::size_t i = 2; i < xyz.size(); i += 3) {
            const double h = xyz[i] > 0. ? 2. : xyz[i] < 0. ? 1. : 1.5;
            requireNear(Complex{hr[i], hi[i]}, Complex{h, h}, 1e-13,
                        "Expected arithmetic average of H on the two-material interface");
        }
        if (p == 3) {
            const auto ids = values(xml, "connectivity");
            require(ids.size() == 40 && ids[6] == ids[27] && ids[7] == ids[26] && ids[19] == ids[39],
                    "Cubic VTU reversed-edge or face indexing mismatch");
            requireNear(xyz.at(3 * static_cast<std::size_t>(ids[6])), 2./3, 1e-14,
                        "Cubic VTU edge positions reversed");
        }
    }
}

inline void testInvalidFields(const std::filesystem::path& path) {
    const auto mesh = unitTet();
    const fem::EdgeTopology topology(mesh);
    const std::vector<Complex> field(topology.edgeCount(), {1., 1.});
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    std::string failures;
    const auto reject = [&](const char* label, const fem::Mesh& input, const std::vector<Complex>& data,
                            double hz = frequency, int sampling = 2,
                            const fem::ProjectDefinition& project = {}) {
        std::ofstream(path) << "original";
        try {
            fem::OutputWriter::writeVTU(path, input, project, topology, data, hz, sampling);
            failures += std::string(label) + " accepted; ";
        } catch (const std::exception&) {
            if (read(path) != "original") failures += std::string(label) + " truncated output; ";
        }
    };
    for (const double hz : {0., -1., inf, nan, std::numeric_limits<double>::max()})
        reject("invalid frequency", mesh, field, hz);
    reject("unsupported order", mesh, field, frequency, lastOrder + 1);
    fem::ProjectDefinition project;
    project.backgroundMaterial = "undefined";
    reject("unknown material", mesh, field, frequency, 1, project);
    project.materials["undefined"] = {"extreme", 1., std::numeric_limits<double>::max()};
    reject("overflow in omega*mu", mesh, field, frequency, 1, project);
    reject("underflow in omega*mu", mesh, field, std::numeric_limits<double>::denorm_min());
    auto data = field;
    data.pop_back();
    reject("missing DOF", mesh, data);
    data.resize(field.size() + 1);
    reject("extra DOF", mesh, data);
    data = field;
    data[0] = {nan, 0.};
    reject("NaN real DOF", mesh, data);
    data[0] = {0., inf};
    reject("infinite imaginary DOF", mesh, data);
    data[0] = {std::numeric_limits<double>::max(), 0.};
    reject("overflow in curl", mesh, data);

    auto invalid = mesh;
    invalid.pointIds.pop_back();
    reject("incomplete point index", invalid, field);
    invalid = mesh;
    invalid.pointIds[0] = b;
    reject("repeated point ID", invalid, field);
    invalid = mesh;
    invalid.pointsById.erase(c);
    reject("missing corner", invalid, field);
    invalid = mesh;
    invalid.pointsById[d].z = 0.;
    reject("degenerate cell", invalid, field);
    invalid.pointsById[d].z = nan;
    reject("nonfinite corner", invalid, field);
    invalid = mesh;
    std::swap(invalid.tetrahedra[0].vertexIds[0], invalid.tetrahedra[0].vertexIds[1]);
    reject("mismatched topology", invalid, field);
    invalid.tetrahedra.clear();
    reject("inconsistent cell count", invalid, field);
    if (!failures.empty()) throw std::runtime_error("VTU validation: " + failures);
}

inline void testVertexIndex(const std::filesystem::path& path) {
    auto mesh = unitTet();
    mesh.pointIds.clear(); // In-memory models may only initialize pointsById.
    const fem::EdgeTopology topology(mesh);
    const std::vector<Complex> field(topology.edgeCount());
    fem::OutputWriter::writeVTU(path, mesh, {}, topology, field, frequency);
    require(values(read(path), "connectivity") == std::vector<double>{0, 1, 2, 3},
            "VTU omitted corner slots for a mesh without a pointId cache");
    mesh.pointIds = {a, b, c, d, 77};
    mesh.pointsById[77] = {7, 8, 9};
    fem::OutputWriter::writeVTU(path, mesh, {}, topology, field, frequency);
    const auto xyz = values(read(path), "points");
    require(xyz.size() == 15 && xyz[12] == 7 && xyz[13] == 8 && xyz[14] == 9,
            "VTU moved an unused mesh point to the origin");
}

} // namespace fastsweep_tests::vtu
