#pragma once

#include "WaveguideFixture.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/post/ResultExtractor.hpp"
#include "bpfem/tfe/ModalSystem.hpp"

#include <cmath>
#include <stdexcept>

namespace fastsweep_tests {

// Hand-specified restriction for two physical ports retaining three and
// two TE modes. No volume quadrature, port eigensolver or sparse scatter
// is used to obtain the expected matrix or the expected field map.
inline void checkModalTraceReference() {
    using System = fem::tfe::ModalSystem;
    using Vector = System::Vector;
    const fem::Mesh empty;
    const fem::EdgeTopology topology(empty);
    const fem::PortModeSolver modes(empty, topology);
    fem::ProjectDefinition project;
    project.ports = {{11, 10, 1}, {2, 20, 1}};
    const auto shape = [](int face, double kc2, std::vector<std::pair<int, double>> weights) {
        auto mode = makePortMode(face, weights.front().first);
        mode.cutoffWavenumberSquared = kc2;
        mode.traceDofs = face == 10 ? std::vector<int>{1,2,3} : std::vector<int>{4,5};
        mode.couplingWeights = mode.edgeDofs = weights;  // identity surface metric
        return mode;
    };
    modes.setMultiMode(10, {10, {shape(10, 9., {{1,0.6},{2,0.8}}),
                                 shape(10, 41., {{1,-0.8},{2,0.6}}),
                                 shape(10, 89., {{3,1.}})}, 0});
    modes.setMultiMode(20, {20, {shape(20, 64., {{5,-1.}}), shape(20, 136., {{4,1.}})}, 0});
    modes.setUniformMaterial(10, 4., 0.25);
    modes.setUniformMaterial(20, 1., 4.);
    modes.orientSingleMode(20, {{5,1.}}, true);
    // A positive integration line reverses the second incident mode only.
    // Volume DOF 6 is PEC, compact coordinates are interior, signals, extras.
    constexpr double t[7][6] = {{1,0,0,0,0,0}, {0,0.6,0,-0.8,0,0}, {0,0.8,0,0.6,0,0},
                                 {0,0,0,0,1,0}, {0,0,0,0,0,1}, {0,0,1,0,0,0}, {0,0,0,0,0,0}};
    fem::FEMAssembler::AffineSystem affine;
    affine.K = fem::SparseMatrix(7);
    affine.M = fem::SparseMatrix(7);
    affine.constrainedDofs.insert(6);
    double volume[7][7]{};
    for (int i = 0; i < 7; ++i) {
        for (int j = i; j < 7; ++j) {
            const double k = i == j ? 50. + i : 0.1 * (i+j+1);
            const double m = i == j ? 0.2 + i * 0.01 : 0.0001 * (i+j+2);
            affine.K.add(i, j, k);
            affine.M.add(i, j, m);
            volume[i][j] = volume[j][i] = k - 25. * m;
        }
    }
    const System system(affine, project, modes);
    require(system.portCount() == 2 && system.modeCount() == 5 && system.interiorSize() == 1,
            "Incorrect physical, evanescent or interior coordinate count");
    const double unit = fem::c0/(2.*fem::pi);
    const double f = 5.*unit;
    const double wmu = 5.*fem::c0*fem::mu0;
    // |beta|/mu_r from each physical material at k0=5.
    const double d[]{1., std::sqrt(wmu/16.), std::sqrt(wmu/1.5),
                     std::sqrt(wmu/16.), std::sqrt(wmu/32.), std::sqrt(wmu/1.5)};
    const auto matrix = system.matrix(f);
    for (int col = 0; col < 6; ++col) {
        Vector x(6);
        x[col] = 1.;
        const auto y = matrix.multiply(x);
        for (int row = 0; row < 6; ++row) {
            Complex expected{};
            for (int i = 0; i < 7; ++i) {
                for (int j = 0; j < 7; ++j)
                    expected += t[i][row]*d[row]*volume[i][j]*d[col]*t[j][col];
            }
            if (row == col && col > 0)
                expected += col < 3 ? Complex(0., wmu) : Complex(wmu, 0.);
            require(std::abs(y[row]-expected) < 1.e-12*(1.+std::abs(expected)),
                    "Three-mode compact restriction differs from the dense reference");
        }
        const auto field = system.lift(f, x);
        for (int i = 0; i < 7; ++i) {
            require(std::abs(field[i]-std::sqrt(2.)*t[i][col]*d[col]) < 1.e-12,
                    "Incorrect direction, PEC or evanescent coordinate in peak E recovery");
        }
    }
    const fem::ResultExtractor extractor(project, modes);
    Vector columns[2];
    for (std::size_t incident = 0; incident < 2; ++incident) {
        const Complex amplitude(0.6, -0.8);
        const auto b = system.rhs(f, incident, amplitude);
        for (std::size_t i = 0; i < b.size(); ++i) {
            const auto want = i == 1+incident ? Complex(0., 2.*wmu)*amplitude : Complex{};
            require(std::abs(b[i]-want) < 1.e-11, "Wrong amplitude or modal incident slot");
        }
        const auto x = DenseReferenceSolver{}.solve(matrix, system.rhs(f, incident), {}).field;
        auto& s = columns[incident];
        s = extractor.extractMatrixColumn(f, incident, system.lift(f, x));
        for (std::size_t i = 0; i < 2; ++i) {
            require(std::abs(s.at(i)-x[1+i]+(i==incident ? 1. : 0.)) < 1.e-12,
                    "A signal coordinate was rescaled or had its incident wave subtracted twice");
        }
        require(s.size() == 2 && std::abs(std::norm(s[0])+std::norm(s[1])-1.) < 1.e-12,
                "Undriven evanescent coordinates leaked into active power");
    }
    require(std::abs(columns[0][1]-columns[1][0]) < 1.e-12, "Nonreciprocal modal transfer");
    const auto rejected = [](auto action) {
        try { action(); } catch (const std::invalid_argument&) { return true; }
        return false;
    };
    for (const double k : {3.9, 4., std::sqrt(34.), 6.}) {
        require(rejected([&] { (void)system.matrix(k*unit); }) &&
                rejected([&] { (void)system.rhs(k*unit, 0); }) &&
                rejected([&] { (void)system.lift(k*unit, Vector(6)); }),
                "A primary cutoff or an extra propagating mode bypassed a modal check");
    }
    auto crossing = project;
    crossing.sweep.startHz = f;
    crossing.sweep.endHz = 6.*unit;
    require(rejected([&] { const System invalid(affine, crossing, modes); }),
            "Modal trace accepted a sweep through a retained higher cutoff");
    affine.lossless = false;
    require(rejected([&] { const System invalid(affine, project, modes); }), "Lossy modal volume accepted");
    affine.lossless = true;
    affine.K.add(0, 0, Complex(0., 0.01));
    require(rejected([&] { const System invalid(affine, project, modes); }),
            "A complex stiffness was silently truncated to its real part");
}

}  // namespace fastsweep_tests
