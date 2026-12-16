// Offline diagnostic only. Use the section 4.6 input pairing with --sweep direct.
// Exact and P1 are full-order systems. Never use P1 as a measurement reference.
#include "../src/app/ModelBuilder.hpp"
#include "bpfem/app/Application.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/core/RunEnvironment.hpp"
#include "bpfem/core/RunReport.hpp"
#include "bpfem/factory/SparseSolverFactory.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/linalg/SolveResidual.hpp"
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

int main(int argc, char** argv) try {
    using namespace fem;
    using Builder = fastsweep::PolynomialPortMomentBuilder;
    auto opt = parseOptions(argc, argv);
    if (opt.sweepStrategy != SweepStrategy::Direct || opt.preferFullSMatrix || opt.fullSMatrix
        || opt.inputPairing.empty() || opt.portMethod != PortMethod::Transfinite || opt.tfeModesPerPort != 1
        || opt.modalTfe)
        throw std::runtime_error("Use paired Direct, TFE single mode, explicit legacy output");
    Logger log(std::cout);
    RunReport report;
    const auto env = captureRunEnvironment(argc, argv);
    fillReportFromEnvironment(report, env, opt);
    captureRunInputs(report, opt, argv[0]);
    captureInputPairing(report, opt);
    const auto model = buildModel(opt, env, report, log);
    const auto& assembly = model.assembler;
    const auto affine = assembly.buildAffineSystem();
    if (!affine.lossless || affine.portCoupling.size() != 2 || !affine.isExcitationMode[0]
        || affine.isExcitationMode[1]) throw std::runtime_error("Requires the two lossless ports of section 4.6");
    const double lo = model.project.sweep.startHz, hi = model.project.sweep.endHz;
    std::vector<double> grid;
    if (lo == 9.35e9 && hi == 9.65e9) grid = {9.5e9,9.35e9,9.565e9,9.567e9,9.57e9,9.65e9};
    else if (lo == 9e9 && hi == 11e9) grid = {10e9,9e9,9.1e9,9.5e9,10.5e9,11e9};
    else throw std::runtime_error("Unknown section 4.6 band");
    auto solver = factory::makeSparseSolver(opt);
    const auto ports = Builder::buildPortVectors(affine, affine.K.size());
    const double center = .5 * (lo + hi);
    const auto p1 = Builder::buildLosslessLinearization(model.project, assembly, model.portModeSolver,
                                                       affine, center, ports);
    const auto path = opt.outDir / "spots.csv";
    if (std::filesystem::exists(path)) throw std::runtime_error("Refusing to overwrite spots");
    std::filesystem::create_directories(opt.outDir);
    std::ofstream out(path);
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << "model,freq_Hz,S11_real,S11_imag,S21_real,S21_imag,residual\n" << std::setprecision(17);
    for (const double f : grid) {
        std::vector<std::complex<double>> rhs;
        auto matrix = assembly.assemble(f, rhs);
        auto solve = [&](const char* name) {
            auto result = solver->solve(matrix, rhs, {opt.maxIterations, opt.tolerance});
            linalg::checkResidual(matrix, rhs, opt.tolerance, result);
            linalg::requireConverged(result, solver->name());
            const auto pt = model.extractor.extract(f, result.field);
            out << name << ',' << f << ',' << pt.s11.real() << ',' << pt.s11.imag() << ','
                << pt.s21.real() << ',' << pt.s21.imag() << ',' << result.residual << std::endl;
        };
        solve("Direct");
        // Volume law is exactly affine in k^2. Replace only the two port terms and source.
        const double k = 2. * pi * f / c0;
        const double t = (k*k - p1.lambda0) / p1.lambdaScale;
        for (std::size_t i = 0; i < rhs.size(); ++i) rhs[i] = p1.rhs0[i] + t*p1.rhs1[i];
        for (int v = 0; v < 2; ++v) {
            const auto& mode = model.portModeSolver.solve(affine.portFaceIds[v]);
            const auto y = [&](double l) {return bc::wavePortAdmittance(l, affine.portCutoffSquared[v], mode);};
            const std::complex<double> delta(0., y(p1.lambda0) + t*p1.portAdmittanceFirstCoefficients[v] - y(k*k));
            const auto& p = affine.portCoupling[v];
            for (std::size_t i=0; i<p.size(); ++i) for (std::size_t j=i; j<p.size(); ++j)
                matrix.add(p[i].first, p[j].first, delta*p[i].second*p[j].second);
        }
        solve("P1");
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
