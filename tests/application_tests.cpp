#include "bpfem/app/Application.hpp"
#include "../src/app/CommandLine.hpp"
#include "bpfem/core/EnvironmentValue.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/core/RunEnvironment.hpp"
#include "bpfem/core/RunReport.hpp"
#include "bpfem/core/SimulationConfig.hpp"
#include "bpfem/factory/SparseSolverFactory.hpp"
#include "bpfem/factory/SweepStrategyFactory.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/fem/EdgeTopology.hpp"
#include "bpfem/io/AEDTParser.hpp"
#include "bpfem/io/NGMeshParser.hpp"
#include "bpfem/io/PortFaceResolver.hpp"
#include "bpfem/mor/AlpsSweep.hpp"
#include "bpfem/sweep/GaweSweep.hpp"

#include <complex>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace {

// The old public includes must still expose complete strategy types.
static_assert(std::is_base_of_v<fem::sweep::ISweepStrategy, fem::sweep::AlpsSweep>);
static_assert(std::is_base_of_v<fem::sweep::ISweepStrategy, fem::sweep::GaweSweep>);

void require(bool value, const std::string& message) {
    if (!value) throw std::runtime_error(message);
}

fem::Options parse(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "bp_fem_solver");
    std::vector<char*> argv;
    for (auto& value : arguments) argv.push_back(value.data());
    return fem::parseOptions(static_cast<int>(argv.size()), argv.data());
}

void checkCommandLine() {
    const auto defaults = parse({});
    require(defaults.sweepStrategy == fem::SweepStrategy::Direct && defaults.preferFullSMatrix
            && defaults.portMethod == fem::PortMethod::Numerical && defaults.basisOrder == 0
            && defaults.linearSolver == fem::LinearSolverKind::Auto && defaults.maxSweepPoints == 101
            && defaults.wcaweOrder == 12 && defaults.mgawePointCount == 3 && defaults.mgaweOrder == 12,
            "CLI defaults changed");
    const auto options = parse({"--sweep", "wcawe", "--wcawe-order", "16", "--s-output", "matrix",
        "--sweep-points", "7", "--linear-solver", "gmres", "--gmres-restart", "11",
        "--field-incident", "2", "--write-all-fields"});
    require(options.matrixFieldsRequested && options.fieldIncidentChannel == 2 && options.fullSMatrix
            && options.gmresRestart == 11, "Explicit output or solver selection changed");
    fem::RunReport report;
    fem::fillReportFromEnvironment(report, {}, options);
    const std::map<std::string, std::string> fields(report.options.begin(), report.options.end());
    require(report.schema == 4 && fields.at("sweepStrategy") == "wcawe" && fields.at("sweepPoints") == "7"
            && fields.at("wcaweOrder") == "16", "Run metadata does not match the parsed options");
    require(!parse({"--s-output", "legacy"}).preferFullSMatrix, "Legacy output no longer overrides auto-selection");
    for (const auto& sweep : {"direct", "mgawe"}) {
        std::vector<std::string> args{"--sweep", sweep, "--port-method", "tfe",
                                      "--tfe-formulation", "modal", "--s-output", "matrix"};
        if (std::string(sweep) == "mgawe") args.insert(args.end(), {"--mgawe-model", "paper"});
        const auto cfg = parse(args);
        fem::RunReport record;
        fem::fillReportFromEnvironment(record, {}, cfg);
        const std::map<std::string, std::string> data(record.options.begin(), record.options.end());
        require(cfg.fullSMatrix && data.at("tfeFormulation") == "modal", "Modal TFE selection lost");
        args.insert(args.end(), {"--tfe-modes-per-port", "3"});
        const auto extra = parse(args);
        require(extra.fullSMatrix && extra.tfeModesPerPort == 3, "Retained modes must not change channel count");
    }
    for (const auto& args : std::vector<std::vector<std::string>>{
             {"--sweep","mgawe","--s-output","legacy","--mgawe-model","paper",
              "--mgawe-matrix-degree","10","--mgawe-rhs-degree","7"},
#ifdef BPFEM_USE_MKL
             {"--sweep","alps","--alps-model","block","--alps-adaptive","--report-true-residual","0.001"},
#endif
        }) {
        const auto cfg = parse(args);
        fem::RunReport record;
        fem::fillReportFromEnvironment(record, {}, cfg);
        const std::map<std::string, std::string> data(record.options.begin(), record.options.end());
        if (args[1] == "mgawe") {
            require(data.at("mgaweModel") == "paper" && data.at("mgaweMatrixDegree") == "10"
                    && data.at("mgaweRhsDegree") == "7", "Missing MGAWE interpolation configuration");
        } else {
            require(!cfg.fullSMatrix && !cfg.preferFullSMatrix && data.at("alpsModel") == "block"
                    && data.at("alpsAdaptive") == "true",
                    "Missing ALPS block configuration");
        }
    }
    const auto paper = parse({"--sweep","mgawe","--mgawe-model","paper","--s-output","matrix"});
    require(paper.fullSMatrix && !paper.modalTfe && !paper.preferFullSMatrix,
            "Numerical FEM paper MGAWE must run as an explicit full matrix");
    const auto modalWcawe = parse({"--sweep","wcawe","--port-method","tfe",
                                   "--tfe-formulation","modal","--s-output","matrix"});
    require(modalWcawe.modalTfe && modalWcawe.fullSMatrix && !modalWcawe.preferFullSMatrix,
            "Modal WCAWE must preserve explicit full matrix selection");
    for (const auto& args : std::vector<std::vector<std::string>>{
             {"--sweep","mgawe","--mgawe-model","residual","--s-output","matrix"},
             {"--sweep","mgawe","--mgawe-model","paper","--s-output","matrix","--mgawe-adaptive"},
             {"--sweep","mgawe","--mgawe-model","paper","--s-output","matrix","--port-method","analytic"},
             {"--sweep","wcawe","--port-method","tfe","--tfe-formulation","modal","--s-output","legacy"},
             {"--sweep","wcawe","--port-method","tfe","--tfe-formulation","modal","--s-output","matrix","--tfe-modes-per-port","2"},
             {"--tfe-formulation","modal"},
             {"--port-method","tfe","--tfe-formulation","typo"},
             {"--port-method","tfe","--tfe-formulation","legacy","--tfe-modes-per-port","2","--s-output","matrix"},
             {"--port-method","tfe","--tfe-formulation","modal","--sweep","wcawe"},
             {"--port-method","tfe","--tfe-formulation","modal","--sweep","mgawe"},
             {"--sweep","mgawe","--mgawe-model","paper","--s-output","legacy","--mgawe-adaptive"},
             {"--sweep","mgawe","--mgawe-matrix-degree","4"},
             {"--sweep","mgawe","--mgawe-model","paper","--s-output","legacy","--mgawe-rhs-degree","25"},
             {"--sweep","wcawe","--alps-model","block"}, {"--sweep","alps","--alps-model","pade","--alps-adaptive"},
             {"--sweep","alps","--alps-model","projected","--alps-adaptive"},
             {"--sweep", "awe", "--s-output", "matrix"}, {"--sweep-points", "2.5"},
             {"--field-incident", "0"}, {"--vf-poles", "4"}, {"--tolerance", "nan"}}) {
        try {
            parse(args);
        } catch (const std::runtime_error&) {
            continue;
        }
        throw std::runtime_error("Accepted invalid CLI combination starting with " + args.front());
    }
}

void checkCommandLineCompatibility() {
    auto config = parse({"--mgawe-expansion", "9e9", "4", "--sweep", "mgawe",
                         "--mgawe-expansion", "10e9", "6", "--s-output", "legacy",
                         "--port-method", "npm", "--write-all-fields", "--no-write-all-fields"});
    require(config.mgaweExpansions == std::vector<std::pair<double, int>>{{9e9, 4}, {10e9, 6}}
            && config.portMethod == fem::PortMethod::Numerical && !config.matrixFieldsRequested
            && !config.writeAllFields, "Repeatable MGAWE options or last field flag lost");
    config = parse({"--alps-krylov-order", "5", "--sweep", "alps", "--alps-model", "pade",
                    "--port-method", "transfinite"});
    require(config.alpsOrder == 5 && config.portMethod == fem::PortMethod::Transfinite,
            "Legacy ALPS order or port alias changed");
    config = parse({"--wcawe-expansion", "9.5e9", "--require-true-residual", "1e-5",
                    "--sweep", "wcawe", "--linear-solver", "mumps", "--mumps-mode", "blr",
                    "--mumps-blr-tolerance", "1e-8", "--field-incident", "2", "--no-write-all-fields"});
    require(config.ignoredWcaweExpansionFrequencyHz == 9.5e9 && config.usesLegacyTrueResidualOption
            && config.reportedTrueResidualTolerance == 1e-5 && config.matrixFieldsRequested
            && config.linearSolver == fem::LinearSolverKind::Mumps && config.mumpsMode == "blr"
            && config.mumpsBlrTolerance == 1e-8, "WCAWE legacy metadata or solver selection lost");

    const auto expectError = [](std::vector<std::string> args, const std::string& expected) {
        try {
            parse(args);
        } catch (const std::runtime_error& e) {
            require(std::string(e.what()).find(expected) != std::string::npos,
                    std::string("Unexpected CLI error priority: ") + e.what());
            return;
        }
        throw std::runtime_error("CLI did not reject " + args.front());
    };
    expectError({"--mgawe-expansion", "1e9"}, "Missing value for --mgawe-expansion");
    expectError({"--alps-order", "3", "--alps-krylov-order"}, "cannot be specified together");
    expectError({"--alps-krylov-order", "3", "--alps-order"}, "cannot be specified together");
    expectError({"--alps-adaptive", "--port-method", "npm", "--tfe-formulation", "modal"},
                "--alps-model and --alps-adaptive");
    expectError({"--alps-adaptive", "--sweep-points", "2junk"}, "--sweep-points requires an integer");
    expectError({"--vf-unknown"}, "Unknown VF option");
    expectError({"--vf-diagnostic-hz", "3e9,0"}, "--vf-diagnostic-hz");
    for (const auto* name : {"direct", "awe", "gawe", "vf"}) {
        expectError({"--sweep", name, "--report-true-residual", "1e-5"}, "--report-true-residual");
    }
    expectError({"--sweep", "alps", "--alps-model", "pade", "--report-true-residual", "0.01"},
                "--report-true-residual");
#ifdef BPFEM_USE_MKL
    const auto block = parse({"--sweep", "alps", "--field-incident", "1", "--report-true-residual", "1e-5"});
    require(block.alpsModel == "block" && block.alpsOrder == 12 && !block.alpsAdaptive
            && block.fullSMatrix && !block.preferFullSMatrix && block.matrixFieldsRequested
            && block.fieldIncidentChannel == 1 && block.reportedTrueResidualTolerance == 1e-5,
            "ALPS must default to a fixed block matrix without legacy fallback");
    const auto guarded = parse({"--sweep","alps","--port-method","tfe","--tfe-formulation","modal",
        "--alps-eigen-adaptive","--alps-response-guard","--alps-s-tol","1e-9"});
    require(guarded.alpsAdapt.responseGuard && guarded.alpsAdapt.sTolerance==1.e-9, "ALPS guard not parsed");
    for (const auto* flag : {"--alps-port-adaptive", "--alps-eigen-adaptive"}) {
        const auto o = parse({"--sweep","alps","--port-method","tfe","--tfe-formulation","modal",flag});
        require(o.fullSMatrix && o.modalTfe && !o.alpsAdaptive, "Wrong ALPS adaptive dispatch");
        expectError({"--sweep","alps",flag}, "modal");
        expectError({"--sweep","alps","--port-method","tfe","--tfe-formulation","modal",flag,
                     "--s-output","legacy"}, "matrix");
    }
    expectError({"--sweep","alps","--alps-port-max-order","5"}, "port-adaptive");
    const auto modal = parse({"--port-method", "tfe", "--tfe-formulation", "modal", "--sweep", "alps"});
    require(modal.modalTfe && modal.fullSMatrix && modal.tfeModesPerPort == 1, "Missing ALPS modal matrix");
    const auto retained = parse({"--sweep", "alps", "--alps-model", "block", "--port-method", "tfe",
                                 "--tfe-formulation", "modal", "--tfe-modes-per-port", "2", "--s-output", "matrix"});
    require(retained.modalTfe && retained.fullSMatrix && retained.tfeModesPerPort == 2, "Lost ALPS internal mode");
    for (const auto& args : std::vector<std::vector<std::string>>{
            {"--sweep", "alps", "--alps-model", "ritz"},
            {"--sweep", "alps", "--s-output", "legacy"},
            {"--sweep", "alps", "--alps-adaptive"}}) {
        const auto old = parse(args);
        require(!old.fullSMatrix && !old.preferFullSMatrix, "Legacy ALPS must keep first-column output");
    }
    expectError({"--sweep", "alps", "--alps-model", "ritz", "--s-output", "matrix"}, "fixed");
    expectError({"--sweep", "alps", "--alps-adaptive", "--s-output", "matrix"}, "fixed");
    expectError({"--sweep", "alps", "--port-method", "tfe", "--tfe-formulation", "modal",
                 "--s-output", "legacy"}, "Modal TFE");
    expectError({"--sweep", "alps", "--port-method", "tfe", "--tfe-formulation", "modal",
                 "--alps-model", "projected"}, "Modal TFE");
    expectError({"--sweep", "alps", "--port-method", "tfe", "--tfe-modes-per-port", "2"}, "one mode");
    config = parse({"--vf-diagnostic-hz", "8e9,9e9", "--vf-diagnostic", "reference", "--sweep", "vf"});
    require(config.vfDiagnosticFrequenciesHz == std::vector<double>{8e9, 9e9}
            && config.fullSMatrix && !config.preferFullSMatrix, "VF diagnostic grid or matrix output lost");
    expectError({"--sweep", "vf", "--vf-sampling", "adaptive-probe", "--vf-samples", "8"},
                "--vf-solve-budget in place of --vf-samples");
#else
    expectError({"--sweep", "alps"}, "oneMKL");
    expectError({"--sweep", "alps", "--alps-model", "ritz"}, "oneMKL");
    expectError({"--sweep", "vf", "--s-output", "legacy"}, "oneMKL-enabled build");
#endif
    for (const auto* model : {"pade", "projected"}) {
        const auto old = parse({"--sweep", "alps", "--alps-model", model});
        require(!old.fullSMatrix && !old.preferFullSMatrix, "ALPS single-channel model selected matrix output");
        expectError({"--sweep", "alps", "--alps-model", model, "--s-output", "matrix"}, "fixed");
    }
}

void checkHelpDispatch() {
    std::string exe = "bp_fem_solver", help = "-h", invalid = "--invalid";
    char* args[] = {exe.data(), help.data(), invalid.data()};
    std::ostringstream text;
    require(!fem::cli::parse(3, args, text) && text.str().find("--sweep") != std::string::npos,
            "Help must stop before consuming later invalid options");
}

void checkEnvironmentRead() {
    // Use an isolated key so this test never changes the solver's OMP budget.
    const auto* key = "BPFEM_TEST_ENVIRONMENT_VALUE";
    const std::string original = "  " + std::string(512, '7') + ",2 ";
#ifdef _MSC_VER
    require(_putenv_s(key, original.c_str()) == 0, "Cannot set test variable");
#else
    require(setenv(key, original.c_str(), 1) == 0, "Cannot set test variable");
#endif
    const auto snapshot = fem::detail::environmentValue(key);
#ifdef _MSC_VER
    require(_putenv_s(key, "") == 0, "Cannot clear test variable");
#else
    require(setenv(key, "", 1) == 0 && fem::detail::environmentValue(key).empty(),
            "Empty environment value changed");
    require(unsetenv(key) == 0, "Cannot clear test variable");
#endif
    require(snapshot == original && fem::detail::environmentValue(key).empty(),
            "Environment read truncated, normalized or retained a stale value");
}

void checkStrategySelection() {
    for (const std::string name : {"direct", "awe", "gawe", "alps", "mgawe", "wcawe"}) {
        std::vector<std::string> args{"--sweep", name};
#ifndef BPFEM_USE_MKL
        if (name == "alps") args.insert(args.end(), {"--alps-model", "pade"});
#endif
        auto strategy = fem::factory::makeSweepStrategy(parse(args));
        require(strategy->name() == name, "Incorrect strategy selected for " + name);
    }
}

void checkVolumeAssembly(const std::filesystem::path& fixture) {
    auto project = fem::AEDTParser{}.parse(fixture / "waveguide.aedt");
    auto mesh = fem::NGMeshParser{}.parse(fixture / "waveguide.ngmesh");
    fem::PortFaceResolver::resolve(project, mesh);
    for (int order : {0, 1}) {
        fem::EdgeTopology topology(mesh, order);
        fem::PortModeSolver modes(mesh, topology);
        fem::FEMAssembler assembler(mesh, project, topology, modes);
        // Isolate volume terms and PEC. The affine route assembles K and M
        // separately, while the ordinary path combines them inside each element.
        const auto affine = assembler.buildAffineSystem();
        require(!affine.constrainedDofs.empty() && affine.constrainedDofs.size() < topology.edgeCount(),
                "Guide must contain both constrained and free unknowns");
        std::vector<std::complex<double>> rhs;
        for (double frequency : {9.e9, 10.e9}) {
            const auto matrix = assembler.assemble(frequency, rhs);
            require(matrix.rowOffsets() == affine.K.rowOffsets() && matrix.columnIndices() == affine.K.columnIndices()
                    && rhs == std::vector<std::complex<double>>(topology.edgeCount()), "Volume pattern or RHS changed");
            const double k = 2. * fem::pi * frequency / fem::c0;
            for (std::size_t row = 0; row < matrix.size(); ++row) {
                const bool fixed = affine.constrainedDofs.count(static_cast<int>(row)) != 0;
                for (int p = matrix.rowOffsets()[row]; p < matrix.rowOffsets()[row + 1]; ++p) {
                    const auto curl = affine.K.values()[p];
                    const auto mass = k * k * affine.M.values()[p];
                    const auto expected = fixed ? 1. : curl - mass;
                    require(std::abs(matrix.values()[p] - expected) <= 1.e-12 * (1. + std::abs(curl) + std::abs(mass)),
                            "Volume coefficient or PEC diagonal differs from affine assembly");
                }
            }
        }
        try {
            (void)assembler.assemble(9.e9, rhs, project.ports.size());
            throw std::runtime_error("Assembly accepted an out-of-range incident port");
        } catch (const std::out_of_range&) {}
    }
}

#ifdef BPFEM_USE_MKL
void checkDirectFields(const std::filesystem::path& fixture) {
    auto project = fem::AEDTParser{}.parse(fixture / "waveguide.aedt");
    auto mesh = fem::NGMeshParser{}.parse(fixture / "waveguide.ngmesh");
    for (auto& port : project.ports) port.modes = 1;
    fem::PortFaceResolver::resolve(project, mesh);
    fem::EdgeTopology topology(mesh);
    fem::PortModeSolver modes(mesh, topology);
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream messages;
    fem::Logger log(messages);
    auto solver = fem::factory::makeSparseSolver(parse({"--linear-solver", "direct"}));
    auto direct = fem::factory::makeSweepStrategy(parse({"--sweep", "direct", "--s-output", "legacy"}));
    fem::sweep::SweepContext context{{project, assembler, modes, extractor}, *solver, log, {}};
    const std::vector<double> grid{9.e9, 9.5e9, 10.e9};
    std::vector<double> emitted;
    std::vector<std::complex<double>> last;
    context.onFieldSolved = [&](double f, const auto& field) {
        require(field.size() == topology.edgeCount() && field != last, "Missing or stale Direct field");
        emitted.push_back(f);
        last = field;
    };
    const auto result = direct->run(grid, context);
    require(emitted == grid && result.lastEdgeDofs == last && result.lastFrequencyHz == grid.back(),
            "Direct dropped or reordered field callbacks, or lost the last field");
    context.onFieldSolved = {};
    const auto single = direct->run({grid.back()}, context);
    require(single.lastEdgeDofs == last, "Direct without callbacks lost its final field");
    struct Stop {};
    emitted.clear();
    context.onFieldSolved = [&](double f, const auto&) {
        emitted.push_back(f);
        if (emitted.size() == 2) throw Stop{};
    };
    try {
        (void)direct->run(grid, context);
        throw std::runtime_error("Direct ignored a field callback failure");
    } catch (const Stop&) {
        require(emitted == std::vector<double>{grid[0], grid[1]}, "Direct emitted fields after callback failure");
    }
}

std::vector<std::complex<double>> solveGuide(const std::filesystem::path& fixture, double lengthFactor,
                                           fem::sweep::ISweepStrategy& strategy) {
    auto project = fem::AEDTParser{}.parse(fixture / "waveguide.aedt");
    auto mesh = fem::NGMeshParser{}.parse(fixture / "waveguide.ngmesh");
    for (auto& point : mesh.pointsById) point.second.z *= lengthFactor;
    for (auto& port : project.ports) port.modes = 1;
    fem::PortFaceResolver::resolve(project, mesh);
    fem::EdgeTopology topology(mesh, 0);
    fem::PortModeSolver modes(mesh, topology);
    fem::FEMAssembler assembler(mesh, project, topology, modes);
    assembler.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    fem::ResultExtractor extractor(project, modes);
    std::ostringstream messages;
    fem::Logger log(messages);
    auto solver = fem::factory::makeSparseSolver(parse({"--linear-solver", "direct"}));
    fem::sweep::SweepContext context{{project, assembler, modes, extractor}, *solver, log, {}};
    context.fullSMatrix = true;
    const auto result = strategy.run({9.5e9}, context);
    require(result.matrixPoints.size() == 1 && result.matrixPoints.front().values.size() == 4,
            "Missing waveguide S matrix");
    return result.matrixPoints.front().values;
}

void checkModelLifetime(const std::filesystem::path& fixture) {
    auto wcawe = fem::factory::makeSweepStrategy(parse({"--sweep", "wcawe", "--wcawe-order", "6"}));
    auto direct = fem::factory::makeSweepStrategy(parse({"--sweep", "direct"}));
    std::complex<double> previous;
    for (const double scale : {1.0, 1.25, 1.0}) {
        const auto reference = solveGuide(fixture, scale, *direct);
        const auto actual = solveGuide(fixture, scale, *wcawe);
        require(std::abs(previous - actual[1]) > 0.1, "The changed mesh did not change the transmission");
        for (std::size_t i = 0; i < reference.size(); ++i) {
            require(std::abs(actual[i] - reference[i]) < 1e-8, "Strategy used a stale model or solver");
        }
        previous = actual[1];
    }
}
#endif

}  // namespace

int main(int argc, char** argv) {
    try {
        checkCommandLine();
        checkCommandLineCompatibility();
        checkHelpDispatch();
        checkEnvironmentRead();
        checkStrategySelection();
        require(argc == 2 && std::filesystem::is_directory(argv[1]), "Missing rectangular guide fixture");
        checkVolumeAssembly(argv[1]);
#ifdef BPFEM_USE_MKL
        checkDirectFields(argv[1]);
        checkModelLifetime(argv[1]);
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
