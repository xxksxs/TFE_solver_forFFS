#include "bpfem/app/Application.hpp"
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
#include <filesystem>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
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
    for (const auto& args : std::vector<std::vector<std::string>>{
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

void checkStrategySelection() {
    for (const std::string name : {"direct", "awe", "gawe", "alps", "mgawe", "wcawe"}) {
        auto strategy = fem::factory::makeSweepStrategy(parse({"--sweep", name}));
        require(strategy->name() == name, "Incorrect strategy selected for " + name);
    }
}

#ifdef BPFEM_USE_MKL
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
        checkStrategySelection();
        require(argc == 2 && std::filesystem::is_directory(argv[1]), "Missing rectangular guide fixture");
#ifdef BPFEM_USE_MKL
        checkModelLifetime(argv[1]);
#endif
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
    return 0;
}
