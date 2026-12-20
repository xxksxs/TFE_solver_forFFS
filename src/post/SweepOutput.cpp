#include "bpfem/post/SweepOutput.hpp"

#include "bpfem/core/Logger.hpp"
#include "bpfem/core/SweepNames.hpp"
#include "bpfem/post/FastSweepDiagnostics.hpp"
#include "bpfem/post/VfOutput.hpp"
#include "bpfem/core/WcaweBuildResult.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace fem::sweep {

std::shared_ptr<const SweepOutputSink> directoryOutput(const std::filesystem::path& directory) {
    if (directory.empty()) {
        static const auto disabled = std::make_shared<const post::SweepOutput>(std::filesystem::path{});
        return disabled;
    }
    return std::make_shared<const post::SweepOutput>(directory);
}

bool exportBasisConditionCsv(const std::filesystem::path& path, const fastsweep::WcaweBuildResult& build) {
    return post::SweepOutput::writeBasisConditionCsv(path, build);
}

}  // namespace fem::sweep

namespace fem::post {

void SweepOutput::samples(sweep::VfSamples kind, const std::vector<SParameterMatrixPoint>& data,
                          std::size_t ports) const {
    VfOutput::writeSamples(directory_, kind, data, ports);
}

void SweepOutput::fullOrder(const std::map<double, sweep::FullOrderMatrixSample>& samples,
                            const std::vector<double>& frequencies, const std::array<double, 3>& steps,
                            std::size_t ports, bool derivatives) const {
    VfOutput::writeFullOrder(directory_, samples, frequencies, steps, ports, derivatives);
}

void SweepOutput::slopeObservations(const std::map<double, sweep::SlopeObservation>& observations,
                                    std::size_t ports) const {
    VfOutput::writeSlopeObservations(directory_, observations, ports);
}

void SweepOutput::frozenModel(const fastsweep::VectorFitModel& model, const ProjectDefinition& project) const {
    VfOutput::writeFrozenModel(directory_, model, project);
}

std::filesystem::path SweepOutput::destination(std::optional<std::size_t> incident) const {
    if (!incident) return directory_;
    auto column = directory_ / ("incident_" + std::to_string(*incident + 1));
    std::filesystem::create_directories(column);
    return column;
}

void SweepOutput::diagnostics(const fastsweep::FastSweepDiagnostics& data,
                              std::optional<std::size_t> incident, Logger* log) const {
    if (directory_.empty()) return;
    const auto path = destination(incident) / "diagnostics.json";
    if (!incident && data.algorithm == "direct") std::filesystem::create_directories(directory_);
    if (!fastsweep::writeDiagnosticsJson(path, data)) {
        if (data.algorithm == "direct") throw std::runtime_error("Failed to write S matrix Direct diagnostics");
        if (data.algorithm == "vf") throw std::runtime_error("Failed to write VF diagnostics.json");
        std::string name = data.algorithm;
        for (const auto& entry : sweepNames) {
            if (name == entry.option) {
                name = entry.directory;
                break;
            }
        }
        throw std::runtime_error("Failed to write required " + name + " output " + path.u8string());
    }
    if (log) log->info("Wrote " + path.u8string());
}

void SweepOutput::legacyDiagnostics(const fastsweep::FastSweepDiagnostics& data, Logger& log) const {
    if (directory_.empty()) return;
    const auto path = directory_ / "diagnostics.json";
    if (!fastsweep::writeDiagnosticsJson(path, data)) {
        throw std::runtime_error("Failed to write required diagnostics " + path.u8string());
    }
    log.info("Wrote " + path.u8string());
}

void SweepOutput::basis(const fastsweep::WcaweBuildResult& build,
                        std::optional<std::size_t> incident, Logger* log) const {
    if (directory_.empty()) return;
    const auto path = destination(incident) / "basis_condition.csv";
    if (!writeBasisConditionCsv(path, build)) {
        throw std::runtime_error("Failed to write required WCAWE output " + path.u8string());
    }
    if (log) log->info("Wrote " + path.u8string());
}

bool SweepOutput::writeBasisConditionCsv(const std::filesystem::path& path,
                                         const fastsweep::WcaweBuildResult& build) {
    std::ofstream output(path, std::ios::out | std::ios::trunc);
    if (!output.good()) {
        return false;
    }
    output
        << "order,u_diagonal_abs,u_diagonal_ratio,recurrence_residual,"
           "basis_relation_residual,orthogonality_error,"
           "triangular_solve_count\n";
    output << std::setprecision(17);
    for (const auto& step : build.steps) {
        output << step.order << ','
               << step.diagonalAbs << ','
               << step.diagonalRatio << ','
               << step.recurrenceResidual << ','
               << step.basisRelationResidual << ','
               << step.orthogonalityError << ','
               << step.triangularSolveCount << '\n';
    }
    output.close();
    return output.good();
}

}  // namespace fem::post
