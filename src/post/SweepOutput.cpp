#include "bpfem/post/SweepOutput.hpp"

#include "bpfem/core/Logger.hpp"
#include "bpfem/post/FastSweepDiagnostics.hpp"
#include "bpfem/core/WcaweBuildResult.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

namespace fem::post {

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
        const auto name = data.algorithm == "mgawe" ? "MGAWE" : "WCAWE";
        throw std::runtime_error(std::string("Failed to write required ") + name + " output " + path.string());
    }
    if (log) log->info("Wrote " + path.string());
}

void SweepOutput::legacyDiagnostics(const fastsweep::FastSweepDiagnostics& data, Logger& log) const {
    if (directory_.empty()) return;
    const auto path = directory_ / "diagnostics.json";
    if (!fastsweep::writeDiagnosticsJson(path, data)) {
        throw std::runtime_error("Failed to write required diagnostics " + path.string());
    }
    log.info("Wrote " + path.string());
}

void SweepOutput::basis(const fastsweep::WcaweBuildResult& build,
                        std::optional<std::size_t> incident, Logger* log) const {
    if (directory_.empty()) return;
    const auto path = destination(incident) / "basis_condition.csv";
    if (!writeBasisConditionCsv(path, build)) {
        throw std::runtime_error("Failed to write required WCAWE output " + path.string());
    }
    if (log) log->info("Wrote " + path.string());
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
