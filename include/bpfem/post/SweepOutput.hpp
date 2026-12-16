#pragma once

#include "bpfem/core/SweepOutputSink.hpp"

#include <cstddef>
#include <filesystem>
#include <optional>

namespace fem::post {

// An empty directory means an in-memory run. Incident indices are zero-based.
class SweepOutput : public sweep::SweepOutputSink {
public:
    explicit SweepOutput(const std::filesystem::path& directory) : directory_(directory) {}

    void diagnostics(const fastsweep::FastSweepDiagnostics& data,
                     std::optional<std::size_t> incident = {}, Logger* log = nullptr) const override;
    void legacyDiagnostics(const fastsweep::FastSweepDiagnostics& data, Logger& log) const override;
    void basis(const fastsweep::WcaweBuildResult& build,
               std::optional<std::size_t> incident = {}, Logger* log = nullptr) const override;
    void samples(sweep::VfSamples kind, const std::vector<SParameterMatrixPoint>& data,
                 std::size_t ports) const override;
    void fullOrder(const std::map<double, sweep::FullOrderMatrixSample>& samples,
                   const std::vector<double>& frequencies, const std::array<double, 3>& steps,
                   std::size_t ports, bool derivatives) const override;
    void slopeObservations(const std::map<double, sweep::SlopeObservation>& observations,
                           std::size_t ports) const override;
    void frozenModel(const fastsweep::VectorFitModel& model, const ProjectDefinition& project) const override;
    static bool writeBasisConditionCsv(const std::filesystem::path& path,
                                       const fastsweep::WcaweBuildResult& build);
private:
    std::filesystem::path directory_;
    std::filesystem::path destination(std::optional<std::size_t> incident) const;
};

}  // namespace fem::post
