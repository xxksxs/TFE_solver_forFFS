#pragma once

#include <cstddef>
#include <filesystem>
#include <optional>

namespace fem {
class Logger;
namespace fastsweep {
struct FastSweepDiagnostics;
struct WcaweBuildResult;
}

namespace post {

// An empty directory means an in-memory run. Incident indices are zero-based.
class SweepOutput {
public:
    explicit SweepOutput(const std::filesystem::path& directory) : directory_(directory) {}

    void diagnostics(const fastsweep::FastSweepDiagnostics& data,
                     std::optional<std::size_t> incident = {}, Logger* log = nullptr) const;
    void legacyDiagnostics(const fastsweep::FastSweepDiagnostics& data, Logger& log) const;
    void basis(const fastsweep::WcaweBuildResult& build,
               std::optional<std::size_t> incident = {}, Logger* log = nullptr) const;
    static bool writeBasisConditionCsv(const std::filesystem::path& path,
                                       const fastsweep::WcaweBuildResult& build);
private:
    std::filesystem::path directory_;
    std::filesystem::path destination(std::optional<std::size_t> incident) const;
};

}  // namespace post
}  // namespace fem
