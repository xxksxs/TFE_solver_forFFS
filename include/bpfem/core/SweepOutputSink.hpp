#pragma once

#include "bpfem/core/FullOrderMatrixSample.hpp"

#include <array>
#include <filesystem>
#include <map>
#include <memory>
#include <optional>
#include <string>

namespace fem {
class Logger;
namespace fastsweep {
struct FastSweepDiagnostics;
struct VectorFitModel;
struct WcaweBuildResult;
}

namespace sweep {

enum class VfSamples { Training, Probe, Validation };

struct SlopeObservation {
    std::vector<std::complex<double>> values;
    std::string status;
    double seconds = 0.0;
    std::string decision;
    std::optional<double> nextValueHz;
    double slopeCost = 0.0;
    double newValueCost = 0.0;
    double slopeScore = 0.0;
    double newValueScore = 0.0;
    double scoringSec = 0.0;
};

// All deliveries are synchronous and borrowed, including WCAWE's active basis.
// Implement only the optional records of interest. Throw to reject a delivery.
// Incident indices are zero-based. No incident denotes the aggregate report.
class SweepOutputSink {
public:
    virtual ~SweepOutputSink() = default;
    virtual void diagnostics(const fastsweep::FastSweepDiagnostics& data,
                             std::optional<std::size_t> incident = {}, Logger* log = nullptr) const = 0;
    virtual void legacyDiagnostics(const fastsweep::FastSweepDiagnostics& data, Logger& log) const {
        diagnostics(data, {}, &log);
    }
    virtual void basis(const fastsweep::WcaweBuildResult&,
                       std::optional<std::size_t> = {}, Logger* = nullptr) const {}
    virtual void samples(VfSamples, const std::vector<SParameterMatrixPoint>&, std::size_t) const {}
    virtual void fullOrder(const std::map<double, FullOrderMatrixSample>&,
                           const std::vector<double>&, const std::array<double, 3>&,
                           std::size_t, bool) const {}
    virtual void slopeObservations(const std::map<double, SlopeObservation>&, std::size_t) const {}
    virtual void frozenModel(const fastsweep::VectorFitModel&, const ProjectDefinition&) const {}
};

// Compatibility adapters implemented by post. An empty directory disables file output.
std::shared_ptr<const SweepOutputSink> directoryOutput(const std::filesystem::path& directory);
bool exportBasisConditionCsv(const std::filesystem::path& path, const fastsweep::WcaweBuildResult& build);

}  // namespace sweep
}  // namespace fem
