#pragma once

#include "bpfem/core/VectorFitModel.hpp"
#include "bpfem/core/FullOrderMatrixSample.hpp"

#include <array>
#include <filesystem>
#include <map>
#include <optional>
#include <string>

namespace fem::post {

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

class VfOutput {
public:
    enum class Samples { Training, Probe, Validation };

    static void writeSamples(const std::filesystem::path& directory, Samples kind,
                             const std::vector<SParameterMatrixPoint>& data, std::size_t ports);
    static void writeFullOrder(const std::filesystem::path& directory,
                               const std::map<double, sweep::FullOrderMatrixSample>& samples,
                               const std::vector<double>& frequencies, const std::array<double, 3>& steps,
                               std::size_t ports, bool derivatives);
    static void writeSlopeObservations(const std::filesystem::path& directory,
                                       const std::map<double, SlopeObservation>& observations,
                                       std::size_t ports);
    static void writeFrozenModel(const std::filesystem::path& directory,
                                 const fastsweep::VectorFitModel& model, const ProjectDefinition& project);
};

}  // namespace fem::post
