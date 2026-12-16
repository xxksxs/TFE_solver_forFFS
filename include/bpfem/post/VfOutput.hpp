#pragma once

#include "bpfem/core/VectorFitModel.hpp"
#include "bpfem/core/SweepOutputSink.hpp"

#include <array>
#include <filesystem>
#include <map>
#include <optional>
#include <string>

namespace fem::post {

using SlopeObservation = sweep::SlopeObservation;

class VfOutput {
public:
    using Samples = sweep::VfSamples;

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
