#pragma once

#include "bpfem/core/Logger.hpp"
#include "bpfem/core/RunReport.hpp"
#include "bpfem/core/SimulationConfig.hpp"
#include "bpfem/core/Types.hpp"

#include <chrono>
#include <exception>
#include <filesystem>
#include <vector>

namespace fem {
class SimulationModel;
namespace sweep { struct SweepResult; }

class RunPublisher {
public:
    explicit RunPublisher(std::ostream& console) : log(console) {}

    Logger log;
    RunReport report;
    void begin(Options& options);
    void writeResults(const Options& options, const SimulationModel& model, const sweep::SweepResult& swept);
    void complete(const Options& options);
    void fail(const std::exception& error);

private:
    void recordResources();

    std::filesystem::path outputRoot;
    std::filesystem::path activeDirectory;
    const std::chrono::steady_clock::time_point runStart = std::chrono::steady_clock::now();
};

}  // namespace fem
