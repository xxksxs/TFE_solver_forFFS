#pragma once

#include "bpfem/core/SimulationConfig.hpp"
#include "bpfem/fem/EdgeTopology.hpp"
#include "bpfem/sweep/ISweepStrategy.hpp"

namespace fem {
struct RunEnvironment;
struct RunReport;

// Members are destroyed in reverse order. Topology, modes, assembler and extractor
// refer to earlier members, so a prepared model must stay at its original address.
class SimulationModel final {
public:
    SimulationModel(const SimulationModel&) = delete;
    SimulationModel& operator=(const SimulationModel&) = delete;
    SimulationModel(SimulationModel&&) = delete;
    SimulationModel& operator=(SimulationModel&&) = delete;

    const ProjectDefinition project;
    const Mesh mesh;
    const EdgeTopology topology;
    PortModeSolver portModeSolver;
    FEMAssembler assembler;
    const ResultExtractor extractor;
    const int effectiveFieldOrder;
    const bool referenceTransform;
    std::vector<double> modeVoltages;
    std::vector<double> frequencies;

    sweep::SweepModel sweepModel() const & { return {project, assembler, portModeSolver, extractor}; }
    sweep::SweepModel sweepModel() const && = delete;

private:
    friend SimulationModel buildModel(Options&, const RunEnvironment&, RunReport&, Logger&);
    SimulationModel(ProjectDefinition&& inputProject, Mesh&& inputMesh, Options& options, bool transform,
                    bool requiresMatrix, const RunEnvironment& env, RunReport& report, Logger& log);
    void preparePorts(const Options& options, const RunReport& report, Logger& log);
    void prepareSweep(Options& options, const RunEnvironment& env, RunReport& report, Logger& log, bool requiresMatrix);
};

SimulationModel buildModel(Options& options, const RunEnvironment& env, RunReport& report, Logger& log);

}  // namespace fem
