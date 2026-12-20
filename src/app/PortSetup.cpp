#include "ModelBuilder.hpp"

#include "bpfem/apm/AnalyticPortBuilder.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/RunReport.hpp"
#include "bpfem/core/Utilities.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"
#include "bpfem/io/PortFaceResolver.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>

namespace fem {
namespace {

void configurePortMaterials(const Mesh& mesh, const ProjectDefinition& project,
                            const Options& options, const PortModeSolver& modes) {
    const auto adjacent = PortFaceResolver::adjacentVolumeBodies(project, mesh);
    for (std::size_t index = 0; index < adjacent.size(); ++index) {
        const auto& port = project.ports[index];
        if (port.parameters.lumpedResistanceOhm) continue;
        const auto description = "Wave port AEDT ID " + std::to_string(port.id);
        const auto& bodies = adjacent[index];
        const auto first = resolveBodyMaterial(mesh, project, *bodies.begin());
        for (int body : bodies) {
            const auto material = resolveBodyMaterial(mesh, project, body);
            if (material.conductivity != 0.0 || material.dielectricLossTangent != 0.0
                || material.magneticLossTangent != 0.0) {
                throw std::runtime_error(description + " has a lossy cross-section material: " + material.name);
            }
            if (material.relativePermittivity != first.relativePermittivity
                || material.relativePermeability != first.relativePermeability) {
                throw std::runtime_error(description + " has a mixed-material cross-section");
            }
        }
        if (first.relativePermittivity == 1.0 && first.relativePermeability == 1.0) continue;
        if ((!options.modalTfe && options.sweepStrategy != SweepStrategy::Direct && options.sweepStrategy != SweepStrategy::Wcawe)
            || port.modes != 1
            || (!options.modalTfe && options.portMethod == PortMethod::Transfinite && options.tfeModesPerPort != 1)) {
            throw std::runtime_error(description + " with uniform material filling requires one mode and Direct or WCAWE, or modal TFE");
        }
        modes.setUniformMaterial(port.faceId, first.relativePermittivity, first.relativePermeability);
    }
}

std::optional<std::array<Vec3, 2>> integrationLineCoordinates(
    const PortDefinition& port, const Mesh& mesh, const std::optional<InputPairingReport>& pairing) {
    if (!port.parameters.usesIntegrationLine) return std::nullopt;
    const auto& ids = port.parameters.integrationEdgeIds;
    std::array<Vec3, 2> line;
    if (ids[0] >= 0 || ids[1] >= 0) {
        if (!pairing) return std::nullopt;
        const auto found = pairing->portLines.find(port.id);
        if (found == pairing->portLines.end()) return std::nullopt;
        const auto& evidence = found->second;
        if ((ids[0] >= 0 && ids[0] != evidence.startEdgeId)
            || (ids[1] >= 0 && ids[1] != evidence.endEdgeId)) {
            throw std::runtime_error("Input pairing CAD edges do not match the AEDT integration line on port "
                                     + std::to_string(port.id));
        }
        line = {evidence.startMeters, evidence.endMeters};
    }
    auto value = [&](const std::string& token) {
        return parseEngineeringValue(token, EngineeringQuantity::Length, 1.0 / mesh.userUnitsPerMeter);
    };
    for (std::size_t point = 0; point < line.size(); ++point) {
        if (ids[point] >= 0) continue;
        const auto& xyz = port.parameters.integrationCoordinates;
        line[point] = {value(xyz[3 * point]), value(xyz[3 * point + 1]), value(xyz[3 * point + 2])};
    }
    return line;
}

std::vector<PortMode> prepareNumerical(const SimulationModel& model, const Options& options, Logger& log) {
    std::vector<PortMode> terminationModes;
    // Solve the port eigenproblem once, including the outgoing
    // termination modes when requested.
    apm::AnalyticPortBuilder rectDetector(model.mesh, model.topology);
    for (const auto& port : model.project.ports) {
        if (port.parameters.lumpedResistanceOhm) continue;
        if (options.wavePortExtraModes > 0) {
            if (port.modes != 1) {
                throw std::runtime_error("--wave-port-extra-modes requires one signal mode on AEDT port "
                                         + std::to_string(port.id));
            }
            const int requested = options.wavePortExtraModes + 1;
            auto modes = model.portModeSolver.computeMultiMode(port.faceId, requested);
            if (modes.modes.size() != static_cast<std::size_t>(requested)) {
                throw std::runtime_error("Not enough numerical TE modes on AEDT port " + std::to_string(port.id)
                                         + " for --wave-port-extra-modes");
            }
            model.portModeSolver.setPrecomputed(port.faceId, std::move(modes.modes.front()));
            for (std::size_t i = 1; i < modes.modes.size(); ++i) {
                auto& termination = modes.modes[i];
                log.info("Wave port AEDT ID " + std::to_string(port.id)
                         + " undriven TE termination " + std::to_string(i)
                         + " cutoff Hz=" + std::to_string(termination.cutoffFrequencyHz()));
                terminationModes.push_back(std::move(termination));
            }
        }
        const auto geo = rectDetector.detectRectangular(port.faceId);
        if (geo.valid) {
            log.info("Port face " + std::to_string(port.faceId)
                     + " rectangular dimensions (informational): a="
                     + std::to_string(geo.a * 1.0e3) + " mm, b="
                     + std::to_string(geo.b * 1.0e3) + " mm");
        } else {
            log.info("Port face " + std::to_string(port.faceId)
                     + " non-rectangular cross section; numerical eigensolve still applies");
        }
        const auto& mode = model.portModeSolver.solve(port.faceId);
        log.info("Port face " + std::to_string(port.faceId) + " numerical mode: k_c^2="
                 + std::to_string(mode.cutoffWavenumberSquared)
                 + " (k_c=" + std::to_string(std::sqrt(mode.cutoffWavenumberSquared))
                 + " rad/m)");
    }
    if (options.wavePortExtraModes > 0 && terminationModes.empty()) {
        throw std::runtime_error("--wave-port-extra-modes requires at least one wave port");
    }
    return terminationModes;
}

void prepareAnalytic(const SimulationModel& model, Logger& log) {
    apm::AnalyticPortBuilder apmBuilder(model.mesh, model.topology);
    for (const auto& port : model.project.ports) {
        if (port.parameters.lumpedResistanceOhm) continue;
        const auto geo = apmBuilder.detectRectangular(port.faceId);
        if (!geo.valid) {
            throw std::runtime_error("--port-method analytic: face " + std::to_string(port.faceId) + " is not a recognizable rectangular port");
        }
        log.info("Port face " + std::to_string(port.faceId) + " rectangular dimensions: a="
                 + std::to_string(geo.a * 1.0e3) + " mm, b="
                 + std::to_string(geo.b * 1.0e3) + " mm");
        model.portModeSolver.setPrecomputed(port.faceId, apmBuilder.build(port.faceId));
    }
}

void prepareTransfinite(const SimulationModel& model, const Options& options, Logger& log) {
    tfe::TfeOptions tfeOpts;
    tfeOpts.modesPerPort = options.tfeModesPerPort;
    tfe::TransfiniteElementBuilder tfeBuilder(model.mesh, model.topology, model.portModeSolver, tfeOpts);
    for (const auto& port : model.project.ports) {
        if (port.parameters.lumpedResistanceOhm) continue;
        const auto geo = tfeBuilder.detectRectangular(port.faceId);
        if (geo.valid) {
            log.info("Port face " + std::to_string(port.faceId) + " rectangular dimensions (informational): a="
                     + std::to_string(geo.a * 1.0e3) + " mm, b="
                     + std::to_string(geo.b * 1.0e3) + " mm");
        } else {
            log.info("Port face " + std::to_string(port.faceId)
                     + " rectangular detection skipped; using numerical eigenmodes only");
        }
        MultiPortMode multi = tfeBuilder.build(port.faceId);
        if (options.modalTfe && multi.modes.size() != static_cast<std::size_t>(options.tfeModesPerPort)) {
            throw std::runtime_error("Insufficient numerical TE modes for modal TFE on face " +
                                     std::to_string(port.faceId));
        }
        log.info("Port face " + std::to_string(port.faceId) + " TFE retained modes: "
                 + std::to_string(multi.modes.size()));
        for (std::size_t k = 0; k < multi.modes.size(); ++k) {
            log.info("  mode " + std::to_string(k) + ": k_c^2="
                     + std::to_string(multi.modes[k].cutoffWavenumberSquared)
                     + " (k_c=" + std::to_string(std::sqrt(multi.modes[k].cutoffWavenumberSquared))
                     + " rad/m)");
        }
        model.portModeSolver.setMultiMode(port.faceId, std::move(multi));
    }
}

}  // namespace

void SimulationModel::preparePorts(const Options& options, const RunReport& report, Logger& log) {
    configurePortMaterials(mesh, project, options, portModeSolver);
    std::vector<std::vector<std::pair<int, double>>> lineWeights(project.ports.size());
    for (std::size_t i = 0; i < project.ports.size(); ++i) {
        const auto& port = project.ports[i];
        const auto line = integrationLineCoordinates(port, mesh, report.inputPairing);
        if (line) {
            lineWeights[i] = portModeSolver.integrationLineWeights(port.faceId, (*line)[0], (*line)[1]);
        } else if (port.parameters.usesIntegrationLine) {
            if (port.parameters.lumpedResistanceOhm || port.parameters.targetReferenceOhm || report.inputPairing) {
                throw std::runtime_error("Missing verified CAD integration line on AEDT port "
                    + std::to_string(port.id) + ". Supply the matching --input-pairing geometry.");
            }
            log.warn("Missing CAD integration-line evidence on AEDT port " + std::to_string(port.id)
                + ". Using the solver's native mode polarity.");
        }
        if (port.parameters.lumpedResistanceOhm) {
            portModeSolver.setLumpedPort(port.faceId, lineWeights[i], *port.parameters.lumpedResistanceOhm);
        }
    }
    if (options.modalTfe) log.info("Explicit TFE trace replacement, equation (6.139)");
    std::vector<PortMode> terminationModes;
    switch (options.portMethod) {
        case PortMethod::Numerical:
            log.info("Port-mode method: numerical (2D H(curl) port eigensolve, dominant mode)");
            terminationModes = prepareNumerical(*this, options, log);
            break;
        case PortMethod::Analytic:
            log.info("Port-mode method: analytic (TE10 closed-form, rectangular only)");
            prepareAnalytic(*this, log);
            break;
        case PortMethod::Transfinite:
            log.info("Port-mode method: transfinite (TFE numerical eigenmodes, "
                     + std::to_string(options.tfeModesPerPort) + " modes/port)");
            prepareTransfinite(*this, options, log);
            break;
        default:
            throw std::invalid_argument("Unknown port-mode method");
    }
    for (std::size_t i = 0; i < project.ports.size(); ++i) {
        const auto& port = project.ports[i];
        // A missing discrete trace is different from an actual modal cutoff.
        // Reject it before automatic matrix selection could fall back to a
        // legacy zero right-hand side and claim a zero-residual solution.
        const auto& weights = portModeSolver.solve(port.faceId).couplingWeights;
        if (std::none_of(weights.begin(), weights.end(), [](const auto& entry) { return entry.second != 0.; })) {
            throw std::runtime_error("Driven-modal port AEDT ID " + std::to_string(port.id)
                + " has no mode coupling on face " + std::to_string(port.faceId)
                + ". Check the trace mesh and basis order.");
        }
        if (!port.parameters.lumpedResistanceOhm && !lineWeights[i].empty()) {
            portModeSolver.orientSingleMode(port.faceId, lineWeights[i], options.modalTfe);
            modeVoltages[i] = portModeSolver.modeVoltage(port.faceId, lineWeights[i]);
        }
        const auto& mode = portModeSolver.solve(port.faceId);
        log.info("Port face " + std::to_string(port.faceId) + " mode DOFs: " + std::to_string(mode.edgeDofs.size()));
    }
    const bool fullOrderPortBoundary = options.sweepStrategy == SweepStrategy::Direct
        || options.sweepStrategy == SweepStrategy::Vf;
    assembler.setBoundaryConditions({std::make_shared<bc::WavePortBC>(std::move(terminationModes), fullOrderPortBoundary)});
}

}  // namespace fem
