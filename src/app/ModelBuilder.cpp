#include "ModelBuilder.hpp"

#include "bpfem/apm/AnalyticPortBuilder.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/RunEnvironment.hpp"
#include "bpfem/core/RunReport.hpp"
#include "bpfem/core/Utilities.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"
#include "bpfem/io/AEDTParser.hpp"
#include "bpfem/io/NGMeshParser.hpp"
#include "bpfem/io/PortFaceResolver.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <set>
#include <stdexcept>
#include <utility>

namespace fem {
namespace {

bool supportsDefaultMatrix(const ProjectDefinition& project, const PortModeSolver& modes,
                           const std::vector<double>& frequencies) {
    if (project.ports.empty() || frequencies.empty()) return false;
    const double lowestFrequency = *std::min_element(frequencies.begin(), frequencies.end());
    return std::all_of(project.ports.begin(), project.ports.end(), [&](const auto& port) {
        const auto* multi = modes.multiMode(port.faceId);
        if (port.modes != 1 || (multi && multi->modes.size() != 1)) return false;
        const double normalization = powerNormalizationFactor(modes.solve(port.faceId), lowestFrequency);
        return std::isfinite(normalization) && normalization > 0.0;
    });
}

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
    const bool attached = ids[0] >= 0 || ids[1] >= 0;
    const InputPortLine* evidence = nullptr;
    if (attached) {
        if (!pairing) return std::nullopt;
        const auto found = pairing->portLines.find(port.id);
        if (found == pairing->portLines.end()) return std::nullopt;
        evidence = &found->second;
        if ((ids[0] >= 0 && ids[0] != evidence->startEdgeId)
            || (ids[1] >= 0 && ids[1] != evidence->endEdgeId)) {
            throw std::runtime_error("Input pairing CAD edges do not match the AEDT integration line on port "
                                     + std::to_string(port.id));
        }
    }
    auto value = [&](const std::string& token) {
        return parseEngineeringValue(token, EngineeringQuantity::Length, 1.0 / mesh.userUnitsPerMeter);
    };
    std::array<Vec3, 2> line;
    for (std::size_t point = 0; point < line.size(); ++point) {
        if (ids[point] >= 0) {
            line[point] = point == 0 ? evidence->startMeters : evidence->endMeters;
            continue;
        }
        const auto& xyz = port.parameters.integrationCoordinates;
        line[point] = {value(xyz[3 * point]), value(xyz[3 * point + 1]), value(xyz[3 * point + 2])};
    }
    return line;
}

bool hasReferenceTransform(const PortDefinition& port) {
    return port.parameters.deembedDistanceMeters != 0.0 || port.parameters.targetReferenceOhm.has_value();
}

}  // namespace

SimulationModel buildModel(Options& options, const RunEnvironment& env, RunReport& report, Logger& log) {
    // -------------------- Project import --------------------
    log.phase("Project import");
    log.info("Reading AEDT project: " + options.aedt.string());
    const AEDTParser aedt;
    const auto& pairing = report.inputPairing;
    ProjectDefinition project = pairing ? aedt.parse(options.aedt, pairing->design, pairing->setup, pairing->sweep)
                                        : aedt.parse(options.aedt);
    if (pairing) {
        const auto& band = project.sweep;
        if (std::abs(band.startHz - pairing->startHz) > 1.0e-12 * band.startHz
            || std::abs(band.endHz - pairing->endHz) > 1.0e-12 * band.endHz) {
            throw std::runtime_error("Input pairing frequency band differs from the selected AEDT sweep");
        }
    }
    log.info("Materials: " + std::to_string(project.materials.size()));
    log.info("Driven-modal ports: " + std::to_string(project.ports.size()));
    log.info("Sweep: " + std::to_string(project.sweep.startHz / 1.0e9) + " GHz to " + std::to_string(project.sweep.endHz / 1.0e9) + " GHz, " + std::to_string(project.sweep.count) + " points");

    log.info("Reading NGMesh: " + options.mesh.string());
    Mesh mesh = NGMeshParser{}.parse(options.mesh);
    verifyRunInputs(report, options);
    PortFaceResolver::resolve(project, mesh);
    const auto removed = NGMeshParser::retainVolumeSurfaces(mesh, project);
    if (removed != 0) {
        log.warn("Discarded surface triangles between background and excluded PEC: " + std::to_string(removed));
    }
    log.info("Mesh points: " + std::to_string(mesh.pointsById.size()));
    log.info("Surface triangles: " + std::to_string(mesh.surfaceTriangles.size()));
    log.info("Tetrahedra: " + std::to_string(mesh.tetrahedra.size()));
    verifyBodyMaterialAssignments(mesh, project);
    if (options.sweepStrategy == SweepStrategy::Vf) {
        std::set<int> activeBodies;
        for (const auto& tet : mesh.tetrahedra) activeBodies.insert(tet.bodyId);
        for (const int body : activeBodies) {
            const auto material = resolveBodyMaterial(mesh, project, body);
            if (material.conductivity != 0.0 || material.dielectricLossTangent != 0.0
                || material.magneticLossTangent != 0.0) {
                throw std::runtime_error("VF requires lossless active mesh materials: " + material.name);
            }
        }
    }
    const bool direct = options.sweepStrategy == SweepStrategy::Direct;
    const bool singlePortDirect = direct && project.ports.size() == 1;
    const bool referenceTransform = std::any_of(project.ports.begin(), project.ports.end(), hasReferenceTransform);
    if ((!options.vfDiagnostic.empty() || (!options.vfSlope.empty() && options.vfSlope != "off")) && referenceTransform) {
        throw std::runtime_error("VF diagnostics and slopes require native port reference planes and normalization");
    }
    const bool containsLumped = std::any_of(project.ports.begin(), project.ports.end(),
        [](const PortDefinition& port) { return port.parameters.lumpedResistanceOhm.has_value(); });
    if (containsLumped && !direct && options.sweepStrategy != SweepStrategy::Wcawe
        && (options.sweepStrategy != SweepStrategy::Mgawe
            || options.mgaweAdaptive || options.mgaweAdaptiveTrueResidual || options.mgawe2001)) {
        throw std::runtime_error("Driven Modal lumped ports require Direct, WCAWE or fixed MGAWE");
    }
    const bool requiresMatrix = containsLumped || referenceTransform;
    if (options.modalTfe && (containsLumped || referenceTransform)) {
        throw std::runtime_error("Modal TFE requires wave ports at their native modal reference planes and impedances");
    }
    if (!options.fullSMatrix && !options.preferFullSMatrix) {
        if (requiresMatrix) {
            throw std::runtime_error("Lumped ports and port reference transformations require S-matrix output");
        }
        if (singlePortDirect) {
            throw std::runtime_error("Direct legacy output requires at least two ports. Use --s-output matrix for one port.");
        }
        if (options.fieldIncidentChannel) {
            throw std::runtime_error("--field-incident requires the S-matrix output path");
        }
        ResultExtractor::validatePortExcitation(project);
    }
    for (const auto& port : project.ports) {
        const std::string source = port.objectId >= 0
            ? "sheet object " + std::to_string(port.objectId)
            : "direct face";
        log.info("Wave port " + std::to_string(port.id)
                 + ": " + source + " -> mesh face " + std::to_string(port.faceId));
    }

    // -------------------- Frequency-domain solve setup --------------------
    log.phase("Frequency-domain solve");
    return SimulationModel(std::move(project), std::move(mesh), options, referenceTransform, requiresMatrix,
                           env, report, log);
}

SimulationModel::SimulationModel(ProjectDefinition&& inputProject, Mesh&& inputMesh, Options& options,
                                 bool transform, bool requiresMatrix, const RunEnvironment& env,
                                 RunReport& report, Logger& log)
    : project(std::move(inputProject)), mesh(std::move(inputMesh)), topology(mesh, options.basisOrder),
      portModeSolver(mesh, topology), assembler(mesh, project, topology, portModeSolver),
      extractor(project, portModeSolver),
      effectiveFieldOrder(options.fieldOutputOrder > 0 ? options.fieldOutputOrder : std::max(1, options.basisOrder + 1)),
      referenceTransform(transform), modeVoltages(project.ports.size(), 0.0) {
    log.info("Nedelec basis order: " + std::to_string(options.basisOrder));
    log.info("Field output order: " + std::to_string(effectiveFieldOrder));
    log.info("Nedelec unknowns: " + std::to_string(topology.edgeCount()));
    log.info("Geometric edges: " + std::to_string(topology.geometricEdgeCount()));
    log.info("Local basis functions per tetrahedron: " + std::to_string(topology.localDofCount()));
    preparePorts(options, report, log);
    prepareSweep(options, env, report, log, requiresMatrix);
}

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
    std::string portMethodName;
    switch (options.portMethod) {
        case PortMethod::Transfinite:
            portMethodName = "transfinite (TFE numerical eigenmodes, "
                             + std::to_string(options.tfeModesPerPort) + " modes/port)";
            break;
        case PortMethod::Analytic:
            portMethodName = "analytic (TE10 closed-form, rectangular only)";
            break;
        case PortMethod::Numerical:
        default:
            portMethodName = "numerical (2D H(curl) port eigensolve, dominant mode)";
            break;
    }
    log.info("Port-mode method: " + portMethodName);
    if (options.modalTfe) log.info("Explicit TFE trace replacement, equation (6.139)");
    std::vector<PortMode> terminationModes;
    if (options.portMethod == PortMethod::Numerical) {
        // Solve the port eigenproblem once, including the outgoing
        // termination modes when requested.
        apm::AnalyticPortBuilder rectDetector(mesh, topology);
        for (const auto& port : project.ports) {
            if (port.parameters.lumpedResistanceOhm) continue;
            if (options.wavePortExtraModes > 0) {
                if (port.modes != 1) {
                    throw std::runtime_error("--wave-port-extra-modes requires one signal mode on AEDT port "
                                             + std::to_string(port.id));
                }
                const int requested = options.wavePortExtraModes + 1;
                auto modes = portModeSolver.computeMultiMode(port.faceId, requested);
                if (modes.modes.size() != static_cast<std::size_t>(requested)) {
                    throw std::runtime_error("Not enough numerical TE modes on AEDT port " + std::to_string(port.id)
                                             + " for --wave-port-extra-modes");
                }
                portModeSolver.setPrecomputed(port.faceId, std::move(modes.modes.front()));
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
            const auto& mode = portModeSolver.solve(port.faceId);
            log.info("Port face " + std::to_string(port.faceId) + " numerical mode: k_c^2="
                     + std::to_string(mode.cutoffWavenumberSquared)
                     + " (k_c=" + std::to_string(std::sqrt(mode.cutoffWavenumberSquared))
                     + " rad/m)");
        }
        if (options.wavePortExtraModes > 0 && terminationModes.empty()) {
            throw std::runtime_error("--wave-port-extra-modes requires at least one wave port");
        }
    } else if (options.portMethod == PortMethod::Analytic) {
        apm::AnalyticPortBuilder apmBuilder(mesh, topology);
        for (const auto& port : project.ports) {
            if (port.parameters.lumpedResistanceOhm) continue;
            const auto geo = apmBuilder.detectRectangular(port.faceId);
            if (!geo.valid) {
                throw std::runtime_error("--port-method analytic: face " + std::to_string(port.faceId) + " is not a recognizable rectangular port");
            }
            log.info("Port face " + std::to_string(port.faceId) + " rectangular dimensions: a="
                     + std::to_string(geo.a * 1.0e3) + " mm, b="
                     + std::to_string(geo.b * 1.0e3) + " mm");
            portModeSolver.setPrecomputed(port.faceId, apmBuilder.build(port.faceId));
        }
    } else {  // PortMethod::Transfinite
        tfe::TfeOptions tfeOpts;
        tfeOpts.modesPerPort = options.tfeModesPerPort;
        tfe::TransfiniteElementBuilder tfeBuilder(mesh, topology, portModeSolver, tfeOpts);
        for (const auto& port : project.ports) {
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
            portModeSolver.setMultiMode(port.faceId, std::move(multi));
        }
    }
    for (std::size_t i = 0; i < project.ports.size(); ++i) {
        const auto& port = project.ports[i];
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

void SimulationModel::prepareSweep(Options& options, const RunEnvironment& env, RunReport& report, Logger& log,
                                   bool requiresMatrix) {
    const bool direct = options.sweepStrategy == SweepStrategy::Direct;
    const bool singlePortDirect = direct && project.ports.size() == 1;
    frequencies = options.vfDiagnostic.empty()
        ? buildFrequencies(project.sweep, options.maxSweepPoints, options.sweepPoints)
        : options.vfDiagnosticFrequenciesHz;
    if (!options.vfDiagnostic.empty()) {
        std::sort(frequencies.begin(), frequencies.end());
        if (frequencies.front() < project.sweep.startHz || frequencies.back() > project.sweep.endHz) {
            throw std::runtime_error("VF diagnostic frequency is outside the AEDT sweep band");
        }
    }
    const double lowestFrequency = *std::min_element(frequencies.begin(), frequencies.end());
    for (const auto& port : project.ports) {
        const auto& mode = portModeSolver.solve(port.faceId);
        if ((mode.relativePermittivity != 1.0 || mode.relativePermeability != 1.0)
            && powerNormalizationFactor(mode, lowestFrequency) <= 0.0) {
            throw std::runtime_error("Uniformly filled wave port AEDT ID " + std::to_string(port.id)
                + " requires the retained mode to propagate over the whole sweep");
        }
    }
    if (options.preferFullSMatrix) {
        // Mandatory Direct matrix requests must reach full port validation, never silently fall back.
        const bool requireDirectMatrix = direct
            && (singlePortDirect || requiresMatrix || options.fieldIncidentChannel.has_value());
        options.fullSMatrix = options.modalTfe || requireDirectMatrix || supportsDefaultMatrix(project, portModeSolver, frequencies);
        if (!options.fullSMatrix) {
            if ((!direct && options.matrixFieldsRequested) || requiresMatrix) {
                throw std::runtime_error("Requested field output requires a supported S-matrix port configuration. "
                    "Use --s-output legacy to request legacy fields explicitly.");
            }
            ResultExtractor::validatePortExcitation(project);
            log.info("Using legacy S11/S21 output outside the supported matrix port configuration");
        }
    }
    if (options.fullSMatrix) {
        options.writeAllFields = options.matrixFieldsRequested && options.writeAllFields;
        report.options.clear();
        fillReportFromEnvironment(report, env, options);
        extractor.validateMatrixPorts(frequencies, options.modalTfe);
        if (static_cast<std::size_t>(options.fieldIncidentChannel.value_or(1)) > project.ports.size()) {
            throw std::runtime_error("--field-incident exceeds the number of S-matrix channels");
        }
        log.info("Using the complete S matrix for this single-mode sweep");
        for (std::size_t i = 0; i < project.ports.size(); ++i) {
            const auto& port = project.ports[i];
            const auto& mode = portModeSolver.solve(port.faceId);
            const auto& parameters = port.parameters;
            report.sMatrixPorts.push_back({port.id, port.name, port.faceId, mode.cutoffFrequencyHz(),
                parameters.lumpedResistanceOhm, modeVoltages[i] != 0.0,
                parameters.deembedDistanceMeters, parameters.targetReferenceOhm});
        }
    }
}

}  // namespace fem
