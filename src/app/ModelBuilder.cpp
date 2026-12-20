#include "ModelBuilder.hpp"

#include "bpfem/core/RunEnvironment.hpp"
#include "bpfem/core/RunReport.hpp"
#include "bpfem/core/Utilities.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"
#include "bpfem/io/AEDTParser.hpp"
#include "bpfem/io/NGMeshParser.hpp"
#include "bpfem/io/PortFaceResolver.hpp"

#include <algorithm>
#include <cmath>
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

bool hasReferenceTransform(const PortDefinition& port) {
    return port.parameters.deembedDistanceMeters != 0.0 || port.parameters.targetReferenceOhm.has_value();
}

}  // namespace

SimulationModel buildModel(Options& options, const RunEnvironment& env, RunReport& report, Logger& log) {
    // -------------------- Project import --------------------
    log.phase("Project import");
    log.info("Reading AEDT project: " + options.aedt.u8string());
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

    log.info("Reading NGMesh: " + options.mesh.u8string());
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
    report.problem = ProblemSize{mesh.pointsById.size(), mesh.tetrahedra.size(), mesh.surfaceTriangles.size(),
        topology.geometricEdgeCount(), topology.edgeCount(), topology.localDofCount(),
        project.ports.size(), effectiveFieldOrder};
    preparePorts(options, report, log);
    prepareSweep(options, env, report, log, requiresMatrix);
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
    } else {
        for (const auto& port : project.ports) {
            const auto& mode = portModeSolver.solve(port.faceId);
            if (powerNormalizationFactor(mode, lowestFrequency) <= 0.0) {
                log.warn("Legacy port " + std::to_string(port.id)
                    + " has no propagating power wave at the lower end of the sweep. "
                      "Zero placeholders at or below cutoff are not normalized S parameters.");
            }
        }
    }
}

}  // namespace fem
