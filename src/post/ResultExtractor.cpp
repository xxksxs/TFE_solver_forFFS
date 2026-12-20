#include "bpfem/post/ResultExtractor.hpp"

#include "bpfem/core/Constants.hpp"

#include <cmath>
#include <stdexcept>
#include <string>
#include <unordered_set>

namespace fem {

ResultExtractor::ResultExtractor(const ProjectDefinition& project, const PortModeSolver& portModeSolver)
    : project_(project), portModeSolver_(portModeSolver) {}

void ResultExtractor::validatePortExcitation(const ProjectDefinition& project) {
    if (project.ports.empty()) {
        throw std::runtime_error("S11/S21 requires positive-power excitation on the first port, but no wave ports were found");
    }
    const auto& input = project.ports.front();
    if (!input.excited || !std::isfinite(input.magnitudeW) || input.magnitudeW <= 0.0) {
        throw std::runtime_error("S11/S21 requires positive finite incident power on the first port (AEDT ID "
            + std::to_string(input.id) + ")");
    }
    if (!std::isfinite(input.phaseDeg)) {
        throw std::runtime_error("S11/S21 requires a finite incident phase on the first port (AEDT ID "
            + std::to_string(input.id) + ")");
    }
    for (std::size_t i = 1; i < project.ports.size(); ++i) {
        const auto& port = project.ports[i];
        if (!std::isfinite(port.magnitudeW) || port.magnitudeW < 0.0) {
            throw std::runtime_error("Invalid incident power on AEDT port " + std::to_string(port.id));
        }
        if (!std::isfinite(port.phaseDeg)) {
            throw std::runtime_error("Invalid incident phase on AEDT port " + std::to_string(port.id));
        }
        if (port.excited && port.magnitudeW > 0.0) {
            throw std::runtime_error("S11/S21 accepts positive incident power on the first port only. AEDT ports "
                + std::to_string(input.id) + " and " + std::to_string(port.id) + " are both excited");
        }
    }
}

void ResultExtractor::validateMatrixPorts(const std::vector<double>& frequencies, bool allowEvanescentTfe) const {
    if (project_.ports.empty() || frequencies.empty()) {
        throw std::runtime_error("S matrix requires wave ports and at least one frequency");
    }
    std::unordered_set<int> ids;
    std::unordered_set<int> faces;
    for (const auto& port : project_.ports) {
        const auto label = "S matrix port AEDT ID " + std::to_string(port.id);
        if (port.id < 0 || !ids.insert(port.id).second) {
            throw std::runtime_error(label + " has an invalid or duplicate ID");
        }
        if (port.faceId < 0 || !faces.insert(port.faceId).second) {
            throw std::runtime_error(label + " has an invalid or duplicate mesh face");
        }
        const auto* multi = portModeSolver_.multiMode(port.faceId);
        if (port.modes != 1 || (multi && (multi->modes.empty() ||
            (multi->modes.size() != 1 && !allowEvanescentTfe)))) {
            throw std::runtime_error(label + (allowEvanescentTfe
                ? " requires exactly one signal mode" : " requires exactly one retained mode"));
        }
        if (multi && allowEvanescentTfe) {
            if (multi->excitationModeIndex != 0) throw std::runtime_error(label + " requires the dominant signal mode");
            for (std::size_t k = 1; k < multi->modes.size(); ++k) {
                const auto cutoff = multi->modes[k].cutoffFrequencyHz();
                for (double f : frequencies) {
                    if (!(f < cutoff)) {
                        throw std::runtime_error(label + " requires every additional TFE mode to remain below cutoff");
                    }
                }
            }
        }
        const auto& mode = portModeSolver_.solve(port.faceId);
        if (mode.couplingWeights.empty()) {
            throw std::runtime_error(label + " has no mode coupling");
        }
        for (double frequency : frequencies) {
            const double norm = powerNormalizationFactor(mode, frequency);
            if (!std::isfinite(norm) || norm <= 0.0) {
                throw std::runtime_error(label + " has no propagating power-wave normalization at "
                                         + std::to_string(frequency) + " Hz");
            }
        }
    }
}

std::vector<std::complex<double>> ResultExtractor::extractMatrixColumn(
    double frequencyHz, std::size_t incidentPort,
    const std::vector<std::complex<double>>& edgeDofs) const {
    std::vector<std::complex<double>> projections;
    projections.reserve(project_.ports.size());
    for (const auto& port : project_.ports) {
        projections.push_back(portProjection(edgeDofs, port.faceId));
    }
    return extractMatrixColumnFromProjections(frequencyHz, incidentPort, projections);
}

std::vector<std::complex<double>> ResultExtractor::extractMatrixColumnFromProjections(
    double frequencyHz, std::size_t incidentPort,
    const std::vector<std::complex<double>>& projections) const {
    if (projections.size() != project_.ports.size() || incidentPort >= projections.size()) {
        throw std::invalid_argument("S matrix column has an invalid port index or projection count");
    }
    std::vector<std::complex<double>> column;
    column.reserve(projections.size());
    for (std::size_t i = 0; i < projections.size(); ++i) {
        const auto& port = project_.ports[i];
        const double norm = powerNormalizationFactor(portModeSolver_.solve(port.faceId), frequencyHz);
        if (!std::isfinite(norm) || norm <= 0.0) {
            throw std::runtime_error("S matrix receive channel cannot be normalized for AEDT ID "
                                     + std::to_string(port.id));
        }
        const auto value = projections[i] / norm - (i == incidentPort ? 1.0 : 0.0);
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) {
            throw std::runtime_error("S matrix column contains a non-finite scattering coefficient");
        }
        column.push_back(value);
    }
    return column;
}

SParameterPoint ResultExtractor::extract(double frequencyHz, const std::vector<std::complex<double>>& edgeDofs) const {
    if (project_.ports.size() < 2) {
        SParameterPoint sp;
        sp.frequencyHz = frequencyHz;
        return sp;
    }
    return extractFromPortProjections(frequencyHz,
        portProjection(edgeDofs, project_.ports[0].faceId),
        portProjection(edgeDofs, project_.ports[1].faceId));
}

SParameterPoint ResultExtractor::extractFromPortProjections(double frequencyHz,
                                                           std::complex<double> inputProjection,
                                                           std::complex<double> outputProjection) const {
    SParameterPoint sp;
    sp.frequencyHz = frequencyHz;
    if (project_.ports.size() < 2) {
        sp.s11 = 0.0;
        sp.s21 = 0.0;
        return sp;
    }
    const auto& mIn = portModeSolver_.solve(project_.ports[0].faceId);
    const auto& mOut = portModeSolver_.solve(project_.ports[1].faceId);
    const double sIn = powerNormalizationFactor(mIn, frequencyHz);
    const double sOut = powerNormalizationFactor(mOut, frequencyHz);
    return extractFromPortProjections(frequencyHz, inputProjection, outputProjection, sIn, sOut);
}

SParameterPoint ResultExtractor::extractFromPortProjections(double frequencyHz,
                                                           std::complex<double> inputProjection,
                                                           std::complex<double> outputProjection,
                                                           double sIn, double sOut) const {
    SParameterPoint sp;
    sp.frequencyHz = frequencyHz;
    if (!std::isfinite(sIn) || !std::isfinite(sOut)
        || !std::isfinite(inputProjection.real()) || !std::isfinite(inputProjection.imag())
        || !std::isfinite(outputProjection.real()) || !std::isfinite(outputProjection.imag())) {
        throw std::invalid_argument("Legacy S extraction requires finite normalizations and projections");
    }
    if (project_.ports.size() < 2 || sIn <= 0.0) {
        sp.s11 = 0.0;
        sp.s21 = 0.0;
        return sp;
    }
    const std::complex<double> bIn = inputProjection / sIn;
    const std::complex<double> bOut = (sOut > 0.0)
        ? outputProjection / sOut
        : std::complex<double>(0.0, 0.0);
    const std::complex<double> incident = project_.ports[0].excited
        ? std::polar(std::sqrt(std::max(project_.ports[0].magnitudeW, 0.0)), project_.ports[0].phaseDeg * pi / 180.0)
        : std::complex<double>(1.0, 0.0);
    sp.s11 = incident == std::complex<double>(0.0, 0.0) ? 0.0 : (bIn - incident) / incident;
    sp.s21 = incident == std::complex<double>(0.0, 0.0) ? 0.0 : bOut / incident;
    if (!std::isfinite(sp.s11.real()) || !std::isfinite(sp.s11.imag())
        || !std::isfinite(sp.s21.real()) || !std::isfinite(sp.s21.imag())) {
        throw std::runtime_error("Legacy output contains a non-finite scattering coefficient");
    }
    return sp;
}

std::complex<double> ResultExtractor::portProjection(const std::vector<std::complex<double>>& edgeDofs, int faceId) const {
    const auto& mode = portModeSolver_.solve(faceId).couplingWeights;
    if (mode.empty()) {
        return 0.0;
    }
    std::complex<double> sum = 0.0;
    for (const auto& [edgeIndex, value] : mode) {
        if (edgeIndex < 0 || static_cast<std::size_t>(edgeIndex) >= edgeDofs.size()) {
            throw std::invalid_argument("Port face " + std::to_string(faceId)
                + " references unavailable field DOF " + std::to_string(edgeIndex));
        }
        sum += edgeDofs[static_cast<std::size_t>(edgeIndex)] * value;
    }
    if (!std::isfinite(sum.real()) || !std::isfinite(sum.imag())) {
        throw std::runtime_error("Non-finite field projection on port face " + std::to_string(faceId));
    }
    return sum;
}

}  // namespace fem
