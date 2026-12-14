#include "bpfem/bc/WavePortBC.hpp"

#include "bpfem/core/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem::bc {

double wavePortAdmittance(double k0Squared, double cutoffSquared) {
    return std::sqrt(k0Squared > cutoffSquared ? k0Squared - cutoffSquared : k0Squared);
}

double wavePortAdmittance(double k0Squared, double cutoffSquared, const PortMode& mode) {
    if (k0Squared <= cutoffSquared
        && (mode.relativePermittivity != 1.0 || mode.relativePermeability != 1.0)) {
        throw std::runtime_error("Uniform-material wave port face " + std::to_string(mode.faceId)
            + " must be above cutoff");
    }
    return mode.boundaryAdmittanceScale() * wavePortAdmittance(k0Squared, cutoffSquared);
}

std::complex<double> unitPowerWavePortCoefficient(const PortMode& mode, double frequencyHz) {
    const double k0 = 2.0 * pi * frequencyHz / c0;
    const double norm = powerNormalizationFactor(mode, frequencyHz);
    const double admittance = wavePortAdmittance(k0 * k0, mode.effectiveCutoffWavenumberSquared(), mode);
    return {0.0, 2.0 * admittance * norm};
}

namespace {

std::complex<double> outgoingTeCoefficient(double k0Squared, const PortMode& mode) {
    const double delta = k0Squared - mode.effectiveCutoffWavenumberSquared();
    const double scale = mode.boundaryAdmittanceScale();
    // For the exp(+j omega t) convention, j beta is real below cutoff.
    return delta < 0.0 ? std::complex<double>{scale * std::sqrt(-delta), 0.0}
                       : std::complex<double>{0.0, scale * std::sqrt(delta)};
}

// Apply one mode of a port: rank-1 update on `matrix` plus optional
// incident-amplitude contribution on `rhs`.
void applyOneMode(SparseMatrix& matrix,
                  std::vector<std::complex<double>>& rhs,
                  const PortMode& portMode,
                  bool excited,
                  double magnitudeW,
                  double phaseDeg,
                  double frequencyHz,
                  const std::unordered_set<int>& constrainedDofs,
                  bool outgoing = false) {
    const auto& mode = portMode.couplingWeights;
    if (mode.empty()) {
        return;
    }
    const double k0 = 2.0 * pi * frequencyHz / c0;
    const double s = excited ? powerNormalizationFactor(portMode, frequencyHz) : 0.0;
    const std::complex<double> incident = (excited && s > 0.0)
        ? std::polar(std::sqrt(std::max(magnitudeW, 0.0)) * s, phaseDeg * pi / 180.0)
        : std::complex<double>(0.0, 0.0);
    const auto admittance = outgoing ? outgoingTeCoefficient(k0 * k0, portMode)
        : std::complex<double>{0.0, wavePortAdmittance(k0 * k0, portMode.effectiveCutoffWavenumberSquared(), portMode)};
    for (std::size_t rowIndex = 0; rowIndex < mode.size(); ++rowIndex) {
        const auto& [row, rowValue] = mode[rowIndex];
        if (constrainedDofs.count(row) != 0) {
            continue;
        }
        rhs[static_cast<std::size_t>(row)] += 2.0 * admittance * incident * rowValue;
        for (std::size_t colIndex = rowIndex; colIndex < mode.size(); ++colIndex) {
            const auto& [col, colValue] = mode[colIndex];
            if (constrainedDofs.count(col) != 0) {
                continue;
            }
            matrix.add(row, col, admittance * rowValue * colValue);
        }
    }
}

}  // namespace

WavePortBC::WavePortBC(std::vector<PortMode> terminationModes, bool outgoingHigherModes)
    : terminationModes_(std::move(terminationModes)), outgoingHigherModes_(outgoingHigherModes) {}

void WavePortBC::apply(SparseMatrix& matrix,
                       std::vector<std::complex<double>>& rhs,
                       const AssemblyContext& ctx) const {
    for (std::size_t portIndex = 0; portIndex < ctx.project.ports.size(); ++portIndex) {
        const auto& port = ctx.project.ports[portIndex];
        const bool excited = ctx.unitIncidentPort ? *ctx.unitIncidentPort == portIndex : port.excited;
        const double power = ctx.unitIncidentPort ? 1.0 : port.magnitudeW;
        const double phase = ctx.unitIncidentPort ? 0.0 : port.phaseDeg;
        // TFE multi-mode path: each analytic mode contributes a rank-1 port
        // operator. Only the excitation mode of an excited project port
        // carries an incident amplitude; the other modes terminate the field.
        if (const auto* multi = ctx.portModeSolver.multiMode(port.faceId); multi != nullptr) {
            for (std::size_t mIdx = 0; mIdx < multi->modes.size(); ++mIdx) {
                const bool primary = static_cast<int>(mIdx) == multi->excitationModeIndex;
                applyOneMode(matrix, rhs, multi->modes[mIdx], excited && primary,
                             power, phase, ctx.frequencyHz,
                             ctx.constrainedDofs, outgoingHigherModes_ && !primary);
            }
            continue;
        }
        // Single-mode path (NPM, APM).
        applyOneMode(matrix, rhs, ctx.portModeSolver.solve(port.faceId),
                     excited, power, phase,
                     ctx.frequencyHz, ctx.constrainedDofs);
    }
    for (const auto& mode : terminationModes_) {
        applyOneMode(matrix, rhs, mode, false, 0.0, 0.0, ctx.frequencyHz, ctx.constrainedDofs, true);
    }
}

void WavePortBC::declareSparsity(SparsePatternBuilder& builder,
                                 const AssemblyContext& ctx) const {
    auto declareCoupling = [&](const std::vector<std::pair<int, double>>& mode) {
        for (std::size_t rowIndex = 0; rowIndex < mode.size(); ++rowIndex) {
            const int row = mode[rowIndex].first;
            for (std::size_t colIndex = rowIndex; colIndex < mode.size(); ++colIndex) {
                builder.add(row, mode[colIndex].first);
            }
        }
    };
    for (const auto& port : ctx.project.ports) {
        if (const auto* multi = ctx.portModeSolver.multiMode(port.faceId); multi != nullptr) {
            for (const auto& m : multi->modes) {
                declareCoupling(m.couplingWeights);
            }
        } else {
            declareCoupling(ctx.portModeSolver.solve(port.faceId).couplingWeights);
        }
    }
    for (const auto& mode : terminationModes_) {
        declareCoupling(mode.couplingWeights);
    }
}

std::vector<AffinePortContribution> WavePortBC::affineContributions(
    const AssemblyContext& ctx) const {
    if (!terminationModes_.empty()) {
        throw std::logic_error("Additional wave-port termination modes require full-order assembly");
    }
    std::vector<AffinePortContribution> out;
    out.reserve(ctx.project.ports.size());
    for (std::size_t projectIdx = 0; projectIdx < ctx.project.ports.size(); ++projectIdx) {
        const auto& port = ctx.project.ports[projectIdx];
        auto pushOneMode = [&](const PortMode& portMode, bool excited) {
            AffinePortContribution c;
            c.coupling.reserve(portMode.couplingWeights.size());
            for (const auto& [dof, weight] : portMode.couplingWeights) {
                if (ctx.constrainedDofs.count(dof) != 0) {
                    continue;
                }
                c.coupling.emplace_back(dof, weight);
            }
            c.cutoffSquared = portMode.effectiveCutoffWavenumberSquared();
            c.faceId = port.faceId;
            c.projectPortIndex = static_cast<int>(projectIdx);
            c.isExcitationMode = excited;
            out.push_back(std::move(c));
        };

        if (const auto* multi = ctx.portModeSolver.multiMode(port.faceId); multi != nullptr) {
            if (outgoingHigherModes_ && multi->modes.size() > 1) {
                throw std::logic_error("Outgoing higher wave modes require full-order assembly");
            }
            for (std::size_t mIdx = 0; mIdx < multi->modes.size(); ++mIdx) {
                const bool isExc = port.excited
                    && (static_cast<int>(mIdx) == multi->excitationModeIndex);
                pushOneMode(multi->modes[mIdx], isExc);
            }
        } else {
            pushOneMode(ctx.portModeSolver.solve(port.faceId), port.excited);
        }
    }
    return out;
}

}  // namespace fem::bc

