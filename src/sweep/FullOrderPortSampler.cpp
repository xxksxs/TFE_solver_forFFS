#include "bpfem/sweep/FullOrderPortSampler.hpp"
#include "direct/PortBatch.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"
#include "bpfem/linalg/SolveResidual.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem::sweep {
namespace {

using Complex = std::complex<double>;
using Clock = std::chrono::steady_clock;

void evaluateDerivative(const SweepContext& ctx, const std::vector<std::vector<Complex>>& fields,
                        FullOrderMatrixSample& sample) {
    const double f = sample.point.frequencyHz;
    const double k0 = 2.0 * pi * f / c0;
    const double dk0Squared = 2.0 * k0 * k0 / f;
    const auto ports = fields.size();
    std::vector<double> norm(ports), admittance(ports), admittanceRatio(ports);
    std::vector<Complex> h(ports), projection(sample.point.values);
    for (std::size_t port = 0; port < ports; ++port) {
        const auto& mode = ctx.portModeSolver.solve(ctx.project.ports[port].faceId);
        const double delta = k0 * k0 - mode.effectiveCutoffWavenumberSquared();
        norm[port] = powerNormalizationFactor(mode, f);
        admittance[port] = bc::wavePortAdmittance(k0 * k0, mode.effectiveCutoffWavenumberSquared(), mode);
        admittanceRatio[port] = 0.5 * dk0Squared / delta;
        h[port] = 1.0 / (norm[port] * bc::unitPowerWavePortCoefficient(mode, f));
        for (std::size_t incident = 0; incident < ports; ++incident) {
            auto& value = projection[incident * ports + port];
            if (port == incident) value += 1.0;
            value *= norm[port];
        }
    }

    // C'X + CA^-1B' = (G(S+I) + (S+I)G)/2, G = diag(g'/g).
    // The terms from differentiating the factor sqrt(f) cancel between C and B.
    // CA^-1A'X = H X^T A'X by complex symmetry. The port part of A'
    // uses the same already computed modal projections as S.
    std::vector<Complex> massAction;
    std::vector<Complex> derivative(ports * ports);
    for (std::size_t incident = 0; incident < ports; ++incident) {
        ctx.assembler.applyLosslessVolumeMass(fields[incident], massAction);
        for (std::size_t receive = 0; receive < ports; ++receive) {
            const auto entry = incident * ports + receive;
            Complex operatorDerivative = -dk0Squared * fastsweep::bilinear(fields[receive], massAction);
            for (std::size_t mode = 0; mode < ports; ++mode) {
                operatorDerivative += Complex(0.0, admittance[mode] * admittanceRatio[mode])
                    * projection[receive * ports + mode] * projection[incident * ports + mode];
            }
            derivative[entry] = 0.5 * (admittanceRatio[receive] + admittanceRatio[incident])
                * projection[entry] / norm[receive] - h[receive] * operatorDerivative;
            if (!std::isfinite(derivative[entry].real()) || !std::isfinite(derivative[entry].imag())) {
                sample.derivativeStatus = "nonfinite";
                return;
            }
        }
    }
    sample.dSdfPerHz = std::move(derivative);
    sample.derivativeStatus = "available";
}

}  // namespace

bool fullOrderMatrixDerivativeEligible(const SweepContext& ctx, double frequencyHz) {
    ctx.assembler.validateWavePortFrequencyDerivative();
    if (!std::isfinite(frequencyHz) || frequencyHz <= 0.0 || ctx.project.ports.empty()) {
        throw std::invalid_argument("S-matrix frequency derivatives require ports and a positive finite frequency");
    }
    bool eligible = true;
    for (const auto& port : ctx.project.ports) {
        const auto& mode = ctx.portModeSolver.solve(port.faceId);
        if (port.modes != 1 || ctx.portModeSolver.multiMode(port.faceId) || mode.lumpedResistanceOhm
            || mode.relativePermittivity != 1.0 || mode.relativePermeability != 1.0
            || port.parameters.targetReferenceOhm || port.parameters.deembedDistanceMeters != 0.0) {
            throw std::invalid_argument("S-matrix frequency derivatives require native vacuum single-mode wave ports");
        }
        const double cutoffHz = c0 * std::sqrt(mode.effectiveCutoffWavenumberSquared()) / (2.0 * pi);
        eligible = eligible && frequencyHz > 1.01 * cutoffHz;
    }
    return eligible;
}

namespace {

FullOrderMatrixSample sampleMatrix(
    const SweepContext& ctx, double frequencyHz,
    const std::function<void(std::size_t, const SolveResult&)>& onColumn, bool requestDerivative,
    const std::function<bool(const SParameterMatrixPoint&)>& selectDerivative, bool direct) {
    const auto derivativeCheckStart = Clock::now();
    const bool derivativeEligible = requestDerivative && fullOrderMatrixDerivativeEligible(ctx, frequencyHz);
    const auto started = Clock::now();
    std::vector<std::complex<double>> firstRhs;
    const auto matrix = ctx.assembler.assemble(frequencyHz, firstRhs, 0);
    const auto assembled = Clock::now();

    FullOrderMatrixSample sample;
    const auto ports = ctx.project.ports.size();
    std::vector<std::vector<Complex>> fields;
    if (derivativeEligible) fields.reserve(ports);
    if (requestDerivative) {
        sample.derivativeStatus = derivativeEligible ? "pending" : "near_cutoff";
        sample.derivativeSec = std::chrono::duration<double>(started - derivativeCheckStart).count();
    }
    sample.point.frequencyHz = frequencyHz;
    sample.point.values.reserve(ports * ports);
    sample.worst.status = SolveStatus::Converged;

    linalg::SolverConfig config;
    config.maxIterations = ctx.linearMaxIterations;
    config.tolerance = ctx.linearTolerance;
    linalg::FactorizedSolveSession session(ctx.solver, matrix, config);
    Clock::duration callbackTime{};
    auto build = [&](std::size_t incident) {
        return incident == 0 ? std::move(firstRhs)
                             : ctx.assembler.buildUnitPortRhs(frequencyHz, incident);
    };
    auto consume = [&](std::size_t incident, SolveResult& solve) {
        const auto label = std::string(ctx.solver.name()) + " incident port AEDT ID "
            + std::to_string(ctx.project.ports[incident].id) + " at " + std::to_string(frequencyHz) + " Hz";
        linalg::requireConverged(solve, label.c_str());
        const auto column = ctx.extractor.extractMatrixColumn(frequencyHz, incident, solve.field);
        sample.point.values.insert(sample.point.values.end(), column.begin(), column.end());
        sample.worst.residual = std::max(sample.worst.residual, solve.residual);
        sample.worst.absoluteResidual = std::max(sample.worst.absoluteResidual, solve.absoluteResidual);
        sample.worst.iterations = std::max(sample.worst.iterations, solve.iterations);
        if (onColumn) {
            const auto beforeCallback = Clock::now();
            onColumn(incident, solve);
            callbackTime += Clock::now() - beforeCallback;
        }
        if (derivativeEligible) fields.push_back(std::move(solve.field));
    };
    detail::solvePortColumns(session, matrix.size(), ports, direct, build, consume);
    sample.assembleSec = std::chrono::duration<double>(assembled - started).count();
    sample.solveSec = std::chrono::duration<double>(Clock::now() - assembled - callbackTime).count();
    if (derivativeEligible && (!selectDerivative || selectDerivative(sample.point))) {
        const auto derivativeStart = Clock::now();
        evaluateDerivative(ctx, fields, sample);
        sample.derivativeSec += std::chrono::duration<double>(Clock::now() - derivativeStart).count();
    } else if (derivativeEligible) {
        sample.derivativeStatus = "not_selected";
    }
    return sample;
}

}  // namespace

FullOrderMatrixSample solveDirectMatrixSample(
    const SweepContext& ctx, double frequencyHz,
    const std::function<void(std::size_t, const SolveResult&)>& onColumn) {
    return sampleMatrix(ctx, frequencyHz, onColumn, false, {}, true);
}

FullOrderMatrixSample solveFullOrderMatrixSample(
    const SweepContext& ctx, double frequencyHz,
    const std::function<void(std::size_t, const SolveResult&)>& onColumn, bool requestDerivative,
    const std::function<bool(const SParameterMatrixPoint&)>& selectDerivative) {
    return sampleMatrix(ctx, frequencyHz, onColumn, requestDerivative, selectDerivative, false);
}

}  // namespace fem::sweep
