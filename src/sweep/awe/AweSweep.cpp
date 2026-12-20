#include "bpfem/sweep/awe/AweSweep.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/post/ResultExtractor.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fem::sweep {

namespace {

using Complex = std::complex<double>;

}  // namespace

AweSweep::AweSweep(const ProjectDefinition& project,
                   const FEMAssembler& assembler,
                   const PortModeSolver& portModeSolver,
                   AweOptions options)
    : project_(project), assembler_(assembler), portModeSolver_(portModeSolver), options_(options) {
    if (options_.order < 1) {
        options_.order = 1;
    }
    if (options_.order > (std::numeric_limits<int>::max)() / 2) {
        throw std::overflow_error("AWE: 2q moments exceed the order index range");
    }
}

SweepResult AweSweep::run(const std::vector<double>& frequencies, const SweepContext& ctx) {
    const double expansionHz = options_.expansionFrequencyHz > 0.0
        ? options_.expansionFrequencyHz
        : (frequencies.empty()
            ? 0.5 * (project_.sweep.startHz + project_.sweep.endHz)
            : 0.5 * (frequencies.front() + frequencies.back()));

    ctx.log.info("AWE expansion frequency: " + std::to_string(expansionHz / 1.0e9) + " GHz");
    ctx.log.info("AWE Padé denominator order: " + std::to_string(options_.order));
    ctx.log.info("AWE moment variable: normalized wavenumber shift (k-k0)/k0");

    linalg::SolverConfig solverCfg;
    solverCfg.maxIterations = ctx.linearMaxIterations;
    solverCfg.tolerance = ctx.linearTolerance;
    const auto offlineStarted = std::chrono::steady_clock::now();
    buildOffline(expansionHz, ctx.solver, solverCfg);
    if (options_.fieldPade) {
        const auto lambdaAt = [](double f) {
            const double k = 2.0 * pi * f / c0;
            return k * k;
        };
        const double lambda0 = lambdaAt(expansionHz);
        for (double f : frequencies) {
            const double lambda = lambdaAt(f);
            for (double cutoff : affine_.portCutoffSquared) {
                if ((lambda > cutoff) != (lambda0 > cutoff)) {
                    throw std::runtime_error("AWE field Padé crosses a modal cutoff; split the frequency band");
                }
            }
        }
    }
    const double offlineBuildSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - offlineStarted).count();

    if (options_.fieldPade) {
        ctx.log.info("AWE paper mode: component-wise field Padé");
    } else {
        ctx.log.info("AWE input Padé order: ["
                     + std::to_string(inputProjectionPade_.numeratorOrder()) + "/"
                     + std::to_string(inputProjectionPade_.denominatorOrder()) + "]");
        ctx.log.info("AWE output Padé order: ["
                     + std::to_string(outputProjectionPade_.numeratorOrder()) + "/"
                     + std::to_string(outputProjectionPade_.denominatorOrder()) + "]");
    }

    SweepResult out;
    out.offlineBuildSec = offlineBuildSec;
    out.points.reserve(frequencies.size());
    const auto onlineStarted = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < frequencies.size(); ++i) {
        const double f = frequencies[i];
        if (i == 0 || (i + 1) % 50 == 0 || i + 1 == frequencies.size()) {
            ctx.log.info("AWE evaluating point " + std::to_string(i + 1) + "/"
                         + std::to_string(frequencies.size())
                         + " @ " + std::to_string(f / 1.0e9) + " GHz");
        }
        out.points.push_back(evaluate(f));
        out.lastFrequencyHz = f;
    }
    out.onlineSweepSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - onlineStarted).count();
    if (ctx.hasOutput()) {
        fastsweep::FastSweepDiagnostics diag;
        diag.algorithm = name();
        diag.model = options_.fieldPade ? "wavenumber_field_pade" : "wavenumber_port_pade";
        diag.expansionFrequenciesHz = {expansionHz};
        diag.requestedOrder = options_.order;
        if (options_.fieldPade) {
            for (const auto& pade : fieldPade_) {
                diag.padeCoefficientMatchingError = std::max(
                    diag.padeCoefficientMatchingError, pade.coefficientMatchingError());
            }
        } else {
            diag.padeInputPivotRatio = inputProjectionPade_.pivotRatio();
            diag.padeOutputPivotRatio = outputProjectionPade_.pivotRatio();
            diag.padeCoefficientMatchingError = std::max(inputProjectionPade_.coefficientMatchingError(),
                                                          outputProjectionPade_.coefficientMatchingError());
        }
        diag.maxPassivityError = fastsweep::maxPassivityError(out.points);
        ctx.output()->legacyDiagnostics(diag, ctx.log);
    }
    if (options_.fieldPade && !frequencies.empty()) {
        const double t = frequencies.back() / expansionFrequencyHz_ - 1.0;
        out.lastEdgeDofs.reserve(fieldPade_.size());
        for (const auto& pade : fieldPade_) out.lastEdgeDofs.push_back(pade.evaluate(t));
    }
    return out;
}

int AweSweep::buildOffline(double expansionFrequencyHz,
                           linalg::ISparseSolver& solver,
                           const linalg::SolverConfig& solverConfig) {
    if (project_.ports.size() < 2) {
        throw std::runtime_error("AweSweep: at least two project ports are required");
    }

    expansionFrequencyHz_ = expansionFrequencyHz;
    ready_ = false;
    fieldPade_.clear();

    affine_ = assembler_.buildAffineSystem();
    if (!affine_.lossless) {
        throw std::runtime_error("AweSweep: lossy materials (conductivity or loss tangent) are not supported. Use --sweep direct.");
    }

    const int q = std::max(1, options_.order);
    const int momentCount = 2 * q;
    const auto portVectors =
        fastsweep::PolynomialPortMomentBuilder::buildPortVectors(affine_, affine_.K.size());
    const auto fieldMoments =
        fastsweep::PolynomialPortMomentBuilder::generateLosslessMoments(
            project_, assembler_, portModeSolver_, affine_, expansionFrequencyHz_,
            momentCount, solver, solverConfig, portVectors,
            fastsweep::PolynomialPortMomentBuilder::Variable::WavenumberShift);

    if (options_.fieldPade) {
        std::vector<Complex> coefficients(fieldMoments.size());
        fieldPade_.reserve(affine_.K.size());
        for (std::size_t i = 0; i < affine_.K.size(); ++i) {
            for (std::size_t r = 0; r < coefficients.size(); ++r) coefficients[r] = fieldMoments[r][i];
            try {
                const bool zero = std::all_of(coefficients.begin(), coefficients.end(),
                    [](Complex value) { return value == Complex{}; });
                fieldPade_.push_back(fastsweep::PadeApproximant::build(coefficients, zero ? 0 : q - 1, zero ? 0 : q));
            } catch (const std::runtime_error& error) {
                throw std::runtime_error("AWE field Padé at DOF " + std::to_string(i) + ": " + error.what());
            }
        }
        ready_ = true;
        return momentCount;
    }

    std::vector<Complex> inputProjectionMoments;
    std::vector<Complex> outputProjectionMoments;
    inputProjectionMoments.reserve(fieldMoments.size());
    outputProjectionMoments.reserve(fieldMoments.size());
    const ResultExtractor extractor(project_, portModeSolver_);
    const int inputFaceId = project_.ports[0].faceId;
    const int outputFaceId = project_.ports[1].faceId;
    for (const auto& xj : fieldMoments) {
        inputProjectionMoments.push_back(extractor.portProjection(xj, inputFaceId));
        outputProjectionMoments.push_back(extractor.portProjection(xj, outputFaceId));
    }

    inputProjectionPade_ = fastsweep::PadeApproximant::buildBestEffort(
        inputProjectionMoments, q - 1, q);
    outputProjectionPade_ = fastsweep::PadeApproximant::buildBestEffort(
        outputProjectionMoments, q - 1, q);

    ready_ = true;
    return momentCount;
}

SParameterPoint AweSweep::evaluate(double frequencyHz) const {
    if (!ready()) {
        throw std::runtime_error("AweSweep::evaluate called before buildOffline");
    }

    SParameterPoint sp;
    sp.frequencyHz = frequencyHz;
    if (project_.ports.size() < 2) {
        return sp;
    }

    const PortMode& inputMode = portModeSolver_.solve(project_.ports[0].faceId);
    const double sIn = powerNormalizationFactor(inputMode, frequencyHz);
    // Below cutoff the legacy incident power wave has a zero Taylor RHS at
    // every order. Extrapolating those zeros across cutoff would manufacture
    // S11 = -1 and S21 = 0 after subtraction of the unit incident wave.
    if (sIn > 0.0 && powerNormalizationFactor(inputMode, expansionFrequencyHz_) <= 0.0) {
        throw std::runtime_error("AWE: incident port " + std::to_string(project_.ports[0].id)
            + " is at or below cutoff at expansion " + std::to_string(expansionFrequencyHz_)
            + " Hz but propagates at " + std::to_string(frequencyHz)
            + " Hz. Choose a propagating expansion or split the band.");
    }
    const Complex t(frequencyHz / expansionFrequencyHz_ - 1.0, 0.0);
    if (options_.fieldPade) {
        std::vector<Complex> field;
        field.reserve(fieldPade_.size());
        for (const auto& pade : fieldPade_) field.push_back(pade.evaluate(t));
        return ResultExtractor(project_, portModeSolver_).extract(frequencyHz, field);
    }

    const PortMode& outputMode = portModeSolver_.solve(project_.ports[1].faceId);
    const double sOut = powerNormalizationFactor(outputMode, frequencyHz);
    if (sIn <= 0.0) {
        return sp;
    }

    const Complex rawInput = inputProjectionPade_.evaluate(t);
    const Complex rawOutput = outputProjectionPade_.evaluate(t);
    return ResultExtractor(project_, portModeSolver_).extractFromPortProjections(
        frequencyHz, rawInput, rawOutput, sIn, sOut);
}

}  // namespace fem::sweep
