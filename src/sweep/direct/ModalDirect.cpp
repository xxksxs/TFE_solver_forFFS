#include "ModalDirect.hpp"
#include "../PortBatch.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"
#include "bpfem/tfe/ModalSystem.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem::sweep {

SweepResult runModalDirect(const std::vector<double>& frequencies, const SweepContext& ctx) {
    using Clock = std::chrono::steady_clock;
    using Complex = std::complex<double>;
    const auto start = Clock::now();
    const auto n = ctx.project.ports.size();
    ctx.extractor.validateMatrixPorts(frequencies, true);
    Complex drive = 1.;
    if (!ctx.fullSMatrix) {
        if (n != 2) throw std::invalid_argument("Modal TFE legacy output requires two ports");
        ResultExtractor::validatePortExcitation(ctx.project);
        const auto& p = ctx.project.ports.front();
        drive = std::polar(std::sqrt(p.magnitudeW), p.phaseDeg * pi / 180.);
    }

    const tfe::ModalSystem system(ctx.assembler, ctx.project, ctx.portModeSolver);
    const auto ni = system.interiorSize();
    const auto size = ni + system.modeCount();
    ctx.log.info("Modal TFE: interior=" + std::to_string(ni) + ", modes=" + std::to_string(system.modeCount())
                 + ", system=" + std::to_string(size));
    SweepResult result;
    linalg::SolverConfig config;
    config.tolerance = ctx.linearTolerance;
    config.maxIterations = ctx.linearMaxIterations;
    fastsweep::FastSweepDiagnostics diag;
    diag.algorithm = "direct";
    diag.model = "tfe_modal_6_139";
    diag.romDimension = static_cast<int>(size);
    diag.reducedSolveSucceeded = true;
    const std::size_t count = ctx.fullSMatrix ? n : 1;
    std::vector<fastsweep::FastSweepDiagnostics> columns(count, diag);
    for (double f : frequencies) {
        const auto before = result.lastFrequencyHz == 0. ? start : Clock::now();
        const auto matrix = system.matrix(f);
        const auto assembled = Clock::now();
        SParameterMatrixPoint point{f, {}};
        point.values.reserve(n * count);
        SolveResult worst;
        worst.status = SolveStatus::Converged;
        Clock::duration callbackTime{};
        linalg::FactorizedSolveSession session(ctx.solver, matrix, config);
        auto build = [&](std::size_t k) { return system.rhs(f, k, drive); };
        auto consume = [&](std::size_t k, const SolveResult& solved) {
            linalg::requireConverged(solved, ctx.solver.name());
            if (solved.field.size() != size) throw std::runtime_error("Invalid modal solution size");
            // The last entries are total amplitudes. Subtract the incident wave once.
            for (std::size_t i = 0; i < n; ++i) {
                const auto s = solved.field[ni+i] / drive - (k == i ? 1. : 0.);
                if (!std::isfinite(s.real()) || !std::isfinite(s.imag()))
                    throw std::runtime_error("Nonfinite modal scattering coefficient");
                point.values.push_back(s);
            }
            worst.iterations = std::max(worst.iterations, solved.iterations);
            worst.residual = std::max(worst.residual, solved.residual);
            worst.absoluteResidual = std::max(worst.absoluteResidual, solved.absoluteResidual);
            fastsweep::SweepResidualSample sample;
            sample.frequencyHz = f;
            sample.nearCutoff = system.nearCutoff(f);
            sample.trueRelative = solved.residual;
            sample.trueAbsolute = solved.absoluteResidual;
            columns[k].residualSamples.push_back(sample);
            if (ctx.fullSMatrix) {
                columns[k].observeColumnPower(point.values, n, k);
                diag.observeColumnPower(point.values, n, k);
                if (ctx.onMatrixFieldSolved && ctx.wantsMatrixField && ctx.wantsMatrixField(k, f)) {
                    const auto field = system.lift(f, solved.field);
                    const auto t = Clock::now();
                    ctx.onMatrixFieldSolved(k, f, field);
                    callbackTime += Clock::now() - t;
                }
            } else {
                result.points.push_back({f, point.values[0], point.values[1]});
                if (ctx.onFieldSolved || f == frequencies.back()) {
                    auto field = system.lift(f, solved.field);
                    if (ctx.onFieldSolved) {
                        const auto t = Clock::now();
                        ctx.onFieldSolved(f, field);
                        callbackTime += Clock::now() - t;
                    }
                    if (f == frequencies.back()) result.lastEdgeDofs = std::move(field);
                }
            }
        };
        detail::solvePortColumns(session, size, count, true, build, consume);
        if (ctx.onFrequencyStat) {
            ctx.onFrequencyStat(f, std::chrono::duration<double>(assembled-before).count(),
                                std::chrono::duration<double>(Clock::now()-assembled-callbackTime).count(), worst);
        }
        if (ctx.fullSMatrix) result.matrixPoints.push_back(std::move(point));
        result.lastFrequencyHz = f;
    }
    if (ctx.hasOutput()) {
        const auto sink = ctx.output();
        if (ctx.fullSMatrix) {
            for (const auto& column : columns) diag.mergeResiduals(column);
            sink->diagnostics(diag);
            for (std::size_t i = 0; i < n; ++i) sink->diagnostics(columns[i], i);
        } else {
            columns.front().observeTwoPortPower(result.points);
            sink->legacyDiagnostics(columns.front(), ctx.log);
        }
    }
    return result;
}

}  // namespace fem::sweep
