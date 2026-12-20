#include "bpfem/sweep/direct/DirectSweep.hpp"
#include "bpfem/core/RunProfile.hpp"
#include "ModalDirect.hpp"

#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/linalg/SolveResidual.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"

#include <algorithm>
#include <chrono>
#include <complex>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace fem::sweep {

namespace {

// Format wall-clock seconds as a fixed-precision string for log lines.
std::string formatSec(double s) {
    std::ostringstream oss;
    oss << std::fixed << std::setprecision(3) << s << " s";
    return oss.str();
}

SweepResult runDirectMatrix(const std::vector<double>& frequencies, const SweepContext& ctx) {
    SweepResult output;
    const auto n = ctx.project.ports.size();
    ctx.extractor.validateMatrixPorts(frequencies);
    output.matrixPoints.reserve(frequencies.size());
    fastsweep::FastSweepDiagnostics root;
    root.algorithm = "direct";
    root.model = "unit_incident_s_matrix";
    std::vector<fastsweep::FastSweepDiagnostics> columns(n, root);
    for (double frequency : frequencies) {
        // validateMatrixPorts above restricts this route to one mode per port.
        const bool near = std::any_of(ctx.project.ports.begin(), ctx.project.ports.end(), [&](const auto& port) {
            return nearModeCutoff(frequency, ctx.portModeSolver.solve(port.faceId).effectiveCutoffWavenumberSquared());
        });
        auto sample = solveDirectMatrixSample(ctx, frequency,
            [&](std::size_t incident, const SolveResult& solve) {
                if (ctx.onMatrixFieldSolved && ctx.wantsMatrixField && ctx.wantsMatrixField(incident, frequency)) {
                    ctx.onMatrixFieldSolved(incident, frequency, solve.field);
                }
                fastsweep::SweepResidualSample residual;
                residual.frequencyHz = frequency;
                residual.nearCutoff = near;
                residual.trueRelative = solve.residual;
                residual.trueAbsolute = solve.absoluteResidual;
                columns[incident].residualSamples.push_back(residual);
            });
        if (ctx.onFrequencyStat) {
            ctx.onFrequencyStat(frequency, sample.assembleSec, sample.solveSec, sample.worst);
        }
        for (std::size_t incident = 0; incident < n; ++incident) {
            columns[incident].observeColumnPower(sample.point.values, n, incident);
        }
        output.matrixPoints.push_back(std::move(sample.point));
        output.lastFrequencyHz = frequency;
    }
    const auto sink = ctx.output();
    // This path has no reduced basis. Aggregate the column powers as well as
    // residuals. A passive lossy column may have zero excess but a large deficit.
    for (const auto& column : columns) root.mergeColumn(column);
    sink->diagnostics(root);
    for (std::size_t incident = 0; incident < n; ++incident) {
        sink->diagnostics(columns[incident], incident);
    }
    return output;
}

}  // namespace

SweepResult DirectSweep::run(const std::vector<double>& frequencies,
                             const SweepContext& ctx) {
    if (ctx.modalTfe) return runModalDirect(frequencies, ctx);
    if (ctx.fullSMatrix) return runDirectMatrix(frequencies, ctx);
    SweepResult out;
    out.points.reserve(frequencies.size());

    linalg::SolverConfig solverCfg;
    solverCfg.maxIterations = ctx.linearMaxIterations;
    solverCfg.tolerance = ctx.linearTolerance;

    using clk = std::chrono::steady_clock;
    for (std::size_t i = 0; i < frequencies.size(); ++i) {
        const double f = frequencies[i];

        // Push a context tag so any crash-dump in the subsequent assemble /
        // solve labels which point we were on.
        std::ostringstream tag;
        tag << (i + 1) << "/" << frequencies.size() << " @ " << (f / 1.0e9) << " GHz";
        ctx.log.pushContext("freq", tag.str());

        ctx.log.info("Solving point " + tag.str());

        // 1. Assemble: build A(f) and rhs in CSR.
        const auto t0 = clk::now();
        std::vector<std::complex<double>> rhs;
        SparseMatrix matrix = ctx.assembler.assemble(f, rhs);
        const auto t1 = clk::now();
        const double assembleSec = std::chrono::duration<double>(t1 - t0).count();
        ctx.log.info("  assemble: " + formatSec(assembleSec) + " ("
                     + std::to_string(matrix.values().size()) + " nnz upper-tri)");

        // 2. Solve: PARDISO numeric factor + back-substitute (or iterative).
        ctx.log.info("  solving (this may take seconds for direct factorization)...");
        const auto t2 = clk::now();
        if (auto* profile = ProfileScope::current()) {
            profile->systems.observe(matrix.size(), matrix.columnIndices().size());
        }
        SolveResult result = ctx.solver.solve(matrix, rhs, solverCfg);
        if (result.status == SolveStatus::Unchecked) {
            linalg::checkResidual(matrix, rhs, solverCfg.tolerance, result);
        }
        const auto t3 = clk::now();
        const double solveSec = std::chrono::duration<double>(t3 - t2).count();
        ctx.log.info("  solve:    " + formatSec(solveSec)
                     + ", iterations=" + std::to_string(result.iterations)
                     + ", residual=" + std::to_string(result.residual));

        // 3. Extract S parameters from the solved field.
        if (ctx.onFrequencyStat) {
            ctx.onFrequencyStat(f, assembleSec, solveSec, result);
        }
        linalg::requireConverged(result, ctx.solver.name());
        out.points.push_back(ctx.extractor.extract(f, result.field));
        if (ctx.onFieldSolved) {
            ctx.onFieldSolved(f, result.field);
        }
        if (i + 1 == frequencies.size()) {
            out.lastEdgeDofs = std::move(result.field);
            out.lastFrequencyHz = f;
        }

        ctx.log.popContext();
    }

    if (ctx.hasOutput()) {
        fastsweep::FastSweepDiagnostics diag;
        diag.algorithm = name();
        diag.romDimension = static_cast<int>(out.lastEdgeDofs.size());
        diag.reducedSolveSucceeded = true;
        if (ctx.project.ports.size() == 2) diag.observeTwoPortPower(out.points);
        else diag.maxPassivityError = fastsweep::maxPassivityError(out.points);
        ctx.output()->legacyDiagnostics(diag, ctx.log);
    }
    return out;
}

}  // namespace fem::sweep
