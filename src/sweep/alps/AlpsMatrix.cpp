#include "bpfem/sweep/alps/AlpsSweep.hpp"

#include "AlpsSupport.hpp"
#include "ModalAlps.hpp"
#include "bpfem/sweep/alps/AlpsBandSelector.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <optional>
#include <stdexcept>
#include <utility>

namespace fem::sweep {

SweepResult AlpsSweep::runMatrix(const std::vector<double>& frequencies, const SweepContext& ctx) {
    using Clock = std::chrono::steady_clock;
    using Block = fastsweep::AlpsBlock;
    using Diagnostics = fastsweep::FastSweepDiagnostics;
    const auto offline = Clock::now();
    ctx.extractor.validateMatrixPorts(frequencies, ctx.modalTfe);
    const auto n = project_.ports.size();
    for (const auto& port : project_.ports) {
        if (port.parameters.lumpedResistanceOhm)
            throw std::invalid_argument("Block ALPS requires wave ports");
    }
    const auto limits = std::minmax_element(frequencies.begin(), frequencies.end());
    const double lower = *limits.first, upper = *limits.second;
    const double f0 = options_.expansionFrequencyHz > 0. ? options_.expansionFrequencyHz : .5 * (lower + upper);
    if (options_.adapt.enabled() && (!(upper>lower) || std::abs(f0-.5*(lower+upper)) > 1.e-14*f0))
        throw std::invalid_argument("Adaptive ALPS requires a nonzero bandwidth and midpoint expansion");
    expansionFrequencyHz_ = f0;
    ctx.extractor.validateMatrixPorts({f0}, ctx.modalTfe);
    ctx.log.info(std::string(options_.adapt.enabled() ? "ALPS adaptive block, " : "ALPS fixed block, ") + std::to_string(n) + " unit incident channels, " +
                 std::to_string(options_.order) + " steps, expansion at " + std::to_string(f0 / 1.e9) + " GHz");
    linalg::SolverConfig config;
    config.maxIterations = ctx.linearMaxIterations;
    config.tolerance = ctx.linearTolerance;
    std::optional<alps::ModalAlps> modal;
    std::optional<fastsweep::AlpsBandSelector> band;
    Block basis;
    if (ctx.modalTfe) {
        modal.emplace(ctx, f0);
        if (options_.adapt.fitPorts) {
            modal->fitPorts(lower, upper, options_.adapt);
            ctx.log.info("ALPS Chebyshev port degree " + std::to_string(modal->fitReport().degree));
        }
        if (options_.adapt.selectEigen)
            band.emplace(frequencies, n, options_.adapt.sTolerance, [&](double f) { return modal->portRatios(f); },
                         options_.adapt.responseGuard);
        basis = buildPencil(modal->expansionMatrix(),
            [&](const auto& x) { return modal->applyA1(x); }, modal->starts(),
            lower, upper, ctx.solver, config, &ctx.log, band ? &*band : nullptr);
        if (band && band->report.status=="response_only")
            ctx.log.warn("ALPS response-only compression: not all retained directions meet the Ritz residual tolerance");
        if (band && !band->report.accepted)
            ctx.log.warn("ALPS retained full basis: " + band->report.status);
    } else {
        prepareAffineModel(true);
        // Only the pencil freezes port dispersion. All N starts use independent
        // incident power waves, irrespective of the legacy project excitation.
        Block starts(n);
        const auto a0 = assembler_.assembleAndReleaseElements(f0, starts.front(), 0);
        for (std::size_t k = 0; k < n; ++k) {
            if (k != 0) starts[k] = assembler_.buildUnitPortRhs(f0, k);
            const double drive = fastsweep::norm2(starts[k]);
            if (!(drive > 0.) || !std::isfinite(drive)) {
                throw std::invalid_argument("Invalid ALPS unit excitation on channel " + std::to_string(k + 1));
            }
        }
        const double k0 = 2. * pi * f0 / c0;
        const auto a1 = [&](const auto& x) {
            auto y = affine_->M.multiply(x);
            for (auto& v : y) v *= 2. * k0 * k0;
            return y;
        };
        basis = buildPencil(a0, a1, starts, lower, upper, ctx.solver, config, &ctx.log);
    }
    // The fixed-matrix session has ended. All remaining operations, including
    // residuals and field reconstruction, are independent of its factors.
    if (auto* backend = dynamic_cast<linalg::IFactorizedSparseSolver*>(&ctx.solver)) {
        backend->clearFactorization();
        alps::snapshot(&ctx.log, "block_factors_released");
    }
    Block backup;
    if (band && band->report.accepted) backup=band->backupPrefix(basis);
    const auto initialDeflations=deflatedColumns_;
    auto q = orthonormalize(std::move(basis));
    Diagnostics summary;
    const auto project = Clock::now();
    const auto projectBasis = [&](Block directions) {
        romDim_ = retainedColumns_ = static_cast<int>(directions.size());
        if (ctx.hasOutput()) summary.basisOrthogonalityError = fastsweep::orthogonalityError(directions);
        if (modal) {
            modal->build(std::move(directions));
        } else {
            const fastsweep::SparsePortVectors ports(*affine_, affine_->K.size());
            projection_.buildSparse(project_, *affine_, portModeSolver_, std::move(directions), ports,
                                    fastsweep::GalerkinReducedModel::Projection::Transpose);
        }
    };
    if (backup.empty()) {
        projectBasis(std::move(q));
    } else {
        // No fields or diagnostics have been emitted yet. Verify the physical
        // re-projection before committing to the smaller space.
        std::string reject;
        const auto selected = static_cast<std::size_t>(band->report.eigenCount) + band->report.background;
        if (q.size() != selected) {
            reject="qr_rank_loss_full_prefix";
            q.clear();
        } else {
            projectBasis(std::move(q));
            for (std::size_t i=0;i<frequencies.size();++i) {
                const auto f=frequencies[i];
                const auto coords=modal->solveReducedBatch(f);
                fastsweep::AlpsVector values;
                for (std::size_t j=0;j<n;++j) {
                    const auto col=modal->matrixColumn(f,j,coords.at(j));
                    values.insert(values.end(),col.begin(),col.end());
                }
                if (!band->checkPreflight(i,values)) {
                    reject="online_mismatch_full_prefix";
                    break;
                }
            }
        }
        if (!reject.empty()) {
            ctx.log.warn("ALPS: restoring uncompressed Lanczos prefix: "+reject);
            band->rejectCompression(reject);
            pencil_.reason=reject;
            deflatedColumns_=initialDeflations;
            // Both rejection paths rebuild directly from the untouched prefix.
            projectBasis(orthonormalize(std::move(backup)));
        }
        Block{}.swap(backup);
    }
    romProjectionSec_ = std::chrono::duration<double>(Clock::now() - project).count();
    alps::snapshot(&ctx.log, "projection_ready");
    const auto tolerance = options_.reportedTrueResidualTolerance;
    const bool requestFields = ctx.wantsMatrixField && ctx.onMatrixFieldSolved;
    if (!tolerance && !requestFields) {
        if (modal) {
            modal->releaseFullOrderStorage();
        } else {
            projection_.releaseFullOrderStorage();
            // Keep virtual-port indexing, cutoffs and normalization data.
            affine_->K = SparseMatrix{};
            affine_->M = SparseMatrix{};
        }
        alps::snapshot(&ctx.log, "full_order_released");
    }
    ctx.log.info("ALPS shared projected dimension: " + std::to_string(romDim_) +
                 ", termination: " + pencil_.reason);

    SweepResult out;
    out.offlineBuildSec = std::chrono::duration<double>(Clock::now() - offline).count();
    out.lanczosOperatorSec = lanczosOperatorSec_;
    out.poleDecompositionSec = poleDecompositionSec_;
    out.orthogonalizationSec = orthogonalizationSec_;
    out.romProjectionSec = romProjectionSec_;
    out.matrixPoints.reserve(frequencies.size());
    std::vector<Diagnostics> columns(n);
    for (double f : frequencies) {
        const auto online = Clock::now();
        // One reduced factorization per frequency. The outer index is incident.
        const auto coordinates = modal ? modal->solveReducedBatch(f) : projection_.solveReducedBatch(f);
        if (coordinates.size() != n) throw std::runtime_error("Incomplete ALPS reduced solution");
        auto point = SParameterMatrixPoint::zeros(f, n);
        for (std::size_t k = 0; k < n; ++k) {
            const auto& x = coordinates[k];
            const auto column = modal ? modal->matrixColumn(f, k, x) : projection_.matrixColumn(f, k, x);
            point.setColumn(k, column);
        }
        if (band && !band->checkOnline(out.matrixPoints.size(), point.values))
            throw std::runtime_error("ALPS response changed after preflight");
        out.matrixPoints.push_back(std::move(point));
        out.lastFrequencyHz = f;
        out.onlineSweepSec += std::chrono::duration<double>(Clock::now() - online).count();

        // Exclude optional field reconstruction, output and diagnostics.
        ++summary.reducedFactorizationCount;
        summary.reducedRhsSolveCount += coordinates.size();
        if (ctx.hasOutput()) summary.observeFullMatrix(out.matrixPoints.back(), n);
        for (std::size_t k = 0; k < n; ++k) {
            if (ctx.hasOutput()) columns[k].observeColumnPower(out.matrixPoints.back().values, n, k);
            const bool emit = requestFields && ctx.wantsMatrixField(k, f);
            if (!emit && !tolerance) continue;
            const auto& x = coordinates[k];
            fastsweep::AlpsVector field;
            if (emit || !modal) field = modal ? modal->liftField(f, x) : projection_.liftField(x);
            if (tolerance) {
                auto& col = columns[k];
                const auto sample = modal ? modal->residual(f, k, x) :
                    fastsweep::losslessResiduals(project_, portModeSolver_, *affine_, f, field, nullptr, k);
                if (!sample.zeroRhs && sample.trueRelative && std::isfinite(*sample.trueRelative))
                    col.maximumRelativeResidual = std::max(col.maximumRelativeResidual, *sample.trueRelative);
                col.residualSamples.push_back(sample);
            }
            if (emit) ctx.onMatrixFieldSolved(k, f, field);
        }
    }
    if (ctx.hasOutput()) {
        const auto sink = ctx.output();
        for (std::size_t k = 0; k < n; ++k) {
            auto& col = columns[k];
            col.algorithm = name();
            col.model = "symmetric_block_lanczos_full_projection";
            col.requestedOrder = options_.order;
            col.romDimension = romDim_;
            col.lanczosBlockSteps = pencil_.steps;
            col.stoppingReason = pencil_.reason;
            col.expansionFrequenciesHz = {f0};
            if (tolerance) fastsweep::assessTrueResidual(col, frequencies, *tolerance);
            sink->diagnostics(col, k);
            summary.mergeColumn(col);
        }
        // One shared basis and one set of offline counts, not the sum over ports.
        describeProjection(summary, ctx);
        if (options_.adapt.fitPorts) summary.alpsPortFit = modal->fitReport();
        if (band) summary.alpsEigenSelection = band->report;
        if (tolerance) {
            fastsweep::assessTrueResidual(summary, frequencies, *tolerance);
            if (summary.trueResidualWithinTolerance == false)
                ctx.log.warn("ALPS true residual reporting tolerance was not met. Publishing the computed sweep.");
        }
        sink->diagnostics(summary);
    }
    return out;
}

}  // namespace fem::sweep
