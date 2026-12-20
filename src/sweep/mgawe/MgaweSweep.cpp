#include "bpfem/sweep/mgawe/MgaweSweep.hpp"

#include "MgaweReduction.hpp"
#include "../BacksolveWindow.hpp"
#include "bpfem/sweep/mgawe/ModalMgawe.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>

namespace fem::sweep {

MgaweSweep::MgaweSweep(const ProjectDefinition& project,
                       const FEMAssembler& assembler,
                       const PortModeSolver& portModeSolver,
                       MgaweOptions options)
    : project_(project),
      assembler_(assembler),
      portModeSolver_(portModeSolver),
      options_(options) {
    if (!options_.chebyshev && (options_.residualMoments || options_.hermitianProjection)) {
        throw std::invalid_argument("MGAWE: residual moments and independent projection need Chebyshev mode");
    }
    if (options_.chebyshev) {
        if (options_.adaptive || options_.adaptiveTrueResidual || options_.useLastPolynomial) {
            throw std::invalid_argument("MGAWE Chebyshev supports fixed points only, without --mgawe-2001");
        }
        if (options_.matrixDegree < 2 || options_.matrixDegree > 24 ||
            options_.rhsDegree < 1 || options_.rhsDegree > 24) {
            throw std::invalid_argument("MGAWE Chebyshev requires matrix degree 2..24 and RHS degree 1..24");
        }
        options_.polynomialProjection = true;
    }
    if (const auto tolerance = options_.reportedTrueResidualTolerance) {
        if (!std::isfinite(*tolerance) || *tolerance <= 0.0) {
            throw std::invalid_argument("MGAWE true residual reporting tolerance must be finite and positive");
        }
        if (options_.adaptiveTrueResidual || !options_.polynomialProjection) {
            throw std::invalid_argument("MGAWE true residual reporting applies to the paper polynomial ROM");
        }
    }
    if (options_.adaptiveTrueResidual) {
        options_.adaptive = true;
        options_.polynomialProjection = true;
        if (!std::isfinite(options_.trueResidualTolerance) || options_.trueResidualTolerance <= 0.0) {
            throw std::invalid_argument("MGAWE true residual tolerance must be finite and positive");
        }
    }
    if (options_.adaptive && !options_.expansions.empty()) {
        throw std::invalid_argument("MGAWE: explicit expansions are only supported in fixed-point modes");
    }
    if (options_.adaptive && options_.useLastPolynomial) {
        throw std::invalid_argument("MGAWE: --mgawe-2001 and --mgawe-adaptive are mutually exclusive");
    }
    options_.expansionPointCount = std::max(1, options_.expansionPointCount);
    options_.localOrder = std::max(1, options_.localOrder);
    mgawe::checkedMomentCount(options_, options_.expansionPointCount);
    if (!std::isfinite(options_.dropTolerance) || options_.dropTolerance <= 0.0) {
        options_.dropTolerance = 1.0e-10;
    }
}

SweepResult MgaweSweep::run(const std::vector<double>& frequencies, const SweepContext& ctx) {
    if (ctx.modalTfe) {
        resetModel();
        return mgawe::runModalMgawe(frequencies, ctx, options_);
    }
    if (frequencies.empty()) {
        if (const auto tolerance = options_.reportedTrueResidualTolerance) {
            fastsweep::FastSweepDiagnostics diagnostics;
            diagnostics.algorithm = name();
            fastsweep::assessTrueResidual(diagnostics, frequencies, *tolerance);
            if (ctx.hasOutput()) {
                ctx.output()->legacyDiagnostics(diagnostics, ctx.log);
            }
        }
        return {};
    }

    const double left = frequencies.front();
    const double right = frequencies.back();
    const int pointCount = std::max(1, options_.expansionPointCount);
    std::vector<double> expansionFrequencies;
    if (ctx.fullSMatrix) {
        mgawe::checkedMomentCount(options_, pointCount, project_.ports.size());
    }
    if (!options_.expansions.empty()) {
        expansionFrequencies.reserve(options_.expansions.size());
        for (const auto& [frequency, order] : options_.expansions) {
            if (!std::isfinite(frequency) || frequency <= 0.0 || order < 1
                || std::find(expansionFrequencies.begin(), expansionFrequencies.end(), frequency)
                    != expansionFrequencies.end()) {
                throw std::invalid_argument("MGAWE explicit expansion points must be positive and distinct");
            }
            expansionFrequencies.push_back(frequency);
        }
    } else if (pointCount == 1 || left == right) {
        expansionFrequencies.push_back(0.5 * (left + right));
    } else {
        expansionFrequencies.reserve(static_cast<std::size_t>(pointCount));
        for (int i = 0; i < pointCount; ++i) {
            const double t = static_cast<double>(i) / static_cast<double>(pointCount - 1);
            expansionFrequencies.push_back(left + t * (right - left));
        }
    }

    std::ostringstream points;
    points << std::fixed << std::setprecision(6);
    for (std::size_t i = 0; i < expansionFrequencies.size(); ++i) {
        if (i != 0) {
            points << ", ";
        }
        points << (expansionFrequencies[i] / 1.0e9);
    }
    if (!options_.adaptive) ctx.log.info("MGAWE expansion frequencies: [" + points.str() + "] GHz");
    ctx.log.info("MGAWE local AWE moment count per point: " + std::to_string(options_.localOrder));
    std::ostringstream dropTol;
    dropTol << std::scientific << std::setprecision(3) << options_.dropTolerance;
    ctx.log.info("MGAWE global MGS drop tolerance: " + dropTol.str());

    linalg::SolverConfig solverCfg;
    solverCfg.maxIterations = ctx.linearMaxIterations;
    solverCfg.tolerance = ctx.linearTolerance;
    const auto offlineStarted = std::chrono::steady_clock::now();
    if (options_.adaptive) {
        // Equation (18) uses ceil((1 + N) / 2) with one-based indices.
        expansionFrequencies = {frequencies[frequencies.size() / 2]};
    }
    if (options_.chebyshev) {
        if (ctx.fullSMatrix && !(options_.residualMoments && options_.hermitianProjection)) {
            throw std::invalid_argument("MGAWE Chebyshev matrix output requires the paper model");
        }
        ctx.log.info("MGAWE Chebyshev-Lobatto matrix/RHS degrees: " +
            std::to_string(options_.matrixDegree) + "/" + std::to_string(options_.rhsDegree)
            + (options_.residualMoments ? ", residual moments" : ", raw moments")
            + (options_.hermitianProjection ? ", V^H" : ", V^T"));
    }
    if (ctx.fullSMatrix) return runMatrix(frequencies, expansionFrequencies, ctx);
    const detail::BacksolveWindow work(ctx.solver);
    const int dim = build(expansionFrequencies, frequencies, ctx.solver, solverCfg);
    if (options_.adaptive) {
        std::ostringstream summary;
        summary << "MGAWE adaptive stop: "
                << (options_.adaptiveTrueResidual ? engineeringStopReason_
                    : (adaptiveConverged_ ? "residual tolerance" : "configured expansion-point limit"))
                << ", max relative residual " << maxRelativeResidual_ << ", expansions:";
        for (std::size_t i = 0; i < expansionFrequencies.size(); ++i) {
            summary << ' ' << expansionFrequencies[i] / 1.0e9 << "GHz/q=" << localOrders_[i];
        }
        ctx.log.info(summary.str());
    }
    const double offlineBuildSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - offlineStarted).count();
    ctx.log.info("MGAWE ROM dimension: " + std::to_string(dim));
    ctx.log.info("MGAWE retained candidate columns: " + std::to_string(retainedColumns_));
    ctx.log.info("MGAWE deflated candidate columns: " + std::to_string(deflatedColumns_));

    SweepResult out;
    out.offlineBuildSec = offlineBuildSec;
    out.orthogonalizationSec = orthogonalizationSec_;
    out.romProjectionSec = romProjectionSec_;
    out.points.reserve(frequencies.size());
    const auto onlineStarted = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < frequencies.size(); ++i) {
        const double f = frequencies[i];
        if (i == 0 || (i + 1) % 50 == 0 || i + 1 == frequencies.size()) {
            ctx.log.info("MGAWE evaluating point " + std::to_string(i + 1) + "/"
                         + std::to_string(frequencies.size())
                         + " @ " + std::to_string(f / 1.0e9) + " GHz");
        }
        out.points.push_back(evaluate(f));
        out.lastFrequencyHz = f;
    }
    out.onlineSweepSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - onlineStarted).count();
    if (!frequencies.empty()) {
        out.lastEdgeDofs = reconstructField(frequencies.back());
    }
    if (ctx.hasOutput() || options_.reportedTrueResidualTolerance) {
        fastsweep::FastSweepDiagnostics diag;
        diag.algorithm = name();
        diag.model = options_.polynomialProjection ? "wavenumber_taylor_polynomial" : "exact_port_frequency_law";
        if (options_.useLastPolynomial) diag.model = "wavenumber_taylor_last_expansion_2001";
        if (options_.chebyshev) {
            diag.model = std::string("chebyshev_lobatto_") +
                (options_.residualMoments ? "residual" : "raw") +
                (options_.hermitianProjection ? "_hermitian" : "_transpose");
        }
        diag.localOrders = localOrders_;
        work.report(diag);
        diag.stoppingReason = options_.adaptive
            ? (adaptiveConverged_ ? "residual_tolerance" : "expansion_budget_or_no_unused_point")
            : "fixed_expansion_points";
        if (options_.adaptive) diag.maximumRelativeResidual = maxRelativeResidual_;
        if (options_.adaptiveTrueResidual) {
            diag.model = "exact_port_frequency_law_taylor_basis";
            diag.stoppingReason = engineeringStopReason_;
            diag.trueResidualTolerance = options_.trueResidualTolerance;
            diag.residualSamples = std::move(residualSamples_);
            diag.unmetFrequenciesHz = std::move(unmetFrequenciesHz_);
        }
        if (const auto tolerance = options_.reportedTrueResidualTolerance) {
            diag.residualSamples.reserve(frequencies.size());
            for (double frequency : frequencies) {
                diag.residualSamples.push_back(fastsweep::losslessResiduals(project_, portModeSolver_,
                    *affine_, frequency, reconstructField(frequency),
                    options_.chebyshev ? nullptr : polynomialAt(frequency)));
            }
            fastsweep::assessTrueResidual(diag, frequencies, *tolerance);
            if (diag.trueResidualWithinTolerance == false) {
                ctx.log.warn("MGAWE true residual reporting tolerance was not met. Publishing the computed sweep.");
            }
        }
        diag.expansionFrequenciesHz = expansionFrequencies;
        diag.requestedOrder = options_.localOrder;
        diag.romDimension = romDim_;
        diag.orthogonalizationSec = out.orthogonalizationSec;
        diag.retainedColumns = retainedColumns_;
        diag.deflatedColumns = deflatedColumns_;
        diag.basisOrthogonalityError = model_.basisOrthogonalityError();
        diag.reducedSolveSucceeded = model_.lastSolveSucceeded();
        if (project_.ports.size() == 2) diag.observeTwoPortPower(out.points);
        else diag.maxPassivityError = fastsweep::maxPassivityError(out.points);
        if (ctx.hasOutput()) {
            ctx.output()->legacyDiagnostics(diag, ctx.log);
        }
    }
    (void)ctx.onFieldSolved;
    return out;
}

const MgaweSweep::PortTaylorSeries* MgaweSweep::polynomialAt(double frequencyHz) const {
    return mgawe::selectPolynomial(*affine_, polynomials_, frequencyHz, options_.useLastPolynomial);
}

const MgaweSweep::PortTaylorSeries* MgaweSweep::requirePolynomialAt(double frequencyHz) const {
    if (options_.adaptiveTrueResidual) return nullptr;
    const auto* series = polynomialAt(frequencyHz);
    if (options_.polynomialProjection && !series) {
        throw std::runtime_error("MGAWE: no polynomial expansion on the port cutoff branch at "
                                 + std::to_string(frequencyHz) + " Hz");
    }
    return series;
}

SParameterPoint MgaweSweep::evaluate(double frequencyHz) const {
    if (!ready()) return SParameterPoint{frequencyHz};
    if (options_.adaptiveTrueResidual
        && !fastsweep::hasLosslessExcitation(project_, portModeSolver_, *affine_, frequencyHz)) {
        return SParameterPoint{frequencyHz};
    }
    const auto* series = requirePolynomialAt(frequencyHz);
    if (options_.chebyshev) {
        // Only the constant term of the translated polynomial is needed online.
        // Do not rescale its coefficients into the Taylor coordinate f/f0 - 1.
        const auto point = mgawe::localPolynomial(*series, frequencyHz, 1);
        return model_.evaluate(frequencyHz, &point);
    }
    return model_.evaluate(frequencyHz, series);
}

std::vector<MgaweSweep::Complex> MgaweSweep::reconstructField(double frequencyHz) const {
    if (!ready()) throw std::runtime_error("MgaweSweep: field reconstruction requires a built model");
    if (options_.adaptiveTrueResidual
        && !fastsweep::hasLosslessExcitation(project_, portModeSolver_, *affine_, frequencyHz)) {
        return mgawe::Vector(affine_->K.size());
    }
    const auto* series = requirePolynomialAt(frequencyHz);
    if (options_.chebyshev) {
        const auto point = mgawe::localPolynomial(*series, frequencyHz, 1);
        return model_.reconstructField(frequencyHz, &point);
    }
    return model_.reconstructField(frequencyHz, series);
}

}  // namespace fem::sweep
