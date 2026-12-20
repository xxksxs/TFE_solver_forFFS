#include "bpfem/post/FastSweepDiagnostics.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <locale>
#include <stdexcept>

namespace fem::fastsweep {

namespace {

// 写出 JSON 字符串，并处理引号、反斜杠和换行转义。
void writeJsonString(std::ostream& out, const std::string& value) {
    out << '"';
    for (char character : value) {
        if (character == '"' || character == '\\') {
            out << '\\' << character;
        } else if (character == '\n') {
            out << "\\n";
        } else {
            out << character;
        }
    }
    out << '"';
}

void writeOptionalNumber(std::ostream& out, std::optional<double> value) {
    if (value && std::isfinite(*value)) out << *value;
    else out << "null";
}

void writeFrequencyArray(std::ostream& out, const std::vector<double>& frequencies) {
    out << '[';
    for (std::size_t i = 0; i < frequencies.size(); ++i) {
        if (i != 0) out << ", ";
        writeOptionalNumber(out, frequencies[i]);
    }
    out << ']';
}

void writeVectorFitProbeDiagnostics(std::ostream& out, const VectorFitProbeDiagnostics& probe) {
    out << "  \"fit_probe_frequencies_hz\": ";
    writeFrequencyArray(out, probe.controlFrequenciesHz);
    out << ",\n  \"fit_model_training_frequencies_hz\": ";
    writeFrequencyArray(out, probe.modelTrainingFrequenciesHz);
    out << ",\n  \"fit_solve_budget\": " << probe.solveBudget
        << ",\n  \"fit_full_solve_count\": " << probe.fullSolveCount
        << ",\n  \"fit_probe_promotion_count\": " << probe.promotionCount
        << ",\n  \"fit_max_gap_limit_hz\": " << probe.maxGapLimitHz
        << ",\n  \"fit_max_gap_hz\": " << probe.maxGapHz
        << ",\n  \"fit_minimum_remaining_coverage_points\": " << probe.minimumRemainingCoveragePoints
        << ",\n  \"fit_coverage_satisfied\": " << (probe.coverageSatisfied ? "true" : "false")
        << ",\n  \"fit_rank_satisfied\": " << (probe.rankSatisfied ? "true" : "false")
        << ",\n  \"fit_controls_satisfied\": " << (probe.controlsSatisfied ? "true" : "false")
        << ",\n  \"fit_denominator_rank\": " << probe.denominatorRank
        << ",\n  \"fit_denominator_columns\": " << probe.denominatorColumns
        << ",\n  \"fit_residue_rank\": " << probe.residueRank
        << ",\n  \"fit_residue_columns\": " << probe.residueColumns
        << ",\n  \"fit_assessment\": ";
    writeJsonString(out, probe.assessment);
    out << ",\n  \"fit_probe_events\": [";
    for (std::size_t i = 0; i < probe.events.size(); ++i) {
        if (i != 0) out << ',';
        const auto& event = probe.events[i];
        out << "\n    {\"kind\": ";
        writeJsonString(out, event.kind);
        out << ", \"frequency_hz\": ";
        writeOptionalNumber(out, event.frequencyHz);
        out << ", \"max_error_ratio\": ";
        writeOptionalNumber(out, event.maximumErrorRatio);
        out << ", \"zero_tolerance_exceeded\": " << (event.zeroToleranceExceeded ? "true" : "false") << '}';
    }
    out << "\n  ],\n";
}

void writeVectorFitDiagnostics(std::ostream& out, const VectorFitDiagnostics& fit) {
    out << "  \"fit_sampling_mode\": ";
    writeJsonString(out, fit.samplingMode);
    out << ",\n  \"fit_training_budget\": " << fit.trainingBudget
        << ",\n  \"fit_sampling_stop_reason\": ";
    writeJsonString(out, fit.samplingStopReason);
    out << ",\n  \"fit_model_fits\": " << fit.modelFits
        << ",\n  \"fit_training_frequencies_hz\": ";
    writeFrequencyArray(out, fit.trainingFrequenciesHz);
    out << ",\n  \"fit_validation_frequencies_hz\": ";
    writeFrequencyArray(out, fit.validationFrequenciesHz);
    out << ",\n  \"fit_frequency_scale_hz\": " << fit.frequencyScaleHz
        << ",\n  \"fit_requested_pole_count\": " << fit.requestedPoleCount
        << ",\n  \"fit_pole_count\": " << fit.poles.size()
        << ",\n  \"fit_poles_normalized\": [";
    for (std::size_t i = 0; i < fit.poles.size(); ++i) {
        if (i != 0) out << ", ";
        out << '[' << fit.poles[i].real() << ", " << fit.poles[i].imag() << ']';
    }
    out << "],\n  \"fit_iterations\": " << fit.iterations
        << ",\n  \"fit_poles_converged\": " << (fit.polesConverged ? "true" : "false")
        << ",\n  \"fit_accuracy\": ";
    writeJsonString(out, fit.accuracy);
    out << ",\n  \"fit_error_reference\": \"native_modal_power_wave\",\n"
        << "  \"fit_absolute_tolerance\": " << fit.absoluteTolerance
        << ",\n  \"fit_relative_tolerance\": " << fit.relativeTolerance
        << ",\n  \"fit_max_absolute_error\": ";
    writeOptionalNumber(out, fit.maximumAbsoluteError);
    out << ",\n  \"fit_relative_frobenius\": ";
    writeOptionalNumber(out, fit.relativeFrobenius);
    out << ",\n  \"fit_max_sample_relative_residual\": " << fit.maximumSampleRelativeResidual
        << ",\n  \"fit_sample_assembly_s\": " << fit.assemblySec
        << ",\n  \"fit_sample_solve_s\": " << fit.solveSec
        << ",\n  \"fit_training_sampling_s\": " << fit.trainingSamplingSec
        << ",\n  \"fit_model_build_s\": " << fit.modelBuildSec
        << ",\n  \"fit_validation_s\": " << fit.validationSec << ",\n";
    if (!fit.slopeMode.empty()) {
        out << "  \"fit_slope_mode\": ";
        writeJsonString(out, fit.slopeMode);
        out << ",\n  \"fit_slope_count\": " << fit.slopeCount
            << ",\n  \"fit_slope_s\": " << fit.slopeSec
            << ",\n  \"fit_slope_length_hz\": " << fit.slopeLengthHz << ",\n";
    }
    if (fit.probe) writeVectorFitProbeDiagnostics(out, *fit.probe);
}

void writeAlpsAdaptive(std::ostream& out, const FastSweepDiagnostics& d) {
    if (d.alpsPortFit) {
        const auto& p=*d.alpsPortFit;
        out << "  \"alps_port_fit\": {\"degree\":" << p.degree
            << ",\"condition_limit\":" << p.limit << ",\"stop\":";
        writeJsonString(out,p.stop);
        out << ",\"max_offgrid_relative_error\":" << p.maxRelativeError
            << ",\"basis\":\"Chebyshev-Lobatto; ds=(f-f0)/f0; V[0..n+1,0..n+1]\",\"trials\":[";
        for (std::size_t i=0;i<p.conditions.size();++i) {
            if (i) out << ',';
            out << "{\"degree\":" << 3+2*i << ",\"cond2\":";
            writeOptionalNumber(out,p.conditions[i]);
            out << '}';
        }
        out << "],\"coefficients_by_port\":[";
        for (std::size_t i=0;i<p.coefficients.size();++i) {
            if (i) out << ',';
            writeFrequencyArray(out,p.coefficients[i]);
        }
        out << "]},\n";
    }
    if (!d.alpsEigenSelection) return;
    const auto& b=*d.alpsEigenSelection;
    out << "  \"alps_eigen_selection\": {\"accepted\":" << (b.accepted?"true":"false")
        << ",\"status\":";
    writeJsonString(out,b.status);
    out << ",\"response_guard\":" << (b.responseGuard?"true":"false")
        << ",\"edge_overlap_count\":" << b.edgeOverlapCount
        << ",\"selected_count\":" << b.eigenCount << ",\"background_count\":" << b.background
        << ",\"s_tolerance\":" << b.sTolerance << ",\"ritz_tolerance\":1e-8"
        << ",\"root_tolerance_relative_to_center\":1e-5,\"selection_error\":";
    writeOptionalNumber(out,b.selectionError);
    out << ",\"online_vs_prefix_max_abs\":";
    writeOptionalNumber(out,b.onlineError);
    out << ",\"history\":[";
    for (std::size_t i=0;i<b.history.size();++i) {
        const auto& c=b.history[i];
        if (i) out << ',';
        out << "{\"step\":" << c.step << ",\"candidate_count\":" << c.size
            << ",\"in_band_count\":" << c.inBand << ",\"roots_stable\":" << (c.stable?"true":"false")
            << ",\"s_change\":";
        writeOptionalNumber(out,c.sChange);
        out << '}';
    }
    out << "],\"pairs\":[";
    for (std::size_t i=0;i<b.pairs.size();++i) {
        const auto& p=b.pairs[i];
        if (i) out << ',';
        out << "{\"frequency_hz\":";
        writeOptionalNumber(out,p.real);
        out << ",\"imag_hz\":";
        writeOptionalNumber(out,p.imag);
        out << ",\"lambda_real\":";
        writeOptionalNumber(out,p.lambdaReal);
        out << ",\"lambda_imag\":";
        writeOptionalNumber(out,p.lambdaImag);
        out << ",\"residual\":";
        writeOptionalNumber(out,p.residual);
        out << ",\"in_band\":" << (p.inBand?"true":"false")
            << ",\"selected\":" << (p.selected?"true":"false") << '}';
    }
    out << "]},\n";
}

void writePadeDiagnostics(std::ostream& output, const PadeDiagnostics& d) {
    output << "  \"pade_coefficient_matching_error\": " << d.padeCoefficientMatchingError << ",\n";
    output << "  \"pade_input_pivot_ratio\": "
           << d.padeInputPivotRatio << ",\n";
    output << "  \"pade_output_pivot_ratio\": "
           << d.padeOutputPivotRatio << ",\n";
}

void writeWcaweLinearSolves(std::ostream& output, const WcaweDiagnostics& d) {
    if (d.wcaweLinearSolves.empty()) return;
    // Count the logical RHS once, including independent moments. The backend
    // already accounts for each scalar correction in factorized_rhs_solve_count.
    std::size_t logical = 0, refinements = 0;
    output << "  \"wcawe_linear_solves\": [";
    for (const auto& column : d.wcaweLinearSolves) {
        std::size_t rhsIndex = 0;
        for (const auto& solve : column.solves) {
            if (logical != 0) output << ',';
            ++logical;
            refinements += solve.refinementSteps;
            output << "\n    {\"incident_channel\": " << column.incidentChannel
                   << ", \"rhs_index\": " << ++rhsIndex
                   << ", \"moment_check\": " << (solve.momentCheck ? "true" : "false")
                   << ", \"initial_relative_residual\": ";
            writeOptionalNumber(output, solve.initialResidual);
            output << ", \"final_relative_residual\": ";
            writeOptionalNumber(output, solve.finalResidual);
            output << ", \"refinement_steps\": " << solve.refinementSteps << '}';
        }
    }
    output << "\n  ],\n  \"wcawe_logical_rhs_count\": " << logical
           << ",\n  \"wcawe_refinement_rhs_count\": " << refinements << ",\n";
}

void writeWcaweDiagnostics(std::ostream& output, const WcaweDiagnostics& d) {
    writeWcaweLinearSolves(output, d);
    output << "  \"wcawe_moment_reconstruction_error\": "
           << d.wcaweMomentReconstructionError << ",\n";
    output << "  \"wcawe_recurrence_residual_max\": "
           << d.wcaweRecurrenceResidualMax << ",\n";
    output << "  \"wcawe_basis_relation_residual_max\": "
           << d.wcaweBasisRelationResidualMax << ",\n";
    output << "  \"wcawe_orthogonality_error\": "
           << d.wcaweOrthogonalityError << ",\n";
    output << "  \"wcawe_min_u_diagonal\": "
           << d.wcaweMinUpperDiagonalAbs << ",\n";
    output << "  \"wcawe_u_diagonal_ratio\": "
           << d.wcaweUpperDiagonalRatio << ",\n";
    output << "  \"wcawe_triangular_solve_count\": "
           << d.wcaweTriangularSolveCount << ",\n";
    output << "  \"wcawe_breakdown_order\": "
           << d.wcaweBreakdownOrder << ",\n";
    output << "  \"wcawe_termination_reason\": ";
    writeJsonString(output, d.wcaweTerminationReason);
    output << ",\n";
    output << "  \"wcawe_moment_matching_error\": "
           << d.wcaweMomentMatchingError << ",\n";
}

void writeBlockDiagnostics(std::ostream& output, const FastSweepDiagnostics& d) {
    output << "  \"initial_block_width\": " << d.initialBlockWidth << ",\n"
           << "  \"retained_block_widths\": [";
    for (std::size_t i = 0; i < d.retainedBlockWidths.size(); ++i) {
        if (i != 0) output << ", ";
        output << d.retainedBlockWidths[i];
    }
    output << "],\n  \"reduced_factorization_count\": " << d.reducedFactorizationCount
           << ",\n  \"reduced_rhs_solve_count\": " << d.reducedRhsSolveCount << ",\n";
    const auto writePeak = [&](const char* key, std::optional<double> peak, std::optional<double> hz) {
        output << "  \"" << key << "\": ";
        writeOptionalNumber(output, peak);
        output << ",\n  \"" << key << "_hz\": ";
        writeOptionalNumber(output, hz);
        output << ",\n";
    };
    writePeak("max_reciprocity_error", d.maxReciprocityError, d.maxReciprocityErrorHz);
    writePeak("max_unitarity_error", d.maxUnitarityError, d.maxUnitarityErrorHz);
    writePeak("max_singular_value", d.maxSingularValue, d.maxSingularValueHz);
}

void writeLanczosDiagnostics(std::ostream& output, const LanczosDiagnostics& d) {
    output << "  \"lanczos_biorthogonality_error\": "
           << d.lanczosBiorthogonalityError << ",\n";
    output << "  \"lanczos_tridiagonal_leakage\": "
           << d.lanczosTridiagonalLeakage << ",\n";
    output << "  \"lanczos_final_coupling\": "
           << d.lanczosFinalCoupling << ",\n";
    output << "  \"moment_matching_error\": "
           << d.momentMatchingError << ",\n";
    output << "  \"lanczos_recurrence_residual\": "
           << d.lanczosRecurrenceResidual << ",\n";
    output << "  \"lookahead_count\": " << d.lookAheadCount << ",\n";
    output << "  \"selective_reorthogonalization_count\": "
           << d.selectiveReorthogonalizationCount << ",\n";
    output << "  \"pole_residue_reconstruction_error\": "
           << d.poleResidueReconstructionError << ",\n";
    output << "  \"spurious_pole_count\": "
           << d.spuriousPoleCount << ",\n";
}

}  // namespace

// 将 fast-sweep 统一诊断信息写成 diagnostics.json。
bool writeDiagnosticsJson(const std::filesystem::path& path,
                          const FastSweepDiagnostics& diagnostics) {
    std::ofstream output(path, std::ios::out | std::ios::trunc);
    if (!output.good()) {
        return false;
    }
    output.imbue(std::locale::classic());
    const auto& d = diagnostics;
    output << std::setprecision(17);
    output << "{\n";
    output << "  \"schema\": 1,\n";
    output << "  \"algorithm\": ";
    writeJsonString(output, d.algorithm);
    output << ",\n";
    output << "  \"expansion_frequencies_hz\": ";
    writeFrequencyArray(output, d.expansionFrequenciesHz);
    output << ",\n";
    output << "  \"model\": ";
    writeJsonString(output, d.model);
    output << ",\n";
    output << "  \"local_orders\": [";
    for (std::size_t i = 0; i < d.localOrders.size(); ++i) {
        if (i != 0) output << ", ";
        output << d.localOrders[i];
    }
    output << "],\n";
    output << "  \"stopping_reason\": ";
    writeJsonString(output, d.stoppingReason);
    output << ",\n  \"maximum_relative_residual\": ";
    if (d.maximumRelativeResidual >= 0.0 && std::isfinite(d.maximumRelativeResidual)) output << d.maximumRelativeResidual;
    else output << "null";
    const char* acceptance = "not_evaluated";
    if (d.trueResidualWithinTolerance) {
        acceptance = *d.trueResidualWithinTolerance ? "met" : "unmet";
    } else if (!d.residualSamples.empty()) {
        if (!d.trueResidualTolerance) acceptance = "diagnostic_only";
        else if (!d.unmetFrequenciesHz.empty()) acceptance = "unmet";
        else if (std::any_of(d.residualSamples.begin(), d.residualSamples.end(),
                            [](const SweepResidualSample& sample) { return !sample.zeroRhs; })) {
            acceptance = "met";
        }
    }
    output << ",\n  \"true_residual_acceptance\": ";
    writeJsonString(output, acceptance);
    if (d.trueResidualWithinTolerance || !d.residualSamples.empty()) {
        output << ",\n  \"true_residual_tolerance\": ";
        writeOptionalNumber(output, d.trueResidualTolerance);
        output << ",\n  \"unmet_frequencies_hz\": [";
        for (std::size_t i = 0; i < d.unmetFrequenciesHz.size(); ++i) {
            if (i) output << ", ";
            output << d.unmetFrequenciesHz[i];
        }
        output << "],\n  \"residual_samples\": [";
        for (std::size_t i = 0; i < d.residualSamples.size(); ++i) {
            const auto& sample = d.residualSamples[i];
            if (i) output << ',';
            output << "\n    {\"frequency_hz\": " << sample.frequencyHz
                   << ", \"zero_rhs\": " << (sample.zeroRhs ? "true" : "false")
                   << ", \"near_cutoff\": " << (sample.nearCutoff ? "true" : "false")
                   << ", \"true_absolute_residual\": ";
            writeOptionalNumber(output, sample.trueAbsolute);
            output << ", \"true_relative_residual\": ";
            writeOptionalNumber(output, sample.trueRelative);
            output << ", \"taylor_relative_residual\": ";
            writeOptionalNumber(output, sample.taylorRelative);
            output << '}';
        }
        output << "\n  ]";
    }
    output << ",\n  \"full_moment_projection_error\": ";
    if (d.fullMomentProjectionError >= 0.0 && std::isfinite(d.fullMomentProjectionError)) output << d.fullMomentProjectionError;
    else output << "null";
    output << ",\n";
    output << "  \"requested_order\": " << d.requestedOrder << ",\n";
    output << "  \"rom_dimension\": " << d.romDimension << ",\n";
    output << "  \"retained_columns\": " << d.retainedColumns << ",\n";
    output << "  \"deflated_columns\": " << d.deflatedColumns << ",\n";
    output << "  \"basis_orthogonality_error\": "
           << d.basisOrthogonalityError << ",\n";
    writeAlpsAdaptive(output, d);
    writePadeDiagnostics(output, d);
    writeWcaweDiagnostics(output, d);
    writeLanczosDiagnostics(output, d);
    if (d.initialBlockWidth > 0) writeBlockDiagnostics(output, d);
    if (d.lanczosBlockSteps > 0) {
        output << "  \"lanczos_block_steps\": " << d.lanczosBlockSteps << ",\n";
        output << "  \"converged_ritz_count\": " << d.convergedRitzCount << ",\n";
        output << "  \"ritz_frequencies_hz\": ";
        writeFrequencyArray(output, d.ritzFrequenciesHz);
        output << ",\n  \"ritz_residuals\": ";
        writeFrequencyArray(output, d.ritzResiduals);
        output << ",\n";
    }
    output << "  \"factorized_rhs_solve_count\": "
           << d.factorizedRhsSolveCount << ",\n";
    output << "  \"factorized_solve_call_count\": "
           << d.factorizedSolveCallCount << ",\n";
    output << "  \"batch_rhs_max\": " << d.batchRhsMax << ",\n";
    output << "  \"port_linearization_s\": "
           << d.portLinearizationSec << ",\n";
    output << "  \"lanczos_operator_s\": "
           << d.lanczosOperatorSec << ",\n";
    output << "  \"orthogonalization_s\": "
           << d.orthogonalizationSec << ",\n";
    output << "  \"pole_decomposition_s\": "
           << d.poleDecompositionSec << ",\n";
    output << "  \"lanczos_breakdown_detected\": "
           << (d.lanczosBreakdownDetected ? "true" : "false") << ",\n";
    output << "  \"reduced_solve_succeeded\": "
           << (d.reducedSolveSucceeded ? "true" : "false") << ",\n";
    if (d.vectorFit) writeVectorFitDiagnostics(output, *d.vectorFit);
    output << "  \"max_power_deviation\": ";
    writeOptionalNumber(output, d.maxPowerDeviation);
    output << ",\n";
    output << "  \"max_passivity_error\": ";
    writeOptionalNumber(output, d.maxPassivityError);
    output << '\n';
    output << "}\n";
    output.close();
    if (!output) throw std::runtime_error("Incomplete diagnostics write: " + path.string());
    if (!d.reducedSolveSucceeded) {
        throw std::runtime_error("A reduced solve failed; see " + path.string());
    }
    return true;
}

}  // namespace fem::fastsweep
