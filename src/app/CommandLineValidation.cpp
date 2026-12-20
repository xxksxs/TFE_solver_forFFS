#include "CommandLine.hpp"

#include <stdexcept>

namespace fem::cli {

// Preserve the original order of cross-option errors even if several rules fail.
void Parser::validate() {
    if (alpsPortControlSpecified && !options.alpsAdapt.fitPorts)
        throw std::runtime_error("ALPS fit controls require --alps-port-adaptive");
    if (options.alpsAdapt.responseGuard && !options.alpsAdapt.selectEigen)
        throw std::runtime_error("--alps-response-guard requires --alps-eigen-adaptive");
    if (alpsBandControlSpecified && !options.alpsAdapt.selectEigen)
        throw std::runtime_error("--alps-s-tol requires --alps-eigen-adaptive");
    if (options.alpsAdapt.enabled()) {
        if (options.sweepStrategy != SweepStrategy::Alps || options.alpsModel != "block" || options.alpsAdaptive)
            throw std::runtime_error("Adaptive matrix options require --sweep alps --alps-model block without --alps-adaptive");
        if (!options.modalTfe || options.tfeModesPerPort != 1 || options.portMethod != PortMethod::Transfinite)
            throw std::runtime_error("Adaptive ALPS requires --port-method tfe --tfe-formulation modal with one mode per port");
        if (sOutputSpecified && !options.fullSMatrix)
            throw std::runtime_error("Adaptive ALPS requires --s-output matrix");
    }
    if ((alpsModelSpecified || options.alpsAdaptive) && options.sweepStrategy != SweepStrategy::Alps) {
        throw std::runtime_error("--alps-model and --alps-adaptive require --sweep alps");
    }
    if (options.alpsAdaptive && options.alpsModel != "block" && options.alpsModel != "ritz") {
        throw std::runtime_error("--alps-adaptive requires --alps-model block or ritz");
    }
    const bool alps = options.sweepStrategy == SweepStrategy::Alps;
    const bool fixedBlock = alps && options.alpsModel == "block" && !options.alpsAdaptive;
    if (alps && options.fullSMatrix && !fixedBlock) {
        throw std::runtime_error("ALPS --s-output matrix requires fixed --alps-model block");
    }
#ifndef BPFEM_USE_MKL
    if (alps && (options.alpsModel == "block" || options.alpsModel == "ritz")) {
        throw std::runtime_error("ALPS block and ritz require a oneMKL-enabled build");
    }
#endif
    // Require matrix validation even when --s-output is omitted. Invalid ports
    // must not silently turn a fixed Block ALPS run into a legacy sweep.
    if (fixedBlock && !sOutputSpecified) options.fullSMatrix = true;
    if (tfeFormulationSpecified && options.portMethod != PortMethod::Transfinite) {
        throw std::runtime_error("--tfe-formulation requires --port-method tfe");
    }
    const bool modalWcawe = options.modalTfe && options.sweepStrategy == SweepStrategy::Wcawe;
    if (modalWcawe && (!options.fullSMatrix || options.tfeModesPerPort != 1)) {
        throw std::runtime_error("Modal TFE WCAWE requires --s-output matrix and one mode per port");
    }
    if (options.modalTfe && !modalWcawe && options.sweepStrategy != SweepStrategy::Direct &&
        !(options.sweepStrategy == SweepStrategy::Mgawe && options.mgaweModel == "paper") &&
        !(fixedBlock && options.fullSMatrix)) {
        throw std::runtime_error("Modal TFE requires Direct, fixed MGAWE paper, WCAWE matrix or fixed Block ALPS matrix output");
    }
    if ((mgaweModelSpecified || degreeSpecified) && options.sweepStrategy != SweepStrategy::Mgawe) {
        throw std::runtime_error("MGAWE model and interpolation options require --sweep mgawe");
    }
    if (degreeSpecified && options.mgaweModel == "taylor") {
        throw std::runtime_error("Interpolation degrees require a Chebyshev MGAWE model");
    }
    const bool numericalPaperMatrix = options.mgaweModel == "paper" && options.fullSMatrix
        && options.portMethod == PortMethod::Numerical;
    if (options.mgaweModel != "taylor"
        && ((!options.modalTfe && !numericalPaperMatrix && (!sOutputSpecified || options.fullSMatrix)) || options.mgaweAdaptive
            || options.mgaweAdaptiveTrueResidual || options.mgawe2001)) {
        throw std::runtime_error("Chebyshev MGAWE requires fixed expansions and explicit --s-output legacy except paper with modal TFE or numerical --s-output matrix");
    }
    if (options.mgaweAdaptiveTrueResidual && options.sweepStrategy != SweepStrategy::Mgawe) {
        throw std::runtime_error("--mgawe-adaptive-true-residual requires --sweep mgawe");
    }
    if (options.wcaweResidualDiagnostics && options.sweepStrategy != SweepStrategy::Wcawe) {
        throw std::runtime_error("--wcawe-residual-diagnostics requires --sweep wcawe");
    }
    if (options.mgaweAdaptiveTrueResidual && (options.mgaweAdaptive || options.mgawe2001)) {
        throw std::runtime_error("--mgawe-adaptive-true-residual cannot be combined with --mgawe-adaptive or --mgawe-2001");
    }
    if (options.mgaweTrueResidualToleranceSpecified && !options.mgaweAdaptiveTrueResidual) {
        throw std::runtime_error("--mgawe-true-residual-tolerance requires --mgawe-adaptive-true-residual");
    }
    if (options.reportedTrueResidualTolerance
        && (options.mgaweAdaptiveTrueResidual
            || (options.sweepStrategy != SweepStrategy::Mgawe && options.sweepStrategy != SweepStrategy::Wcawe
                && !(alps && options.alpsModel != "pade")))) {
        throw std::runtime_error("--report-true-residual requires MGAWE, WCAWE or projected/block/ritz ALPS"
                                 " and cannot be combined with --mgawe-adaptive-true-residual");
    }
    options.matrixFieldsRequested = (fieldWritingSpecified && options.writeAllFields)
        || options.fieldOutputOrder > 0 || options.fieldIncidentChannel.has_value();
    if (vfOptionsSpecified && options.sweepStrategy != SweepStrategy::Vf) {
        throw std::runtime_error("--vf-* options require --sweep vf");
    }
    if (options.wavePortExtraModes > 0
        && (options.portMethod != PortMethod::Numerical
            || (options.sweepStrategy != SweepStrategy::Direct && options.sweepStrategy != SweepStrategy::Vf))) {
        throw std::runtime_error("--wave-port-extra-modes requires numerical ports and --sweep direct or vf");
    }
    if (options.sweepStrategy == SweepStrategy::Vf) validateVf();
    if (options.fullSMatrix) {
        if (options.sweepStrategy != SweepStrategy::Direct && options.sweepStrategy != SweepStrategy::Mgawe
            && options.sweepStrategy != SweepStrategy::Wcawe && options.sweepStrategy != SweepStrategy::Vf
            && !fixedBlock) {
            throw std::runtime_error("--s-output matrix requires Direct, MGAWE, WCAWE, VF or fixed Block ALPS");
        }
        if (options.portMethod == PortMethod::Transfinite && options.tfeModesPerPort != 1 && !options.modalTfe) {
            throw std::runtime_error("--s-output matrix requires one mode per physical port");
        }
    }
    options.preferFullSMatrix = !sOutputSpecified
        && (options.sweepStrategy == SweepStrategy::Direct || options.sweepStrategy == SweepStrategy::Mgawe
            || options.sweepStrategy == SweepStrategy::Wcawe);
}

void Parser::validateVf() {
#ifndef BPFEM_USE_MKL
    throw std::runtime_error("VF requires a oneMKL-enabled build");
#endif
    if (sOutputSpecified && !options.fullSMatrix) {
        throw std::runtime_error("VF requires --s-output matrix");
    }
    if (options.matrixFieldsRequested) {
        throw std::runtime_error("VF calculates S parameters and does not support field output");
    }
    if (options.portMethod != PortMethod::Numerical) {
        throw std::runtime_error("VF requires --port-method numerical");
    }
    const bool probe = options.vfSampling == "adaptive-probe";
    if (!options.vfSlope.empty() && (!probe || !options.vfDiagnostic.empty())) {
        throw std::runtime_error("--vf-slope requires --vf-sampling adaptive-probe without diagnostics");
    }
    if (!options.vfSlope.empty() && options.vfSlope != "off" && options.wavePortExtraModes > 0) {
        throw std::runtime_error("VF slopes require native signal modes without extra wave-port modes");
    }
    if (options.vfDiagnostic.empty() != options.vfDiagnosticFrequenciesHz.empty()) {
        throw std::runtime_error("--vf-diagnostic and --vf-diagnostic-hz must be used together");
    }
    if (!options.vfDiagnostic.empty() && (options.sweepPoints || options.vfSampling != "fixed"
            || options.wavePortExtraModes > 0)) {
        throw std::runtime_error("VF diagnostics use the specified frequencies and native signal modes only");
    }
    if (options.vfPoleCount < 1) {
        throw std::runtime_error("VF requires --vf-poles >= 1");
    }
    if (!probe && (options.vfTrainingPoints < 3 || options.vfPoleCount > options.vfTrainingPoints - 2)) {
        throw std::runtime_error("VF fixed and adaptive sampling require at least pole count + 2 training samples");
    }
    if (options.vfMaxIterations < 1 || options.vfValidationPoints < 0
        || options.vfAbsoluteTolerance < 0.0 || options.vfRelativeTolerance < 0.0) {
        throw std::runtime_error("VF requires a positive iteration limit, nonnegative check points and nonnegative tolerances");
    }
    if (options.vfSampling != "fixed" && options.vfValidationPoints == 0) {
        throw std::runtime_error("VF adaptive sampling requires --vf-check-points >= 1");
    }
    if (probe) {
        if (vfSamplesSpecified) {
            throw std::runtime_error("VF adaptive-probe uses --vf-solve-budget in place of --vf-samples");
        }
        if (options.vfSeedCount < 2 || options.vfMaxGapHz <= 0.0) {
            throw std::runtime_error("VF adaptive-probe requires --vf-seed-count >= 2 and --vf-max-gap-hz > 0");
        }
        if (options.vfSolveBudget < options.vfValidationPoints
            || options.vfSolveBudget - options.vfValidationPoints < options.vfSeedCount) {
            throw std::runtime_error("VF adaptive-probe --vf-solve-budget must cover seed and blind check points");
        }
    } else if (vfProbeOptionsSpecified) {
        throw std::runtime_error("VF probe options require --vf-sampling adaptive-probe");
    }
    options.fullSMatrix = true;
}

}  // namespace fem::cli
