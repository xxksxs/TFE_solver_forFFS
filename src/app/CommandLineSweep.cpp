#include "CommandLine.hpp"

#include <cmath>
#include <stdexcept>

namespace fem::cli {

bool Parser::readSweep(const std::string& arg) {
    if (arg == "--max-sweep-points") {
        options.maxSweepPoints = requireInteger(arg);
    } else if (arg == "--sweep-points") {
        options.sweepPoints = requireInteger(arg);
        if (*options.sweepPoints < 1) throw std::runtime_error("--sweep-points must be positive");
    } else if (arg == "--sweep") {
        const std::string mode = requireValue(arg);
        if (mode == "direct") {
            options.sweepStrategy = SweepStrategy::Direct;
        } else if (mode == "alps") {
            options.sweepStrategy = SweepStrategy::Alps;
        } else if (mode == "awe") {
            options.sweepStrategy = SweepStrategy::Awe;
        } else if (mode == "gawe") {
            options.sweepStrategy = SweepStrategy::Gawe;
        } else if (mode == "mgawe") {
            options.sweepStrategy = SweepStrategy::Mgawe;
        } else if (mode == "wcawe") {
            options.sweepStrategy = SweepStrategy::Wcawe;
        } else if (mode == "vf") {
            options.sweepStrategy = SweepStrategy::Vf;
        } else {
            throw std::runtime_error("--sweep must be 'direct', 'alps', 'awe', 'gawe', 'mgawe', 'wcawe', or 'vf'");
        }
    } else if (arg == "--report-true-residual" || arg == "--require-true-residual") {
        const double tolerance = requireReal(arg);
        if (tolerance <= 0.0) {
            throw std::runtime_error(arg + " must be a finite positive number");
        }
        options.reportedTrueResidualTolerance = tolerance;
        options.usesLegacyTrueResidualOption |= arg == "--require-true-residual";
    } else {
        return false;
    }
    return true;
}

bool Parser::readAlps(const std::string& arg) {
    if (arg == "--alps-model") {
        options.alpsModel = requireValue(arg);
        alpsModelSpecified = true;
        if (options.alpsModel != "pade" && options.alpsModel != "projected"
            && options.alpsModel != "block" && options.alpsModel != "ritz") {
            throw std::runtime_error("--alps-model requires pade, projected, block or ritz");
        }
    } else if (arg == "--alps-port-adaptive") {
        options.alpsAdapt.fitPorts = true;
    } else if (arg == "--alps-port-cond-max") {
        alpsPortControlSpecified = true;
        options.alpsAdapt.conditionLimit = requireReal(arg);
        if (!(options.alpsAdapt.conditionLimit > 1.)) throw std::runtime_error("--alps-port-cond-max must exceed 1");
    } else if (arg == "--alps-port-max-order") {
        alpsPortControlSpecified = true;
        const int cap = requireInteger(arg);
        if (cap < 3 || cap > 63 || cap%2 == 0)
            throw std::runtime_error("--alps-port-max-order must be odd in [3,63]");
        options.alpsAdapt.degreeCap = cap;
    } else if (arg == "--alps-eigen-adaptive") {
        options.alpsAdapt.selectEigen = true;
    } else if (arg == "--alps-response-guard") {
        options.alpsAdapt.responseGuard = true;
    } else if (arg == "--alps-s-tol") {
        alpsBandControlSpecified = true;
        options.alpsAdapt.sTolerance = requireReal(arg);
        if (!(options.alpsAdapt.sTolerance > 0.)) throw std::runtime_error("--alps-s-tol must be positive");
    } else if (arg == "--alps-adaptive") {
        options.alpsAdaptive = true;
    } else if (arg == "--alps-order") {
        if (alpsLegacyOrderSpecified) {
            throw std::runtime_error(
                "--alps-order and --alps-krylov-order cannot be specified together");
        }
        options.alpsOrder = requireInteger(arg);
        alpsOrderSpecified = true;
        if (options.alpsOrder < 1) {
            throw std::runtime_error("--alps-order must be >= 1");
        }
    } else if (arg == "--alps-krylov-order") {
        if (alpsOrderSpecified) {
            throw std::runtime_error(
                "--alps-order and --alps-krylov-order cannot be specified together");
        }
        options.alpsOrder = requireInteger(arg);
        alpsLegacyOrderSpecified = true;
        if (options.alpsOrder < 1) {
            throw std::runtime_error("--alps-krylov-order must be >= 1");
        }
    } else if (arg == "--alps-expansion") {
        options.alpsExpansionFrequencyHz = requireReal(arg);
        if (options.alpsExpansionFrequencyHz <= 0.0) {
            throw std::runtime_error("--alps-expansion must be > 0 Hz");
        }
    } else {
        return false;
    }
    return true;
}

bool Parser::readAwe(const std::string& arg) {
    if (arg == "--awe-field-pade") {
        options.aweFieldPade = true;
    } else if (arg == "--awe-order") {
        options.aweOrder = requireInteger(arg);
        if (options.aweOrder < 1) {
            throw std::runtime_error("--awe-order must be >= 1");
        }
    } else if (arg == "--awe-expansion") {
        options.aweExpansionFrequencyHz = requireReal(arg);
        if (options.aweExpansionFrequencyHz <= 0.0) {
            throw std::runtime_error("--awe-expansion must be > 0 Hz");
        }
    } else if (arg == "--gawe-order") {
        options.gaweOrder = requireInteger(arg);
        if (options.gaweOrder < 1) {
            throw std::runtime_error("--gawe-order must be >= 1");
        }
    } else if (arg == "--gawe-expansion") {
        options.gaweExpansionFrequencyHz = requireReal(arg);
        if (options.gaweExpansionFrequencyHz <= 0.0) {
            throw std::runtime_error("--gawe-expansion must be > 0 Hz");
        }
    } else if (arg == "--gawe-drop-tolerance") {
        options.gaweDropTolerance = requireReal(arg);
        if (options.gaweDropTolerance <= 0.0) {
            throw std::runtime_error("--gawe-drop-tolerance must be > 0");
        }
    } else if (arg == "--wcawe-check-moments") {
        options.wcaweCheckMoments = true;
    } else if (arg == "--wcawe-residual-diagnostics") {
        options.wcaweResidualDiagnostics = true;
    } else if (arg == "--wcawe-order") {
        options.wcaweOrder = requireInteger(arg);
        if (options.wcaweOrder < 1) {
            throw std::runtime_error("--wcawe-order must be >= 1");
        }
    } else if (arg == "--wcawe-expansion") {
        options.ignoredWcaweExpansionFrequencyHz = requireReal(arg);
        if (options.ignoredWcaweExpansionFrequencyHz <= 0.0) {
            throw std::runtime_error("--wcawe-expansion must be > 0 Hz");
        }
    } else if (arg == "--wcawe-drop-tolerance") {
        options.wcaweDropTolerance = requireReal(arg);
        if (options.wcaweDropTolerance <= 0.0) {
            throw std::runtime_error("--wcawe-drop-tolerance must be > 0");
        }
    } else {
        return false;
    }
    return true;
}

bool Parser::readMgawe(const std::string& arg) {
    if (arg == "--mgawe-expansion") {
        const double hz = requireReal(arg);
        const int order = requireInteger(arg);
        if (!std::isfinite(hz) || hz <= 0.0 || order < 1) {
            throw std::runtime_error("--mgawe-expansion requires a positive frequency in Hz and order");
        }
        options.mgaweExpansions.emplace_back(hz, order);
    } else if (arg == "--mgawe-model") {
        options.mgaweModel = requireValue(arg);
        mgaweModelSpecified = true;
        if (options.mgaweModel != "taylor" && options.mgaweModel != "chebyshev"
            && options.mgaweModel != "residual" && options.mgaweModel != "paper") {
            throw std::runtime_error("--mgawe-model requires taylor, chebyshev, residual or paper");
        }
    } else if (arg == "--mgawe-matrix-degree" || arg == "--mgawe-rhs-degree") {
        degreeSpecified = true;
        const bool matrix = arg == "--mgawe-matrix-degree";
        const int degree = requireInteger(arg);
        if (degree < (matrix ? 2 : 1) || degree > 24) {
            throw std::runtime_error(arg + (matrix ? " requires 2..24" : " requires 1..24"));
        }
        (matrix ? options.mgaweMatrixDegree : options.mgaweRhsDegree) = degree;
    } else if (arg == "--mgawe-2001") {
        options.mgawe2001 = true;
    } else if (arg == "--mgawe-adaptive") {
        options.mgaweAdaptive = true;
    } else if (arg == "--mgawe-adaptive-true-residual") {
        options.mgaweAdaptiveTrueResidual = true;
    } else if (arg == "--mgawe-true-residual-tolerance") {
        options.mgaweTrueResidualTolerance = requireReal(arg);
        if (options.mgaweTrueResidualTolerance <= 0.0) {
            throw std::runtime_error("--mgawe-true-residual-tolerance must be a finite positive number");
        }
        options.mgaweTrueResidualToleranceSpecified = true;
    } else if (arg == "--mgawe-points") {
        options.mgawePointCount = requireInteger(arg);
        if (options.mgawePointCount < 1) {
            throw std::runtime_error("--mgawe-points must be >= 1");
        }
    } else if (arg == "--mgawe-order") {
        options.mgaweOrder = requireInteger(arg);
        if (options.mgaweOrder < 1) {
            throw std::runtime_error("--mgawe-order must be >= 1");
        }
    } else if (arg == "--mgawe-drop-tolerance") {
        options.mgaweDropTolerance = requireReal(arg);
        if (options.mgaweDropTolerance <= 0.0) {
            throw std::runtime_error("--mgawe-drop-tolerance must be > 0");
        }
    } else {
        return false;
    }
    return true;
}

void Parser::readVf(const std::string& arg) {
    vfOptionsSpecified = true;
    if (arg == "--vf-poles") {
        options.vfPoleCount = requireInteger(arg);
    } else if (arg == "--vf-max-iters") {
        options.vfMaxIterations = requireInteger(arg);
    } else if (arg == "--vf-samples") {
        options.vfTrainingPoints = requireInteger(arg);
        vfSamplesSpecified = true;
    } else if (arg == "--vf-check-points") {
        options.vfValidationPoints = requireInteger(arg);
    } else if (arg == "--vf-sampling") {
        const auto mode = requireValue(arg);
        if (mode != "fixed" && mode != "adaptive" && mode != "adaptive-probe") {
            throw std::runtime_error("--vf-sampling requires 'fixed', 'adaptive', or 'adaptive-probe'");
        }
        options.vfSampling = mode;
    } else if (arg == "--vf-seed-count") {
        options.vfSeedCount = requireInteger(arg);
        vfProbeOptionsSpecified = true;
    } else if (arg == "--vf-seed-layout") {
        const auto layout = requireValue(arg);
        if (layout != "uniform" && layout != "chebyshev") {
            throw std::runtime_error("--vf-seed-layout requires 'uniform' or 'chebyshev'");
        }
        options.vfChebyshevSeeds = layout == "chebyshev";
        vfProbeOptionsSpecified = true;
    } else if (arg == "--vf-max-gap-hz") {
        options.vfMaxGapHz = requireReal(arg);
        vfProbeOptionsSpecified = true;
    } else if (arg == "--vf-solve-budget") {
        options.vfSolveBudget = requireInteger(arg);
        vfProbeOptionsSpecified = true;
    } else if (arg == "--vf-atol") {
        options.vfAbsoluteTolerance = requireReal(arg);
    } else if (arg == "--vf-rtol") {
        options.vfRelativeTolerance = requireReal(arg);
    } else if (arg == "--vf-slope") {
        options.vfSlope = requireValue(arg);
        if (options.vfSlope != "off" && options.vfSlope != "all" && options.vfSlope != "cost") {
            throw std::runtime_error("--vf-slope requires off, all or cost");
        }
    } else if (arg == "--vf-diagnostic") {
        options.vfDiagnostic = requireValue(arg);
        if (options.vfDiagnostic != "derivative" && options.vfDiagnostic != "reference") {
            throw std::runtime_error("--vf-diagnostic requires derivative or reference");
        }
    } else if (arg == "--vf-diagnostic-hz") {
        const auto list = requireValue(arg);
        std::size_t start = 0;
        for (;;) {
            const auto end = list.find(',', start);
            const auto value = list.substr(start, end == std::string::npos ? end : end - start);
            std::size_t consumed = 0;
            const double f = std::stod(value, &consumed);
            if (consumed != value.size() || !std::isfinite(f) || f <= 0.0) {
                throw std::runtime_error("--vf-diagnostic-hz requires positive finite frequencies in Hz");
            }
            options.vfDiagnosticFrequenciesHz.push_back(f);
            if (end == std::string::npos) break;
            start = end + 1;
        }
    } else {
        throw std::runtime_error("Unknown VF option: " + arg);
    }
}

}  // namespace fem::cli
