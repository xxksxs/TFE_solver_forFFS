#include "bpfem/app/Application.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace fem {

// Parse the bp_fem_solver command line into an Options struct. Each option
// takes either zero or one value (`--flag` vs `--flag <value>`), with the
// value consumed via the requireValue lambda to give a precise error if the
// user dropped the value. Unknown options throw rather than silently
// continue. The full list of supported flags + valid values is mirrored in
// the --help text emitted at the end of the parser.
Options parseOptions(int argc, char** argv) {
    Options options;
    bool alpsOrderSpecified = false;
    bool alpsLegacyOrderSpecified = false;
    bool fieldWritingSpecified = false;
    bool sOutputSpecified = false;
    bool vfOptionsSpecified = false;
    bool vfSamplesSpecified = false;
    bool vfProbeOptionsSpecified = false;
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        auto requireValue = [&](const std::string& name) -> std::string {
            if (i + 1 >= argc) {
                throw std::runtime_error("Missing value for " + name);
            }
            return argv[++i];
        };
        auto requireInteger = [&](const std::string& name) {
            const auto value = requireValue(name);
            std::size_t consumed = 0;
            const auto error = name + " requires an integer";
            int parsed;
            try {
                parsed = std::stoi(value, &consumed);
            } catch (const std::logic_error&) {
                throw std::runtime_error(error);
            }
            if (consumed != value.size()) {
                throw std::runtime_error(error);
            }
            return parsed;
        };
        auto requireReal = [&](const std::string& name) {
            const auto value = requireValue(name);
            std::size_t consumed = 0;
            const auto error = name + " requires a finite number";
            double parsed;
            try {
                parsed = std::stod(value, &consumed);
            } catch (const std::logic_error&) {
                throw std::runtime_error(error);
            }
            if (consumed != value.size() || !std::isfinite(parsed)) {
                throw std::runtime_error(error);
            }
            return parsed;
        };
        if (arg == "--aedt") {
            options.aedt = requireValue(arg);
        } else if (arg == "--mesh") {
            options.mesh = requireValue(arg);
        } else if (arg == "--input-pairing") {
            options.inputPairing = requireValue(arg);
        } else if (arg == "--out") {
            options.outDir = requireValue(arg);
        } else if (arg == "--max-sweep-points") {
            options.maxSweepPoints = requireInteger(arg);
        } else if (arg == "--sweep-points") {
            options.sweepPoints = requireInteger(arg);
            if (*options.sweepPoints < 1) throw std::runtime_error("--sweep-points must be positive");
        } else if (arg == "--max-iterations") {
            options.maxIterations = requireInteger(arg);
        } else if (arg == "--basis-order") {
            options.basisOrder = requireInteger(arg);
            if (options.basisOrder < 0 || options.basisOrder > 1) {
                throw std::runtime_error("--basis-order must be 0 or 1");
            }
        } else if (arg == "--field-output-order") {
            options.fieldOutputOrder = requireInteger(arg);
            if (options.fieldOutputOrder < 1 || options.fieldOutputOrder > 3) {
                throw std::runtime_error("--field-output-order must be in [1, 3]");
            }
        } else if (arg == "--field-incident") {
            options.fieldIncidentChannel = requireInteger(arg);
            if (*options.fieldIncidentChannel < 1) {
                throw std::runtime_error("--field-incident must be a positive channel number");
            }
        } else if (arg == "--tolerance") {
            options.tolerance = requireReal(arg);
        } else if (arg == "--write-all-fields") {
            options.writeAllFields = true;
            fieldWritingSpecified = true;
        } else if (arg == "--no-write-all-fields") {
            options.writeAllFields = false;
            fieldWritingSpecified = true;
        } else if (arg == "--s-output") {
            const std::string mode = requireValue(arg);
            if (mode != "matrix" && mode != "legacy") {
                throw std::runtime_error("--s-output must be 'matrix' or 'legacy'");
            }
            options.fullSMatrix = mode == "matrix";
            sOutputSpecified = true;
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
        } else if (arg.rfind("--vf-", 0) == 0) {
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
        } else if (arg == "--awe-field-pade") {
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
        } else if (arg == "--mgawe-expansion") {
            const double hz = requireReal(arg);
            const int order = requireInteger(arg);
            if (!std::isfinite(hz) || hz <= 0.0 || order < 1) {
                throw std::runtime_error("--mgawe-expansion requires a positive frequency in Hz and order");
            }
            options.mgaweExpansions.emplace_back(hz, order);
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
        } else if (arg == "--report-true-residual" || arg == "--require-true-residual") {
            const double tolerance = requireReal(arg);
            if (tolerance <= 0.0) {
                throw std::runtime_error(arg + " must be a finite positive number");
            }
            options.reportedTrueResidualTolerance = tolerance;
            options.usesLegacyTrueResidualOption |= arg == "--require-true-residual";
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
        } else if (arg == "--port-method") {
            const std::string m = requireValue(arg);
            if (m == "numerical" || m == "npm") {
                options.portMethod = PortMethod::Numerical;
            } else if (m == "analytic") {
                options.portMethod = PortMethod::Analytic;
            } else if (m == "tfe" || m == "transfinite") {
                options.portMethod = PortMethod::Transfinite;
            } else {
                throw std::runtime_error("--port-method must be 'numerical', 'analytic', or 'tfe'");
            }
        } else if (arg == "--tfe-modes-per-port") {
            options.tfeModesPerPort = requireInteger(arg);
            if (options.tfeModesPerPort < 1) {
                throw std::runtime_error("--tfe-modes-per-port must be >= 1");
            }
        } else if (arg == "--wave-port-extra-modes") {
            options.wavePortExtraModes = requireInteger(arg);
            if (options.wavePortExtraModes < 0 || options.wavePortExtraModes == std::numeric_limits<int>::max()) {
                throw std::runtime_error("--wave-port-extra-modes must be a nonnegative count that leaves room for the signal mode");
            }
        } else if (arg == "--linear-solver") {
            const std::string m = requireValue(arg);
            if (m == "auto") {
                options.linearSolver = LinearSolverKind::Auto;
            } else if (m == "direct") {
                options.linearSolver = LinearSolverKind::Direct;
            } else if (m == "bicgstab") {
                options.linearSolver = LinearSolverKind::BiCGStab;
            } else if (m == "gmres") {
                options.linearSolver = LinearSolverKind::Gmres;
            } else if (m == "mumps") {
                options.linearSolver = LinearSolverKind::Mumps;
            } else {
                throw std::runtime_error("--linear-solver must be auto, direct, bicgstab, gmres or mumps");
            }
        } else if (arg == "--pardiso-mode") {
            const auto mode = requireValue(arg);
            if (mode != "incore" && mode != "ooc") {
                throw std::runtime_error("--pardiso-mode must be 'incore' or 'ooc'");
            }
            options.pardisoOutOfCore = mode == "ooc";
        } else if (arg == "--mumps-mode") {
            options.mumpsMode = requireValue(arg);
            if (options.mumpsMode != "incore" && options.mumpsMode != "ooc"
                && options.mumpsMode != "blr") {
                throw std::runtime_error("--mumps-mode must be incore, ooc or blr");
            }
        } else if (arg == "--mumps-blr-tolerance") {
            options.mumpsBlrTolerance = requireReal(arg);
            if (!(options.mumpsBlrTolerance > 0.0 && options.mumpsBlrTolerance < 1.0)) {
                throw std::runtime_error("--mumps-blr-tolerance must be between 0 and 1");
            }
        } else if (arg == "--schwarz-local-solver") {
            const auto value = requireValue(arg);
            if (value != "pardiso" && value != "mumps") {
                throw std::runtime_error("--schwarz-local-solver must be pardiso or mumps");
            }
            options.schwarzLocalMumps = value == "mumps";
        } else if (arg == "--schwarz-subdomains") {
            options.schwarzSubdomains = requireInteger(arg);
            if (options.schwarzSubdomains < 1) {
                throw std::runtime_error("--schwarz-subdomains must be >= 1");
            }
        } else if (arg == "--schwarz-overlap") {
            options.schwarzOverlap = requireInteger(arg);
            if (options.schwarzOverlap < 0) {
                throw std::runtime_error("--schwarz-overlap must be >= 0");
            }
        } else if (arg == "--precon") {
            const std::string m = requireValue(arg);
            if (m == "none") {
                options.preconditioner = PreconditionerKind::None;
            } else if (m == "jacobi") {
                options.preconditioner = PreconditionerKind::Jacobi;
            } else if (m == "ilu0") {
                options.preconditioner = PreconditionerKind::Ilu0;
            } else if (m == "schwarz") {
                options.preconditioner = PreconditionerKind::Schwarz;
            } else {
                throw std::runtime_error("--precon must be none, jacobi, ilu0 or schwarz");
            }
        } else if (arg == "--iterative-spmv") {
            const auto value = requireValue(arg);
            if (value != "native" && value != "mkl") {
                throw std::runtime_error("--iterative-spmv must be native or mkl");
            }
            options.iterativeMklSpmv = value == "mkl";
        } else if (arg == "--gmres-restart") {
            options.gmresRestart = requireInteger(arg);
            if (options.gmresRestart < 1) {
                throw std::runtime_error("--gmres-restart must be >= 1");
            }
        } else if (arg == "--help" || arg == "-h") {
            std::cout << "Usage: bp_fem_solver [--aedt wg_bp_filter.aedt] [--mesh current.ngmesh] [--out result]\n"
                      << "                     [--input-pairing <manifest>]\n"
                      << "                     [--sweep-points <count>] [--max-sweep-points 101]\n"
                      << "                     [--max-iterations 400] [--tolerance 1e-7]\n"
                      << "                     [--basis-order 0|1] [--field-output-order 1|2|3]\n"
                      << "                     [--write-all-fields|--no-write-all-fields]\n"
                      << "                     [--field-incident <1-based channel>] (matrix field output, default channel 1)\n"
                      << "                     [--sweep direct|alps|awe|gawe|mgawe|wcawe|vf]\n"
                      << "                     [--s-output matrix|legacy] (VF requires matrix output)\n"
                      << "                     [--alps-order 12] [--alps-krylov-order <deprecated-alias>] [--alps-expansion <Hz>]\n"
                      << "                     [--awe-order 8] [--awe-expansion <Hz>] [--awe-field-pade]\n"
                      << "                     [--gawe-order 12] [--gawe-expansion <Hz>] [--gawe-drop-tolerance 1e-10]\n"
                      << "                     [--mgawe-points 3] [--mgawe-order 12] [--mgawe-drop-tolerance 1e-10] [--mgawe-adaptive|--mgawe-2001]\n"
                      << "                     [--mgawe-adaptive-true-residual] [--mgawe-true-residual-tolerance 1e-3]\n"
                      << "                     [--mgawe-expansion <Hz> <order>] (repeatable)\n"
                      << "                     [--wcawe-order 12] [--wcawe-drop-tolerance 1e-12] [--wcawe-check-moments] [--wcawe-residual-diagnostics]\n"
                      << "                     [--report-true-residual <tolerance>] for MGAWE/WCAWE paper modes (diagnostics only)\n"
                      << "                     [--vf-poles 6] [--vf-max-iters 10] [--vf-samples 13] [--vf-check-points 6]\n"
                      << "                     [--vf-sampling fixed|adaptive|adaptive-probe] (default fixed)\n"
                      << "                     --vf-samples sets the fixed count or the adaptive training limit\n"
                      << "                     adaptive-probe requires --vf-seed-count N --vf-max-gap-hz Hz --vf-solve-budget N\n"
                      << "                       [--vf-seed-layout uniform|chebyshev] (budget includes final blind checks)\n"
                      << "                     [--vf-atol 1e-4] [--vf-rtol 1e-2] (VF requires oneMKL)\n"
                      << "                     [--vf-slope off|all|cost (adaptive-probe only)]\n"
                      << "                     [--vf-diagnostic derivative|reference --vf-diagnostic-hz Hz[,Hz...]]\n"
                      << "                     [--port-method numerical|analytic|tfe] [--tfe-modes-per-port N]\n"
                      << "                     [--wave-port-extra-modes N] (numerical Direct/VF ports, default 0)\n"
                      << "                     [--linear-solver auto|direct|bicgstab|gmres|mumps]\n"
                      << "                     [--precon none|jacobi|ilu0|schwarz] [--gmres-restart 30]\n"
                      << "                     [--iterative-spmv native|mkl]\n"
                      << "                     [--pardiso-mode incore|ooc] [--mumps-mode incore|ooc|blr]\n"
                      << "                     [--mumps-blr-tolerance 1e-10] [--schwarz-subdomains 8]\n"
                      << "                     [--schwarz-overlap 1] [--schwarz-local-solver pardiso|mumps]\n";
            std::exit(0);
        } else {
            throw std::runtime_error("Unknown option: " + arg);
        }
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
            || (options.sweepStrategy != SweepStrategy::Mgawe && options.sweepStrategy != SweepStrategy::Wcawe))) {
        throw std::runtime_error("--report-true-residual (legacy --require-true-residual) requires a MGAWE or WCAWE paper mode");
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
    if (options.sweepStrategy == SweepStrategy::Vf) {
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
    if (options.fullSMatrix) {
        if (options.sweepStrategy != SweepStrategy::Direct && options.sweepStrategy != SweepStrategy::Mgawe
            && options.sweepStrategy != SweepStrategy::Wcawe && options.sweepStrategy != SweepStrategy::Vf) {
            throw std::runtime_error("--s-output matrix requires --sweep direct, mgawe, wcawe or vf");
        }
        if (options.portMethod == PortMethod::Transfinite && options.tfeModesPerPort != 1) {
            throw std::runtime_error("--s-output matrix requires one mode per physical port");
        }
    }
    options.preferFullSMatrix = !sOutputSpecified
        && (options.sweepStrategy == SweepStrategy::Direct || options.sweepStrategy == SweepStrategy::Mgawe
            || options.sweepStrategy == SweepStrategy::Wcawe);
    return options;
}

}  // namespace fem
