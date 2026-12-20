#include "bpfem/app/Application.hpp"
#include "CommandLine.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fem::cli {

std::string Parser::requireValue(const std::string& name) {
    if (i + 1 >= argc) {
        throw std::runtime_error("Missing value for " + name);
    }
    return argv[++i];
}

int Parser::requireInteger(const std::string& name) {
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
}

double Parser::requireReal(const std::string& name) {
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
}

bool Parser::readInput(const std::string& arg) {
    if (arg == "--aedt") {
        options.aedt = std::filesystem::u8path(requireValue(arg));
    } else if (arg == "--mesh") {
        options.mesh = std::filesystem::u8path(requireValue(arg));
    } else if (arg == "--input-pairing") {
        options.inputPairing = std::filesystem::u8path(requireValue(arg));
    } else if (arg == "--basis-order") {
        options.basisOrder = requireInteger(arg);
        if (options.basisOrder < 0 || options.basisOrder > 1) {
            throw std::runtime_error("--basis-order must be 0 or 1");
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
    } else if (arg == "--tfe-formulation") {
        const auto value = requireValue(arg);
        if (value != "legacy" && value != "modal") {
            throw std::runtime_error("--tfe-formulation requires legacy or modal");
        }
        tfeFormulationSpecified = true;
        options.modalTfe = value == "modal";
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
    } else {
        return false;
    }
    return true;
}

bool Parser::readOutput(const std::string& arg) {
    if (arg == "--out") {
        options.outDir = std::filesystem::u8path(requireValue(arg));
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
    } else {
        return false;
    }
    return true;
}

bool Parser::readSolver(const std::string& arg) {
    if (arg == "--max-iterations") {
        options.maxIterations = requireInteger(arg);
        if (options.maxIterations < 1) throw std::runtime_error("--max-iterations must be positive");
    } else if (arg == "--tolerance") {
        options.tolerance = requireReal(arg);
        if (!(options.tolerance > 0.)) throw std::runtime_error("--tolerance must be positive");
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
    } else {
        return false;
    }
    return true;
}

std::optional<Options> Parser::run(std::ostream& help) {
    for (; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            writeHelp(help);
            return std::nullopt;
        }
        if (arg.rfind("--vf-", 0) == 0) {
            readVf(arg);
        } else if (!readInput(arg) && !readOutput(arg) && !readSolver(arg) && !readSweep(arg)
                   && !readAlps(arg) && !readAwe(arg) && !readMgawe(arg)) {
            throw std::runtime_error("Unknown option: " + arg);
        }
    }
    validate();
    return std::move(options);
}

std::optional<Options> parse(int argc, char** argv, std::ostream& help) {
    return Parser(argc, argv).run(help);
}

}  // namespace fem::cli

namespace fem {

Options parseOptions(int argc, char** argv) {
    auto options = cli::parse(argc, argv, std::cout);
    if (!options) std::exit(0);
    return std::move(*options);
}

}  // namespace fem
