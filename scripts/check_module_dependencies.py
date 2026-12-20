"""Static checks on direct includes and file IO. Run with Python 3, no build required.

Checks literal includes in include/bpfem and src, including compatibility headers.
Does not expand macros, conditional compilation or transitive dependencies.
See docs/architecture/dependency-direction.md for the module contracts.
"""

import argparse
import posixpath
import re
import sys
from pathlib import Path


ALGORITHMS = {"sweep", "fastsweep", "mor"}
# Each module may include itself and core. Other entries name public modules
# or individual headers. AssemblyContext borrows topology and port data,
# never an assembler. TFE uses APM only for rectangular geometry detection.
PORT_TYPES = {"fem/EdgeTopology.hpp", "fem/PortModeSolver.hpp"}
SOLVER_API = {
    "linalg/ISparseSolver.hpp", "linalg/IFactorizedSparseSolver.hpp",
    "linalg/IPreconditioner.hpp", "linalg/SparseMatrix.hpp",
    "linalg/SolveResidual.hpp", "linalg/FactorizedSolveSession.hpp",
}
SWEEP_API = {"fem", "bc/WavePortBC.hpp", "post/ResultExtractor.hpp"} | SOLVER_API
ALLOWED = {
    "core": set(),
    "io": set(),
    "linalg": set(),
    "bc": PORT_TYPES | SOLVER_API,
    "apm": PORT_TYPES,
    "fem": {"bc/IBoundaryCondition.hpp"} | SOLVER_API,
    "tfe": {"fem", "apm/AnalyticPortBuilder.hpp"} | SOLVER_API,
    "post": {"fem"},
    "fastsweep": SWEEP_API,
    "sweep": {"tfe", "fastsweep"} | SWEEP_API,
    "mor": set(),
    "factory": {"linalg/ISparseSolver.hpp", "sweep/ISweepStrategy.hpp"},
    "app": {"apm", "bc", "factory", "fem", "io", "post", "tfe", "sweep/ISweepStrategy.hpp"} | SOLVER_API,
    "main.cpp": {"app/Application.hpp"},
}

# Old public paths forward to exactly one header. A caller of a legacy
# algorithm header still depends on its owner, not on shared fastsweep code.
STRATEGIES = {
    f"sweep/{name}Sweep.hpp": f"sweep/{name.lower()}/{name}Sweep.hpp"
    for name in ("Alps", "Awe", "Direct", "Gawe", "Mgawe", "Vf", "Wcawe")
}
FORWARDERS = {
    **STRATEGIES,
    "sweep/VfProbeSampling.hpp": "sweep/vf/VfProbeSampling.hpp",
    "mor/AlpsSweep.hpp": "sweep/AlpsSweep.hpp",
    "fastsweep/LanczosPadeModel.hpp": "sweep/alps/LanczosPadeModel.hpp",
    "fastsweep/PadeApproximant.hpp": "sweep/awe/PadeApproximant.hpp",
    "fastsweep/PolynomialWcaweRecurrence.hpp": "sweep/wcawe/PolynomialWcaweRecurrence.hpp",
    "fastsweep/UpperTriangularBlockAction.hpp": "sweep/wcawe/UpperTriangularBlockAction.hpp",
    "fastsweep/WellConditionedBasisBuilder.hpp": "sweep/wcawe/WellConditionedBasisBuilder.hpp",
    "fastsweep/VectorFitting.hpp": "sweep/vf/VectorFitting.hpp",
    "fastsweep/FastSweepDiagnostics.hpp": "post/FastSweepDiagnostics.hpp",
    "fastsweep/MomentDiagnostics.hpp": "post/MomentDiagnostics.hpp",
    "fastsweep/VectorFitDiagnostics.hpp": "post/VectorFitDiagnostics.hpp",
}
# A spelling change on case-insensitive filesystems must not turn a legacy
# algorithm header into a seemingly shared helper.
FORWARDER_OWNERS = {name.casefold(): owner for name, owner in FORWARDERS.items()}

INCLUDE = re.compile(r'^\s*#\s*include\s*([<"])([^>"]+)[>"]')
STRING = re.compile(r'"(?:\\[^\n]|[^"\\\n])*"')
# Preserve quoted and system header names (including repeated slashes) for
# INCLUDE. Ignore line/block comments and raw string examples, keeping line numbers.
TOKENS = re.compile(
    r"(?P<keep>#\s*include\s*<[^>\n]+>|" + STRING.pattern + r")"
    r"|//[^\n]*|/\*.*?\*/"
    r'|R"(?P<delimiter>[^\s()\\]{0,16})\(.*?\)(?P=delimiter)"',
    re.S,
)
FILE_IO = re.compile(
    r"\b(?:[io]?fstream|fopen|freopen|fwrite|writeDiagnosticsJson)\b"
    r"|\bfilesystem\s*::\s*(?!path\b)\w+"
    r"|\bpost\s*::\s*(?:SweepOutput|VfOutput|OutputWriter)\b"
)


def project_include(source, name, quoted):
    """Return a project-relative path, distinguishing public and private trees."""
    name = name.replace("\\", "/")
    bases = ("include", posixpath.dirname(source)) if quoted else ("include",)
    for base in bases:
        path = posixpath.normpath(posixpath.join(base, name))
        for prefix in ("include/bpfem/", "src/"):
            if path.casefold().startswith(prefix):
                return prefix + path[len(prefix):]
    return None


def module_path(path):
    return path[len("src/"):] if path.startswith("src/") else path[len("include/bpfem/"):]


def allowed(source, module, resolved):
    target = module_path(resolved)
    dependency = target.partition("/")[0]
    if resolved.startswith("src/") and (module != dependency or not source.startswith("src/")):
        return False
    origin = module_path(source)
    if source.startswith("include/") and origin in FORWARDERS:
        return target == FORWARDERS[origin]
    if source == "src/main.cpp":
        return target in ALLOWED[module]
    # Only the sparse and sweep factory implementations choose concrete types.
    if source == "src/factory/SparseSolverFactory.cpp" and dependency == "linalg":
        return True
    if source == "src/factory/SweepStrategyFactory.cpp" and target in STRATEGIES.values():
        return True
    # The analytic projection shares the numerical port's triangle geometry
    # and quadrature. Keep this exception out of the public APM contract.
    if source == "src/apm/AnalyticPortBuilder.cpp" and target == "fem/detail/PortTriangle.hpp":
        return True
    # Validating modal TFE and S derivatives requires excluding extra wave
    # terminations. FEMAssembler also uses the unit-power excitation coefficient.
    if source == "src/fem/FEMAssembler.cpp" and target == "bc/WavePortBC.hpp":
        return True
    # GAWE delegates single-point model construction to MGAWE's public API.
    if source == "include/bpfem/sweep/gawe/GaweSweep.hpp" and target == "sweep/mgawe/MgaweSweep.hpp":
        return True
    owner = FORWARDER_OWNERS.get(target.casefold(), target).split("/")
    if owner[0] == "sweep" and len(owner) >= 3:
        return origin.startswith(f"sweep/{owner[1]}/")
    return dependency in (module, "core") or dependency in ALLOWED[module] or target in ALLOWED[module]


def check(source, module, text):
    if module not in ALLOWED:
        yield 1, f"unclassified module {module}"
        return
    text = TOKENS.sub(lambda m: m["keep"] or " " + "\n" * m[0].count("\n"), text)
    for number, raw in enumerate(text.splitlines(), 1):
        match = INCLUDE.match(raw)
        if match:
            name = match[2]
            target = project_include(source, name, match[1] == '"')
            if module in ALGORITHMS and name == "fstream":
                yield number, "algorithm includes <fstream>"
            elif target and not allowed(source, module, target):
                yield number, f"{module} must not include {target}"
        elif module in ALGORITHMS and FILE_IO.search(STRING.sub(" ", raw)):
            yield number, "algorithm must route output through SweepContext"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", nargs="?", type=Path, default=Path(__file__).resolve().parents[1])
    root = parser.parse_args().root
    checked = failures = 0
    for base in (root / "include" / "bpfem", root / "src"):
        if not base.is_dir():
            parser.error(f"missing source tree {base}")
        for path in sorted(base.rglob("*")):
            if path.suffix.lower() not in {".h", ".hh", ".hpp", ".hxx", ".ipp", ".cpp", ".cc", ".cxx", ".inl"}:
                continue
            module = path.relative_to(base).parts[0]
            checked += 1
            source = path.relative_to(root).as_posix()
            for line, message in check(source, module, path.read_text(encoding="utf-8-sig")):
                print(f"{source}:{line}: {message}", file=sys.stderr)
                failures += 1
    print(f"Checked {checked} source files, {failures} dependency violations")
    return int(failures != 0 or checked == 0)


if __name__ == "__main__":
    sys.exit(main())
