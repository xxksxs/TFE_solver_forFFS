#if defined(_MSC_VER)
#define NOMINMAX
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#include <crtdbg.h>
#endif

#include "TestWorkspace.hpp"
#include "../src/core/ReportFormatting.hpp"
#include "bpfem/app/Application.hpp"
#include "bpfem/core/RunEnvironment.hpp"
#include "bpfem/core/RunReport.hpp"
#include "bpfem/core/SimulationConfig.hpp"
#include "bpfem/core/Utilities.hpp"
#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/io/AEDTParser.hpp"
#include "bpfem/io/NGMeshParser.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"
#include "bpfem/linalg/MumpsBackend.hpp"
#include "bpfem/linalg/PardisoBackend.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <limits>
#include <new>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

// Only this test executable replaces throwing scalar new. Fail one allocation
// on the calling thread, then let cleanup, exceptions and diagnostics allocate.
namespace {
struct Fault {
    std::size_t minimum = 0, ordinal = 0, seen = 0;
    bool triggered = false;
};
thread_local Fault fault;
}

void* operator new(std::size_t bytes) {
    bool candidate = fault.ordinal && bytes >= fault.minimum;
#if defined(_MSVC_STL_VERSION) && _ITERATOR_DEBUG_LEVEL != 0
    // The checked STL allocates an iterator proxy even inside noexcept
    // string/vector constructors. Throwing there calls terminate before
    // BP-FEM can see the exception. Exclude only this size on those builds.
    candidate = candidate && bytes != sizeof(std::_Container_proxy);
#endif
    if (candidate && ++fault.seen == fault.ordinal) {
        fault.triggered = true;
        fault.ordinal = 0;
        throw std::bad_alloc{};
    }
    if (auto* p = std::malloc(bytes ? bytes : 1)) return p;
    throw std::bad_alloc{};
}

void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }

namespace {
int failures = 0;
std::size_t totalHits = 0;

// A successful operation must return the entire unmodified value, even when
// streams handle an allocation exception internally. Discover allocation sites
// with a normal call because STL implementations allocate differently.
template<class Operation>
void check(const char* name, std::size_t minimum, Operation operation) {
    if (!operation()) throw std::runtime_error(name);
    fault = {minimum, std::numeric_limits<std::size_t>::max()};
    if (!operation()) throw std::runtime_error(name);
    const auto count = fault.seen;
    fault = {};
    std::size_t hits = 0;
    for (std::size_t i = 1; i <= count; ++i) {
        fault = {minimum, i};
        bool exact = false;
        try {
            exact = operation();
        } catch (const std::bad_alloc&) {
            if (!fault.triggered) throw;
            exact = true;
        } catch (const std::runtime_error&) {
            if (!fault.triggered) throw;
            exact = true;  // Refusing an incomplete operation is valid.
        }
        hits += fault.triggered;
        fault = {};
        if (!exact) {
            std::fprintf(stderr, "Silent data loss in %s at allocation %zu\n", name, i);
            ++failures;
        }
    }
    if (count && !hits) throw std::runtime_error("No measured allocation reached the fault injector");
    totalHits += hits;
    std::printf("%s: %zu injections\n", name, hits);
}

std::filesystem::path put(const char* file, const std::string& bytes) {
    const auto path = bpfem_test::fixtureRoot() / file;
    std::ofstream out(path, std::ios::binary);
    out << bytes;
    out.close();
    if (!out) throw std::runtime_error("Failed to prepare input fixture");
    return path;
}

// Fail only inside the operation. A later diagonal may fail after earlier
// rows were prepared. Both the CSR cache and its dynamic source must agree.
void checkDynamicConstraints(bool zero, bool diagonal) {
    using Column = std::vector<std::complex<double>>;
    const Column x{1., 2., 3.}, initial{19., 23., 29.};
    const std::unordered_set<int> rows{1, 2};
    for (std::size_t ordinal = 1; ; ++ordinal) {
        fem::SparseMatrix matrix(3);
        matrix.add(0, 0, 4.);
        matrix.add(0, 1, 2.);
        matrix.add(0, 2, 3.);
        matrix.add(1, 2, 5.);
        if (diagonal) {
            matrix.add(1, 1, 7.);
            matrix.add(2, 2, 8.);
        }
        const auto original = matrix.multiply(x);
        const auto* storage = matrix.values().data();
        auto rhs = initial;
        fault = {1, ordinal};
        try {
            if (zero) matrix.imposeZeroDirichlet(rows, rhs);
            else matrix.imposeDirichlet(1, rhs.back(), rhs);
        } catch (const std::bad_alloc&) {
            const bool injected = fault.triggered;
            fault = {};
            if (!injected) throw;
            ++totalHits;
            const bool unchanged = matrix.isCompressed() && matrix.values().data() == storage
                                && rhs == initial && matrix.multiply(x) == original;
            matrix.add(0, 0, 0.);  // Invalidate CSR and recompute from the row maps.
            if (!unchanged || matrix.multiply(x) != original) {
                std::fprintf(stderr, "Dynamic Dirichlet changed on allocation failure %zu (zero=%d)\n",
                             ordinal, static_cast<int>(zero));
                ++failures;
            }
            continue;
        }
        fault = {};
        const Column product = zero ? Column{4., 2., 3.} : Column{13., 2., diagonal ? 27. : 3.};
        const Column expected = zero ? Column{19., 0., 0.} : Column{-39., 29., -116.};
        if (matrix.multiply(x) != product || rhs != expected) {
            throw std::runtime_error("Incorrect dynamic Dirichlet result");
        }
        std::printf("Dynamic Dirichlet zero=%d diagonal=%d: %zu injections\n",
                    static_cast<int>(zero), static_cast<int>(diagonal), ordinal - 1);
        break;
    }
}

// A failed injection must not publish either half of a new trace or leave
// an old sparsity revision attached to new coupling weights.
void checkPortReplacement(bool existing, bool multi) {
    const fem::Mesh mesh;
    const fem::EdgeTopology topology(mesh);
    fem::PortMode old;
    old.faceId = 7;
    old.cutoffWavenumberSquared = 1.;
    old.couplingWeights = {{1, 1.}};
    auto replacement = old;
    replacement.cutoffWavenumberSquared = 2.;
    replacement.couplingWeights = {{2, 5.}, {3, 6.}};
    for (std::size_t ordinal = 1; ; ++ordinal) {
        fem::PortModeSolver modes(mesh, topology);
        if (multi) modes.setMultiMode(7, {7, {old}, 0});
        else if (existing) modes.setPrecomputed(7, old);
        fem::MultiPortMode next{7, {old, replacement}, 1};
        const auto revision = modes.couplingRevision();
        fault = {1, ordinal};
        try {
            modes.setMultiMode(7, std::move(next));
        } catch (const std::bad_alloc&) {
            const bool injected = fault.triggered;
            fault = {};
            if (!injected) throw;
            ++totalHits;
            const auto& signal = modes.solve(7);
            const auto* group = modes.multiMode(7);
            // With no prior injection this empty mesh resolves to an empty mode.
            const bool unchanged = existing
                ? signal.cutoffWavenumberSquared == 1. && signal.couplingWeights == old.couplingWeights
                : signal.cutoffWavenumberSquared == 0. && signal.couplingWeights.empty();
            if (!unchanged || signal.faceId != 7 || modes.couplingRevision() != revision ||
                (group != nullptr) != multi ||
                (group && (group->modes.size() != 1 || group->modes[0].couplingWeights != old.couplingWeights))) {
                std::fprintf(stderr, "Partial port replacement at allocation %zu (existing=%d multi=%d)\n",
                             ordinal, static_cast<int>(existing), static_cast<int>(multi));
                ++failures;
            }
            continue;
        }
        fault = {};
        const auto* group = modes.multiMode(7);
        if (!group || group->excitationModeIndex != 1 || group->modes.size() != 2 ||
            group->modes[1].couplingWeights != replacement.couplingWeights ||
            modes.solve(7).couplingWeights != replacement.couplingWeights ||
            modes.couplingRevision() != revision + 1) throw std::runtime_error("Incomplete mode replacement");
        // The reference passed as weights belongs to the group being replaced.
        modes.setLumpedPort(7, group->modes[1].couplingWeights, 50.);
        if (modes.multiMode(7) || modes.solve(7).couplingWeights != replacement.couplingWeights ||
            modes.couplingRevision() != revision + 2) throw std::runtime_error("Lost aliased port weights");
        if (ordinal == 1) throw std::runtime_error("No port allocation was intercepted");
        std::printf("Port replacement existing=%d multi=%d: %zu injections\n",
                    static_cast<int>(existing), static_cast<int>(multi), ordinal - 1);
        break;
    }
}

#if defined(BPFEM_USE_MKL) || defined(BPFEM_USE_MUMPS)
template<class Backend>
void checkProfiledReplacement(Backend& solver) {
    using fem::linalg::FactorizedSolveSession;
    fem::SparseMatrix first(2), second(2);
    first.add(0, 0, 2.);
    first.add(1, 1, 4.);
    second.add(0, 0, 3.);
    second.add(1, 1, 6.);
    const std::vector<std::complex<double>> rhs{6., 12.};
    const auto verify = [&](FactorizedSolveSession& session, double expected) {
        const auto result = session.solve(rhs);
        if (result.status != fem::SolveStatus::Converged || result.field.size() != 2 ||
            !(std::abs(result.field[0] - expected) < 1.e-12 && std::abs(result.field[1] - expected) < 1.e-12))
            throw std::runtime_error("Wrong solution from a profiled session");
    };
    fem::RunProfile profile;
    const fem::ProfileScope scope(profile);
    {
        FactorizedSolveSession original(solver, first);
        verify(original, 3.);
    }
    // First allocation compresses the dynamic graph for the profile, before
    // the direct backend has a chance to invalidate the preceding factors.
    fault = {1, 1};
    try {
        FactorizedSolveSession rejected(solver, second);
    } catch (const std::bad_alloc&) {
        if (!fault.triggered) throw;
    }
    const bool injected = fault.triggered;
    fault = {};
    if (!injected || second.isCompressed() || profile.systems.count != 1)
        throw std::runtime_error("Expected a failure during profiled CSR compression");
    ++totalHits;
    try {
        (void)solver.solveFactorized(rhs);
        std::fprintf(stderr, "%s retained old factors after compression failed\n", solver.name());
        ++failures;
    } catch (const std::logic_error&) {
        // MUMPS rejects a missing factorization.
    } catch (const std::runtime_error&) {
        // PARDISO rejects a missing factorization.
    }
    // A complete CSR that the backend subsequently rejects still belongs
    // in the count of attempted systems, including unsuccessful runs.
    const fem::SparseMatrix empty;
    try {
        FactorizedSolveSession invalid(solver, empty);
        throw std::runtime_error("Accepted an empty matrix");
    } catch (const std::invalid_argument&) {}
    FactorizedSolveSession recovered(solver, second);
    verify(recovered, 2.);
    if (profile.systems.count != 3 || profile.systems.minEntries != 0 || profile.systems.maxEntries != 2)
        throw std::runtime_error("Lost attempted-system statistics during recovery");
    std::printf("%s profiled replacement: one injection and a recovered solve\n", solver.name());
}
#endif

void exercise() {
    checkPortReplacement(false, false);
    checkPortReplacement(true, false);
    checkPortReplacement(true, true);
#ifdef BPFEM_USE_MKL
    fem::linalg::PardisoBackend pardiso;
    checkProfiledReplacement(pardiso);
#endif
#ifdef BPFEM_USE_MUMPS
    fem::linalg::MumpsBackend mumps(fem::linalg::MumpsMode::InCore, 1.e-12);
    checkProfiledReplacement(mumps);
#endif
    for (const bool zero : {false, true}) {
        checkDynamicConstraints(zero, false);
        checkDynamicConstraints(zero, true);
    }
    const auto content = std::string(98304, '\0') + "BoundType='Radiation'";
    const auto project = put("binary.aedt", content);
    check("binary read", 32768, [&] { return fem::readTextFile(project) == content; });
    if (!fem::readTextFile(put("empty.aedt", "")).empty()) throw std::runtime_error("Empty input changed");

    const auto file = put("abc.csv", "abc");
    check("SHA-256", 16, [&] {
        fem::RunReport report;
        fem::captureRunOutputs(report, file);
        return report.sParametersSha256 == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad";
    });
    check("report number", 16, [] {
        return fem::report::precise(std::numeric_limits<double>::max()) == "1.7976931348623157e+308";
    });

    fem::Options options;
    options.inputPairing = put("pair.txt",
        "format=bp-fem-input-pairing-1\naedt_sha256=a\nmesh_sha256=m\ndesign=D\nvariation=V\n"
        "setup=Setup\nsweep=Sweep\nstart_hz=9000000000\nend_hz=10000000000\n#" + std::string(98304, '-') +
        "\nport_line.1=12,13,0,0,0,1,0,0\n");
    check("pairing port line", 32768, [&] {
        fem::RunReport report;
        report.aedtSha256 = "a";
        report.meshSha256 = "m";
        fem::captureInputPairing(report, options);
        return report.inputPairing && report.inputPairing->portLines.count(1) == 1;
    });

    const std::string name(256, 'a');
    const auto variable = put("variable.aedt", "VariableProp('" + name + "', 'A', 'B', '7mm')\n");
    check("project variable", 256, [&] {
        const auto parsed = fem::AEDTParser{}.parse(variable);
        const auto it = parsed.variablesSI.find(name);
        return it != parsed.variablesSI.end() && it->second == 7.0e-3;
    });
    std::string longArg(98304, 'x');
    char* args[] = {longArg.data()};
    check("command line", 32768, [&] {
        const auto env = fem::captureRunEnvironment(1, args);
        return env.commandLine == longArg;
    });
    const auto mesh = put("mesh.ngmesh", "user_unit_name " + longArg + "\n"
        "body_id 1 " + longArg + " body_name Dielectric nvelems_on_body 1\n"
        "facet_id 9 " + longArg + " face_ids 3\n");
    check("mesh attributes", 32768, [&] {
        const auto parsed = fem::NGMeshParser{}.parse(mesh);
        const auto body = parsed.bodies.find(1);
        const auto facet = parsed.facets.find(9);
        return parsed.unitName == longArg && body != parsed.bodies.end() && body->second.name == "Dielectric"
            && facet != parsed.facets.end() && facet->second.faceId == 3;
    });
    if (!totalHits) throw std::runtime_error("No allocations were intercepted");
    // An allocation can fail while constructing the publisher, before any
    // staging directory exists. The portable entry point must return failure.
    char app[] = "bp_fem_solver", invalid[] = "--invalid-option";
    char* argv[] = {app, invalid, nullptr};
    fault = {1, 1};
    const int status = fem::runApplication(2, argv);
    const bool injected = fault.triggered;
    fault = {};
    if (!injected) throw std::runtime_error("Startup allocation failure was not injected");
    if (status != 1) throw std::runtime_error("Startup allocation failure accepted");
}
}

int main() {
#if defined(_MSC_VER)
    // A failed assertion must reach CTest without opening a desktop dialog.
    SetErrorMode(GetErrorMode() | SEM_FAILCRITICALERRORS | SEM_NOGPFAULTERRORBOX | SEM_NOOPENFILEERRORBOX);
    _set_error_mode(_OUT_TO_STDERR);
    _set_abort_behavior(0, _CALL_REPORTFAULT);
#if defined(_DEBUG)
    for (const int kind : {_CRT_ERROR, _CRT_ASSERT}) {
        _CrtSetReportMode(kind, _CRTDBG_MODE_FILE);
        _CrtSetReportFile(kind, _CRTDBG_FILE_STDERR);
    }
#endif
#endif
    try {
        exercise();
        return failures ? 1 : 0;
    } catch (const std::exception& error) {
        std::fprintf(stderr, "Allocation check failed: %s\n", error.what());
        return 1;
    }
}
