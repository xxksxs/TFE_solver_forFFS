#pragma once
#include "bpfem/core/AlpsAdaptivity.hpp"

#include <filesystem>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace fem {

enum class SweepStrategy {
    Direct,  // per-frequency full-order solve
    Alps,    // Block projection (default), Ritz or legacy Lanczos-Pade
    Awe,     // Asymptotic Waveform Evaluation (single-point Padé MVP)
    Gawe,    // Galerkin AWE (single-point moment basis ROM)
    Mgawe,   // Multipoint Galerkin AWE (global reduced basis)
    Wcawe,   // Well-Conditioned AWE (orthogonalized moment basis)
    Vf       // Vector Fitting of full-order S-matrix samples
};

enum class PortMethod {
    // Numerical single-mode 2D H(curl) eigensolve on the port face mesh.
    // Internally calls PortModeSolver::solve(faceId), which assembles the
    // port-face stiffness/mass and solves K_port v = k_c^2 M_port v. The
    // dominant (lowest k_c^2) physical eigenmode is used as the port mode.
    // Works for arbitrary cross sections and is the default.
    Numerical,
    // Analytic closed-form TE10 (rectangular only) projected onto FE port
    // DOFs (bpfem::apm). Kept as a legacy / reference path; aborts on
    // non-rectangular ports.
    Analytic,
    // Multi-mode transfinite element (bpfem::tfe). Same 2D eigensolve as
    // Numerical, but keeps the `tfeModesPerPort` lowest physical modes,
    // as either rank-one loads (legacy) or explicit trace coordinates (modalTfe).
    Transfinite
};

// Sparse-solver backend selection. Auto mirrors the legacy compile-time
// choice (PARDISO when built with BPFEM_USE_MKL, else BiCGSTAB) so unchanged
// CLI invocations keep their existing behavior. Direct / BiCGStab override
// the choice at runtime.
enum class LinearSolverKind {
    Auto,
    Direct,
    BiCGStab,
    Gmres,
    Mumps
};

// Iterative-solver preconditioner selection. None = no preconditioning
// (default; matches behavior before Step 3 of strategy-interfaces phase).
// Jacobi = diagonal preconditioner.
// Ilu0 = zero-fill ILU(0).
// Direct backends ignore this field.
enum class PreconditionerKind {
    None,
    Jacobi,
    Ilu0,
    Schwarz
};

inline const char* preconditionerName(PreconditionerKind kind) noexcept {
    switch (kind) {
        case PreconditionerKind::Jacobi: return "jacobi";
        case PreconditionerKind::Ilu0: return "ilu0";
        case PreconditionerKind::Schwarz: return "schwarz";
        case PreconditionerKind::None: return "none";
    }
    return "unknown";
}

struct InputSettings {
    std::filesystem::path aedt = "wg_bp_filter.aedt";
    std::filesystem::path mesh = "current.ngmesh";
    std::filesystem::path inputPairing;
    int basisOrder = 0;
    // Port-mode construction strategy. Default = Numerical (2D H(curl)
    // eigensolve on the port face mesh). Use Analytic only when an exact
    // TE10 closed-form reference is needed on a known rectangular port.
    PortMethod portMethod = PortMethod::Numerical;
    int tfeModesPerPort = 1;
    bool modalTfe = false; // Explicit trace restriction, Zhu & Cangellaris (6.139).
    int wavePortExtraModes = 0;
};

struct OutputSettings {
    // Output root. A run writes into a stable per-sweep subdirectory such as
    // result/result_AWE or result/result_MGAWE; the selected subdirectory is
    // published to a new sibling when the preferred directory already exists.
    std::filesystem::path outDir = "result";
    int fieldOutputOrder = 0;  // 0 means "auto: max(1, basisOrder + 1)"
    bool writeAllFields = true;
    bool matrixFieldsRequested = false;
    std::optional<int> fieldIncidentChannel;
    bool fullSMatrix = false;
    bool preferFullSMatrix = false;
};

struct SweepSettings {
    int maxSweepPoints = 101;
    std::optional<int> sweepPoints;
    SweepStrategy sweepStrategy = SweepStrategy::Direct;
    int alpsOrder = 12;                     // block steps or scalar [q-1/q] Lanczos-Padé order
    std::string alpsModel = "block";
    bool alpsAdaptive = false;
    AlpsAdaptivity alpsAdapt;
    double alpsExpansionFrequencyHz = 0.0;  // 0 means "use band center"
    bool aweFieldPade = false;
    int aweOrder = 8;                       // q for [q-1/q] Padé
    double aweExpansionFrequencyHz = 0.0;   // 0 means "use band center"
    int gaweOrder = 12;                     // single-point Galerkin AWE basis size
    double gaweExpansionFrequencyHz = 0.0;  // 0 means "use band center"
    double gaweDropTolerance = 1.0e-10;     // MGS deflation threshold
    bool mgaweAdaptive = false;
    bool mgaweAdaptiveTrueResidual = false;
    double mgaweTrueResidualTolerance = 1.0e-3;
    bool mgaweTrueResidualToleranceSpecified = false;
    bool mgawe2001 = false;
    std::string mgaweModel = "taylor";
    int mgaweMatrixDegree = 8;
    int mgaweRhsDegree = 8;
    std::vector<std::pair<double, int>> mgaweExpansions;
    int mgawePointCount = 3;                // number of expansion points
    int mgaweOrder = 12;                    // local moment count per expansion point
    double mgaweDropTolerance = 1.0e-10;    // global basis deflation threshold
    bool wcaweCheckMoments = false;
    bool wcaweResidualDiagnostics = false;
    std::optional<double> reportedTrueResidualTolerance;
    bool usesLegacyTrueResidualOption = false;
    int wcaweOrder = 12;                    // target well-conditioned basis size
    double ignoredWcaweExpansionFrequencyHz = 0.0; // Legacy request, kept in the run report.
    double wcaweDropTolerance = 1.0e-12;    // R diagonal / MGS deflation threshold
};

struct VectorFittingSettings {
    int vfPoleCount = 6;
    int vfMaxIterations = 10;
    int vfTrainingPoints = 13;
    int vfValidationPoints = 6;
    std::string vfSampling = "fixed";
    std::string vfSlope;
    std::string vfDiagnostic;
    std::vector<double> vfDiagnosticFrequenciesHz;
    int vfSeedCount = 0;
    bool vfChebyshevSeeds = false;
    double vfMaxGapHz = 0.0;
    int vfSolveBudget = 0;
    double vfAbsoluteTolerance = 1.0e-4;
    double vfRelativeTolerance = 1.0e-2;
};

struct SolverSettings {
    int maxIterations = 400;
    double tolerance = 1.0e-7;
    // Sparse solver backend selection (Step 1 of strategy-interfaces phase).
    LinearSolverKind linearSolver = LinearSolverKind::Auto;
    bool pardisoOutOfCore = false;
    std::string mumpsMode = "incore";
    double mumpsBlrTolerance = 1.0e-10;

    // Iterative-solver preconditioner selection (Step 3).
    PreconditionerKind preconditioner = PreconditionerKind::None;
    int schwarzSubdomains = 8;
    int schwarzOverlap = 1;
    bool schwarzLocalMumps = false;

    // GMRES restart length (only used when linearSolver == Gmres).
    int gmresRestart = 30;
    bool iterativeMklSpmv = false;
};

// The groups own their values. Keep the existing field names for CLI clients and run metadata.
struct Options : InputSettings, OutputSettings, SweepSettings, VectorFittingSettings, SolverSettings {};

}  // namespace fem
