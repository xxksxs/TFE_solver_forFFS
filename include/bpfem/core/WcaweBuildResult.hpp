#pragma once

#include <complex>
#include <cstdint>
#include <string>
#include <vector>

namespace fem::fastsweep {

enum class WcaweTerminationReason {
    ReachedRequestedOrder,
    HappyBreakdown,
    NearSingularUpperTriangularFactor,
    SolverFailure,
    ToleranceExceeded,
    NonFiniteValue
};

struct WcaweStepDiagnostics {
    int order = 0;
    double candidateNormBeforeMgs = 0.0;
    double diagonalAbs = 0.0;
    double diagonalRatio = 0.0;
    double recurrenceResidual = 0.0;
    double basisRelationResidual = 0.0;
    double orthogonalityError = 0.0;
    int reorthogonalizationPasses = 0;
    std::uint64_t triangularSolveCount = 0;
};

struct WcaweLinearSolve {
    double initialResidual = 0.0;
    double finalResidual = 0.0;
    int refinementSteps = 0;
    bool momentCheck = false;
};

struct WcaweBuildResult {
    std::vector<std::vector<std::complex<double>>> basis;
    std::vector<std::complex<double>> upperTriangularU;
    int requestedOrder = 0;
    int achievedOrder = 0;
    WcaweTerminationReason terminationReason =
        WcaweTerminationReason::ReachedRequestedOrder;
    std::string terminationMessage;
    std::vector<WcaweStepDiagnostics> steps;
    std::vector<WcaweLinearSolve> linearSolves;
    double maxRecurrenceResidual = 0.0;
    double maxBasisRelationResidual = 0.0;
    double maxOrthogonalityError = 0.0;
    double minUpperDiagonalAbs = 0.0;
    double upperDiagonalRatio = 0.0;
    double momentMatchingError = 0.0;
    double orthogonalizationSec = 0.0;
    std::uint64_t triangularSolveCount = 0;
};

}  // namespace fem::fastsweep
