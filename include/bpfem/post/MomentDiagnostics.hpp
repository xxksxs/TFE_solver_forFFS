#pragma once

#include "bpfem/core/WcaweBuildResult.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace fem::fastsweep {

// Schema 1 writes flat fields, including legacy defaults for unselected methods.
struct PadeDiagnostics {
    double padeCoefficientMatchingError = 0.0;
    double padeInputPivotRatio = 0.0;
    double padeOutputPivotRatio = 0.0;
};

struct WcaweDiagnostics {
    struct ColumnSolves {
        std::size_t incidentChannel; // 1-based S-matrix column, not the AEDT object ID
        std::vector<WcaweLinearSolve> solves;
    };
    std::vector<ColumnSolves> wcaweLinearSolves;
    // 兼容旧结果读取器；WCAWE v2 中该字段等于 basis relation residual。
    double wcaweMomentReconstructionError = 0.0;
    double wcaweRecurrenceResidualMax = 0.0;
    double wcaweBasisRelationResidualMax = 0.0;
    double wcaweOrthogonalityError = 0.0;
    double wcaweMinUpperDiagonalAbs = 0.0;
    double wcaweUpperDiagonalRatio = 0.0;
    std::uint64_t wcaweTriangularSolveCount = 0;
    int wcaweBreakdownOrder = 0;
    std::string wcaweTerminationReason;
    double wcaweMomentMatchingError = 0.0;
};

struct LanczosDiagnostics {
    double lanczosBiorthogonalityError = 0.0;
    double lanczosTridiagonalLeakage = 0.0;
    double lanczosFinalCoupling = 0.0;
    double momentMatchingError = 0.0;
    double lanczosRecurrenceResidual = 0.0;
    int lookAheadCount = 0;
    int selectiveReorthogonalizationCount = 0;
    double poleResidueReconstructionError = 0.0;
    int spuriousPoleCount = 0;
    double portLinearizationSec = 0.0;
    double lanczosOperatorSec = 0.0;
    double poleDecompositionSec = 0.0;
    bool lanczosBreakdownDetected = false;
};

}  // namespace fem::fastsweep
