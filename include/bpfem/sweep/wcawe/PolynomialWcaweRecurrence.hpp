#pragma once

#include "bpfem/core/WcaweBuildResult.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"

#include <cstdint>
#include <functional>
#include <optional>
#include <string>
#include <vector>

namespace fem::fastsweep {

using WcaweLinearOperator =
    std::function<std::vector<Complex>(const std::vector<Complex>&)>;
using WcaweRhsCoefficientFunction =
    std::function<std::vector<Complex>(std::size_t order)>;
using WcaweSolveFunction =
    std::function<std::vector<Complex>(const std::vector<Complex>& rhs)>;

// A product belongs to this candidate and corrected RHS only. Leave it empty
// when the solve did not check the same A0, so the recurrence applies A0 itself.
struct WcaweSolvedCandidate {
    std::vector<Complex> field;
    std::vector<Complex> checkedProduct;
};
using WcaweProductSolveFunction =
    std::function<WcaweSolvedCandidate(const std::vector<Complex>& rhs)>;

struct PolynomialWcaweModel {
    std::size_t fullDimension = 0;
    std::size_t matrixDegree = 0;
    std::size_t rhsDegree = 0;
    WcaweLinearOperator applyA0;
    std::vector<WcaweLinearOperator> applyHigherOrder;
    WcaweRhsCoefficientFunction rhsCoefficientAt;
    // Optional action of A_m on a linear combination of columns. A null result
    // requests ordinary full-space assembly (e.g. a nonzero mass term).
    std::function<std::optional<std::vector<Complex>>(
        std::size_t, const std::vector<std::vector<Complex>>&, const std::vector<Complex>&)> applyCombination;
    // Optional validated accumulators for sparse coefficients. A false
    // matrix result leaves the RHS unchanged and requests the ordinary path.
    std::function<void(std::size_t, Complex, std::vector<Complex>&)> addSparseRhs;
    std::function<bool(std::size_t, const std::vector<std::vector<Complex>>&,
                       const std::vector<Complex>&, std::vector<Complex>&)> subtractSparseCombination;
};

struct WcaweBuildOptions {
    int requestedOrder = 12;
    double breakdownTolerance = 1.0e-12;
    double recurrenceTolerance = 1.0e-10;
    double orthogonalityTolerance = 1.0e-10;
    int reorthogonalizationPasses = 2;
};

class PolynomialWcaweRecurrence {
public:
    // 按 Slone 2003 式 (7)-(9)逐阶生成正交 WCAWE 基及上三角系数 U。
    static WcaweBuildResult build(
        const PolynomialWcaweModel& model,
        const WcaweSolveFunction& solveAtExpansion,
        const WcaweBuildOptions& options = {});

    static WcaweBuildResult buildWithProduct(
        const PolynomialWcaweModel& model,
        const WcaweProductSolveFunction& solveAtExpansion,
        const WcaweBuildOptions& options = {});

    // 组装第 n 阶论文校正 RHS；n 使用一基索引，basis/U 必须已包含前 n-1 阶。
    static std::vector<Complex> assembleCorrectedRhs(
        const PolynomialWcaweModel& model,
        const std::vector<std::vector<Complex>>& basis,
        const std::vector<Complex>& upperTriangularU,
        int stride,
        int n,
        double singularTolerance,
        std::uint64_t* triangularSolveCount = nullptr);
};

// 返回稳定的英文终止原因，供日志与 JSON 使用。
const char* wcaweTerminationReasonName(WcaweTerminationReason reason);

}  // namespace fem::fastsweep
