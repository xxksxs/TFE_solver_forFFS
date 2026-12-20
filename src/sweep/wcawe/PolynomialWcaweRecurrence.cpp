#include "bpfem/sweep/wcawe/PolynomialWcaweRecurrence.hpp"
#include "bpfem/core/RunProfile.hpp"
#include "WcaweGroup.hpp"

#include "bpfem/sweep/wcawe/UpperTriangularBlockAction.hpp"
#include "bpfem/sweep/wcawe/WellConditionedBasisBuilder.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace fem::fastsweep {

namespace {

// 判断全阶复向量是否全部为有限值。
bool isFiniteVector(const std::vector<Complex>& values) {
    for (const Complex value : values) {
        if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) {
            return false;
        }
    }
    return true;
}

// 校验算子返回的向量长度和有限性，避免错误回调污染后续递推。
void validateVector(const std::vector<Complex>& values,
                    std::size_t expectedSize,
                    const char* context) {
    if (values.size() != expectedSize) {
        throw std::runtime_error(std::string(context) + " returned the wrong vector size");
    }
    if (!isFiniteVector(values)) {
        throw std::runtime_error(std::string(context) + " returned NaN or Inf");
    }
}

// 将 scale*source 累加到 target，供多个论文校正来源复用同一个全阶 RHS。
void addScaled(std::vector<Complex>& target,
               const std::vector<Complex>& source,
               Complex scale) {
    for (std::size_t i = 0; i < target.size(); ++i) {
        target[i] += scale * source[i];
    }
}

// 返回固定步长 U 的指定对角元绝对值。
double diagonalAbs(const std::vector<Complex>& upper, int stride, int index) {
    return std::abs(
        upper[static_cast<std::size_t>(index) * static_cast<std::size_t>(stride)
              + static_cast<std::size_t>(index)]);
}

// 计算 A0*candidate=rhs 的相对递推残差。
double recurrenceResidual(const PolynomialWcaweModel& model,
                          const std::vector<Complex>& candidate,
                          const std::vector<Complex>& rhs,
                          std::vector<Complex> residual) {
    const StageTimer timer(&RunProfile::wcaweRecurrenceResidual);
    if (residual.empty()) residual = model.applyA0(candidate);
    validateVector(residual, model.fullDimension, "WCAWE A0 operator");
    for (std::size_t i = 0; i < residual.size(); ++i) {
        residual[i] -= rhs[i];
    }
    const double rhsNorm = norm2(rhs);
    if (!std::isfinite(rhsNorm)) {
        throw std::runtime_error("WCAWE: non-finite corrected RHS norm");
    }
    return norm2(residual) / std::max(rhsNorm, 1.0e-300);
}

void validateMatrixOperators(const PolynomialWcaweModel& model) {
    if (model.matrixDegree < 1 || model.applyHigherOrder.size() != model.matrixDegree) {
        throw std::invalid_argument(
            "PolynomialWcaweRecurrence: matrix degree does not match operator count");
    }
    for (const auto& op : model.applyHigherOrder) {
        if (!op) {
            throw std::invalid_argument(
                "PolynomialWcaweRecurrence: matrix coefficient operator is empty");
        }
    }
}

// 校验通用多项式模型和构建选项的基本契约。
void validateInputs(const PolynomialWcaweModel& model,
                    const WcaweBuildOptions& options) {
    if (model.fullDimension == 0 || !model.applyA0 || !model.rhsCoefficientAt) {
        throw std::invalid_argument(
            "PolynomialWcaweRecurrence: incomplete polynomial model");
    }
    validateMatrixOperators(model);
    if (options.requestedOrder < 1
        || !std::isfinite(options.breakdownTolerance)
        || options.breakdownTolerance <= 0.0
        || !std::isfinite(options.recurrenceTolerance)
        || options.recurrenceTolerance <= 0.0
        || !std::isfinite(options.orthogonalityTolerance)
        || options.orthogonalityTolerance <= 0.0
        || options.reorthogonalizationPasses < 1
        || options.reorthogonalizationPasses > 2) {
        throw std::invalid_argument(
            "PolynomialWcaweRecurrence: invalid build options");
    }
}

}  // namespace

// 把 WCAWE 终止枚举转换成稳定字符串，避免输出依赖编译器枚举格式。
const char* wcaweTerminationReasonName(WcaweTerminationReason reason) {
    switch (reason) {
        case WcaweTerminationReason::ReachedRequestedOrder:
            return "reached_requested_order";
        case WcaweTerminationReason::HappyBreakdown:
            return "happy_breakdown";
        case WcaweTerminationReason::NearSingularUpperTriangularFactor:
            return "near_singular_upper_triangular_factor";
        case WcaweTerminationReason::SolverFailure:
            return "solver_failure";
        case WcaweTerminationReason::ToleranceExceeded:
            return "tolerance_exceeded";
        case WcaweTerminationReason::NonFiniteValue:
            return "non_finite_value";
    }
    return "unknown";
}

// 按论文式 (7) 组装一个校正 RHS，并通过式 (9) 的连续子块回代读取历史 U。
std::vector<Complex> PolynomialWcaweRecurrence::assembleCorrectedRhs(
    const PolynomialWcaweModel& model,
    const std::vector<std::vector<Complex>>& basis,
    const std::vector<Complex>& upperTriangularU,
    int stride,
    int n,
    double singularTolerance,
    std::uint64_t* triangularSolveCount) {
    const StageTimer timer(&RunProfile::wcaweCorrectedRhs);
    if (n < 1 || n > stride || basis.size() != static_cast<std::size_t>(n - 1)
        || model.fullDimension == 0
        || std::any_of(basis.begin(), basis.end(), [&](const auto& v) {
               return v.size() != model.fullDimension;
           })) {
        throw std::invalid_argument(
            "PolynomialWcaweRecurrence: inconsistent order in corrected RHS");
    }
    if ((n == 1 || (model.rhsDegree && !model.addSparseRhs)) && !model.rhsCoefficientAt) {
        throw std::invalid_argument("PolynomialWcaweRecurrence: missing RHS coefficient operator");
    }
    if (n == 1) {
        std::vector<Complex> rhs = model.rhsCoefficientAt(0);
        validateVector(rhs, model.fullDimension, "WCAWE RHS coefficient");
        return rhs;
    }

    validateMatrixOperators(model);
    std::vector<Complex> rhs(model.fullDimension, Complex(0.0, 0.0));
    const auto checkAccumulator = [&] {
        if (rhs.size() != model.fullDimension) {
            throw std::runtime_error("WCAWE sparse accumulator changed the corrected RHS dimension");
        }
    };
    const int maxRhsOrder = static_cast<int>(std::min<std::size_t>(model.rhsDegree, n - 1));
    for (int m = 1; m <= maxRhsOrder; ++m) {
        const auto action = UpperTriangularBlockAction::applyToLastUnitVector(
            upperTriangularU, stride, n - 1, n, m, 1,
            singularTolerance, triangularSolveCount);
        if (model.addSparseRhs) {
            model.addSparseRhs(static_cast<std::size_t>(m), action.front(), rhs);
            checkAccumulator();
            continue;
        }
        std::vector<Complex> coefficient =
            model.rhsCoefficientAt(static_cast<std::size_t>(m));
        validateVector(coefficient, model.fullDimension, "WCAWE RHS coefficient");
        addScaled(rhs, coefficient, action.front());
    }

    // This buffer belongs to one corrected RHS. After consuming A1, reuse its
    // storage for every higher-order combination, starting each at zero.
    auto combination = model.applyHigherOrder.front()(basis[static_cast<std::size_t>(n - 2)]);
    validateVector(combination, model.fullDimension, "WCAWE A1 operator");
    addScaled(rhs, combination, Complex(-1.0, 0.0));

    const int maxMatrixOrder = static_cast<int>(std::min<std::size_t>(model.matrixDegree, n - 1));
    for (int m = 2; m <= maxMatrixOrder; ++m) {
        const auto action = UpperTriangularBlockAction::applyToLastUnitVector(
            upperTriangularU, stride, n - 1, n, m, 2,
            singularTolerance, triangularSolveCount);
        if (model.subtractSparseCombination) {
            const bool applied = model.subtractSparseCombination(static_cast<std::size_t>(m), basis, action, rhs);
            checkAccumulator();
            if (applied) continue;
        }
        if (model.applyCombination) {
            if (const auto applied = model.applyCombination(static_cast<std::size_t>(m), basis, action)) {
                validateVector(*applied, model.fullDimension, "WCAWE higher-order operator");
                addScaled(rhs, *applied, Complex(-1.0, 0.0));
                continue;
            }
        }
        std::fill(combination.begin(), combination.end(), Complex{});
        for (int column = 0; column < n - m; ++column) {
            addScaled(combination, basis[static_cast<std::size_t>(column)],
                      action[static_cast<std::size_t>(column)]);
        }
        std::vector<Complex> higherOrder =
            model.applyHigherOrder[static_cast<std::size_t>(m - 1)](combination);
        validateVector(higherOrder, model.fullDimension, "WCAWE higher-order operator");
        addScaled(rhs, higherOrder, Complex(-1.0, 0.0));
    }
    validateVector(rhs, model.fullDimension, "WCAWE corrected RHS");
    return rhs;
}

// 逐阶执行论文校正、A0 回代和 MGS，生成下一阶会继续使用的 V 与 U。
WcaweBuildResult PolynomialWcaweRecurrence::build(
    const PolynomialWcaweModel& model,
    const WcaweSolveFunction& solveAtExpansion,
    const WcaweBuildOptions& options) {
    if (!solveAtExpansion) throw std::invalid_argument("PolynomialWcaweRecurrence: incomplete polynomial model");
    return buildWithProduct(model, [&](const std::vector<Complex>& rhs) {
        return WcaweSolvedCandidate{solveAtExpansion(rhs), {}};
    }, options);
}

WcaweBuildResult PolynomialWcaweRecurrence::buildWithProduct(
    const PolynomialWcaweModel& model,
    const WcaweProductSolveFunction& solveAtExpansion,
    const WcaweBuildOptions& options) {
    if (!solveAtExpansion) throw std::invalid_argument("PolynomialWcaweRecurrence: incomplete polynomial model");
    auto results = WcaweGroup::build({model}, options, [&](const auto&, const auto& rhs) {
        std::vector<WcaweSolvedCandidate> solved;
        solved.push_back(solveAtExpansion(rhs.front()));
        return solved;
    });
    return std::move(results.front());
}

std::vector<WcaweBuildResult> WcaweGroup::build(const Models& models,
                                                const WcaweBuildOptions& options,
                                                const Solve& solve) {
    if (models.empty() || !solve) throw std::invalid_argument("WCAWE: missing column or solver");
    std::vector<WcaweBuildResult> results(models.size());
    std::vector<WellConditionedBasisBuilder> builders(models.size());
    std::vector<std::uint64_t> solvesBefore(models.size());
    for (std::size_t i = 0; i < models.size(); ++i) {
        validateInputs(models[i], options);
        auto& result = results[i];
        result.requestedOrder = options.requestedOrder;
        result.steps.reserve(static_cast<std::size_t>(options.requestedOrder));
        result.minUpperDiagonalAbs = std::numeric_limits<double>::infinity();
        builders[i].reset(options.requestedOrder, options.breakdownTolerance,
                          options.reorthogonalizationPasses);
    }

    std::vector<std::size_t> active;
    std::vector<std::vector<Complex>> batch;
    for (int n = 1; n <= options.requestedOrder; ++n) {
        active.clear();
        batch.clear();
        for (std::size_t i = 0; i < models.size(); ++i) {
            auto& result = results[i];
            if (result.terminationReason != WcaweTerminationReason::ReachedRequestedOrder) continue;
            auto& builder = builders[i];
            solvesBefore[i] = result.triangularSolveCount;
            try {
                batch.push_back(PolynomialWcaweRecurrence::assembleCorrectedRhs(
                    models[i], builder.basis(), builder.upperTriangularU(),
                    builder.stride(), n, options.breakdownTolerance,
                    &result.triangularSolveCount));
                active.push_back(i);
            } catch (const UpperTriangularBreakdown& error) {
                if (n == 1) throw;
                result.terminationReason = WcaweTerminationReason::NearSingularUpperTriangularFactor;
                result.terminationMessage = error.what();
            }
        }
        if (active.empty()) break;
        std::vector<WcaweSolvedCandidate> candidates;
        try {
            candidates = solve(active, batch);
        } catch (const std::exception& error) {
            // Retain the public single-model failure contract. A shared
            // solver failure invalidates the batch and cannot be retried.
            if (n == 1 || models.size() != 1) throw;
            results.front().terminationReason = WcaweTerminationReason::SolverFailure;
            results.front().terminationMessage = error.what();
            break;
        }
        if (candidates.size() != active.size()) throw std::runtime_error("WCAWE: wrong number of solutions");
        for (std::size_t k = 0; k < active.size(); ++k) {
            const auto i = active[k];
            const auto& model = models[i].get();
            auto& result = results[i];
            auto& builder = builders[i];
            auto& rhs = batch[k];
            auto& solved = candidates[k];
            const auto& candidate = solved.field;
            if (candidate.size() != model.fullDimension || !isFiniteVector(candidate)) {
                if (n == 1) {
                    throw std::runtime_error(
                        "PolynomialWcaweRecurrence: invalid first solve result");
                }
                result.terminationReason = WcaweTerminationReason::NonFiniteValue;
                result.terminationMessage =
                    "solver returned a wrong-sized or non-finite candidate";
                continue;
            }

            const double residual = recurrenceResidual(model, candidate, rhs, std::move(solved.checkedProduct));
            if (!std::isfinite(residual) || residual > options.recurrenceTolerance) {
                result.terminationReason = WcaweTerminationReason::ToleranceExceeded;
                result.terminationMessage = "Relative recurrence residual exceeds tolerance at order " + std::to_string(n);
                continue;
            }
            const auto orthogonalizationStarted = std::chrono::steady_clock::now();
            // Equation (7) has consumed this RHS. Reuse it for the independent
            // equation (8) check without modifying the original candidate.
            const WcaweAppendResult append = builder.appendWithWorkspace(candidate, rhs);
            result.orthogonalizationSec += std::chrono::duration<double>(
                std::chrono::steady_clock::now() - orthogonalizationStarted).count();
            if (!append.accepted) {
                if (n == 1) {
                    throw std::runtime_error(
                        "PolynomialWcaweRecurrence: first WCAWE candidate broke down");
                }
                result.terminationReason =
                    append.candidateNormBeforeMgs <= options.breakdownTolerance
                        ? WcaweTerminationReason::HappyBreakdown
                        : WcaweTerminationReason::NearSingularUpperTriangularFactor;
                result.terminationMessage =
                    "MGS produced a near-zero U diagonal at order " + std::to_string(n);
                continue;
            }

            if (append.orthogonalityError > options.orthogonalityTolerance) {
                throw std::runtime_error("WCAWE basis orthogonality exceeds tolerance at order " + std::to_string(n));
            }
            const double diagonal = append.diagonalAbs;
            result.minUpperDiagonalAbs = std::min(result.minUpperDiagonalAbs, diagonal);
            double maxDiagonal = 0.0;
            for (int index = 0; index < n; ++index) {
                maxDiagonal = std::max(
                    maxDiagonal,
                    diagonalAbs(builder.upperTriangularU(), builder.stride(), index));
            }
            result.upperDiagonalRatio =
                maxDiagonal / std::max(result.minUpperDiagonalAbs, 1.0e-300);

            WcaweStepDiagnostics step;
            step.order = n;
            step.candidateNormBeforeMgs = append.candidateNormBeforeMgs;
            step.diagonalAbs = diagonal;
            step.diagonalRatio = result.upperDiagonalRatio;
            step.recurrenceResidual = residual;
            step.basisRelationResidual = append.basisRelationResidual;
            step.orthogonalityError = append.orthogonalityError;
            step.reorthogonalizationPasses = append.reorthogonalizationPasses;
            step.triangularSolveCount =
                result.triangularSolveCount - solvesBefore[i];
            result.steps.push_back(step);
            result.maxRecurrenceResidual =
                std::max(result.maxRecurrenceResidual, residual);
            result.maxBasisRelationResidual =
                std::max(result.maxBasisRelationResidual, append.basisRelationResidual);
            result.maxOrthogonalityError =
                std::max(result.maxOrthogonalityError, append.orthogonalityError);
        }
    }

    for (std::size_t i = 0; i < models.size(); ++i) {
        auto& result = results[i];
        auto& builder = builders[i];
        result.achievedOrder = builder.dimension();
        result.upperTriangularU = builder.upperTriangularU();
        result.basis = builder.takeBasis();
        if (result.achievedOrder == options.requestedOrder) {
            result.terminationReason = WcaweTerminationReason::ReachedRequestedOrder;
            result.terminationMessage.clear();
        }
        if (!std::isfinite(result.minUpperDiagonalAbs)) {
            result.minUpperDiagonalAbs = 0.0;
        }
        result.momentMatchingError =
            std::max(result.maxRecurrenceResidual, result.maxBasisRelationResidual);
    }
    return results;
}

}  // namespace fem::fastsweep
