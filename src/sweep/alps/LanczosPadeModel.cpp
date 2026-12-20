#include "bpfem/sweep/alps/LanczosPadeModel.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace fem::fastsweep {
namespace {

using Complex = LanczosPadeModel::Complex;
using Vector = LanczosPadeModel::Vector;
constexpr double lookAheadProjectionTolerance = 1.0e-8;

// 从目标向量中减去一个带复系数的基向量。
void subtractScaled(Vector& target, const Vector& basis, Complex scale) {
    for (std::size_t i = 0; i < target.size(); ++i) {
        target[i] -= scale * basis[i];
    }
}

// Compare to the original recurrence, before reorthogonalization or look-ahead.
double recurrenceDifferenceNorm(const Vector& original, const Vector& next, Complex lower) {
    double squared = 0.0;
    for (std::size_t i = 0; i < original.size(); ++i) {
        squared += std::norm(original[i] - next[i] * lower);
    }
    return std::sqrt(squared);
}

// 候选方向未被再正交化时，投影检查测得的范数也用于击穿判定。
double rightProjectionError(const Vector& candidate,
                            const std::vector<Vector>& leftBasis, double& length) {
    length = norm2(candidate);
    const double scale = std::max(length, 1.0e-300);
    double error = 0.0;
    for (const auto& left : leftBasis) {
        error = std::max(error, std::abs(bilinear(left, candidate)) / scale);
    }
    return error;
}

// 计算左候选向量对已有右基的最大相对投影。
double leftProjectionError(const Vector& candidate,
                           const std::vector<Vector>& rightBasis, double& length) {
    length = norm2(candidate);
    const double scale = std::max(length, 1.0e-300);
    double error = 0.0;
    for (const auto& right : rightBasis) {
        error = std::max(error, std::abs(bilinear(candidate, right)) / scale);
    }
    return error;
}

// 对右候选向量执行两遍选择性双正交化。
void reorthogonalizeRight(Vector& candidate,
                          const std::vector<Vector>& rightBasis,
                          const std::vector<Vector>& leftBasis) {
    for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t i = 0; i < rightBasis.size(); ++i) {
            subtractScaled(candidate, rightBasis[i], bilinear(leftBasis[i], candidate));
        }
    }
}

// 对左候选向量执行两遍选择性双正交化。
void reorthogonalizeLeft(Vector& candidate,
                         const std::vector<Vector>& rightBasis,
                         const std::vector<Vector>& leftBasis) {
    for (int pass = 0; pass < 2; ++pass) {
        for (std::size_t i = 0; i < rightBasis.size(); ++i) {
            subtractScaled(candidate, leftBasis[i], bilinear(candidate, rightBasis[i]));
        }
    }
}

// 将算子像正交投影到当前双正交基的补空间。
void projectComplement(Vector& right,
                       Vector& left,
                       const std::vector<Vector>& rightBasis,
                       const std::vector<Vector>& leftBasis) {
    // An invalid look-ahead used to fail inside bilinear. Reject either
    // malformed image before modifying its partner and keep that error type.
    if (right.size() != rightBasis.front().size() || left.size() != leftBasis.front().size()) {
        throw std::invalid_argument("LanczosPadeModel: projection image has the wrong size");
    }
    reorthogonalizeRight(right, rightBasis, leftBasis);
    reorthogonalizeLeft(left, rightBasis, leftBasis);
}

struct CandidatePair {
    Vector& right;
    Vector& left;
    Complex coupling;
    double scale;
    double score;
};

CandidatePair scorePair(Vector& right, double rightNorm, Vector& left, double leftNorm) {
    const double scale = std::max(rightNorm * leftNorm, 1.0e-300);
    const Complex coupling = bilinear(left, right);
    const double score = std::abs(coupling) / scale;
    if (!std::isfinite(scale) || !std::isfinite(score)) {
        throw std::runtime_error("LanczosPadeModel: non-finite look-ahead coupling");
    }
    return {right, left, coupling, scale, score};
}

// Keep candidate order for ties. Each direction already in the winning
// pair remains in place; only transfer buffers from the new Krylov layer.
std::optional<Complex> selectLookAhead(Vector& right, double rightNorm,
                                       Vector& left, double leftNorm,
                                       std::pair<Vector, Vector>& images, double tolerance) {
    auto& [lookRight, lookLeft] = images;
    const double lookRightNorm = norm2(lookRight);
    const double lookLeftNorm = norm2(lookLeft);
    const CandidatePair candidates[] = {
        scorePair(lookRight, lookRightNorm, left, leftNorm),
        scorePair(right, rightNorm, lookLeft, lookLeftNorm),
        scorePair(lookRight, lookRightNorm, lookLeft, lookLeftNorm)
    };
    const auto best = std::max_element(
        std::begin(candidates), std::end(candidates),
        [](const CandidatePair& a, const CandidatePair& b) { return a.score < b.score; });
    if (best->score <= tolerance || std::abs(best->coupling) <= tolerance * best->scale) {
        return std::nullopt;
    }
    if (&best->right != &right) right = std::move(best->right);
    if (&best->left != &left) left = std::move(best->left);
    return best->coupling;
}

// βγ = s^T r. The diagnostic compares against the original three-term
// recurrence, including any correction by reorthogonalization or look-ahead.
struct RecurrenceStep {
    Complex lower;
    Complex upper;
    double residual;
};

RecurrenceStep normalizePair(Vector& right, Vector& left, Complex coupling,
                             const Vector& originalRight, double imageNorm) {
    const Complex lower = std::sqrt(coupling);
    const Complex upper = coupling / lower;
    for (auto& value : right) value /= lower;
    for (auto& value : left) value /= upper;
    const double residual = recurrenceDifferenceNorm(originalRight, right, lower)
        / std::max(imageNorm, 1.0e-300);
    if (!std::isfinite(residual)) {
        throw std::runtime_error("LanczosPadeModel: non-finite recurrence residual");
    }
    return {lower, upper, residual};
}

double relativeProjectionError(const std::vector<Vector>& rightBasis,
                               const std::vector<Vector>& leftBasis,
                               const Vector& reducedOperator,
                               const LanczosPadeModel::Operator& applyRight) {
    const std::size_t dimension = rightBasis.size();
    std::vector<double> leftNorms;
    leftNorms.reserve(dimension);
    for (const auto& left : leftBasis) {
        leftNorms.push_back(norm2(left));
    }

    double maxError = 0.0;
    for (std::size_t col = 0; col < dimension; ++col) {
        const auto image = applyRight(rightBasis[col]);
        if (image.size() != rightBasis[col].size()) {
            throw std::runtime_error("LanczosPadeModel: look-ahead projection operator returned the wrong size");
        }
        const double imageNorm = norm2(image);
        for (std::size_t row = 0; row < dimension; ++row) {
            const Complex expected = reducedOperator[row * dimension + col];
            const Complex projected = bilinear(leftBasis[row], image);
            const double scale = std::max({leftNorms[row] * imageNorm, std::abs(expected),
                                           std::numeric_limits<double>::min()});
            const double error = std::abs(projected - expected) / scale;
            if (!std::isfinite(scale) || !std::isfinite(error)) {
                return std::numeric_limits<double>::infinity();
            }
            maxError = std::max(maxError, error);
        }
    }
    return maxError;
}

}  // namespace

bool LanczosPadeModel::finiteComplex(Complex value) {
    return std::isfinite(value.real()) && std::isfinite(value.imag());
}

// 用分离的左右算子构造标准双边 Lanczos 三项递推。
void LanczosPadeModel::build(const Vector& rightStart,
                             const Vector& leftOutput,
                             const Operator& applyRight,
                             const Operator& applyTranspose,
                             int order,
                             double breakdownTolerance,
                             bool retainReconstructionBasis,
                             bool retainLeftBasisForDiagnostics) {
    buildImpl(rightStart, leftOutput, applyRight, applyTranspose, {}, order,
              breakdownTolerance, retainReconstructionBasis,
              retainLeftBasisForDiagnostics);
}

// 用成对算子构造模型，使右、左移动可共享一次批量稀疏回代。
void LanczosPadeModel::buildPaired(const Vector& rightStart,
                                   const Vector& leftOutput,
                                   const Operator& applyRight,
                                   const PairedOperator& applyPair,
                                   int order,
                                   double breakdownTolerance,
                                   bool retainReconstructionBasis,
                                   bool retainLeftBasisForDiagnostics) {
    if (!applyPair) {
        *this = LanczosPadeModel{};
        lastSolveSucceeded_ = false;
        throw std::runtime_error("LanczosPadeModel: paired operator is empty");
    }
    buildImpl(rightStart, leftOutput, applyRight, {}, applyPair, order,
              breakdownTolerance, retainReconstructionBasis,
              retainLeftBasisForDiagnostics);
}

// 生成 alpha/beta/gamma 三项系数，并在真正耦合击穿时尝试一次 2x2 look-ahead。
void LanczosPadeModel::buildImpl(const Vector& rightInput,
                                 const Vector& leftInput,
                                 const Operator& applyRight,
                                 const Operator& applyTranspose,
                                 const PairedOperator& applyPair,
                                 int order,
                                 double breakdownTolerance,
                                 bool retainReconstructionBasis,
                                 bool retainLeftBasisForDiagnostics) try {
    ready_ = false;
    dimension_ = 0;
    breakdownDetected_ = false;
    happyBreakdown_ = false;
    poleResidueReady_ = false;
    lastSolveSucceeded_ = false;
    biorthogonalityError_ = 0.0;
    tridiagonalLeakage_ = 0.0;
    finalCouplingMagnitude_ = 0.0;
    recurrenceResidual_ = 0.0;
    momentMatchingError_ = 0.0;
    poleResidueReconstructionError_ = 0.0;
    poleDecompositionSec_ = 0.0;
    lookAheadCount_ = 0;
    selectiveReorthogonalizationCount_ = 0;

    if (rightInput.empty() || rightInput.size() != leftInput.size()) {
        throw std::runtime_error("LanczosPadeModel: incompatible start vectors");
    }
    if (!std::isfinite(breakdownTolerance) || breakdownTolerance <= 0.) {
        throw std::invalid_argument("LanczosPadeModel: breakdown tolerance must be finite and positive");
    }
    if (order < 1 || !applyRight) {
        throw std::runtime_error("LanczosPadeModel: invalid order or right operator");
    }
    if (!applyPair && !applyTranspose) {
        throw std::runtime_error("LanczosPadeModel: transpose operator is empty");
    }

    const double rightNorm = norm2(rightInput);
    const double leftNorm = norm2(leftInput);
    if (!std::isfinite(rightNorm) || !std::isfinite(leftNorm)) {
        throw std::runtime_error("LanczosPadeModel: non-finite initial norm");
    }
    if (rightNorm <= std::numeric_limits<double>::min()
        || leftNorm <= std::numeric_limits<double>::min()) {
        throw std::runtime_error("LanczosPadeModel: start vector is numerically zero");
    }

    // Inputs may refer to this model's old operator or basis columns. Reuse the
    // moment-validation snapshots before invalidating those references.
    originalRightStart_ = rightInput;
    originalLeftOutput_ = leftInput;
    const auto& rightStart = originalRightStart_;
    const auto& leftOutput = originalLeftOutput_;
    rightBasis_.clear();
    leftBasis_.clear();
    reducedOperator_.clear();
    reducedRightStart_.clear();
    reducedOutput_.clear();
    poleEigenvalues_.clear();
    poleWeights_.clear();

    Vector firstRight = rightStart;
    for (auto& value : firstRight) {
        value /= rightNorm;
    }
    const Complex initialOverlap = bilinear(leftOutput, firstRight);
    if (!finiteComplex(initialOverlap)) {
        throw std::runtime_error("LanczosPadeModel: non-finite initial overlap");
    }
    if (std::abs(initialOverlap) <= breakdownTolerance * leftNorm) {
        throw std::runtime_error(
            "LanczosPadeModel: left/right start vectors have zero transfer moment");
    }
    Vector firstLeft = leftOutput;
    for (auto& value : firstLeft) {
        value /= initialOverlap;
    }

    // Order limits iterations. Only reserve for independent columns in
    // the input space; the recurrence itself must still detect breakdown.
    const auto reserveColumns = std::min(static_cast<std::size_t>(order), rightStart.size());
    std::vector<Vector> rightBasis;
    std::vector<Vector> leftBasis;
    rightBasis.reserve(reserveColumns);
    leftBasis.reserve(reserveColumns);
    rightBasis.push_back(std::move(firstRight));
    leftBasis.push_back(std::move(firstLeft));
    std::vector<Complex> alpha;
    std::vector<Complex> beta;
    std::vector<Complex> gamma;
    alpha.reserve(reserveColumns);
    beta.reserve(reserveColumns - 1);
    gamma.reserve(reserveColumns - 1);

    // 让选择性再双正交化在双正交漂移进入结果精度前触发；该阈值
    // 仍允许绝大多数稳定步保持纯三项递推。
    const double reorthogonalizationTolerance = std::max(
        breakdownTolerance, 100.0 * std::numeric_limits<double>::epsilon());
    bool usedLookAhead = false;
    Vector rawRightCandidate;
    for (int j = 0; j < order; ++j) {
        Vector rightImage;
        Vector leftImage;
        if (j + 1 < order) {
            if (applyPair) {
                auto images = applyPair(rightBasis[static_cast<std::size_t>(j)],
                                        leftBasis[static_cast<std::size_t>(j)]);
                rightImage = std::move(images.first);
                leftImage = std::move(images.second);
            } else {
                rightImage = applyRight(rightBasis[static_cast<std::size_t>(j)]);
                leftImage = applyTranspose(leftBasis[static_cast<std::size_t>(j)]);
            }
        } else {
            rightImage = applyRight(rightBasis[static_cast<std::size_t>(j)]);
        }
        if (rightImage.size() != rightStart.size()
            || (j + 1 < order && leftImage.size() != rightStart.size())) {
            throw std::runtime_error("LanczosPadeModel: operator returned the wrong size");
        }

        const Complex diagonal = bilinear(
            leftBasis[static_cast<std::size_t>(j)], rightImage);
        if (!finiteComplex(diagonal)) {
            throw std::runtime_error("LanczosPadeModel: non-finite projected diagonal");
        }
        alpha.push_back(diagonal);
        if (j + 1 == order) {
            break;
        }

        const double rightImageNorm = norm2(rightImage);
        const double leftImageNorm = norm2(leftImage);
        Vector rightCandidate = std::move(rightImage);
        Vector leftCandidate = std::move(leftImage);
        subtractScaled(rightCandidate, rightBasis[static_cast<std::size_t>(j)], diagonal);
        subtractScaled(leftCandidate, leftBasis[static_cast<std::size_t>(j)], diagonal);
        if (j > 0) {
            subtractScaled(rightCandidate, rightBasis[static_cast<std::size_t>(j - 1)],
                           gamma[static_cast<std::size_t>(j - 1)]);
            subtractScaled(leftCandidate, leftBasis[static_cast<std::size_t>(j - 1)],
                           beta[static_cast<std::size_t>(j - 1)]);
        }
        rawRightCandidate = rightCandidate;

        double rightCandidateNorm = 0., leftCandidateNorm = 0.;
        if (rightProjectionError(rightCandidate, leftBasis, rightCandidateNorm) > reorthogonalizationTolerance
            || leftProjectionError(leftCandidate, rightBasis, leftCandidateNorm) > reorthogonalizationTolerance) {
            projectComplement(rightCandidate, leftCandidate, rightBasis, leftBasis);
            ++selectiveReorthogonalizationCount_;
            rightCandidateNorm = norm2(rightCandidate);
            leftCandidateNorm = norm2(leftCandidate);
        }

        Complex coupling = bilinear(leftCandidate, rightCandidate);
        finalCouplingMagnitude_ = std::abs(coupling);
        const double couplingScale = std::max(
            rightCandidateNorm * leftCandidateNorm, std::numeric_limits<double>::min());
        if (!std::isfinite(couplingScale) || !std::isfinite(finalCouplingMagnitude_)
            || !std::isfinite(rightImageNorm) || !std::isfinite(leftImageNorm)) {
            throw std::runtime_error("LanczosPadeModel: non-finite recurrence norm or coupling");
        }
        if (rightCandidateNorm <= breakdownTolerance * std::max(rightImageNorm, 1.0)
            || leftCandidateNorm <= breakdownTolerance * std::max(leftImageNorm, 1.0)) {
            happyBreakdown_ = true;
            breakdownDetected_ = true;
            break;
        }

        if (std::abs(coupling) <= breakdownTolerance * couplingScale) {
            // 最小 look-ahead：生成下一 Krylov 层，并从三个交叉配对中选择
            // 数值耦合最强的一对。若仍失败则显式终止，不制造虚假基向量。
            std::pair<Vector, Vector> lookImages = applyPair
                ? applyPair(rightCandidate, leftCandidate)
                : std::make_pair(applyRight(rightCandidate),
                                 applyTranspose(leftCandidate));
            projectComplement(lookImages.first, lookImages.second, rightBasis, leftBasis);
            ++lookAheadCount_;
            const auto selected = selectLookAhead(rightCandidate, rightCandidateNorm,
                                                   leftCandidate, leftCandidateNorm,
                                                   lookImages, breakdownTolerance);
            if (!selected) {
                breakdownDetected_ = true;
                break;
            }
            coupling = *selected;
            usedLookAhead = true;
        }

        const auto step = normalizePair(rightCandidate, leftCandidate, coupling,
                                        rawRightCandidate, rightImageNorm);
        recurrenceResidual_ = std::max(recurrenceResidual_, step.residual);
        beta.push_back(step.lower);
        gamma.push_back(step.upper);
        rightBasis.push_back(std::move(rightCandidate));
        leftBasis.push_back(std::move(leftCandidate));
    }

    const std::size_t dimension = rightBasis.size();
    Vector reducedOperator(dimension * dimension);
    for (std::size_t i = 0; i < dimension; ++i) {
        reducedOperator[i * dimension + i] = alpha[i];
        if (i + 1 < dimension) {
            reducedOperator[(i + 1) * dimension + i] = beta[i];
            reducedOperator[i * dimension + i + 1] = gamma[i];
        }
    }
    // An accepted look-ahead pair can invalidate even non-adjacent entries of T.
    if (usedLookAhead) {
        const double error = relativeProjectionError(rightBasis, leftBasis, reducedOperator, applyRight);
        if (error > lookAheadProjectionTolerance) {
            breakdownDetected_ = true;
            std::ostringstream message;
            message << "LanczosPadeModel: look-ahead projection check failed for T = W^T G V"
                    << " (relative error " << error << ", tolerance " << lookAheadProjectionTolerance << ')';
            throw std::runtime_error(message.str());
        }
    }
    dimension_ = static_cast<int>(dimension);
    reducedOperator_ = std::move(reducedOperator);

    reducedRightStart_.resize(static_cast<std::size_t>(dimension_));
    reducedOutput_.resize(static_cast<std::size_t>(dimension_));
    for (int i = 0; i < dimension_; ++i) {
        reducedRightStart_[static_cast<std::size_t>(i)] =
            bilinear(leftBasis[static_cast<std::size_t>(i)], rightStart);
        reducedOutput_[static_cast<std::size_t>(i)] =
            bilinear(leftOutput, rightBasis[static_cast<std::size_t>(i)]);
    }

    for (int i = 0; i < dimension_; ++i) {
        for (int j = 0; j < dimension_; ++j) {
            const Complex expected = i == j ? Complex(1.0, 0.0) : Complex(0.0, 0.0);
            const double error = std::abs(bilinear(leftBasis[static_cast<std::size_t>(i)],
                                                   rightBasis[static_cast<std::size_t>(j)]) - expected);
            if (!std::isfinite(error)) {
                throw std::runtime_error("LanczosPadeModel: non-finite biorthogonality check");
            }
            biorthogonalityError_ = std::max(biorthogonalityError_, error);
        }
    }
    Complex projectedMoment(0.0, 0.0);
    for (int i = 0; i < dimension_; ++i) {
        projectedMoment += reducedOutput_[static_cast<std::size_t>(i)]
            * reducedRightStart_[static_cast<std::size_t>(i)];
    }
    const Complex exactMoment = bilinear(leftOutput, rightStart);
    momentMatchingError_ = std::abs(projectedMoment - exactMoment)
        / std::max(std::abs(exactMoment), 1.0e-300);
    if (!std::isfinite(momentMatchingError_)) {
        throw std::runtime_error("LanczosPadeModel: non-finite moment matching error");
    }

    if (retainLeftBasisForDiagnostics) {
        // 单元测试需要同时观察左右基，因此在小系统中保留两份。
        rightBasis_ = std::move(rightBasis);
        leftBasis_ = std::move(leftBasis);
    } else if (retainReconstructionBasis) {
        // 大网格只保留场重构所需右基，移动可避免 q 个全尺寸向量的峰值复制。
        rightBasis_ = std::move(rightBasis);
    }
    ready_ = lastSolveSucceeded_ = true;
    buildPoleResidues();
} catch (...) {
    // A rejected look-ahead keeps its diagnostics, never a usable transfer model.
    ready_ = poleResidueReady_ = lastSolveSucceeded_ = false;
    dimension_ = 0;
    rightBasis_.clear();
    leftBasis_.clear();
    reducedOperator_.clear();
    reducedRightStart_.clear();
    reducedOutput_.clear();
    poleEigenvalues_.clear();
    poleWeights_.clear();
    throw;
}

}  // namespace fem::fastsweep
