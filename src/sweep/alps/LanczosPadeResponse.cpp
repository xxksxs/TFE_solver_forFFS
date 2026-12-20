#include "bpfem/sweep/alps/LanczosPadeModel.hpp"

#include "bpfem/fastsweep/LinearAlgebra.hpp"

#ifdef BPFEM_USE_MKL
#include <mkl_lapacke.h>
#endif

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace fem::fastsweep {
namespace {

std::size_t indexOf(int row, int column, int dimension) {
    return static_cast<std::size_t>(row) * dimension + column;
}

}  // namespace

// 用 Thomas 递推求解三对角 Padé 系统，病态时回退到稠密主元法。
LanczosPadeModel::Vector LanczosPadeModel::solveReduced(
    Complex parameter,
    int activeDimension) const {
    lastSolveSucceeded_ = false;
    if (!ready()) {
        throw std::runtime_error("LanczosPadeModel::solveReduced called before build");
    }
    if (!finiteComplex(parameter)) {
        throw std::runtime_error("LanczosPadeModel: non-finite transfer parameter");
    }
    const int q = std::max(1, std::min(activeDimension, dimension_));
    Vector diagonal(static_cast<std::size_t>(q));
    Vector upper(static_cast<std::size_t>(std::max(0, q - 1)));
    Vector lower(static_cast<std::size_t>(std::max(0, q - 1)));
    Vector rhs(reducedRightStart_.begin(),
               reducedRightStart_.begin() + static_cast<std::ptrdiff_t>(q));
    for (int i = 0; i < q; ++i) {
        diagonal[static_cast<std::size_t>(i)] = Complex(1.0, 0.0)
            - parameter * reducedOperator_[indexOf(i, i, dimension_)];
        if (i + 1 < q) {
            upper[static_cast<std::size_t>(i)] =
                -parameter * reducedOperator_[indexOf(i, i + 1, dimension_)];
            lower[static_cast<std::size_t>(i)] =
                -parameter * reducedOperator_[indexOf(i + 1, i, dimension_)];
        }
    }

    bool stable = true;
    constexpr double pivotTolerance = 1.0e-14;
    for (int i = 1; i < q; ++i) {
        const Complex pivot = diagonal[static_cast<std::size_t>(i - 1)];
        if (std::abs(pivot) <= pivotTolerance) {
            stable = false;
            break;
        }
        const Complex factor = lower[static_cast<std::size_t>(i - 1)] / pivot;
        diagonal[static_cast<std::size_t>(i)] -=
            factor * upper[static_cast<std::size_t>(i - 1)];
        rhs[static_cast<std::size_t>(i)] -= factor * rhs[static_cast<std::size_t>(i - 1)];
    }
    if (stable && std::abs(diagonal.back()) > pivotTolerance) {
        rhs.back() /= diagonal.back();
        for (int i = q - 2; i >= 0; --i) {
            if (std::abs(diagonal[static_cast<std::size_t>(i)]) <= pivotTolerance) {
                stable = false;
                break;
            }
            rhs[static_cast<std::size_t>(i)] =
                (rhs[static_cast<std::size_t>(i)]
                 - upper[static_cast<std::size_t>(i)] * rhs[static_cast<std::size_t>(i) + 1])
                / diagonal[static_cast<std::size_t>(i)];
        }
    } else {
        stable = false;
    }
    // A finite Thomas solution can still be inaccurate after pivot growth.
    // Check the original tridiagonal equations in O(q), including after pivoting.
    const auto residualOk = [&] {
        double error = 0., scale = 0.;
        for (int i = 0; i < q; ++i) {
            const auto j = static_cast<std::size_t>(i);
            const Complex center = (1. - parameter * reducedOperator_[indexOf(i, i, dimension_)]) * rhs[j];
            const Complex left = i ? lower[j - 1] * rhs[j - 1] : Complex{};
            const Complex right = i + 1 < q ? upper[j] * rhs[j + 1] : Complex{};
            const Complex b = reducedRightStart_[j];
            const double residual = std::abs(left + center + right - b);
            if (!std::isfinite(residual)) return false;
            error = std::max(error, residual);
            scale = std::max({scale, std::abs(left), std::abs(center), std::abs(right), std::abs(b)});
        }
        // Four terms per row. Use the largest term to avoid overflow in the scale.
        return std::isfinite(scale) && error <= 128. * std::numeric_limits<double>::epsilon() * scale;
    };
    if (stable && std::all_of(rhs.begin(), rhs.end(), finiteComplex) && residualOk()) {
        lastSolveSucceeded_ = true;
        return rhs;
    }

    Vector matrix(static_cast<std::size_t>(q) * q, Complex(0.0, 0.0));
    for (int i = 0; i < q; ++i) {
        matrix[indexOf(i, i, q)] = Complex(1.0, 0.0)
            - parameter * reducedOperator_[indexOf(i, i, dimension_)];
        if (i + 1 < q) {
            matrix[indexOf(i, i + 1, q)] =
                -parameter * reducedOperator_[indexOf(i, i + 1, dimension_)];
            matrix[indexOf(i + 1, i, q)] =
                -parameter * reducedOperator_[indexOf(i + 1, i, dimension_)];
        }
    }
    rhs.assign(reducedRightStart_.begin(),
               reducedRightStart_.begin() + static_cast<std::ptrdiff_t>(q));
    if (!denseSolve(matrix, rhs, q)) {
        throw std::runtime_error("LanczosPadeModel: reduced Padé system is singular");
    }
    if (!residualOk()) {
        throw std::runtime_error("LanczosPadeModel: pivoted Padé solve failed its residual check");
    }
    lastSolveSucceeded_ = true;
    return rhs;
}

// 用指定截断阶数评估三对角模型。
LanczosPadeModel::Complex LanczosPadeModel::evaluateAtOrder(
    Complex parameter,
    int activeDimension) const {
    const int q = std::max(1, std::min(activeDimension, dimension_));
    const auto coordinates = solveReduced(parameter, q);
    Complex value(0.0, 0.0);
    for (int i = 0; i < q; ++i) {
        value += reducedOutput_[static_cast<std::size_t>(i)]
            * coordinates[static_cast<std::size_t>(i)];
    }
    if (!finiteComplex(value)) {
        lastSolveSucceeded_ = false;
        throw std::runtime_error("LanczosPadeModel: non-finite transfer response");
    }
    return value;
}

// 优先按极点-留数求和评估，特征分解不可用时使用三对角求解。
LanczosPadeModel::Complex LanczosPadeModel::evaluate(Complex parameter) const {
    if (poleResidueReady()) {
        lastSolveSucceeded_ = false;
        Complex value(0.0, 0.0);
        for (std::size_t i = 0; i < poleEigenvalues_.size(); ++i) {
            const Complex denominator = Complex(1.0, 0.0) - parameter * poleEigenvalues_[i];
            if (denominator == Complex{} || !finiteComplex(denominator)) {
                throw std::runtime_error("LanczosPadeModel: singular or non-finite pole evaluation");
            }
            value += poleWeights_[i] / denominator;
        }
        if (!finiteComplex(value)) {
            throw std::runtime_error("LanczosPadeModel: non-finite pole-residue response");
        }
        lastSolveSucceeded_ = true;
        return value;
    }
    return evaluateAtOrder(parameter, dimension_);
}

// 以相邻 Padé 阶数差估计频带局部误差。
double LanczosPadeModel::relativeTruncationError(
    Complex parameter,
    int orderDrop) const {
    // Even the order-one convention requires an evaluable transfer function.
    const Complex full = evaluate(parameter);
    if (dimension_ == 1) return 0.0;
    const int reducedOrder = std::max(1, dimension_ - std::max(1, orderDrop));
    const Complex truncated = evaluateAtOrder(parameter, reducedOrder);
    const double error = std::abs(full - truncated) / std::max(std::abs(full), 1.0e-12);
    if (!std::isfinite(error)) {
        lastSolveSucceeded_ = false;
        throw std::runtime_error("LanczosPadeModel: non-finite truncation estimate");
    }
    return error;
}

// 按右基线性组合低维坐标，恢复完整增广状态。
LanczosPadeModel::Vector LanczosPadeModel::reconstruct(Complex parameter) const {
    if (rightBasis_.empty()) {
        throw std::runtime_error("LanczosPadeModel: reconstruction basis was not retained");
    }
    const auto coordinates = solveReduced(parameter, dimension_);
    Vector state(rightBasis_.front().size(), Complex(0.0, 0.0));
    for (int j = 0; j < dimension_; ++j) {
        const Complex coefficient = coordinates[static_cast<std::size_t>(j)];
        const auto& basis = rightBasis_[static_cast<std::size_t>(j)];
        for (std::size_t i = 0; i < state.size(); ++i) {
            state[i] += coefficient * basis[i];
        }
    }
    if (!std::all_of(state.begin(), state.end(), finiteComplex)) {
        lastSolveSucceeded_ = false;
        throw std::runtime_error("LanczosPadeModel: non-finite reconstructed field");
    }
    return state;
}

// 标记带内且留数异常小的极点；仅用于诊断，不做筛除。
int LanczosPadeModel::countSuspectedSpuriousPoles(
    double parameterMin,
    double parameterMax) const {
    if (!poleResidueReady()) {
        return 0;
    }
    const double maxWeight = std::accumulate(
        poleWeights_.begin(), poleWeights_.end(), 0.0,
        [](double value, Complex weight) { return std::max(value, std::abs(weight)); });
    int count = 0;
    for (std::size_t i = 0; i < poleEigenvalues_.size(); ++i) {
        if (std::abs(poleEigenvalues_[i]) <= 1.0e-300) {
            continue;
        }
        const Complex pole = Complex(1.0, 0.0) / poleEigenvalues_[i];
        const double imaginaryTolerance = 1.0e-7 * std::max(1.0, std::abs(pole.real()));
        if (pole.real() >= parameterMin && pole.real() <= parameterMax
            && std::abs(pole.imag()) <= imaginaryTolerance
            && std::abs(poleWeights_[i]) <= 1.0e-8 * std::max(maxWeight, 1.0e-300)) {
            ++count;
        }
    }
    return count;
}

// 显式生成全阶和降阶矩序列，验证 Padé 的 2q 阶矩匹配性质。
double LanczosPadeModel::validateMomentMatching(
    const Operator& applyRight,
    int momentCount) const {
    if (!ready() || !applyRight || momentCount < 1) {
        throw std::runtime_error("LanczosPadeModel: invalid moment validation request");
    }
    Vector fullMoment = originalRightStart_;
    Vector reducedMoment = reducedRightStart_;
    double maxError = 0.0;
    for (int order = 0; order < momentCount; ++order) {
        const Complex exact = bilinear(originalLeftOutput_, fullMoment);
        Complex reduced(0.0, 0.0);
        for (int i = 0; i < dimension_; ++i) {
            reduced += reducedOutput_[static_cast<std::size_t>(i)]
                * reducedMoment[static_cast<std::size_t>(i)];
        }
        const double error = std::abs(exact - reduced) / std::max(std::abs(exact), 1.0e-300);
        if (!std::isfinite(error)) {
            throw std::runtime_error("LanczosPadeModel: non-finite moment validation error");
        }
        maxError = std::max(maxError, error);
        if (order + 1 < momentCount) {
            fullMoment = applyRight(fullMoment);
            Vector next(static_cast<std::size_t>(dimension_), Complex(0.0, 0.0));
            for (int i = 0; i < dimension_; ++i) {
                for (int j = 0; j < dimension_; ++j) {
                    next[static_cast<std::size_t>(i)] +=
                        reducedOperator_[indexOf(i, j, dimension_)]
                        * reducedMoment[static_cast<std::size_t>(j)];
                }
            }
            reducedMoment = std::move(next);
        }
    }
    return maxError;
}

// 对小三对角矩阵做特征分解，得到 h(t)=sum_i weight_i/(1-t*lambda_i)。
void LanczosPadeModel::buildPoleResidues() {
#ifdef BPFEM_USE_MKL
    const auto decompositionStarted = std::chrono::steady_clock::now();
    if (dimension_ == 0) {
        return;
    }
    const lapack_int n = static_cast<lapack_int>(dimension_);
    std::vector<MKL_Complex16> matrix(reducedOperator_.size());
    for (std::size_t i = 0; i < matrix.size(); ++i) {
        matrix[i] = MKL_Complex16{reducedOperator_[i].real(), reducedOperator_[i].imag()};
    }
    std::vector<MKL_Complex16> eigenvalues(static_cast<std::size_t>(n));
    std::vector<MKL_Complex16> rightEigenvectors(matrix.size());
    const lapack_int info = LAPACKE_zgeev(
        LAPACK_ROW_MAJOR, 'N', 'V', n, matrix.data(), n, eigenvalues.data(),
        nullptr, n, rightEigenvectors.data(), n);
    if (info != 0) {
        return;
    }

    std::vector<Complex> eigenvectorMatrix(matrix.size());
    poleEigenvalues_.resize(static_cast<std::size_t>(n));
    for (int i = 0; i < dimension_; ++i) {
        poleEigenvalues_[static_cast<std::size_t>(i)] = Complex(
            eigenvalues[static_cast<std::size_t>(i)].real,
            eigenvalues[static_cast<std::size_t>(i)].imag);
        for (int j = 0; j < dimension_; ++j) {
            const auto value = rightEigenvectors[indexOf(i, j, dimension_)];
            eigenvectorMatrix[indexOf(i, j, dimension_)] =
                Complex(value.real, value.imag);
        }
    }
    // Form c^T X before the pivoted solve overwrites X. Reuse the weights
    // as temporary output coordinates instead of copying a q-by-q matrix.
    poleWeights_.assign(static_cast<std::size_t>(dimension_), Complex(0.0, 0.0));
    for (int mode = 0; mode < dimension_; ++mode) {
        Complex modalOutput(0.0, 0.0);
        for (int row = 0; row < dimension_; ++row) {
            modalOutput += reducedOutput_[static_cast<std::size_t>(row)]
                * eigenvectorMatrix[indexOf(row, mode, dimension_)];
        }
        poleWeights_[static_cast<std::size_t>(mode)] = modalOutput;
    }
    Vector modalInput = reducedRightStart_;
    if (!denseSolve(eigenvectorMatrix, modalInput, dimension_)) {
        poleEigenvalues_.clear();
        poleWeights_.clear();
        return;
    }
    for (std::size_t i = 0; i < poleWeights_.size(); ++i) {
        poleWeights_[i] *= modalInput[i];
    }

    const Complex probes[] = {
        Complex(-0.75, 0.0), Complex(-0.25, 0.0), Complex(0.0, 0.0),
        Complex(0.25, 0.0), Complex(0.75, 0.0)
    };
    for (Complex parameter : probes) {
        const Complex reference = evaluateAtOrder(parameter, dimension_);
        Complex poleValue(0.0, 0.0);
        for (std::size_t i = 0; i < poleEigenvalues_.size(); ++i) {
            poleValue += poleWeights_[i]
                / (Complex(1.0, 0.0) - parameter * poleEigenvalues_[i]);
        }
        const double error = std::abs(reference - poleValue) / std::max(std::abs(reference), 1.0e-300);
        if (!std::isfinite(error)) {
            poleResidueReconstructionError_ = std::numeric_limits<double>::infinity();
            break;
        }
        poleResidueReconstructionError_ = std::max(poleResidueReconstructionError_, error);
    }
    poleResidueReady_ = poleResidueReconstructionError_ <= 1.0e-10;
    if (!poleResidueReady_) {
        poleEigenvalues_.clear();
        poleWeights_.clear();
    }
    poleDecompositionSec_ = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - decompositionStarted).count();
#endif
}

}  // namespace fem::fastsweep
