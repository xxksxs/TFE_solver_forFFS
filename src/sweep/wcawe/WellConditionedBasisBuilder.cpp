#include "bpfem/sweep/wcawe/WellConditionedBasisBuilder.hpp"
#include "bpfem/core/RunProfile.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace fem::fastsweep {

namespace {

// 将固定步长 U 的二维索引转换为行主序位置。
std::size_t matrixIndex(int row, int col, int stride) {
    return static_cast<std::size_t>(row) * static_cast<std::size_t>(stride)
        + static_cast<std::size_t>(col);
}

}  // namespace

// 初始化一次 WCAWE 基构造会话，并固定 U 的存储步长。
void WellConditionedBasisBuilder::reset(int requestedOrder,
                                        double breakdownTolerance,
                                        int reorthogonalizationPasses) {
    if (requestedOrder < 1) {
        throw std::invalid_argument(
            "WellConditionedBasisBuilder: requested order must be positive");
    }
    if (!std::isfinite(breakdownTolerance) || breakdownTolerance <= 0.0) {
        throw std::invalid_argument(
            "WellConditionedBasisBuilder: breakdown tolerance must be finite and positive");
    }
    if (reorthogonalizationPasses < 1 || reorthogonalizationPasses > 2) {
        throw std::invalid_argument(
            "WellConditionedBasisBuilder: MGS passes must be one or two");
    }
    requestedOrder_ = requestedOrder;
    breakdownTolerance_ = breakdownTolerance;
    reorthogonalizationPasses_ = reorthogonalizationPasses;
    maxGramError_ = 0.0;
    basis_.clear();
    basis_.reserve(static_cast<std::size_t>(requestedOrder));
    upperTriangularU_.assign(
        static_cast<std::size_t>(requestedOrder) * static_cast<std::size_t>(requestedOrder),
        Complex(0.0, 0.0));
}

// 清空已有基和 U，防止下一次离线阶段读取旧递推状态。
void WellConditionedBasisBuilder::clear() {
    requestedOrder_ = 0;
    maxGramError_ = 0.0;
    basis_.clear();
    upperTriangularU_.clear();
}

// 对论文递推候选做一至两遍 MGS，并保持 V_tilde=V*U 的当前列关系。
WcaweAppendResult WellConditionedBasisBuilder::appendCandidate(
    const std::vector<Complex>& candidate) {
    std::vector<Complex> reconstructed;
    return appendWithWorkspace(candidate, reconstructed);
}

WcaweAppendResult WellConditionedBasisBuilder::appendWithWorkspace(
    const std::vector<Complex>& candidate, std::vector<Complex>& reconstructed) {
    if (requestedOrder_ < 1
        || upperTriangularU_.size()
            != static_cast<std::size_t>(requestedOrder_)
                * static_cast<std::size_t>(requestedOrder_)) {
        throw std::logic_error(
            "WellConditionedBasisBuilder: reset must be called before appendCandidate");
    }
    if (basis_.size() >= static_cast<std::size_t>(requestedOrder_)) {
        throw std::logic_error(
            "WellConditionedBasisBuilder: requested order has already been reached");
    }
    if (candidate.empty()) {
        throw std::invalid_argument(
            "WellConditionedBasisBuilder: candidate must be non-empty");
    }
    if (!basis_.empty() && candidate.size() != basis_.front().size()) {
        throw std::invalid_argument(
            "WellConditionedBasisBuilder: candidate size does not match the basis");
    }

    WcaweAppendResult result;
    const int oldDim = static_cast<int>(basis_.size());
    result.column = oldDim + 1;
    result.reorthogonalizationPasses = reorthogonalizationPasses_;
    result.candidateNormBeforeMgs = norm2(candidate);
    if (!std::isfinite(result.candidateNormBeforeMgs)) {
        throw std::runtime_error("WellConditionedBasisBuilder: non-finite candidate norm");
    }
    if (result.candidateNormBeforeMgs <= breakdownTolerance_) {
        return result;
    }

    std::vector<Complex> work(candidate);
    if (auto* profile = ProfileScope::current()) {
        profile->wcaweMgsCandidateCopyBytes += candidate.size() * sizeof(Complex);
    }
    std::vector<Complex> coefficients(
        static_cast<std::size_t>(oldDim), Complex(0.0, 0.0));
    for (int pass = 0; pass < reorthogonalizationPasses_; ++pass) {
        for (int column = 0; column < oldDim; ++column) {
            const auto& v = basis_[static_cast<std::size_t>(column)];
            const Complex coefficient = vectors::hermitian(v, work);
            coefficients[static_cast<std::size_t>(column)] += coefficient;
            vectors::accumulate<true>(work, coefficient, v);
        }
    }

    const double diagonal = norm2(work);
    result.diagonalAbs = diagonal;
    if (!std::isfinite(diagonal)) {
        throw std::runtime_error("WellConditionedBasisBuilder: non-finite orthogonalized norm");
    }
    if (diagonal <= breakdownTolerance_ * std::max(result.candidateNormBeforeMgs, 1.0)) {
        return result;
    }

    for (Complex& value : work) {
        value /= diagonal;
    }
    // Check the prospective column before publishing either V or U.
    reconstructed.assign(candidate.size(), Complex{});
    for (std::size_t column = 0; column < basis_.size(); ++column) {
        vectors::accumulate<false>(reconstructed, coefficients[column], basis_[column]);
    }
    vectors::accumulate<false>(reconstructed, Complex(diagonal, 0.0), work);
    for (std::size_t row = 0; row < reconstructed.size(); ++row) {
        reconstructed[row] -= candidate[row];
    }

    result.basisRelationResidual =
        norm2(reconstructed) / std::max(result.candidateNormBeforeMgs, 1.0e-300);
    if (!std::isfinite(result.basisRelationResidual)) {
        throw std::runtime_error("WellConditionedBasisBuilder: non-finite basis reconstruction residual");
    }
    // Existing columns do not change. Hermitian symmetry leaves just one new Gram column.
    double gramError = maxGramError_;
    for (std::size_t i = 0; i <= basis_.size(); ++i) {
        const bool self = i == basis_.size();
        const double error = std::abs(vectors::hermitian(self ? work : basis_[i], work) - (self ? 1.0 : 0.0));
        if (!std::isfinite(error)) {
            throw std::runtime_error("WellConditionedBasisBuilder: non-finite Gram entry");
        }
        gramError = std::max(gramError, error);
    }
    basis_.push_back(std::move(work));
    for (int row = 0; row < oldDim; ++row) {
        upperTriangularU_[matrixIndex(row, oldDim, requestedOrder_)] =
            coefficients[static_cast<std::size_t>(row)];
    }
    upperTriangularU_[matrixIndex(oldDim, oldDim, requestedOrder_)] = Complex(diagonal, 0.0);
    maxGramError_ = gramError;
    result.orthogonalityError = maxGramError_;
    result.accepted = true;
    return result;
}

}  // namespace fem::fastsweep
