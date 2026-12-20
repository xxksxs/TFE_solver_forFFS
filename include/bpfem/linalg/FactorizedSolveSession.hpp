#pragma once

#include "bpfem/core/RunProfile.hpp"
#include "bpfem/linalg/IFactorizedSparseSolver.hpp"
#include "bpfem/linalg/ISparseSolver.hpp"
#include "bpfem/linalg/SolveResidual.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fem::linalg {

// 在一个固定矩阵上统一管理“分解一次、多 RHS 求解”和迭代后端回退路径。
// 同一个后端同一时间仅允许一个会话，并发构造时只有一个会话能占用后端。
// 会话存活期间按顺序调用 solve / solveBatch，且不得直接操作或移动后端。
class FactorizedSolveSession {
public:
    // 若后端支持可复用分解，构造时立即完成该矩阵的数值分解。
    FactorizedSolveSession(ISparseSolver& solver,
                           const SparseMatrix& matrix,
                           const SolverConfig& config = {},
                           bool computeResidual = true)
        : solver_(solver), matrix_(matrix), config_(config),
          computeResidual_(computeResidual),
          factorized_(dynamic_cast<IFactorizedSparseSolver*>(&solver)) {
        if (solver_.fixedMatrixSessionActive_.test_and_set(std::memory_order_acquire)) {
            throw std::logic_error("Sparse solver already has a fixed-matrix session");
        }
        try {
            if (auto* profile = ProfileScope::current()) {
                // Count attempted systems, including those rejected by the
                // backend. Initial CSR compression can fail before factorize()
                // has invalidated the factors of the preceding system.
                try {
                    profile->systems.observe(matrix_.size(), matrix_.columnIndices().size());
                } catch (...) {
                    if (factorized_) {
                        try {
                            factorized_->clearFactorization();
                        } catch (...) {
                            // A third-party cleanup error must not hide the original failure.
                        }
                    }
                    throw;
                }
            }
            if (factorized_ != nullptr) {
                factorized_->factorize(matrix_, config_);
            } else {
                solver_.beginMatrix(matrix_);
            }
        } catch (...) {
            solver_.fixedMatrixSessionActive_.clear(std::memory_order_release);
            throw;
        }
    }

    // The checked residual and iterative operators borrow this matrix for the full session.
    FactorizedSolveSession(ISparseSolver&, const SparseMatrix&&, const SolverConfig& = {}, bool = true) = delete;
    FactorizedSolveSession(const FactorizedSolveSession&) = delete;
    FactorizedSolveSession& operator=(const FactorizedSolveSession&) = delete;

    ~FactorizedSolveSession() {
        if (factorized_ == nullptr) {
            solver_.endMatrix();
        }
        solver_.fixedMatrixSessionActive_.clear(std::memory_order_release);
    }

    // 求解一个 RHS；直接后端使用已有数值因子，迭代后端保持旧行为。
    SolveResult solve(const std::vector<std::complex<double>>& rhs) {
        return solveWithProduct(matrix_, rhs).solution;
    }

    struct CheckedSolve {
        SolveResult solution;
        std::vector<std::complex<double>> product;
    };

    // A prechecked backend may provide only scalar residuals. An empty product
    // then signals the caller to apply its operator independently.
    CheckedSolve solveWithProduct(const SparseMatrix& expectedMatrix,
                                  const std::vector<std::complex<double>>& rhs) {
        if (&expectedMatrix != &matrix_) {
            throw std::invalid_argument("FactorizedSolveSession: product requested for another matrix");
        }
        CheckedSolve checked;
        checked.solution = factorized_ ? factorized_->solveFactorized(rhs, config_)
                                       : solver_.solve(matrix_, rhs, config_);
        if (!factorized_ || computeResidual_) {
            checked.product = updateResidual(rhs, checked.solution);
        }
        return checked;
    }

    // 对同一矩阵批量求解多个 RHS，并统一补算全阶相对残差。
    std::vector<SolveResult> solveBatch(
        const std::vector<std::vector<std::complex<double>>>& rhsList) {
        if (rhsList.empty()) {
            return {};
        }
        std::vector<SolveResult> results;
        if (factorized_ == nullptr) {
            results.reserve(rhsList.size());
            for (const auto& rhs : rhsList) {
                results.push_back(solver_.solve(matrix_, rhs, config_));
            }
        } else {
            results = factorized_->solveFactorizedBatch(rhsList, config_);
        }
        if (results.size() != rhsList.size()) {
            throw std::runtime_error(
                "FactorizedSolveSession: batch solver returned the wrong result count");
        }
        for (std::size_t i = 0; i < rhsList.size(); ++i) {
            if (computeResidual_) {
                updateResidual(rhsList[i], results[i]);
            }
        }
        return results;
    }

    // 指示当前会话是否使用一次分解、多次回代的能力接口。
    bool reusesFactorization() const { return factorized_ != nullptr; }
    bool supportsEquivalentBatch() const {
        return factorized_ && factorized_->supportsEquivalentBatch();
    }

    bool supportsCheckedBatch() const {
        return computeResidual_ && factorized_ && factorized_->supportsCheckedBatch();
    }

    bool supportsResidualCorrection() const {
        return computeResidual_ && factorized_ && factorized_->supportsResidualCorrection();
    }

    // Explicit opt-in for checked callers. Reuse the initial A*x as scratch
    // for b-A*x. Each correction is checked against the ORIGINAL equation,
    // and the replacement A*x can be used by the moment recurrence.
    int refineResidual(const std::vector<std::complex<double>>& rhs, CheckedSolve& checked) {
        auto& result = checked.solution;
        if (result.status != SolveStatus::ResidualTooLarge || !supportsResidualCorrection()) return 0;
        if (rhs.size() != matrix_.size() || result.field.size() != rhs.size()
            || checked.product.size() != rhs.size()) {
            throw std::invalid_argument("Residual correction needs a complete checked product");
        }
        int steps = 0;
        while (result.status == SolveStatus::ResidualTooLarge && steps < 2) {
            for (std::size_t i = 0; i < rhs.size(); ++i) {
                checked.product[i] = rhs[i] - checked.product[i];
            }
            {
                const auto delta = factorized_->solveFactorized(checked.product, config_);
                if (delta.status != SolveStatus::Unchecked) requireConverged(delta, solver_.name());
                if (delta.field.size() != rhs.size()) {
                    throw std::runtime_error("Wrong residual correction dimension");
                }
                for (std::size_t i = 0; i < rhs.size(); ++i) result.field[i] += delta.field[i];
            }
            ++steps;
            ++result.iterations;
            checked.product = checkResidualWithProduct(matrix_, rhs, config_.tolerance, result);
        }
        return steps;
    }

    // Never route a checked batch through a backend's unrefined batch path.
    // A backend that already checked a column may not supply its product.
    std::vector<CheckedSolve> solveBatchWithProducts(
        const SparseMatrix& expectedMatrix,
        const std::vector<std::vector<std::complex<double>>>& rhsList) {
        if (&expectedMatrix != &matrix_) {
            throw std::invalid_argument("FactorizedSolveSession: products requested for another matrix");
        }
        for (const auto& rhs : rhsList) {
            if (rhs.size() != matrix_.size()) {
                throw std::invalid_argument("FactorizedSolveSession: incorrect checked RHS size");
            }
        }
        std::vector<CheckedSolve> checked;
        checked.reserve(rhsList.size());
        if ((rhsList.size() != 2 && rhsList.size() != 4) || !supportsCheckedBatch()) {
            for (const auto& rhs : rhsList) {
                checked.push_back(solveWithProduct(expectedMatrix, rhs));
            }
            return checked;
        }
        auto solutions = factorized_->solveFactorizedCheckedBatch(rhsList, config_);
        if (solutions.size() != rhsList.size()) {
            throw std::runtime_error("FactorizedSolveSession: incorrect checked batch result count");
        }
        for (std::size_t i = 0; i < solutions.size(); ++i) {
            auto product = updateResidual(rhsList[i], solutions[i]);
            checked.push_back({std::move(solutions[i]), std::move(product)});
        }
        return checked;
    }

private:
    // 由原始稀疏矩阵计算相对残差，避免依赖求解器内部工作数组。
    std::vector<std::complex<double>> updateResidual(
        const std::vector<std::complex<double>>& rhs, SolveResult& result) const {
        if (result.status == SolveStatus::Unchecked) {
            return checkResidualWithProduct(matrix_, rhs, config_.tolerance, result);
        }
        return {};
    }

    ISparseSolver& solver_;
    const SparseMatrix& matrix_;
    SolverConfig config_;
    bool computeResidual_ = true;
    IFactorizedSparseSolver* factorized_ = nullptr;
};

}  // namespace fem::linalg
