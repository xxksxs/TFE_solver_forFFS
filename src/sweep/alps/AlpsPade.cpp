#include "bpfem/sweep/alps/AlpsSweep.hpp"

#include "AlpsSupport.hpp"
#include "../BacksolveWindow.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/linalg/FactorizedSolveSession.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <limits>
#include <utility>

namespace fem::sweep {
namespace {

using alps::Complex;
using alps::Vector;

// 把完整场向量扩充一个标量状态，用于表示 b(t)=b0+t*b1。
Vector augmentedField(const Vector& field, Complex scalar) {
    Vector state;
    state.reserve(field.size() + 1);
    state.insert(state.end(), field.begin(), field.end());
    state.push_back(scalar);
    return state;
}

}  // namespace

// 在一个展开点构造增广 P1 算子和 S11/S21 两个双边 Lanczos 模型。
AlpsSweep::LocalPadeModel AlpsSweep::buildLocalModel(
    double expansionFrequencyHz,
    int localOrder,
    linalg::ISparseSolver& solver,
    const linalg::SolverConfig& solverConfig, Logger* log) {
    const auto linearizationStarted = std::chrono::steady_clock::now();
    auto linearization = fastsweep::PolynomialPortMomentBuilder::buildLosslessLinearization(
        project_, assembler_, portModeSolver_, *affine_, expansionFrequencyHz, portVectors_);
    portLinearizationSec_ += std::chrono::duration<double>(
        std::chrono::steady_clock::now() - linearizationStarted).count();

    linalg::FactorizedSolveSession solveSession(
        solver, linearization.matrixAtExpansion, solverConfig);
    detail::BacksolveWindow work(solver);
    alps::snapshot(log, "pade_factorized");
    Vector rightStart;
    {
        const auto expansionSolve = solveSession.solve(linearization.rhs0);
        linalg::requireConverged(expansionSolve, solver.name());
        if (expansionSolve.field.size() != static_cast<std::size_t>(fullDim_)) {
            throw std::runtime_error("AlpsSweep: expansion solve returned the wrong field size");
        }
        rightStart = augmentedField(expansionSolve.field, Complex(1.0, 0.0));
    }

    const auto rightHandSide = [&](const Vector& state) {
        const auto field = alps::fieldPart(state, static_cast<std::size_t>(fullDim_));
        auto rhs = fastsweep::PolynomialPortMomentBuilder::applyLosslessFirstOrderMatrix(
            *affine_, linearization, portVectors_, field);
        for (std::size_t i = 0; i < rhs.size(); ++i) {
            rhs[i] = -rhs[i] + linearization.rhs1[i] * state.back();
        }
        return rhs;
    };

    // 右移动 G=-L0^-1*L1；最后一个 Lanczos 步只需要该算子。
    auto applyRight = [&](const Vector& state) {
        const auto started = std::chrono::steady_clock::now();
        const auto rhs = rightHandSide(state);
        const auto solved = solveSession.solve(rhs);
        linalg::requireConverged(solved, solver.name());
        auto result = augmentedField(solved.field, Complex(0.0, 0.0));
        lanczosOperatorSec_ += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - started).count();
        return result;
    };

    // 同时计算 G*v 与 G^T*w；PARDISO 后端把两个 RHS 合并为一次 phase=33。
    auto applyPair = [&](const Vector& rightState, const Vector& leftState) {
        const auto started = std::chrono::steady_clock::now();
        auto rightRhs = rightHandSide(rightState);
        Vector leftRhs = alps::fieldPart(leftState, static_cast<std::size_t>(fullDim_));
        std::vector<Vector> rhsBatch;
        rhsBatch.reserve(2);
        rhsBatch.push_back(std::move(rightRhs));
        rhsBatch.push_back(std::move(leftRhs));
        auto solved = work.solveBatch(solveSession, rhsBatch);
        rhsBatch.clear();
        for (const auto& solution : solved) {
            linalg::requireConverged(solution, solver.name());
        }
        Vector leftImage = fastsweep::PolynomialPortMomentBuilder::applyLosslessFirstOrderMatrix(
            *affine_, linearization, portVectors_, solved[1].field);
        for (auto& value : leftImage) {
            value = -value;
        }
        auto result = std::make_pair(
            augmentedField(solved[0].field, Complex(0.0, 0.0)),
            augmentedField(leftImage,
                           fastsweep::bilinear(linearization.rhs1, solved[1].field)));
        lanczosOperatorSec_ += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - started).count();
        return result;
    };

    LocalPadeModel local;
    local.expansionFrequencyHz = expansionFrequencyHz;
    local.lambda0 = linearization.lambda0;
    local.lambdaScale = linearization.lambdaScale;

    const double operatorBefore = lanczosOperatorSec_;
    double totalLanczosSec = 0.;
    const auto buildChannel = [&](fastsweep::LanczosPadeModel& model, int index,
                                  bool retainBasis, const char* stage) {
        const auto seed = augmentedField(portVectors_[static_cast<std::size_t>(index)], Complex{});
        const auto started = std::chrono::steady_clock::now();
        model.buildPaired(rightStart, seed, applyRight, applyPair,
                          localOrder, options_.dropTolerance, retainBasis);
        alps::snapshot(log, stage);
        totalLanczosSec += std::chrono::duration<double>(
            std::chrono::steady_clock::now() - started).count();
    };
    buildChannel(local.input, inputVirtualPort_, true, "pade_input");
    if (!options_.projectedPade) {
        buildChannel(local.output, outputVirtualPort_, false, "pade_output");
    }
    const double poleSec = local.input.poleDecompositionSec()
        + local.output.poleDecompositionSec();
    poleDecompositionSec_ += poleSec;
    romProjectionSec_ += poleSec;
    orthogonalizationSec_ += std::max(
        0.0, totalLanczosSec - (lanczosOperatorSec_ - operatorBefore) - poleSec);
    work.report(backsolves_);
    return local;
}

// 用 q 与 q-2 阶 Padé 序列差异选择误差最小的局部模型。
const AlpsSweep::LocalPadeModel& AlpsSweep::nearestModel(double frequencyHz) const {
    if (!ready_ || localModels_.empty()) {
        throw std::runtime_error("AlpsSweep: no local Padé model is ready");
    }
    if (localModels_.size() == 1) {
        return localModels_.front();
    }
    const double k0 = 2.0 * pi * frequencyHz / c0;
    const double lambda = k0 * k0;
    const LocalPadeModel* best = &localModels_.front();
    double bestScore = std::numeric_limits<double>::infinity();
    double bestDistance = std::numeric_limits<double>::infinity();
    for (const auto& local : localModels_) {
        const Complex parameter((lambda - local.lambda0) / local.lambdaScale, 0.0);
        const double score = std::max(
            local.input.relativeTruncationError(parameter),
            local.output.relativeTruncationError(parameter));
        const double distance = std::abs(local.expansionFrequencyHz - frequencyHz);
        if (score < bestScore || (score == bestScore && distance < bestDistance)) {
            best = &local;
            bestScore = score;
            bestDistance = distance;
        }
    }
    return *best;
}

}  // namespace fem::sweep
