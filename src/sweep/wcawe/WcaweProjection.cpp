#include "bpfem/sweep/wcawe/WcaweSweep.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/PortModeUtilities.hpp"
#include "bpfem/post/ResultExtractor.hpp"

#include <algorithm>
#include <stdexcept>

namespace fem::sweep {

// Algorithm 1 投影使用 V^T；生成正交基时的 MGS 内积使用 V^H。
void WcaweSweep::projectPolynomial(
    const FEMAssembler::AffineSystem& affine,
    const fastsweep::PolynomialPortMomentBuilder::PortTaylorSeries& series,
    const SparseMatrix& matrixAtExpansion,
    const std::vector<Complex>& rhsAtExpansion,
    std::size_t observationCount) {
    const auto& basis = wcaweBuild_.basis;
    const auto q = basis.size();
    const auto coefficientCount = series.lambda.size();
    reducedMatrices_.assign(coefficientCount, std::vector<Complex>(q * q));
    reducedRhs_.assign(coefficientCount, std::vector<Complex>(q));
    std::vector<Complex> reducedMass(q * q);
    std::vector<Complex> image;
    auto project = [&](const SparseMatrix& matrix, std::vector<Complex>& reduced, std::size_t j) {
        matrix.multiply(basis[j], image);
        for (std::size_t i = 0; i <= j; ++i) {
            reduced[i * q + j] = reduced[j * q + i] = fastsweep::vectors::project(basis[i], image);
        }
    };
    for (std::size_t j = 0; j < q; ++j) {
        reducedRhs_[0][j] = fastsweep::vectors::project(basis[j], rhsAtExpansion);
        project(matrixAtExpansion, reducedMatrices_[0], j);
        project(affine.M, reducedMass, j);
    }
    for (std::size_t r = 1; r < coefficientCount; ++r) {
        for (std::size_t entry = 0; entry < reducedMass.size(); ++entry) {
            reducedMatrices_[r][entry] = -series.lambda[r] * reducedMass[entry];
        }
    }

    const auto dominant = fastsweep::dominantVirtualPortsByProject(
        portModeSolver_, affine, static_cast<int>(project_.ports.size()));
    observationVectors_.assign(observationCount, std::vector<Complex>(q));
    // 每个端口只投影一次，随后为各阶系数加入降阶后的秩一贡献。
    for (std::size_t port = 0; port < affine.portCoupling.size(); ++port) {
        std::vector<Complex> projectedPort(q);
        for (std::size_t i = 0; i < q; ++i) {
            for (const auto& [dof, weight] : affine.portCoupling[port]) {
                projectedPort[i] += weight * basis[i][static_cast<std::size_t>(dof)];
            }
        }
        for (std::size_t r = 1; r < coefficientCount; ++r) {
            const Complex admittance(0.0, series.admittance[port][r]);
            const Complex excitation = series.excitation[port][r];
            for (std::size_t i = 0; i < q; ++i) {
                reducedRhs_[r][i] += excitation * projectedPort[i];
                const Complex rowFactor = admittance * projectedPort[i];
                for (std::size_t j = 0; j < q; ++j) {
                    reducedMatrices_[r][i * q + j] += rowFactor * projectedPort[j];
                }
            }
        }
        for (std::size_t observed = 0; observed < observationVectors_.size(); ++observed) {
            if (dominant[observed] == static_cast<int>(port)) {
                observationVectors_[observed] = projectedPort;
            }
        }
    }
}

// 在降阶空间内求解指定频率的小型 ROM 线性系统。
std::vector<WcaweSweep::Complex> WcaweSweep::solveReduced(
    double frequencyHz) const {
    if (!ready()) {
        throw std::runtime_error("WcaweSweep::solveReduced called before build");
    }
    const double k = 2.0 * pi * frequencyHz / c0;
    const bool sameBranch = std::all_of(portCutoffsSquared_.begin(), portCutoffsSquared_.end(),
        [&](double cutoff) { return (k * k > cutoff) == (expansionLambda_ > cutoff); });
    if (!sameBranch) {
        throw std::runtime_error("WCAWE has no polynomial expansion on the requested port cutoff branch at "
                                 + std::to_string(frequencyHz) + " Hz");
    }

    const double coordinate = frequencyHz / expansionFrequencyHz_ - 1.0;
    auto matrix = reducedMatrices_.back();
    auto rhs = reducedRhs_.back();
    for (std::size_t r = reducedMatrices_.size() - 1; r > 0; --r) {
        for (std::size_t entry = 0; entry < matrix.size(); ++entry) {
            matrix[entry] = matrix[entry] * coordinate + reducedMatrices_[r - 1][entry];
        }
        for (std::size_t i = 0; i < rhs.size(); ++i) {
            rhs[i] = rhs[i] * coordinate + reducedRhs_[r - 1][i];
        }
    }
    if (!fastsweep::denseSolve(matrix, rhs, romDim_)) {
        throw std::runtime_error("WcaweSweep::solveReduced: reduced system singular at "
                                 + std::to_string(frequencyHz) + " Hz");
    }
    return rhs;
}

// 由 ROM 解提取指定频率的二端口 S 参数。
SParameterPoint WcaweSweep::evaluate(double frequencyHz) const {
    if (!ready()) {
        return SParameterPoint{frequencyHz};
    }
    const auto coordinates = solveReduced(frequencyHz);
    return ResultExtractor(project_, portModeSolver_).extractFromPortProjections(
        frequencyHz, fastsweep::bilinear(observationVectors_[0], coordinates),
        fastsweep::bilinear(observationVectors_[1], coordinates));
}

// 将指定频率的 ROM 解提升回全阶边自由度，用于最后一个频点的场输出。
std::vector<WcaweSweep::Complex> WcaweSweep::reconstructField(
    double frequencyHz) const {
    return liftField(solveReduced(frequencyHz));
}

std::vector<WcaweSweep::Complex> WcaweSweep::liftField(
    const std::vector<Complex>& coordinates) const {
    const auto& basis = wcaweBuild_.basis;
    std::vector<Complex> field(basis.front().size());
    for (std::size_t j = 0; j < basis.size(); ++j) {
        for (std::size_t i = 0; i < field.size(); ++i) {
            field[i] += basis[j][i] * coordinates[j];
        }
    }
    return field;
}

}  // namespace fem::sweep
