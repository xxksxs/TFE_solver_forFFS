#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/fem/FEMAssembler.hpp"
#include "bpfem/fem/PortModeSolver.hpp"

#include <complex>
#include <optional>
#include <vector>

namespace fem::fastsweep {

// True and Taylor residuals evaluated on the same supplied full-order field.
SweepResidualSample losslessResiduals(
    const ProjectDefinition& project, const PortModeSolver& modes,
    const FEMAssembler::AffineSystem& affine, double frequencyHz,
    const std::vector<std::complex<double>>& field,
    const PolynomialPortMomentBuilder::PortTaylorSeries* series,
    std::optional<std::size_t> incidentPort = std::nullopt);

bool nearPortCutoff(const FEMAssembler::AffineSystem& affine, double frequencyHz);
bool hasLosslessExcitation(
    const ProjectDefinition& project, const PortModeSolver& modes,
    const FEMAssembler::AffineSystem& affine, double frequencyHz,
    std::optional<std::size_t> incidentPort = std::nullopt);

class GalerkinReducedModel {
public:
    using Complex = std::complex<double>;
    using PortTaylorSeries = PolynomialPortMomentBuilder::PortTaylorSeries;
    enum class Projection { Transpose, Hermitian };

    // 构造 Galerkin ROM，并缓存投影后的 K/M 矩阵和端口向量。
    void build(const ProjectDefinition& project,
               const FEMAssembler::AffineSystem& affine,
               const PortModeSolver& portModeSolver,
               std::vector<std::vector<Complex>> basis,
               const std::vector<std::vector<Complex>>& portVectors,
               Projection projection = Projection::Transpose,
               std::optional<std::size_t> incidentPort = std::nullopt);

    void buildSparse(const ProjectDefinition& project,
                     const FEMAssembler::AffineSystem& affine,
                     const PortModeSolver& portModeSolver,
                     std::vector<std::vector<Complex>> basis,
                     const SparsePortVectors& portVectors,
                     Projection projection = Projection::Transpose,
                     std::optional<std::size_t> incidentPort = std::nullopt);

    // 在指定频率评估 S 参数。
    SParameterPoint evaluate(double frequencyHz, const PortTaylorSeries* series = nullptr) const;
    // Optionally lift this column's coordinates. A non-null timer accumulates only that lift.
    std::vector<Complex> evaluateMatrixColumn(double frequencyHz,
        const PortTaylorSeries* series = nullptr, std::vector<Complex>* field = nullptr,
        double* liftSeconds = nullptr) const;

    // 在指定频率求解 reduced 坐标。
    std::vector<Complex> solveReduced(double frequencyHz, const PortTaylorSeries* series = nullptr) const;

    // Exact frequency-dependent operator in a shared basis. Outer index is
    // the unit-power incident port in project order. No Taylor expansion.
    std::vector<std::vector<Complex>> solveReducedBatch(double frequencyHz) const;
    // Convert one solved coordinate column to S, including incident subtraction.
    std::vector<Complex> matrixColumn(double frequencyHz, std::size_t incident,
                                     const std::vector<Complex>& coordinates) const;
    std::vector<Complex> liftField(const std::vector<Complex>& coordinates) const;

    // Keep the projected operators and port maps for S-only sweeps. The
    // caller still owns the affine port metadata. Rebuild before lifting fields.
    void releaseFullOrderStorage();

    // 将 reduced 解重构为全阶边自由度。
    std::vector<Complex> reconstructField(double frequencyHz, const PortTaylorSeries* series = nullptr) const;

    // 返回 ROM 维度。
    double relativeResidual(double frequencyHz, const PortTaylorSeries* series = nullptr) const;

    int dimension() const { return ready() ? romDim_ : 0; }

    // 返回原始全阶自由度维度。
    int fullDimension() const { return ready() ? fullDim_ : 0; }

    // 判断 ROM 是否已经构造完成。
    // S-only sweeps keep the reduced operators even after releasing the basis.
    bool ready() const { return ready_ && !Ktilde_.empty(); }

    // 返回 ROM 基的最大正交性误差。
    double basisOrthogonalityError() const;

    // Consume a temporary adaptive model. Its reduced operators cannot be used after this call.
    std::vector<std::vector<Complex>> releaseBasis() &&;

    // 返回最近一次 reduced solve 是否成功。
    bool lastSolveSucceeded() const { return lastSolveSucceeded_ && (!ready_ || ready()); }

private:
    template<class Ports>
    void buildWithPorts(const ProjectDefinition& project,
                        const FEMAssembler::AffineSystem& affine,
                        const PortModeSolver& portModeSolver,
                        std::vector<std::vector<Complex>> basis,
                        const Ports& portVectors,
                        Projection projection,
                        std::optional<std::size_t> incidentPort);

    std::vector<Complex> reducedMatrix(double mass, const std::vector<double>& admittance) const;
    void requireBasis() const;

    const ProjectDefinition* project_ = nullptr;
    const FEMAssembler::AffineSystem* affine_ = nullptr;
    const PortModeSolver* portModeSolver_ = nullptr;

    bool ready_ = false;
    Projection projection_ = Projection::Transpose;
    std::optional<std::size_t> incidentPort_;
    mutable bool lastSolveSucceeded_ = true;
    int romDim_ = 0;
    int fullDim_ = 0;
    int numProjectPorts_ = 0;
    int numVirtualPorts_ = 0;

    std::vector<std::vector<Complex>> basis_;
    std::vector<Complex> Ktilde_;
    std::vector<Complex> Mtilde_;
    std::vector<std::vector<Complex>> portModeReduced_;
    std::vector<int> dominantPorts_;
};

}  // namespace fem::fastsweep
