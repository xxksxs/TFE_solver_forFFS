#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/fem/FEMAssembler.hpp"
#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/linalg/ISparseSolver.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"
#include "bpfem/sweep/ISweepStrategy.hpp"

#include <complex>
#include <memory>
#include <optional>
#include <utility>
#include <vector>

namespace fem::sweep {

struct MgaweOptions {
    // Number of expansion points distributed over the requested sweep band.
    int expansionPointCount = 3;
    bool adaptive = false;
    bool adaptiveTrueResidual = false;
    double trueResidualTolerance = 1.0e-3;
    bool useLastPolynomial = false;
    std::vector<std::pair<double, int>> expansions;
    bool polynomialProjection = false;
    std::optional<double> reportedTrueResidualTolerance;

    // Local AWE moment vectors generated per expansion point before global
    // orthogonalization/deflation.
    int localOrder = 12;

    // Modified Gram-Schmidt deflation threshold for the unified basis.
    double dropTolerance = 1.0e-10;

    // Fixed-point, full-band Chebyshev route (v11, §3.2 and §7.3.1).
    int matrixDegree = 8;
    int rhsDegree = 8;
    bool chebyshev = false;
    bool residualMoments = false;
    bool hermitianProjection = false;
};

class MgaweSweep : public ISweepStrategy {
public:
    using Complex = std::complex<double>;

    MgaweSweep(const ProjectDefinition& project,
               const FEMAssembler& assembler,
               const PortModeSolver& portModeSolver,
               MgaweOptions options = {});

    SweepResult run(const std::vector<double>& frequencies,
                    const SweepContext& ctx) override;

    const char* name() const override { return "mgawe"; }

    int buildOffline(const std::vector<double>& expansionFrequencies,
                     linalg::ISparseSolver& solver,
                     const linalg::SolverConfig& solverConfig);
    SParameterPoint evaluate(double frequencyHz) const;
    std::vector<Complex> reconstructField(double frequencyHz) const;

    int dimension() const { return romDim_; }
    int retainedColumns() const { return retainedColumns_; }
    int deflatedColumns() const { return deflatedColumns_; }
    bool ready() const { return ready_ && affine_ != nullptr; }
    double basisOrthogonalityError() const { return model_.basisOrthogonalityError(); }
    bool reducedSolveSucceeded() const { return model_.lastSolveSucceeded(); }
    double lastOrthogonalizationSec() const { return orthogonalizationSec_; }
    double lastRomProjectionSec() const { return romProjectionSec_; }

private:
    using PortTaylorSeries = fastsweep::PolynomialPortMomentBuilder::PortTaylorSeries;

    SweepResult runMatrix(const std::vector<double>& frequencies,
                          const std::vector<double>& initialExpansions,
                          const SweepContext& ctx);
    void resetModel();
    int build(std::vector<double>& expansionFrequencies,
              const std::vector<double>& sweepFrequencies,
              linalg::ISparseSolver& solver, const linalg::SolverConfig& solverConfig);
    const PortTaylorSeries* polynomialAt(double frequencyHz) const;
    std::optional<double> assessTrueResiduals(const std::vector<double>& frequencies,
        const std::vector<double>& expansions, const std::vector<bool>& expandable);
    const PortTaylorSeries* requirePolynomialAt(double frequencyHz) const;

    const ProjectDefinition& project_;
    const FEMAssembler& assembler_;
    const PortModeSolver& portModeSolver_;
    MgaweOptions options_;

    bool ready_ = false;
    int romDim_ = 0;
    int retainedColumns_ = 0;
    int deflatedColumns_ = 0;
    double orthogonalizationSec_ = 0.0;
    double romProjectionSec_ = 0.0;

    // GalerkinReducedModel borrows the affine system. Give each build a
    // stable address across sweep copies and moves. A rebuild replaces this
    // handle rather than modifying a system used by an older projection.
    std::shared_ptr<const FEMAssembler::AffineSystem> affine_;
    fastsweep::GalerkinReducedModel model_;
    std::vector<PortTaylorSeries> polynomials_;
    std::vector<int> localOrders_;
    double maxRelativeResidual_ = 0.0;
    bool adaptiveConverged_ = false;
    std::string engineeringStopReason_;
    std::vector<fastsweep::SweepResidualSample> residualSamples_;
    std::vector<double> unmetFrequenciesHz_;
};

}  // namespace fem::sweep
