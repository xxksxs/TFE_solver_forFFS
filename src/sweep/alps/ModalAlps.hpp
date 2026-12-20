#pragma once

#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/sweep/ISweepStrategy.hpp"
#include "bpfem/sweep/alps/BlockLanczos.hpp"
#include "bpfem/tfe/ModalSystem.hpp"

#include "bpfem/sweep/alps/PortFit.hpp"
#include <optional>

namespace fem::sweep::alps {

// Compact TFE coordinates: interior, propagating TE amplitudes, evanescent
// amplitudes. Only the propagating rows are externally observable channels.
class ModalAlps {
public:
    using Vector = fastsweep::AlpsVector;
    using Block = fastsweep::AlpsBlock;

    ModalAlps(const SweepContext& ctx, double expansionHz);
    void fitPorts(double low, double high, const AlpsAdaptivity& adapt);
    const AlpsPortReport& fitReport() const { return fit_.value().report; }
    std::vector<double> portRatios(double f) const;
    SparseMatrix expansionMatrix() const;
    Block starts() const;
    Vector applyA1(const Vector& x) const;
    void build(Block basis);
    // S-only mode, after build. Lifting and full residuals require the original data.
    void releaseFullOrderStorage();
    Block solveReducedBatch(double f) const;
    Vector matrixColumn(double f, std::size_t incident, const Vector& coordinates) const;
    Vector liftField(double f, const Vector& coordinates) const;
    fastsweep::SweepResidualSample residual(double f, std::size_t incident, const Vector& coordinates) const;

private:
    // For X = K or M cache only the three distinct blocks of
    // diag(V_I, I)^T X diag(V_I, I). All buffers are row-major.
    struct Projected {
        Vector ii, pi, pp;
    };
    Projected project(const SparseMatrix& x) const;
    std::optional<PortFit> fit_;
    Vector compactField(double f, const Vector& coordinates) const;
    const tfe::ModalSystem& fullSystem() const;
    std::optional<tfe::ModalSystem> system_;
    tfe::ModalSystem::PortScaling scaling_;
    double expansionHz_;
    std::vector<double> scales0_;
    Block basis_, trace_;
    Projected k_, m_;
};

}  // namespace fem::sweep::alps
