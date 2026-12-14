#pragma once

#include "bpfem/bc/IBoundaryCondition.hpp"

namespace fem::bc {

// Signal-mode coefficient and legacy affine-model convention below cutoff.
double wavePortAdmittance(double k0Squared, double cutoffSquared);
// cutoffSquared is the propagation threshold in free-space k0².
double wavePortAdmittance(double k0Squared, double cutoffSquared, const PortMode& mode);
std::complex<double> unitPowerWavePortCoefficient(const PortMode& mode, double frequencyHz);

// Wave-port boundary condition.
//
// Reads the project's port list from AssemblyContext::project and consumes
// either the multi-mode (TFE) or single-mode (NPM, APM) entry that the
// caller has populated in PortModeSolver. For each retained mode it adds
//
//   matrix  +=  +j * (beta / mu_r) * m * m^T       // rank-1 absorber
//   rhs     +=  2j * (beta / mu_r) * a_inc * m     // 2-way Robin source
//
// On the propagating branch beta² = eps_r * mu_r * k0² - k_c².
// Undriven outgoing TE modes use beta = -j * sqrt(-beta²) below cutoff.
// Here m = couplingWeights, k_c² is the transverse geometry eigenvalue, and a_inc
// is built from PortDefinition::magnitudeW / phaseDeg combined with the
// per-frequency Poynting normalization factor `s = 1 / sqrt(P_norm)` so
// that S parameters come out in sqrt(W).
class WavePortBC : public IBoundaryCondition {
public:
    WavePortBC() = default;
    WavePortBC(std::vector<PortMode> terminationModes, bool outgoingHigherModes);

    void apply(SparseMatrix& matrix,
               std::vector<std::complex<double>>& rhs,
               const AssemblyContext& ctx) const override;

    void declareSparsity(SparsePatternBuilder& builder,
                         const AssemblyContext& ctx) const override;

    std::vector<AffinePortContribution> affineContributions(
        const AssemblyContext& ctx) const override;

    const char* name() const override { return "WavePort"; }
    bool hasTerminationModes() const { return !terminationModes_.empty(); }

private:
    std::vector<PortMode> terminationModes_;
    bool outgoingHigherModes_ = true;
};

}  // namespace fem::bc

