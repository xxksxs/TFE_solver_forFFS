#pragma once

#include "bpfem/bc/IBoundaryCondition.hpp"
#include "bpfem/fem/PortModeSolver.hpp"

namespace fem::bc {

// Signal-mode coefficient and legacy affine-model convention below cutoff.
double wavePortAdmittance(double k0Squared, double cutoffSquared);
// cutoffSquared is the propagation threshold in free-space k0².
double wavePortAdmittance(double k0Squared, double cutoffSquared, const PortMode& mode);
std::complex<double> unitPowerWavePortCoefficient(const PortMode& mode, double frequencyHz);

// Wave-port boundary condition.
//
// Reads the project's port list from AssemblyContext::project and consumes
// either the legacy multi-mode TFE or single-mode entry prepared in
// PortModeSolver. For a propagating TE mode the contributions are
//
//   matrix  +=  +j * (beta / mu_r) * m * m^T       // rank-1 absorber
//   rhs     +=  2j * (beta / mu_r) * s * a_inc * m // 2-way Robin source
//
// On the propagating branch beta² = eps_r * mu_r * k0² - k_c².
// Outgoing TE terminations use beta = -j * sqrt(-beta²) below cutoff.
// Here m = couplingWeights and k_c² is the transverse geometry eigenvalue.
// The factor s = 1 / sqrt(P_norm) converts incident power-wave amplitude
// a_inc = sqrt(magnitudeW) * exp(j * phaseRad) to a field coefficient.
// Power waves have units of sqrt(W). Their ratios S_ij are dimensionless.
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

