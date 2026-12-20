#pragma once

#include "bpfem/fem/FEMAssembler.hpp"

#include <complex>
#include <cstddef>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace fem::tfe {

// One real propagating TE mode per physical port, in project order.
// The compact vector orders free interior DOFs, one propagating amplitude
// per physical port, then retained evanescent TE amplitudes in port order.
class ModalSystem {
public:
    using Vector = std::vector<std::complex<double>>;

    // An owning, small copy of this data can outlive the sparse operators in
    // an S-only reduced model. The cutoff and power conventions stay shared.
    class PortScaling {
    public:
        std::size_t portCount() const { return physicalPorts_; }
        std::size_t modeCount() const { return ports_.size(); }
        std::vector<double> scales(double frequencyHz) const;
    private:
        friend class ModalSystem;
        struct Port {
            double cutoffSquared;
            double admittanceScale;
        };
        std::size_t physicalPorts_ = 0;
        std::vector<Port> ports_;
    };

    // One physical E coefficient per port. Unlike the power-wave formulation
    // below, the frequency-dependent conversion belongs in the load and
    // observations, not in K or M. Keep the volume lift only for field output.
    struct ElectricTrace {
        FEMAssembler::AffineSystem affine;
        PortScaling scaling;
        Vector lift(const Vector& electric) const;
    private:
        friend class ModalSystem;
        std::vector<int> compactIndex;
        std::vector<double> weight;
    };
    static ElectricTrace assembleElectricTrace(const FEMAssembler& assembler,
                                               const ProjectDefinition& project,
                                               const PortModeSolver& modes, bool retainLift);

    ModalSystem(const FEMAssembler& assembler, const ProjectDefinition& project,
                const PortModeSolver& modes);
    // Full-volume reference path for independent verification.
    ModalSystem(FEMAssembler::AffineSystem affine, const ProjectDefinition& project,
                const PortModeSolver& modes);

    std::size_t interiorSize() const { return interior_; }
    std::size_t portCount() const { return scaling_.portCount(); }
    std::size_t modeCount() const { return scaling_.modeCount(); }
    PortScaling portScaling() const { return scaling_; }
    bool nearCutoff(double frequencyHz) const;
    const SparseMatrix& stiffness() const { return stiffness_; }
    const SparseMatrix& mass() const { return mass_; }

    // N/sqrt(2) for propagating TE modes and sqrt(omega mu0/|Y|) for evanescent ones.
    std::vector<double> scales(double frequencyHz) const { return scaling_.scales(frequencyHz); }
    SparseMatrix matrix(double frequencyHz) const;
    // Same upper-triangle traversal as matrix(f).multiply(x), without a
    // frequency-specific CSR value array. In-place application is allowed.
    void apply(double frequencyHz, const Vector& x, Vector& out) const;
    Vector rhs(double frequencyHz, std::size_t incident, std::complex<double> amplitude = 1.0) const;
    void rhs(double frequencyHz, std::size_t incident, std::complex<double> amplitude, Vector& out) const;
    // Return peak electric-field coefficients in the original global DOF order.
    Vector lift(double frequencyHz, const Vector& solution) const;

private:
    std::size_t interior_ = 0;
    PortScaling scaling_;
    std::vector<int> compactIndex_;
    std::vector<double> weight_;
    std::unordered_map<int, std::vector<std::pair<int, double>>> extra_;
    void prepareTrace(std::size_t n, const std::unordered_set<int>& constrained,
                      const ProjectDefinition& project, const PortModeSolver& modes);
    void assembleElements(const ElementAssemblyView& view);
    template<class F>
    void visitMatrixEntries(double frequencyHz, const std::vector<double>& factors, F&& visit) const;
    template<class F>
    void visitRow(int dof, F&& apply) const {
        if (compactIndex_[dof] < 0) return;
        if (weight_[dof] != 0.) apply(compactIndex_[dof], weight_[dof]);
        if (extra_.empty() || static_cast<std::size_t>(compactIndex_[dof]) < interior_) return;
        const auto it = extra_.find(dof);
        if (it != extra_.end()) {
            for (const auto& [col, value] : it->second) apply(col, value);
        }
    }
    std::shared_ptr<const SparsePattern> pattern_;
    SparseMatrix stiffness_;
    SparseMatrix mass_;
};

}  // namespace fem::tfe
