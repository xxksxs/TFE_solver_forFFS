#pragma once

#include "bpfem/bc/IBoundaryCondition.hpp"
#include "bpfem/core/Types.hpp"
#include "bpfem/fem/EdgeTopology.hpp"
#include "bpfem/fem/ElementData.hpp"
#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/linalg/SparseMatrix.hpp"

#include <complex>
#include <memory>
#include <optional>
#include <unordered_set>
#include <vector>

namespace fem {

class FEMAssembler {
public:
    FEMAssembler(const Mesh& mesh, const ProjectDefinition& project, const EdgeTopology& topology, const PortModeSolver& portModeSolver);

    // Register the additive boundary conditions (wave ports, ABCs, SIBCs, ...)
    // that contribute to the system matrix and RHS. PEC zero-Dirichlet is
    // *not* a boundary condition; it is collected automatically from
    // exterior faces other than wave ports and explicitly tagged PEC
    // sheets. Order of registration matches
    // the order BCs are applied (apply / declareSparsity / affineContributions).
    //
    // Default: no BCs registered. ModelBuilder must register at least
    // a WavePortBC for waveport projects.
    void setBoundaryConditions(std::vector<std::shared_ptr<bc::IBoundaryCondition>> bcs);

    SparseMatrix assemble(double frequencyHz, std::vector<std::complex<double>>& rhs,
                          std::optional<std::size_t> incidentPort = std::nullopt) const;
    // Last assembly in a single-expansion sweep. Existing snapshots stay
    // valid; a later assembly on this model can integrate a fresh generation.
    SparseMatrix assembleAndReleaseElements(double frequencyHz, std::vector<std::complex<double>>& rhs,
                                           std::optional<std::size_t> incidentPort = std::nullopt) const;
    std::vector<std::complex<double>> buildUnitPortRhs(double frequencyHz,
                                                       std::size_t incidentPort) const;
    void validateWavePortFrequencyDerivative() const;
    void validateModalTfe() const;
    // Keep this snapshot for repeated volume assembly. A one-shot modal
    // transform instead detaches the cache; existing readers keep their data.
    // As before, serialize model setup, BC changes and lazy PEC/pattern setup.
    std::shared_ptr<const ElementData> elementData() const;
    ElementAssemblyView takeModalElements() const;
    void applyLosslessVolumeMass(const std::vector<std::complex<double>>& field,
                                 std::vector<std::complex<double>>& result) const;

    // Frequency-independent affine decomposition of A(omega) for fast-sweep
    // model-order reduction (ALPS / Krylov MOR). For lossless problems
    //     A(omega) = K - k0(omega)^2 * M + j * sum_p beta_p(omega) * m_p m_p^T
    // where K and M are real-valued and pre-built from the element cache.
    // Material losses are outside this affine path. AffineSystem::lossless is
    // false for any nonzero conductivity or electric or magnetic loss tangent.
    struct AffineSystem {
        SparseMatrix K;                                                          // sum_e (1/mu_r,e) * K_e
        SparseMatrix M;                                                          // sum_e (eps_r,e) * M_e
        std::vector<std::vector<std::pair<int, double>>> portCoupling;           // m_p as sparse vectors (one per virtual port = (face, mode))
        std::vector<double> portCutoffSquared;                                   // k_{c,p}^2
        std::vector<int> portFaceIds;                                            // physical face id this virtual port belongs to
        std::vector<int> projectPortIndex;                                       // index into ProjectDefinition::ports (drives excitation phase / magnitude)
        std::vector<bool> isExcitationMode;                                      // true only for the excited mode of an excited port
        std::unordered_set<int> constrainedDofs;                                 // PEC zero-Dirichlet mask
        bool lossless = true;
    };

    AffineSystem buildAffineSystem() const;

    // Partial operator for positive-order polynomial coefficients when A0 is
    // assembled separately. K is empty. Never use this for a full residual.
    AffineSystem buildMassAndPorts() const;

private:
    const Mesh& mesh_;
    const ProjectDefinition& project_;
    const EdgeTopology& topology_;
    const PortModeSolver& portModeSolver_;
    std::vector<std::shared_ptr<bc::IBoundaryCondition>> bcs_;

    void applyBoundaryConditions(SparseMatrix& matrix, std::vector<std::complex<double>>& rhs,
                                 double frequencyHz, const std::unordered_set<int>& constrainedDofs,
                                 std::optional<std::size_t> incidentPort) const;
    std::unordered_set<int> collectPecConstrainedDofs() const;
    std::shared_ptr<const SparsePattern> sparsityPattern(const std::unordered_set<int>& constrainedDofs) const;
    std::shared_ptr<const ElementData> validatedModalElements() const;
    void detachElements(std::shared_ptr<const ElementData> expected) const;
    SparseMatrix assembleFrequency(double frequencyHz, std::vector<std::complex<double>>& rhs,
                                   std::optional<std::size_t> incidentPort, bool releaseElements) const;
    const std::unordered_set<int>& cachedConstrainedDofs() const;

    AffineSystem assembleAffine(bool includeStiffness) const;
    SparseMatrix assembleVolumePiece(const ElementData& elements,
                                     const std::shared_ptr<const SparsePattern>& pattern,
                                     const std::unordered_set<int>& constrainedDofs,
                                     bool useCurlCurl) const;
    std::shared_ptr<const SparsePattern> volumePatternFor(const std::unordered_set<int>& constrainedDofs) const;

    mutable std::shared_ptr<const SparsePattern> sparsityPattern_;
    mutable std::unordered_set<int> sparsityPatternConstrainedDofs_;
    mutable std::shared_ptr<const ElementData> elementCache_;
    mutable std::unordered_set<int> constrainedDofsCache_;
    mutable bool constrainedDofsCached_ = false;
    mutable std::size_t cachedCouplingRevision_ = 0;
};

}  // namespace fem
