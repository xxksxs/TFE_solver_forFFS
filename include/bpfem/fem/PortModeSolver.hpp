#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/fem/EdgeTopology.hpp"

#include <cstdint>
#include <map>
#include <optional>
#include <utility>
#include <vector>

namespace fem {

struct PortQuadraturePoint {
    Vec3 modeFieldValue;
    Vec3 normal;
    double weight = 0.0;
};

struct PortMode {
    int faceId = -1;
    double cutoffWavenumberSquared = 0.0;
    std::vector<std::pair<int, double>> edgeDofs;
    std::vector<std::pair<int, double>> couplingWeights;
    std::vector<PortQuadraturePoint> quadrature;
    double relativePermittivity = 1.0;
    double relativePermeability = 1.0;
    std::optional<double> lumpedResistanceOhm;
    // All free trace unknowns of a numerical port, including zero modal
    // coefficients. A modal restriction replaces this entire set.
    std::vector<int> traceDofs;

    // Geometric k_c² is independent of a uniform transverse filling.
    double effectiveCutoffWavenumberSquared() const;
    double cutoffFrequencyHz() const;
    double boundaryAdmittanceScale() const;

    // An algebraic mode may be supplied before the operator dimension is
    // known. Its consumer must then check the indices against that operator.
    void validateSparseTrace(std::optional<std::size_t> dimension = std::nullopt) const;
};

// Diagnostic proximity to a modal branch point, in vacuum k0^2 units.
// This is independent of the propagation test and of the VF derivative guard.
bool nearModeCutoff(double frequencyHz, double effectiveCutoffSquared);

// Multi-mode port description used by the transfinite-element (TFE) path.
// Carries one PortMode per retained transverse field. The outer-product
// assembler adds a term per mode. The explicit TFE path replaces trace DOFs.
// The single-mode path
// (NPM, APM) still uses the plain PortMode contract above.
struct MultiPortMode {
    int faceId = -1;
    std::vector<PortMode> modes;       // sorted by cutoff k_c^2 ascending
    int excitationModeIndex = 0;       // index into modes; usually TE10 (0)
};

double poyntingPowerIntegral(const PortMode& mode, double frequencyHz);
double powerNormalizationFactor(const PortMode& mode, double frequencyHz);

class PortModeSolver {
public:
    PortModeSolver(const Mesh& mesh, const EdgeTopology& topology);

    const PortMode& solve(int faceId) const;

    // Configure a uniform, lossless, isotropic port cross-section.
    void setUniformMaterial(int faceId, double epsR, double muR) const;

    // Sparse global weights for the line integral of the tangential FEM field.
    // Both endpoints are in metres and the line direction is start to end.
    std::vector<std::pair<int, double>> integrationLineWeights(
        int faceId, const Vec3& start, const Vec3& end) const;
    double modeVoltage(int faceId, const std::vector<std::pair<int, double>>& weights) const;
    void orientSingleMode(int faceId, const std::vector<std::pair<int, double>>& weights,
                          bool allowEvanescentTfe = false) const;
    void setLumpedPort(int faceId, const std::vector<std::pair<int, double>>& weights,
                       double resistanceOhm) const;

    // Numerical multi-mode eigensolve on the port-face mesh. Returns the
    // lowest `count` non-spurious modes (ascending k_c^2) computed from the
    // 2D H(curl) generalized eigenproblem K_port v = k_c^2 M_port v on the
    // port triangulation. This is the same solver used internally by
    // computeMode, generalized to multiple modes; it is purely numerical and
    // makes no assumption about the port cross-section shape.
    //
    // Spurious near-zero eigenvalues (the gradient null space) are filtered
    // out with the same threshold rule as solve(faceId). The MultiPortMode
    // returned has its excitationModeIndex set to 0, i.e. the dominant
    // (lowest physical k_c^2) mode.
    MultiPortMode computeMultiMode(int faceId, int count) const;

    // Single-mode injection (used by APM / numerical paths).
    void setPrecomputed(int faceId, PortMode mode) const;

    // Multi-mode injection (used by the TFE path). When this is set, the
    // FEM assembler will iterate over MultiPortMode::modes and add one
    // rank-1 port term per mode. The legacy single-mode cache is also
    // populated with the dominant (excitationModeIndex) entry so existing
    // log / ResultExtractor code paths still see a valid PortMode.
    void setMultiMode(int faceId, MultiPortMode multi) const;

    // Returns nullptr when no multi-mode entry has been registered for faceId.
    const MultiPortMode* multiMode(int faceId) const;

    // Explicit trace replacement can change both matrix sparsity and which
    // lumped excitations survive the PEC constraints. Serialize setup as before.
    std::size_t couplingRevision() const noexcept { return couplingRevision_; }

private:
    const Mesh& mesh_;
    const EdgeTopology& topology_;
    mutable std::map<int, PortMode> cache_;
    mutable std::map<int, MultiPortMode> multiCache_;
    mutable std::map<int, std::pair<double, double>> uniformMaterials_;
    mutable std::size_t couplingRevision_ = 0;

    void applyUniformMaterial(int faceId, PortMode& mode) const;
    PortMode computeMode(int faceId) const;
    static std::uint64_t edgeKey(int aNode, int bNode);
};

}  // namespace fem
