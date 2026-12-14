#include "bpfem/post/OutputWriter.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"

namespace fem {
namespace {

struct BasisValue {
    Vec3 value;
    Vec3 curl;
};

// H(curl) hierarchical basis on a tetrahedron, evaluated at barycentric
// coordinates lambda. Returns both the vector value (for E reconstruction) and
// the curl (for H = j curl(E) / (omega mu_r mu_0)). The forms here must match
// FEMAssembler::evaluateBasis exactly so that the visualization is consistent
// with the assembled system.
BasisValue evaluateBasis(const LocalDofRef& ref, const std::array<double, 4>& lambda, const std::array<Vec3, 4>& grad) {
    const int a = ref.localNodes[0];
    const int b = ref.localNodes[1];
    const int c = ref.localNodes[2];
    if (a < 0 || b < 0) {
        return {};
    }

    const Vec3 zeroValue = lambda[static_cast<std::size_t>(a)] * grad[static_cast<std::size_t>(b)]
                         - lambda[static_cast<std::size_t>(b)] * grad[static_cast<std::size_t>(a)];
    const Vec3 zeroCurl = 2.0 * cross(grad[static_cast<std::size_t>(a)], grad[static_cast<std::size_t>(b)]);

    if (ref.kind == LocalDofKind::EdgeZero) {
        return {ref.sign * zeroValue, ref.sign * zeroCurl};
    }
    if (ref.kind == LocalDofKind::EdgeFirst) {
        const double factor = lambda[static_cast<std::size_t>(a)] - lambda[static_cast<std::size_t>(b)];
        const Vec3 factorGrad = grad[static_cast<std::size_t>(a)] - grad[static_cast<std::size_t>(b)];
        return {factor * zeroValue, cross(factorGrad, zeroValue) + factor * zeroCurl};
    }
    if (c < 0) {
        return {};
    }

    const Vec3 bcValue = lambda[static_cast<std::size_t>(b)] * grad[static_cast<std::size_t>(c)]
                       - lambda[static_cast<std::size_t>(c)] * grad[static_cast<std::size_t>(b)];
    const Vec3 bcCurl = 2.0 * cross(grad[static_cast<std::size_t>(b)], grad[static_cast<std::size_t>(c)]);
    if (ref.kind == LocalDofKind::FaceFirst0) {
        // FaceFirst0 = lambda_c * N_ab
        const double factor = lambda[static_cast<std::size_t>(c)];
        const Vec3 factorGrad = grad[static_cast<std::size_t>(c)];
        return {factor * zeroValue, cross(factorGrad, zeroValue) + factor * zeroCurl};
    }
    // FaceFirst1 = lambda_a * N_bc (linearly independent from FaceFirst0; see
    // PortModeSolver / FEMAssembler for the matching definition).
    const double factor = lambda[static_cast<std::size_t>(a)];
    const Vec3 factorGrad = grad[static_cast<std::size_t>(a)];
    return {factor * bcValue, cross(factorGrad, bcValue) + factor * bcCurl};
}

}  // namespace

std::vector<OutputWriter::ComplexVec3> OutputWriter::reconstructLagrangePointField(
    const Mesh& mesh,
    const EdgeTopology& topology,
    const std::vector<std::complex<double>>& edgeDofs,
    const LagrangeTetTable& table) {
    const std::size_t nodesPerCell = table.lambda.size();
    std::vector<ComplexVec3> values(mesh.tetrahedra.size() * nodesPerCell);
    const auto& elementDofs = topology.elementDofs();

    for (std::size_t elementIndex = 0; elementIndex < mesh.tetrahedra.size(); ++elementIndex) {
        const auto& tet = mesh.tetrahedra[elementIndex];
        std::array<Vec3, 4> p{};
        bool valid = true;
        for (int i = 0; i < 4; ++i) {
            const auto pit = mesh.pointsById.find(tet.vertexIds[static_cast<std::size_t>(i)]);
            if (pit == mesh.pointsById.end()) {
                valid = false;
                break;
            }
            p[static_cast<std::size_t>(i)] = pit->second;
        }
        if (!valid || tetraVolume(p[0], p[1], p[2], p[3]) <= 1.0e-24) {
            continue;
        }

        const auto grad = tetraGradients(p);
        const std::size_t base = elementIndex * nodesPerCell;
        for (std::size_t n = 0; n < nodesPerCell; ++n) {
            const auto& lambda = table.lambda[n];
            ComplexVec3 cell{};
            for (const auto& ref : elementDofs[elementIndex]) {
                if (ref.globalIndex < 0 || static_cast<std::size_t>(ref.globalIndex) >= edgeDofs.size()) {
                    continue;
                }
                const BasisValue basis = evaluateBasis(ref, lambda, grad);
                const std::complex<double> coeff = edgeDofs[static_cast<std::size_t>(ref.globalIndex)];
                cell[0] += coeff * basis.value.x;
                cell[1] += coeff * basis.value.y;
                cell[2] += coeff * basis.value.z;
            }
            values[base + n] = cell;
        }
    }

    return values;
}

std::vector<OutputWriter::ComplexVec3> OutputWriter::reconstructLagrangeMagneticField(
    const Mesh& mesh,
    const ProjectDefinition& project,
    const EdgeTopology& topology,
    const std::vector<std::complex<double>>& edgeDofs,
    const LagrangeTetTable& table,
    double frequencyHz) {
    const std::size_t nodesPerCell = table.lambda.size();
    std::vector<ComplexVec3> values(mesh.tetrahedra.size() * nodesPerCell);
    const auto& elementDofs = topology.elementDofs();
    const double omega = 2.0 * pi * frequencyHz;
    if (omega <= 0.0) {
        return values;
    }
    const std::complex<double> jUnit(0.0, 1.0);

    for (std::size_t elementIndex = 0; elementIndex < mesh.tetrahedra.size(); ++elementIndex) {
        const auto& tet = mesh.tetrahedra[elementIndex];
        std::array<Vec3, 4> p{};
        bool valid = true;
        for (int i = 0; i < 4; ++i) {
            const auto pit = mesh.pointsById.find(tet.vertexIds[static_cast<std::size_t>(i)]);
            if (pit == mesh.pointsById.end()) {
                valid = false;
                break;
            }
            p[static_cast<std::size_t>(i)] = pit->second;
        }
        if (!valid || tetraVolume(p[0], p[1], p[2], p[3]) <= 1.0e-24) {
            continue;
        }

        const auto grad = tetraGradients(p);
        const Material material = resolveBodyMaterial(mesh, project, tet.bodyId);
        const auto muR = complexRelativePermeability(material);
        // Faraday law (e^{+j omega t} convention): -j omega mu_r mu_0 H = curl(E)
        // => H = j curl(E) / (omega mu_r mu_0)
        const std::complex<double> hScale = jUnit / (omega * muR * mu0);
        const std::size_t base = elementIndex * nodesPerCell;
        for (std::size_t n = 0; n < nodesPerCell; ++n) {
            const auto& lambda = table.lambda[n];
            ComplexVec3 curlE{};
            for (const auto& ref : elementDofs[elementIndex]) {
                if (ref.globalIndex < 0 || static_cast<std::size_t>(ref.globalIndex) >= edgeDofs.size()) {
                    continue;
                }
                const BasisValue basis = evaluateBasis(ref, lambda, grad);
                const std::complex<double> coeff = edgeDofs[static_cast<std::size_t>(ref.globalIndex)];
                curlE[0] += coeff * basis.curl.x;
                curlE[1] += coeff * basis.curl.y;
                curlE[2] += coeff * basis.curl.z;
            }
            values[base + n][0] = hScale * curlE[0];
            values[base + n][1] = hScale * curlE[1];
            values[base + n][2] = hScale * curlE[2];
        }
    }

    return values;
}

}  // namespace fem
