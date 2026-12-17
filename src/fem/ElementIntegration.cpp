#include "bpfem/fem/ElementData.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "bpfem/core/EnvironmentValue.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/core/MeshValidation.hpp"
#include "bpfem/fem/MaterialAssignment.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <future>
#include <thread>
#include <stdexcept>
#include <vector>

namespace fem {

namespace {

// Use only an explicitly set scalar budget. No OpenMP runtime is needed,
// and all workers finish before CSR scatter or a threaded solver starts.
std::size_t integrationWorkers(std::size_t count) {
    constexpr std::size_t minCells = 2048;
    if (count < 2 * minCells) return 1;
    const auto text = detail::environmentValue("OMP_NUM_THREADS");
#ifdef _MSC_VER
    // Keep the previous worker budget for input beyond the old 32-byte buffer.
    if (text.size() >= 32) return 1;
#endif
    const auto* end = text.data() + text.size();
    std::size_t requested = 0;
    const auto parsed = std::from_chars(text.data(), end, requested);
    if (parsed.ec != std::errc{} || parsed.ptr != end || requested < 2) return 1;
    const auto hardware = std::max(1u, std::thread::hardware_concurrency());
    return std::min<std::size_t>({requested, hardware, 4, count / minCells});
}

struct BasisValue {
    Vec3 value;
    Vec3 curl;
};

struct QuadraturePoint {
    std::array<double, 4> lambda;
    double weight = 0.0;
};

std::array<QuadraturePoint, 11> tetraQuadraturePoints() {
    constexpr double a = 0.7857142857142857;
    constexpr double b = 0.0714285714285714;
    constexpr double c = 0.3994035761667992;
    constexpr double d = 0.1005964238332008;
    return {{{{{0.25, 0.25, 0.25, 0.25}}, -0.0789333333333333},
             {{{a, b, b, b}}, 0.0457333333333333},
             {{{b, a, b, b}}, 0.0457333333333333},
             {{{b, b, a, b}}, 0.0457333333333333},
             {{{b, b, b, a}}, 0.0457333333333333},
             {{{c, c, d, d}}, 0.1493333333333333},
             {{{c, d, c, d}}, 0.1493333333333333},
             {{{c, d, d, c}}, 0.1493333333333333},
             {{{d, c, c, d}}, 0.1493333333333333},
             {{{d, c, d, c}}, 0.1493333333333333},
             {{{d, d, c, c}}, 0.1493333333333333}}};
}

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
        const double factor = lambda[static_cast<std::size_t>(c)];
        const Vec3 factorGrad = grad[static_cast<std::size_t>(c)];
        return {factor * zeroValue, cross(factorGrad, zeroValue) + factor * zeroCurl};
    }

    // FaceFirst1: lambda_a * N_bc, linearly independent from FaceFirst0
    // (lambda_c * N_ab). The previous form lambda_a*N_bc - lambda_b*N_ac
    // collapses to -lambda_c * N_ab = -FaceFirst0, leaving the local face
    // bubble pair rank-deficient. PortModeSolver carried the same mistake.
    const double factor = lambda[static_cast<std::size_t>(a)];
    const Vec3 factorGrad = grad[static_cast<std::size_t>(a)];
    return {factor * bcValue, cross(factorGrad, bcValue) + factor * bcCurl};
}

}  // namespace

ElementData::ElementData(const Mesh& mesh, const ProjectDefinition& project, const EdgeTopology& topology)
    : dof_(static_cast<int>(topology.localDofCount())),
      stride_(topology.localDofCount() * (topology.localDofCount() + 1) / 2) {
    const StageTimer timer(&RunProfile::elementIntegration);
    const auto& elementDofs = topology.elementDofs();
    const auto count = mesh.tetrahedra.size();
    if (elementDofs.size() != count || count > curlCurlGeo_.max_size() / stride_) {
        throw std::invalid_argument("Invalid element cache dimensions");
    }
    materials_.resize(count);
    curlCurlGeo_.resize(count * stride_);
    massGeo_.resize(count * stride_);
    const auto quadraturePoints = tetraQuadraturePoints();
    auto integrate = [&](std::size_t begin, std::size_t end) {
        bool lossless = true;
        std::vector<BasisValue> basis(topology.localDofCount());

        for (std::size_t elementIndex = begin; elementIndex < end; ++elementIndex) {
            const auto& tet = mesh.tetrahedra[elementIndex];
            const auto [p, volume] = checkedTetrahedron(mesh, tet);

            const auto grad = tetraGradients(p);
            const auto& refs = elementDofs[elementIndex];
            const int dof = static_cast<int>(refs.size());
            if (dof != dof_) throw std::invalid_argument("Inconsistent element DOF count");
            auto& entry = materials_[elementIndex];
            auto* curlCurlGeo = curlCurlGeo_.data() + elementIndex * stride_;
            auto* massGeo = massGeo_.data() + elementIndex * stride_;
            const Material material = resolveBodyMaterial(mesh, project, tet.bodyId);
            entry.invMu = 1.0 / complexRelativePermeability(material);
            entry.epsR = {material.relativePermittivity, -material.relativePermittivity * material.dielectricLossTangent};
            entry.conductivity = material.conductivity;
            const bool hasMaterialLoss = material.conductivity != 0.0 || material.dielectricLossTangent != 0.0
                || material.magneticLossTangent != 0.0;

            // Reuse traces and curls within one quadrature point. Each matrix
            // entry still receives its contributions in the same quadrature order.
            for (const auto& qp : quadraturePoints) {
                for (std::size_t a = 0; a < refs.size(); ++a) {
                    basis[a] = evaluateBasis(refs[a], qp.lambda, grad);
                }
                const double weight = qp.weight * volume;
                for (int a = 0; a < dof; ++a) {
                    const auto& row = basis[static_cast<std::size_t>(a)];
                    for (int b = a; b < dof; ++b) {
                        const auto& col = basis[static_cast<std::size_t>(b)];
                        const std::size_t idx = detail::upperTriIndex(a, b, dof);
                        curlCurlGeo[idx] += weight * dot(row.curl, col.curl);
                        massGeo[idx] += weight * dot(row.value, col.value);
                    }
                }
            }
            lossless = lossless && !hasMaterialLoss;
        }
        return lossless;
    };

    // Each block owns disjoint array slices and one scratch basis. Visit
    // futures in mesh order so the first invalid cell is still reported.
    const auto workers = integrationWorkers(count);
    std::vector<std::future<bool>> blocks;
    blocks.reserve(workers - 1);
    for (std::size_t i = 1; i < workers; ++i) {
        blocks.push_back(std::async(std::launch::async, integrate,
                                    count * i / workers, count * (i + 1) / workers));
    }
    lossless_ = integrate(0, count / workers);
    for (auto& block : blocks) {
        const auto lossless = block.get();
        lossless_ = lossless_ && lossless;
    }
}

}  // namespace fem
