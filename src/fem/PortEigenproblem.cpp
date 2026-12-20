#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "PortBasis.hpp"
#include "PortEigenAlgebra.hpp"
#include "bpfem/core/Math.hpp"
#include "bpfem/core/MeshValidation.hpp"
#include "bpfem/fem/detail/PortTriangle.hpp"

#ifdef BPFEM_USE_MKL
#include <mkl.h>
#include <mkl_lapacke.h>
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace fem {

namespace {

using Matrix = port_eigen::Matrix;

Matrix makeMatrix(std::size_t n) {
    return Matrix(n, std::vector<double>(n, 0.0));
}

std::vector<double> multiply(const Matrix& a, const std::vector<double>& x) {
    std::vector<double> y(a.size(), 0.0);
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < x.size(); ++j) {
            y[i] += a[i][j] * x[j];
        }
    }
    return y;
}

}  // namespace

namespace port_eigen {

Matrix cholesky(const Matrix& m) {
    const std::size_t n = m.size();
    Matrix l = makeMatrix(n);
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j <= i; ++j) {
            double sum = m[i][j];
            for (std::size_t k = 0; k < j; ++k) {
                sum -= l[i][k] * l[j][k];
            }
            if (i == j) {
                // The mass of independent, non-degenerate traces must be SPD.
                // A diagonal shift can conceal a lost degree of freedom.
                if (!(sum > 0.) || !std::isfinite(sum)) {
                    throw std::runtime_error("Port mass is not positive definite at pivot " + std::to_string(i));
                }
                l[i][j] = std::sqrt(sum);
            } else {
                l[i][j] = sum / l[j][j];
                if (!std::isfinite(l[i][j])) throw std::runtime_error("Non-finite port mass factor");
            }
        }
    }
    return l;
}

std::vector<double> solveLower(const Matrix& l, const std::vector<double>& b) {
    std::vector<double> x(b.size(), 0.0);
    for (std::size_t i = 0; i < b.size(); ++i) {
        double sum = b[i];
        for (std::size_t j = 0; j < i; ++j) {
            sum -= l[i][j] * x[j];
        }
        x[i] = sum / l[i][i];
    }
    return x;
}

std::vector<double> solveUpper(const Matrix& l, const std::vector<double>& b) {
    std::vector<double> x(b.size(), 0.0);
    for (std::ptrdiff_t i = static_cast<std::ptrdiff_t>(b.size()) - 1; i >= 0; --i) {
        double sum = b[static_cast<std::size_t>(i)];
        for (std::size_t j = static_cast<std::size_t>(i) + 1; j < b.size(); ++j) {
            sum -= l[j][static_cast<std::size_t>(i)] * x[j];
        }
        x[static_cast<std::size_t>(i)] = sum / l[static_cast<std::size_t>(i)][static_cast<std::size_t>(i)];
    }
    return x;
}

Matrix generalizedToStandard(const Matrix& k, const Matrix& l) {
    const std::size_t n = k.size();
    Matrix a = makeMatrix(n);
    for (std::size_t j = 0; j < n; ++j) {
        std::vector<double> e(n, 0.0);
        e[j] = 1.0;
        const auto invLtColumn = solveUpper(l, e);
        const auto kInvLtColumn = multiply(k, invLtColumn);
        const auto column = solveLower(l, kInvLtColumn);
        for (std::size_t i = 0; i < n; ++i) {
            a[i][j] = column[i];
        }
    }
    for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = i + 1; j < n; ++j) {
            const double value = 0.5 * (a[i][j] + a[j][i]);
            a[i][j] = value;
            a[j][i] = value;
        }
    }
    return a;
}

std::size_t jacobiRotationLimit(std::size_t n) {
    if (n && n > std::numeric_limits<std::size_t>::max() / 50 / n) {
        throw std::overflow_error("Port Jacobi rotation limit exceeds size_t");
    }
    return std::max<std::size_t>(100, 50 * n * n);
}

std::pair<std::vector<double>, Matrix> jacobiEigen(Matrix a, std::size_t maxIterations) {
    const std::size_t n = a.size();
    const auto checkFinite = [](double value) {
        if (!std::isfinite(value)) throw std::runtime_error("Non-finite port Jacobi matrix");
    };
    Matrix v = makeMatrix(n);
    for (std::size_t i = 0; i < n; ++i) {
        // Validate once, then only where a rotation changes the matrix.
        for (double value : a[i]) checkFinite(value);
        v[i][i] = 1.0;
    }
    for (std::size_t iter = 0; ; ++iter) {
        std::size_t p = 0;
        std::size_t q = 1;
        double maxOffDiagonal = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            for (std::size_t j = i + 1; j < n; ++j) {
                const double value = std::abs(a[i][j]);
                if (value > maxOffDiagonal) {
                    maxOffDiagonal = value;
                    p = i;
                    q = j;
                }
            }
        }
        if (maxOffDiagonal < 1.0e-10) {
            break;
        }
        if (iter == maxIterations) {
            throw std::runtime_error("Port Jacobi eigenproblem did not converge after "
                + std::to_string(iter) + " rotations");
        }
        const double theta = 0.5 * std::atan2(2.0 * a[p][q], a[q][q] - a[p][p]);
        const double c = std::cos(theta);
        const double s = std::sin(theta);
        const double app = a[p][p];
        const double aqq = a[q][q];
        const double apq = a[p][q];
        a[p][p] = c * c * app - 2.0 * s * c * apq + s * s * aqq;
        a[q][q] = s * s * app + 2.0 * s * c * apq + c * c * aqq;
        checkFinite(a[p][p]);
        checkFinite(a[q][q]);
        a[p][q] = 0.0;
        a[q][p] = 0.0;
        for (std::size_t r = 0; r < n; ++r) {
            if (r == p || r == q) {
                continue;
            }
            const double arp = a[r][p];
            const double arq = a[r][q];
            a[r][p] = c * arp - s * arq;
            a[p][r] = a[r][p];
            a[r][q] = s * arp + c * arq;
            a[q][r] = a[r][q];
            checkFinite(a[r][p]);
            checkFinite(a[r][q]);
        }
        for (std::size_t r = 0; r < n; ++r) {
            const double vrp = v[r][p];
            const double vrq = v[r][q];
            v[r][p] = c * vrp - s * vrq;
            v[r][q] = s * vrp + c * vrq;
        }
    }
    std::vector<double> eigenvalues(n, 0.0);
    for (std::size_t i = 0; i < n; ++i) {
        eigenvalues[i] = a[i][i];
    }
    return {std::move(eigenvalues), std::move(v)};
}

}  // namespace port_eigen

namespace {

struct PortEigenpair {
    double eigenvalue;
    bool aboveThreshold;
    std::vector<double> dofs;
};

// Only transform or copy selected columns of the dense eigenbasis. Filter
// the curl kernel identically for both solvers, before mass normalization.
template<class ReadColumn>
std::vector<PortEigenpair> selectEigenpairs(const std::vector<double>& eigenvalues,
                                           std::size_t count, ReadColumn readColumn) {
    const std::size_t n = eigenvalues.size();
    if (!n || !count) return {};
    for (double lambda : eigenvalues) {
        if (!std::isfinite(lambda)) throw std::runtime_error("Non-finite port eigenvalue");
    }
    std::vector<std::size_t> order(n);
    std::iota(order.begin(), order.end(), std::size_t{0});
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return eigenvalues[a] < eigenvalues[b]; });
    const double threshold = std::max(1.0e-9, std::abs(eigenvalues[order.back()]) * 1.0e-10);
    std::vector<PortEigenpair> selected;
    selected.reserve(std::min(n, count));
    for (std::size_t index : order) {
        if (eigenvalues[index] > threshold) {
            selected.push_back({eigenvalues[index], true, readColumn(index)});
            if (selected.size() >= count) break;
        }
    }
    if (selected.empty()) {
        // Preserve the legacy fallback but keep it ineligible for modal substitution.
        selected.push_back({eigenvalues[order.front()], false, readColumn(order.front())});
    }
    return selected;
}

std::vector<PortEigenpair> generalizedEigen(const Matrix& stiffness, const Matrix& mass, std::size_t count) {
    const StageTimer timer(&RunProfile::portEigensolve);
    const std::size_t n = stiffness.size();
#ifdef BPFEM_USE_MKL
    if (n > static_cast<std::size_t>(std::numeric_limits<lapack_int>::max()) ||
        (n && n > std::vector<double>().max_size() / n)) {
        throw std::overflow_error("Port eigenproblem exceeds LAPACK storage limits");
    }
    std::vector<double> a(n * n, 0.0);
    std::vector<double> b(n * n, 0.0);
    for (std::size_t row = 0; row < n; ++row) {
        for (std::size_t col = 0; col < n; ++col) {
            a[col * n + row] = stiffness[row][col];
            b[col * n + row] = mass[row][col];
        }
    }
    std::vector<double> eigenvalues(n, 0.0);
    const auto order = static_cast<lapack_int>(n);
    const lapack_int info = LAPACKE_dsygv(LAPACK_COL_MAJOR, 1, 'V', 'U', order, a.data(), order, b.data(), order, eigenvalues.data());
    if (info != 0) {
        throw std::runtime_error("Port H(curl) eigenproblem failed with LAPACKE_dsygv info " + std::to_string(info));
    }
    return selectEigenpairs(eigenvalues, count, [&](std::size_t col) {
        return std::vector<double>(a.data() + col*n, a.data() + (col+1)*n);
    });
#else
    using namespace port_eigen;
    const Matrix lowerMass = cholesky(mass);
    const auto solution = jacobiEigen(generalizedToStandard(stiffness, lowerMass), jacobiRotationLimit(n));
    return selectEigenpairs(solution.first, count, [&](std::size_t col) {
        std::vector<double> y(n);
        for (std::size_t row = 0; row < n; ++row) y[row] = solution.second[row][col];
        return solveUpper(lowerMass, y);
    });
#endif
}

}  // namespace

PortMode PortModeSolver::computeMode(int faceId) const {
    MultiPortMode multi = computeMultiMode(faceId, 1);
    if (multi.modes.empty()) {
        PortMode empty;
        empty.faceId = faceId;
        return empty;
    }
    return multi.modes.front();
}

MultiPortMode PortModeSolver::computeMultiMode(int faceId, int count) const {
    MultiPortMode multi;
    multi.faceId = faceId;
    multi.excitationModeIndex = 0;
    if (count < 1) {
        count = 1;
    }

    const auto triangles = port_basis::trianglesOnFace(mesh_, faceId);

    if (triangles.empty()) {
        return multi;
    }

    // Validate geometry before classifying free edges. Ignoring one collapsed
    // triangle changes incidence and can leave a spuriously free port trace.
    std::vector<port_basis::TriangleGeometry> triCache;
    triCache.reserve(triangles.size());
    std::unordered_map<std::uint64_t, int> portEdgeUseCounts;
    std::unordered_set<TriangleKey, TriangleKeyHash> faces;
    for (const auto& tri : triangles) {
        // A repeated triangle both doubles its integrals and can turn an
        // exterior PEC edge into a free edge in the eigenproblem.
        if (!faces.insert(triangleKey(tri.vertexIds)).second) {
            throw std::invalid_argument("Duplicate surface triangle on numerical port face "
                + std::to_string(faceId));
        }
        const auto& cache = triCache.emplace_back(port_basis::trianglePoints(mesh_, tri));
        if (!cache.valid()) {
            throw std::invalid_argument("Degenerate surface triangle on numerical port face "
                + std::to_string(faceId));
        }
        for (const auto& [a, b] : port_basis::localEdges) {
            ++portEdgeUseCounts[edgeKey(tri.vertexIds[a], tri.vertexIds[b])];
        }
    }

    std::map<int, int> portIndexByGlobal;
    std::vector<int> globalByPortIndex;
    std::vector<std::vector<port_basis::PortDofRef>> triangleDofs;
    triangleDofs.reserve(triangles.size());
    auto portIndex = [&](int globalIndex) {
        const auto it = portIndexByGlobal.find(globalIndex);
        if (it != portIndexByGlobal.end()) {
            return it->second;
        }
        const int index = static_cast<int>(globalByPortIndex.size());
        portIndexByGlobal[globalIndex] = index;
        globalByPortIndex.push_back(globalIndex);
        return index;
    };

    for (const auto& tri : triangles) {
        std::vector<port_basis::PortDofRef> refs;
        for (const auto& localPair : port_basis::localEdges) {
            const int a = localPair[0];
            const int b = localPair[1];
            const int aNode = tri.vertexIds[static_cast<std::size_t>(a)];
            const int bNode = tri.vertexIds[static_cast<std::size_t>(b)];
            if (portEdgeUseCounts[edgeKey(aNode, bNode)] == 1) {
                continue;
            }
            const auto [zeroDof, firstDof] = topology_.edgeDofsForNodes(aNode, bNode);
            const int orientedA = aNode < bNode ? a : b;
            const int orientedB = aNode < bNode ? b : a;
            if (zeroDof >= 0) {
                refs.push_back({portIndex(zeroDof), zeroDof, LocalDofKind::EdgeZero, {{orientedA, orientedB, -1}}, 1.0});
            }
            if (topology_.basisOrder() >= 1 && firstDof >= 0) {
                refs.push_back({portIndex(firstDof), firstDof, LocalDofKind::EdgeFirst, {{orientedA, orientedB, -1}}, 1.0});
            }
        }
        if (topology_.basisOrder() >= 1) {
            std::array<std::pair<int, int>, 3> sortedNodes{{{tri.vertexIds[0], 0}, {tri.vertexIds[1], 1}, {tri.vertexIds[2], 2}}};
            std::sort(sortedNodes.begin(), sortedNodes.end(), [](const auto& lhs, const auto& rhs) {
                return lhs.first < rhs.first;
            });
            const std::array<int, 3> sortedLocal{{sortedNodes[0].second, sortedNodes[1].second, sortedNodes[2].second}};
            const auto faceDofs = topology_.faceFirstDofsForNodes(tri.vertexIds[0], tri.vertexIds[1], tri.vertexIds[2]);
            for (int i = 0; i < 2; ++i) {
                const int dof = faceDofs[static_cast<std::size_t>(i)];
                if (dof >= 0) {
                    refs.push_back({portIndex(dof), dof, i == 0 ? LocalDofKind::FaceFirst0 : LocalDofKind::FaceFirst1, sortedLocal, 1.0});
                }
            }
        }
        triangleDofs.push_back(std::move(refs));
    }

    const std::size_t n = globalByPortIndex.size();
    if (n == 0) {
        return multi;
    }

    Matrix stiffness = makeMatrix(n);
    Matrix mass = makeMatrix(n);
    constexpr auto quadrature = port_basis::triangleQuadraturePoints();
    for (std::size_t triIndex = 0; triIndex < triangles.size(); ++triIndex) {
        const auto& [area, normal, grad] = triCache[triIndex];
        const auto& refs = triangleDofs[triIndex];
        for (std::size_t a = 0; a < refs.size(); ++a) {
            for (std::size_t b = 0; b < refs.size(); ++b) {
                double localStiffness = 0.0;
                double localMass = 0.0;
                for (const auto& qp : quadrature) {
                    const port_basis::BasisValue rowBasis = port_basis::evaluateBasis(refs[a], qp.lambda, grad, normal);
                    const port_basis::BasisValue colBasis = port_basis::evaluateBasis(refs[b], qp.lambda, grad, normal);
                    localStiffness += area * qp.weight * rowBasis.curl * colBasis.curl;
                    localMass += area * qp.weight * dot(rowBasis.value, colBasis.value);
                }
                stiffness[static_cast<std::size_t>(refs[a].portIndex)][static_cast<std::size_t>(refs[b].portIndex)] += localStiffness;
                mass[static_cast<std::size_t>(refs[a].portIndex)][static_cast<std::size_t>(refs[b].portIndex)] += localMass;
            }
        }
    }

    auto selected = generalizedEigen(stiffness, mass, static_cast<std::size_t>(count));
    multi.modes.reserve(selected.size());
    for (auto& pair : selected) {
        auto& dofs = pair.dofs;
        auto massDofs = multiply(mass, dofs);
        double normM = 0.0;
        for (std::size_t i = 0; i < n; ++i) {
            normM += dofs[i] * massDofs[i];
        }
        if (!(normM > 0.) || !std::isfinite(normM)) throw std::runtime_error("Invalid port mode mass norm");
        normM = std::sqrt(normM);
        for (double& value : dofs) {
            value /= normM;
        }
        massDofs = multiply(mass, dofs);

        PortMode pm;
        pm.faceId = faceId;
        // The fallback eigenpair for the legacy single-mode path does not
        // qualify for a propagating-TE modal substitution.
        if (pair.aboveThreshold) pm.traceDofs = globalByPortIndex;
        pm.cutoffWavenumberSquared = std::max(0.0, pair.eigenvalue);
        applyUniformMaterial(faceId, pm);
        for (std::size_t i = 0; i < dofs.size(); ++i) {
            if (std::abs(dofs[i]) > 1.0e-18) {
                pm.edgeDofs.emplace_back(globalByPortIndex[i], dofs[i]);
            }
            if (std::abs(massDofs[i]) > 1.0e-18) {
                pm.couplingWeights.emplace_back(globalByPortIndex[i], massDofs[i]);
            }
        }
        for (std::size_t triIndex = 0; triIndex < triangles.size(); ++triIndex) {
            const auto& cache = triCache[triIndex];
            const auto& refs = triangleDofs[triIndex];
            for (const auto& qp : quadrature) {
                Vec3 fieldValue{};
                for (const auto& ref : refs) {
                    const port_basis::BasisValue basis = port_basis::evaluateBasis(ref, qp.lambda, cache.grad, cache.normal);
                    fieldValue = fieldValue + dofs[static_cast<std::size_t>(ref.portIndex)] * basis.value;
                }
                pm.quadrature.push_back(PortQuadraturePoint{fieldValue, cache.normal, cache.area * qp.weight});
            }
        }
        multi.modes.push_back(std::move(pm));
    }

    return multi;
}

}  // namespace fem
