#include "bpfem/fastsweep/GalerkinReducedModel.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/fastsweep/LinearAlgebra.hpp"
#include "bpfem/fastsweep/detail/VectorOps.hpp"
#include "bpfem/fastsweep/PortModeUtilities.hpp"
#include "bpfem/post/ResultExtractor.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <type_traits>
#include <utility>

namespace fem::fastsweep {

namespace {
template<class Scalar>
Scalar evaluateSeries(const std::vector<Scalar>& coefficients, double coordinate) {
    Scalar result{};
    for (auto it = coefficients.rbegin(); it != coefficients.rend(); ++it) {
        result = result * coordinate + *it;
    }
    return result;
}

using Complex = std::complex<double>;
using PortTaylorSeries = PolynomialPortMomentBuilder::PortTaylorSeries;

struct Coefficients {
    double mass = 0.0;
    std::vector<double> admittance;
    std::vector<Complex> excitation;
};


Coefficients coefficientsAt(const ProjectDefinition& project, const PortModeSolver& modes,
    const FEMAssembler::AffineSystem& affine, double frequencyHz, const PortTaylorSeries* series,
    std::optional<std::size_t> incidentPort = std::nullopt) {
    const auto portCount = affine.portCoupling.size();
    if (series && (series->lambda.empty() || series->admittance.size() != portCount
                   || series->excitation.size() != portCount)) {
        throw std::invalid_argument("Galerkin: Taylor coefficient count does not match the port map");
    }
    if (!series && (affine.portCutoffSquared.size() != portCount
            || (!incidentPort && affine.isExcitationMode.size() != portCount))) {
        throw std::invalid_argument("Galerkin: incomplete physical port coefficients");
    }
    const double k0 = 2.0 * pi * frequencyHz / c0;
    const double k0Sq = k0 * k0;
    const double coordinate = series ? series->coordinate(frequencyHz) : 0.0;
    Coefficients coefficients;
    coefficients.mass = series ? evaluateSeries(series->lambda, coordinate) : k0Sq;
    coefficients.admittance.resize(portCount);
    coefficients.excitation.resize(portCount);
    const int unitVirtualPort = incidentPort && !series
        ? dominantVirtualPortsByProject(modes, affine, static_cast<int>(project.ports.size())).at(*incidentPort)
        : -1;
    for (std::size_t v = 0; v < portCount; ++v) {
        const auto index = static_cast<std::size_t>(v);
        if (series) {
            if (series->admittance[index].empty() || series->excitation[index].empty()) {
                throw std::invalid_argument("Galerkin: missing polynomial for virtual port " + std::to_string(v));
            }
            coefficients.admittance[index] = evaluateSeries(series->admittance[index], coordinate);
            coefficients.excitation[index] = evaluateSeries(series->excitation[index], coordinate);
            continue;
        }
        const double cutoff = affine.portCutoffSquared[index];
        const auto& mode = virtualPortMode(modes, affine, static_cast<int>(v));
        const double admittance = bc::wavePortAdmittance(k0Sq, cutoff, mode);
        coefficients.admittance[index] = admittance;
        const bool excited = incidentPort ? static_cast<int>(v) == unitVirtualPort : affine.isExcitationMode[index];
        if (k0Sq > cutoff && excited) {
            if (incidentPort) {
                coefficients.excitation[index] = bc::unitPowerWavePortCoefficient(mode, frequencyHz);
                continue;
            }
            const auto& port = project.ports.at(static_cast<std::size_t>(affine.projectPortIndex.at(index)));
            const double amplitude = std::sqrt(std::max(port.magnitudeW, 0.0))
                * powerNormalizationFactor(mode, frequencyHz);
            coefficients.excitation[index] = Complex(0.0, 2.0 * admittance)
                * std::polar(amplitude, port.phaseDeg * pi / 180.0);
        }
    }
    return coefficients;
}

struct ResidualNorms {
    double absolute = 0.0;
    double rhs = 0.0;
};

std::vector<Complex> assembleRhs(const FEMAssembler::AffineSystem& affine,
                                 const Coefficients& coefficients) {
    std::vector<Complex> rhs(affine.K.size());
    for (std::size_t port = 0; port < affine.portCoupling.size(); ++port) {
        if (coefficients.excitation[port] == Complex{}) continue;
        for (const auto& [dof, weight] : affine.portCoupling[port]) {
            rhs.at(static_cast<std::size_t>(dof)) += coefficients.excitation[port] * weight;
        }
    }
    return rhs;
}

ResidualNorms residualNorms(const FEMAssembler::AffineSystem& affine,
                            const std::vector<Complex>& field,
                            const std::vector<Complex>& stiffness,
                            const std::vector<Complex>& mass,
                            const Coefficients& coefficients) {
    auto applied = stiffness;
    for (std::size_t i = 0; i < field.size(); ++i) applied[i] -= coefficients.mass * mass[i];
    for (int dof : affine.constrainedDofs) {
        const auto index = static_cast<std::size_t>(dof);
        applied.at(index) = field.at(index);
    }
    for (std::size_t port = 0; port < affine.portCoupling.size(); ++port) {
        Complex projection{};
        for (const auto& [dof, weight] : affine.portCoupling[port]) {
            projection += weight * field.at(static_cast<std::size_t>(dof));
        }
        const Complex scale = Complex(0.0, coefficients.admittance[port]) * projection;
        for (const auto& [dof, weight] : affine.portCoupling[port]) {
            applied.at(static_cast<std::size_t>(dof)) += scale * weight;
        }
    }
    const auto rhs = assembleRhs(affine, coefficients);
    ResidualNorms norms;
    for (std::size_t i = 0; i < field.size(); ++i) {
        const double defect = std::abs(rhs[i] - applied[i]);
        const double amplitude = std::abs(rhs[i]);
        if (!std::isfinite(defect) || !std::isfinite(amplitude)) {
            return {std::numeric_limits<double>::infinity(), std::numeric_limits<double>::infinity()};
        }
        norms.absolute = std::max(norms.absolute, defect);
        norms.rhs = std::max(norms.rhs, amplitude);
    }
    return norms;
}

}  // namespace

bool nearPortCutoff(const FEMAssembler::AffineSystem& affine, double frequencyHz) {
    return std::any_of(affine.portCutoffSquared.begin(), affine.portCutoffSquared.end(),
        [frequencyHz](double cutoff) { return nearModeCutoff(frequencyHz, cutoff); });
}

bool hasLosslessExcitation(const ProjectDefinition& project, const PortModeSolver& modes,
                           const FEMAssembler::AffineSystem& affine, double frequencyHz,
                           std::optional<std::size_t> incidentPort) {
    const auto rhs = assembleRhs(affine, coefficientsAt(project, modes, affine, frequencyHz, nullptr, incidentPort));
    return std::any_of(rhs.begin(), rhs.end(), [](Complex value) { return value != Complex{}; });
}

SweepResidualSample losslessResiduals(
    const ProjectDefinition& project, const PortModeSolver& modes,
    const FEMAssembler::AffineSystem& affine, double frequencyHz,
    const std::vector<Complex>& field, const PortTaylorSeries* series,
    std::optional<std::size_t> incidentPort) {
    SweepResidualSample sample;
    sample.frequencyHz = frequencyHz;
    sample.nearCutoff = nearPortCutoff(affine, frequencyHz);
    const auto stiffness = affine.K.multiply(field);
    const auto mass = affine.M.multiply(field);
    const auto exact = coefficientsAt(project, modes, affine, frequencyHz, nullptr, incidentPort);
    const auto trueNorms = residualNorms(affine, field, stiffness, mass, exact);
    sample.zeroRhs = trueNorms.rhs == 0.0;
    if (std::isfinite(trueNorms.absolute)) {
        sample.trueAbsolute = trueNorms.absolute;
        if (!sample.zeroRhs) sample.trueRelative = trueNorms.absolute / trueNorms.rhs;
    }
    const bool sameBranch = series && std::all_of(affine.portCutoffSquared.begin(),
        affine.portCutoffSquared.end(), [&](double cutoff) {
            return (exact.mass > cutoff) == (series->lambda0 > cutoff);
        });
    if (sameBranch && !sample.nearCutoff) {
        const auto taylor = coefficientsAt(project, modes, affine, frequencyHz, series);
        const auto norms = residualNorms(affine, field, stiffness, mass, taylor);
        if (norms.rhs > 0.0 && std::isfinite(norms.absolute)) {
            sample.taylorRelative = norms.absolute / norms.rhs;
        }
    }
    return sample;
}

// 用给定正交基构造 Galerkin ROM：投影 K/M 矩阵并预投影端口向量。
void GalerkinReducedModel::build(
    const ProjectDefinition& project,
    const FEMAssembler::AffineSystem& affine,
    const PortModeSolver& portModeSolver,
    std::vector<std::vector<Complex>> basis,
    const std::vector<std::vector<Complex>>& portVectors,
    Projection projection, std::optional<std::size_t> incidentPort) {
    buildWithPorts(project, affine, portModeSolver, std::move(basis), portVectors, projection, incidentPort);
}

void GalerkinReducedModel::buildSparse(
    const ProjectDefinition& project,
    const FEMAssembler::AffineSystem& affine,
    const PortModeSolver& portModeSolver,
    std::vector<std::vector<Complex>> basis,
    const SparsePortVectors& portVectors,
    Projection projection, std::optional<std::size_t> incidentPort) {
    buildWithPorts(project, affine, portModeSolver, std::move(basis), portVectors, projection, incidentPort);
}

template<class Ports>
void GalerkinReducedModel::buildWithPorts(
    const ProjectDefinition& project,
    const FEMAssembler::AffineSystem& affine,
    const PortModeSolver& portModeSolver,
    std::vector<std::vector<Complex>> basis,
    const Ports& portVectors,
    Projection projection, std::optional<std::size_t> incidentPort) try {
    ready_ = false;
    if (basis.empty()) {
        throw std::runtime_error("GalerkinReducedModel: basis is empty");
    }
    const auto full = affine.K.size();
    const auto tooMany = static_cast<std::size_t>((std::numeric_limits<int>::max)());
    if (basis.size() > tooMany || full > tooMany || project.ports.size() > tooMany ||
        affine.portCoupling.size() > tooMany) {
        throw std::overflow_error("GalerkinReducedModel: dimension exceeds the index range");
    }
    if (full == 0 || full != affine.M.size() ||
        std::any_of(basis.begin(), basis.end(), [full](const auto& v) { return v.size() != full; })) {
        throw std::invalid_argument("GalerkinReducedModel: incompatible basis or matrix dimensions");
    }
    if (portVectors.size() != affine.portCoupling.size()) {
        throw std::runtime_error("GalerkinReducedModel: port vector count mismatch");
    }
    if constexpr (!std::is_same_v<Ports, SparsePortVectors>) {
        for (const auto& port : portVectors) {
            if (port.size() != full) throw std::invalid_argument("GalerkinReducedModel: port dimension mismatch");
        }
    }
    for (int dof : affine.constrainedDofs) {
        if (static_cast<std::size_t>(dof) >= full)
            throw std::out_of_range("GalerkinReducedModel: constrained DOF outside basis");
    }
    lastSolveSucceeded_ = true;
    projection_ = projection;
    incidentPort_ = incidentPort;
    const auto testProduct = projection == Projection::Hermitian ? vectors::hermitian : vectors::project;
    project_ = &project;
    affine_ = &affine;
    portModeSolver_ = &portModeSolver;
    basis_ = std::move(basis);

    romDim_ = static_cast<int>(basis_.size());
    fullDim_ = static_cast<int>(affine.K.size());
    numProjectPorts_ = static_cast<int>(project.ports.size());
    numVirtualPorts_ = static_cast<int>(affine.portCoupling.size());
    // Taylor-only models can project a supplied RHS without a physical port
    // map. Require the map only when extracting or driving matrix channels.
    dominantPorts_.clear();
    if (affine.portFaceIds.size() == portVectors.size() && affine.projectPortIndex.size() == portVectors.size()) {
        dominantPorts_ = dominantVirtualPortsByProject(portModeSolver, affine, numProjectPorts_);
    }

    Ktilde_.assign(static_cast<std::size_t>(romDim_) * static_cast<std::size_t>(romDim_),
                   Complex(0.0, 0.0));
    Mtilde_.assign(static_cast<std::size_t>(romDim_) * static_cast<std::size_t>(romDim_),
                   Complex(0.0, 0.0));

    // Project one matrix at a time. Only one full-size image survives
    // between columns, irrespective of dimension or port count.
    std::vector<Complex> image;
    auto projectColumn = [&](const SparseMatrix& matrix, std::vector<Complex>& reduced, int j,
                             bool imposeConstraints) {
        const auto& column = basis_[j];
        matrix.multiply(column, image);
        if (imposeConstraints) {
            for (int dof : affine.constrainedDofs) image[dof] = column[dof];
        }
        for (int i = 0; i < romDim_; ++i) {
            reduced[static_cast<std::size_t>(i) * romDim_ + j] = testProduct(basis_[i], image);
        }
    };
    for (int j = 0; j < romDim_; ++j) {
        projectColumn(affine.K, Ktilde_, j, true);
        projectColumn(affine.M, Mtilde_, j, false);
    }

    portModeReduced_.assign(static_cast<std::size_t>(numVirtualPorts_), {});
    for (int v = 0; v < numVirtualPorts_; ++v) {
        portModeReduced_[static_cast<std::size_t>(v)].assign(static_cast<std::size_t>(romDim_),
                                                              Complex(0.0, 0.0));
        for (int i = 0; i < romDim_; ++i) {
            if constexpr (std::is_same_v<Ports, SparsePortVectors>) {
                portModeReduced_[v][i] = portVectors.project(v, basis_[i]);
            } else {
                portModeReduced_[v][i] = bilinear(basis_[i], portVectors[v]);
            }
        }
    }

    ready_ = true;
} catch (...) {
    // A failed rebuild can otherwise expose the old reduced operators with
    // the new basis size. Discard partial state without copying a full basis.
    *this = GalerkinReducedModel{};
    lastSolveSucceeded_ = false;
    throw;
}

std::vector<GalerkinReducedModel::Complex>
GalerkinReducedModel::reducedMatrix(double mass, const std::vector<double>& admittance) const {
    const int q = romDim_;
    std::vector<Complex> Atilde(static_cast<std::size_t>(q) * static_cast<std::size_t>(q),
                                Complex(0.0, 0.0));
    for (std::size_t k = 0; k < Atilde.size(); ++k) {
        Atilde[k] = Ktilde_[k] - mass * Mtilde_[k];
    }
    for (int v = 0; v < numVirtualPorts_; ++v) {
        const Complex jbeta(0.0, admittance[static_cast<std::size_t>(v)]);
        const auto& vp = portModeReduced_[static_cast<std::size_t>(v)];
        for (int i = 0; i < q; ++i) {
            const Complex right = vp[static_cast<std::size_t>(i)];
            // The coupling vectors are real, so V^H p = conj(p^T V).
            const Complex left = projection_ == Projection::Hermitian ? std::conj(right) : right;
            const Complex jbVi = jbeta * left;
            for (int j = 0; j < q; ++j) {
                Atilde[static_cast<std::size_t>(i) * static_cast<std::size_t>(q)
                       + static_cast<std::size_t>(j)] +=
                    jbVi * vp[static_cast<std::size_t>(j)];
            }
        }
    }

    return Atilde;
}

std::vector<GalerkinReducedModel::Complex>
GalerkinReducedModel::solveReduced(double frequencyHz, const PortTaylorSeries* series) const {
    lastSolveSucceeded_ = false;
    if (!ready() || project_ == nullptr || affine_ == nullptr || portModeSolver_ == nullptr) {
        throw std::runtime_error("GalerkinReducedModel::solveReduced called before build");
    }
    const auto coefficients = coefficientsAt(*project_, *portModeSolver_, *affine_, frequencyHz, series, incidentPort_);
    auto Atilde = reducedMatrix(coefficients.mass, coefficients.admittance);
    const int q = romDim_;
    std::vector<Complex> rhs(static_cast<std::size_t>(q), Complex(0.0, 0.0));
    for (int v = 0; v < numVirtualPorts_; ++v) {
        const Complex factor = coefficients.excitation[static_cast<std::size_t>(v)];
        const auto& vp = portModeReduced_[static_cast<std::size_t>(v)];
        for (int i = 0; i < q; ++i) {
            const Complex right = vp[static_cast<std::size_t>(i)];
            const Complex left = projection_ == Projection::Hermitian ? std::conj(right) : right;
            rhs[static_cast<std::size_t>(i)] += factor * left;
        }
    }

    if (!denseSolve(Atilde, rhs, q)) {
        throw std::runtime_error("GalerkinReducedModel::solveReduced: reduced system singular at "
                                 + std::to_string(frequencyHz) + " Hz");
    }
    lastSolveSucceeded_ = true;
    return rhs;
}

std::vector<std::vector<GalerkinReducedModel::Complex>>
GalerkinReducedModel::solveReducedBatch(double frequencyHz) const {
    lastSolveSucceeded_ = false;
    if (!ready() || dominantPorts_.empty() || affine_->portCutoffSquared.size() != portModeReduced_.size()) {
        throw std::logic_error("Galerkin batch solve requires a model with ports");
    }
    const double k = 2. * pi * frequencyHz / c0;
    std::vector<double> admittance(numVirtualPorts_);
    for (int v = 0; v < numVirtualPorts_; ++v) {
        const auto& mode = virtualPortMode(*portModeSolver_, *affine_, v);
        admittance[v] = bc::wavePortAdmittance(k * k, affine_->portCutoffSquared[v], mode);
    }
    auto matrix = reducedMatrix(k * k, admittance);
    std::vector<std::vector<Complex>> columns;
    columns.reserve(dominantPorts_.size());
    for (const int v : dominantPorts_) {
        if (v < 0 || !(k * k > affine_->portCutoffSquared[v])) {
            throw std::runtime_error("Galerkin batch solve requires a propagating mode on every port");
        }
        const auto& mode = virtualPortMode(*portModeSolver_, *affine_, v);
        const auto drive = bc::unitPowerWavePortCoefficient(mode, frequencyHz);
        auto& column = columns.emplace_back(portModeReduced_[v]);
        for (auto& value : column) {
            value = drive * (projection_ == Projection::Hermitian ? std::conj(value) : value);
        }
    }
    if (!denseSolveBatch(matrix, columns, romDim_)) {
        throw std::runtime_error("Galerkin batch solve failed at " + std::to_string(frequencyHz) + " Hz");
    }
    lastSolveSucceeded_ = true;
    return columns;
}

std::vector<GalerkinReducedModel::Complex> GalerkinReducedModel::matrixColumn(
    double frequencyHz, std::size_t incident, const std::vector<Complex>& reduced) const {
    if (!ready() || dominantPorts_.empty() || reduced.size() != static_cast<std::size_t>(romDim_)) {
        throw std::invalid_argument("Invalid Galerkin matrix column coordinates");
    }
    std::vector<Complex> projections;
    projections.reserve(dominantPorts_.size());
    for (int virtualPort : dominantPorts_) {
        if (virtualPort < 0) {
            throw std::runtime_error("Galerkin matrix evaluation is missing a receive port mode");
        }
        projections.push_back(bilinear(portModeReduced_.at(static_cast<std::size_t>(virtualPort)), reduced));
    }
    return ResultExtractor(*project_, *portModeSolver_).extractMatrixColumnFromProjections(
        frequencyHz, incident, projections);
}

std::vector<GalerkinReducedModel::Complex> GalerkinReducedModel::evaluateMatrixColumn(
    double frequencyHz, const PortTaylorSeries* series, std::vector<Complex>* field, double* liftSeconds) const {
    if (!incidentPort_) {
        throw std::logic_error("Galerkin matrix evaluation requires a unit incident port");
    }
    const auto reduced = solveReduced(frequencyHz, series);
    auto column = matrixColumn(frequencyHz, *incidentPort_, reduced);
    if (field) {
        using Clock = std::chrono::steady_clock;
        const auto start = liftSeconds ? Clock::now() : Clock::time_point{};
        *field = liftField(reduced);
        if (liftSeconds) *liftSeconds += std::chrono::duration<double>(Clock::now() - start).count();
    }
    return column;
}

// 在指定频率求解 ROM 后，从主导输入/输出端口投影中提取 S11 和 S21。
SParameterPoint GalerkinReducedModel::evaluate(double frequencyHz, const PortTaylorSeries* series) const {
    SParameterPoint sp;
    sp.frequencyHz = frequencyHz;
    if (!ready() || dominantPorts_.size() < 2 || affine_ == nullptr || project_ == nullptr
        || portModeSolver_ == nullptr) {
        return sp;
    }

    const auto xTilde = solveReduced(frequencyHz, series);
    auto portProjection = [&](int virtualIdx) {
        if (virtualIdx < 0) return Complex{};
        const auto& vp = portModeReduced_[static_cast<std::size_t>(virtualIdx)];
        return bilinear(vp, xTilde);
    };

    const int vIn = dominantPorts_[0];
    const int vOut = dominantPorts_[1];
    if (vIn < 0) {
        return sp;
    }
    return ResultExtractor(*project_, *portModeSolver_).extractFromPortProjections(
        frequencyHz, portProjection(vIn), portProjection(vOut));
}

// 将 reduced 坐标按基向量线性组合回全阶场，用于 VTU 场文件输出。
std::vector<GalerkinReducedModel::Complex>
GalerkinReducedModel::reconstructField(double frequencyHz, const PortTaylorSeries* series) const {
    requireBasis();
    return liftField(solveReduced(frequencyHz, series));
}

void GalerkinReducedModel::releaseFullOrderStorage() {
    std::vector<std::vector<Complex>>().swap(basis_);
}

void GalerkinReducedModel::requireBasis() const {
    if (ready() && basis_.empty()) {
        throw std::logic_error("Galerkin model released its full-order basis");
    }
}

std::vector<GalerkinReducedModel::Complex>
GalerkinReducedModel::liftField(const std::vector<Complex>& coordinates) const {
    requireBasis();
    if (!ready() || coordinates.size() != basis_.size()) {
        throw std::invalid_argument("Invalid Galerkin field coordinates");
    }
    std::vector<Complex> field(static_cast<std::size_t>(fullDim_), Complex(0.0, 0.0));
    for (int j = 0; j < romDim_; ++j) {
        const auto& v = basis_[static_cast<std::size_t>(j)];
        const Complex coeff = coordinates[static_cast<std::size_t>(j)];
        vectors::accumulate<false>(field, coeff, v);
    }
    return field;
}

double GalerkinReducedModel::relativeResidual(double frequencyHz, const PortTaylorSeries* series) const {
    const auto x = reconstructField(frequencyHz, series);
    const auto coefficients = coefficientsAt(*project_, *portModeSolver_, *affine_, frequencyHz, series, incidentPort_);
    const auto norms = residualNorms(*affine_, x, affine_->K.multiply(x),
                                     affine_->M.multiply(x), coefficients);
    return norms.absolute / std::max(norms.rhs, 1.0e-300);
}

// Return the same storage to the next adaptive expansion and invalidate this projection.
std::vector<std::vector<GalerkinReducedModel::Complex>> GalerkinReducedModel::releaseBasis() && {
    requireBasis();
    auto basis = std::move(basis_);
    *this = GalerkinReducedModel{};
    return basis;
}

// 返回当前 ROM 基的最大正交性误差。
double GalerkinReducedModel::basisOrthogonalityError() const {
    requireBasis();
    return orthogonalityError(basis_);
}

}  // namespace fem::fastsweep
