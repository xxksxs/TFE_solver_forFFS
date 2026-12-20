#include "bpfem/tfe/ModalSystem.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "bpfem/core/Constants.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <unordered_set>
#include <utility>

namespace fem::tfe {

namespace {

using Complex = std::complex<double>;

void check(bool ok, const char* message) {
    if (!ok) throw std::invalid_argument(message);
}

// Numerical transverse E shapes have unit L2 norm. Check the physical
// normalization at k0^2=2*cutoff where each individual mode propagates.
void checkPower(const PortMode& mode, double cutoff, double scale) {
    const double omega = c0 * std::sqrt(2. * cutoff);
    const double expected = .5 * scale * std::sqrt(cutoff) / (omega * mu0);
    const double measured = poyntingPowerIntegral(mode, omega / (2. * pi));
    check(std::abs(measured / expected - 1.) < 1.e-9,
          "Modal TFE trace and power normalization disagree");
}

}  // namespace

ModalSystem::ModalSystem(const FEMAssembler& assembler, const ProjectDefinition& project,
                         const PortModeSolver& modes) {
    const auto view = assembler.takeModalElements();
    prepareTrace(view.topology.edgeCount(), view.constrainedDofs, project, modes);
    assembleElements(view);
}

ModalSystem::ElectricTrace ModalSystem::assembleElectricTrace(
    const FEMAssembler& assembler, const ProjectDefinition& project,
    const PortModeSolver& modes, bool retainLift) {
    ModalSystem system(assembler, project, modes);
    check(system.modeCount() == system.portCount(),
          "Electric trace requires exactly one propagating TE mode per port");
    ElectricTrace trace;
    auto& affine = trace.affine;
    affine.K = std::move(system.stiffness_);
    affine.M = std::move(system.mass_);
    for (std::size_t p = 0; p < system.portCount(); ++p) {
        const auto& port = project.ports[p];
        // U^T M_gamma U = I was checked during trace preparation.
        affine.portCoupling.push_back({{static_cast<int>(system.interior_ + p), 1.}});
        affine.portCutoffSquared.push_back(system.scaling_.ports_[p].cutoffSquared);
        affine.portFaceIds.push_back(port.faceId);
        affine.projectPortIndex.push_back(static_cast<int>(p));
        affine.isExcitationMode.push_back(port.excited);
    }
    trace.scaling = std::move(system.scaling_);
    if (retainLift) {
        trace.compactIndex = std::move(system.compactIndex_);
        trace.weight = std::move(system.weight_);
    }
    return trace;
}

ModalSystem::Vector ModalSystem::ElectricTrace::lift(const Vector& electric) const {
    if (compactIndex.empty()) throw std::logic_error("Electric trace field map was not retained");
    check(electric.size() == affine.M.size(), "Wrong compact electric trace coordinate count");
    Vector field(compactIndex.size());
    for (std::size_t i = 0; i < field.size(); ++i) {
        const int j = compactIndex[i];
        if (j >= 0) field[i] = weight[i] * electric[j];
    }
    return field;
}

void ModalSystem::prepareTrace(std::size_t n, const std::unordered_set<int>& constrained,
                               const ProjectDefinition& project, const PortModeSolver& modes) {
    check(n && n <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
          "Invalid modal TFE volume dimensions");
    scaling_.physicalPorts_ = project.ports.size();
    check(portCount() > 0 && portCount() <= n, "Modal TFE requires wave ports");
    auto& ports = scaling_.ports_;
    ports.resize(portCount());
    // Negative tags mark unassigned interior (-1) and PEC (-2). Until
    // compaction every free trace DOF is tagged by its owning physical port.
    compactIndex_.assign(n, -1);
    weight_.assign(n, 0.);
    const auto valid = [n](int dof) { return dof >= 0 && static_cast<std::size_t>(dof) < n; };
    for (int dof : constrained) {
        check(valid(dof), "Out-of-range modal TFE PEC index");
        compactIndex_[dof] = -2;
    }
    std::unordered_set<int> faces;
    for (int id = 0; id < static_cast<int>(portCount()); ++id) {
        const auto& port = project.ports[id];
        check(port.modes == 1 && !port.parameters.lumpedResistanceOhm && port.faceId >= 0 &&
              faces.insert(port.faceId).second, "Modal TFE requires distinct single-signal wave ports");
        const auto* multi = modes.multiMode(port.faceId);
        check(multi && multi->faceId == port.faceId && !multi->modes.empty() &&
              multi->excitationModeIndex == 0, "Modal TFE requires numerical modes with a primary TE mode");
        const auto& primary = multi->modes.front();
        check(multi->modes.size() <= primary.traceDofs.size(), "Too many modes for this numerical trace");
        for (int dof : primary.traceDofs) {
            check(valid(dof) && compactIndex_[dof] == -1,
                  "Invalid, repeated, shared or PEC-constrained modal TFE trace DOF");
            compactIndex_[dof] = id;
        }
        std::unordered_set<int> seen;
        for (std::size_t i = 0; i < multi->modes.size(); ++i) {
            const auto& mode = multi->modes[i];
            check(mode.faceId == port.faceId && !mode.lumpedResistanceOhm &&
                  mode.traceDofs == primary.traceDofs && mode.relativePermittivity > 0. &&
                  mode.relativePermeability > 0. && mode.relativePermittivity == primary.relativePermittivity &&
                  mode.relativePermeability == primary.relativePermeability,
                  "Inconsistent numerical TE traces or materials");
            const double cutoff = mode.effectiveCutoffWavenumberSquared();
            const double scale = mode.boundaryAdmittanceScale();
            check(std::isfinite(cutoff) && cutoff > 0. && std::isfinite(scale) && scale > 0.,
                  "Invalid numerical TE cutoff or port material");
            checkPower(mode, cutoff, scale);
            const auto index = i == 0 ? id : static_cast<int>(ports.size());
            if (i == 0) ports[index] = {cutoff, scale};
            else ports.push_back({cutoff, scale});
            seen.clear();
            for (const auto& [dof, u] : mode.edgeDofs) {
                check(valid(dof) && compactIndex_[dof] == id && seen.insert(dof).second && std::isfinite(u),
                      "Invalid modal TFE trace coefficient");
                if (i == 0) weight_[dof] = u;
                else if (u != 0.) extra_[dof].emplace_back(index, u);
            }
        }
        // Check every entry of U^T M_gamma U, including off-diagonal overlaps.
        const auto count = multi->modes.size();
        const auto firstExtra = ports.size() - (count - 1);
        std::vector<double> overlap(count);
        for (std::size_t i = 0; i < count; ++i) {
            std::fill(overlap.begin(), overlap.end(), 0.);
            seen.clear();
            for (const auto& [dof, p] : multi->modes[i].couplingWeights) {
                check(valid(dof) && compactIndex_[dof] == id && seen.insert(dof).second && std::isfinite(p),
                      "Invalid modal TFE coupling coefficient");
                visitRow(dof, [&](int j, double u) {
                    const auto local = j == id ? 0 : static_cast<std::size_t>(j) - firstExtra + 1;
                    overlap[local] += u * p;
                });
            }
            for (std::size_t j = 0; j < count; ++j) {
                check(std::abs(overlap[j] - (i == j ? 1. : 0.)) < 1.e-9,
                      "Modal TFE traces are not mass orthonormal");
            }
        }
    }
    interior_ = static_cast<std::size_t>(std::count(compactIndex_.begin(), compactIndex_.end(), -1));
    int next = 0;
    for (std::size_t i = 0; i < n; ++i) {
        auto& index = compactIndex_[i];
        if (index == -1) {
            index = next++;
            weight_[i] = 1.;
        } else if (index >= 0) {
            index += static_cast<int>(interior_);
        }
    }
    for (auto& entry : extra_) {
        for (auto& term : entry.second) term.first += static_cast<int>(interior_);
    }
    // Scaling is monotone in k^2 relative to each cutoff. Endpoints certify
    // the propagating/evanescent classification over the declared interval.
    if (project.sweep.startHz > 0.) (void)scales(project.sweep.startHz);
    if (project.sweep.endHz > 0.) (void)scales(project.sweep.endHz);
}

ModalSystem::ModalSystem(FEMAssembler::AffineSystem affine, const ProjectDefinition& project,
                         const PortModeSolver& modes) {
    check(affine.K.size() == affine.M.size(), "Invalid modal TFE volume dimensions");
    check(affine.lossless, "Modal TFE requires lossless materials");
    prepareTrace(affine.K.size(), affine.constrainedDofs, project, modes);
    // Independent CSR reference. For a full-space off diagonal, include both
    // symmetric source entries, retaining only the compact upper triangle.
    auto visitMapped = [&](const SparseMatrix& matrix, auto&& visit) {
        const auto& offsets = matrix.rowOffsets();
        const auto& columns = matrix.columnIndices();
        const auto& values = matrix.values();
        for (int r = 0; r < static_cast<int>(matrix.size()); ++r) {
            for (int k = offsets[r]; k < offsets[r + 1]; ++k) {
                const int c = columns[k];
                check(values[k].imag() == 0. && std::isfinite(values[k].real()),
                      "Modal TFE requires finite, real volume operators");
                visitRow(r, [&](int a, double u) {
                    visitRow(c, [&](int b, double v) {
                        const double value = u * v * values[k].real();
                        if (a <= b) visit(a, b, value);
                        if (r != c && b <= a) visit(b, a, value);
                    });
                });
            }
        }
    };
    const auto size = interior_ + modeCount();
    std::vector<std::vector<int>> columns(size);
    auto collect = [&](int r, int c, double) { columns[r].push_back(c); };
    visitMapped(affine.K, collect);
    if (affine.K.rowOffsets() != affine.M.rowOffsets() ||
        affine.K.columnIndices() != affine.M.columnIndices()) {
        visitMapped(affine.M, collect);
    }
    std::vector<std::size_t> offsets(size + 1);
    for (std::size_t r = 0; r < size; ++r) {
        auto& row = columns[r];
        row.push_back(static_cast<int>(r));
        std::sort(row.begin(), row.end());
        row.erase(std::unique(row.begin(), row.end()), row.end());
        offsets[r + 1] = offsets[r] + row.size();
    }
    check(offsets.back() <= static_cast<std::size_t>(std::numeric_limits<int>::max()),
          "Modal TFE sparsity exceeds 32-bit indexing");
    // Pack real coefficients, then release the original volume pattern
    // before allocating the compact CSR pattern.
    std::vector<std::array<double, 2>> packed(offsets.back());
    auto transform = [&](SparseMatrix& source, int part) {
        visitMapped(source, [&](int r, int c, double value) {
            const auto& row = columns[r];
            const auto pos = std::lower_bound(row.begin(), row.end(), c) - row.begin();
            packed[offsets[r] + pos][part] += value;
        });
        source = SparseMatrix{};
    };
    transform(affine.K, 0);
    transform(affine.M, 1);
    pattern_ = SparseMatrix::createPattern(size, columns);
    std::vector<std::vector<int>>().swap(columns);
    stiffness_ = SparseMatrix(pattern_);
    mass_ = SparseMatrix(pattern_);
    for (std::size_t k = 0; k < packed.size(); ++k) {
        stiffness_.addAt(k, packed[k][0]);
        mass_.addAt(k, packed[k][1]);
    }
}

bool ModalSystem::nearCutoff(double frequencyHz) const {
    return std::any_of(scaling_.ports_.begin(), scaling_.ports_.end(),
        [frequencyHz](const auto& port) { return nearModeCutoff(frequencyHz, port.cutoffSquared); });
}

std::vector<double> ModalSystem::PortScaling::scales(double frequencyHz) const {
    const double omega = 2. * pi * frequencyHz;
    const double k = omega / c0;
    const double k2 = k * k;
    check(omega > 0. && std::isfinite(k2), "Invalid modal TFE frequency");
    std::vector<double> result;
    result.reserve(modeCount());
    for (const auto& port : ports_) {
        const double beta2 = k2 - port.cutoffSquared;
        const double margin = 8. * std::numeric_limits<double>::epsilon() * k2;
        if (result.size() < portCount()) {
            check(beta2 > margin, "Modal TFE requires each primary TE mode above cutoff");
        } else {
            check(beta2 < -margin, "Modal TFE requires every additional TE mode below cutoff");
        }
        const double y = port.admittanceScale * std::sqrt(std::abs(beta2));
        const double scale = std::sqrt(omega * mu0 / y);
        check(scale > 0. && std::isfinite(scale), "Invalid modal TFE power scale");
        result.push_back(scale);
    }
    return result;
}

template<class F>
void ModalSystem::visitMatrixEntries(double frequencyHz, const std::vector<double>& factors, F&& visit) const {
    const auto factor = [&](std::size_t i) { return i < interior_ ? 1. : factors[i - interior_]; };
    const double omega = 2. * pi * frequencyHz;
    const double k = omega / c0;
    const auto& stiffness = stiffness_.values();
    const auto& mass = mass_.values();
    for (int r = 0; r < static_cast<int>(pattern_->n); ++r) {
        const double left = factor(r);
        for (int t = pattern_->rowOffsets[r]; t < pattern_->rowOffsets[r + 1]; ++t) {
            const int c = pattern_->columnIndices[t];
            Complex value = (stiffness[t] - k * k * mass[t]) * (left * factor(c));
            if (r == c && static_cast<std::size_t>(r) >= interior_) {
                const bool signal = static_cast<std::size_t>(r) < interior_ + portCount();
                value += signal ? Complex(0., omega * mu0) : Complex(omega * mu0, 0.);
            }
            visit(t, r, c, value);
        }
    }
}

SparseMatrix ModalSystem::matrix(double frequencyHz) const {
    const StageTimer timer(&RunProfile::modalMatrix);
    const auto factors = scales(frequencyHz);
    SparseMatrix a(pattern_);
    visitMatrixEntries(frequencyHz, factors, [&](int t, int, int, Complex value) {
        a.addAt(t, value);
    });
    return a;
}

void ModalSystem::apply(double frequencyHz, const Vector& x, Vector& out) const {
    check(x.size() == pattern_->n, "Wrong compact modal TFE coordinate count");
    const auto factors = scales(frequencyHz);
    Vector temporary;
    auto& y = &x == &out ? temporary : out;
    y.assign(pattern_->n, {});
    visitMatrixEntries(frequencyHz, factors, [&](int, int r, int c, Complex value) {
        y[r] += value * x[c];
        if (c != r) y[c] += value * x[r];
    });
    if (&x == &out) out.swap(temporary);
}

ModalSystem::Vector ModalSystem::rhs(double frequencyHz, std::size_t incident, Complex amplitude) const {
    Vector b;
    rhs(frequencyHz, incident, amplitude, b);
    return b;
}

void ModalSystem::rhs(double frequencyHz, std::size_t incident, Complex amplitude, Vector& out) const {
    check(incident < portCount() && std::isfinite(amplitude.real()) && std::isfinite(amplitude.imag()),
          "Invalid modal TFE excitation");
    (void)scales(frequencyHz);
    out.assign(pattern_->n, {});
    out[interior_ + incident] = Complex(0., 4. * pi * frequencyHz * mu0) * amplitude;
}

ModalSystem::Vector ModalSystem::lift(double frequencyHz, const Vector& solution) const {
    check(solution.size() == pattern_->n, "Wrong compact modal TFE coordinate count");
    const auto factors = scales(frequencyHz);
    Vector field(compactIndex_.size());
    for (std::size_t i = 0; i < field.size(); ++i) {
        visitRow(static_cast<int>(i), [&](int col, double u) {
            const auto j = static_cast<std::size_t>(col);
            const double scale = j < interior_ ? 1. : factors[j - interior_];
            field[i] += std::sqrt(2.) * u * scale * solution[j];
        });
    }
    return field;
}

}  // namespace fem::tfe
