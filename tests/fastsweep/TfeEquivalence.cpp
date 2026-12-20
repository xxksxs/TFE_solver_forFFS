#include "WaveguideFixture.hpp"
#include "ReferenceTetrahedron.hpp"

#include "bpfem/bc/WavePortBC.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/GalerkinReducedModel.hpp"
#include "bpfem/post/ResultExtractor.hpp"
#include "bpfem/tfe/TransfiniteElementBuilder.hpp"
#include "bpfem/tfe/ModalSystem.hpp"

#include <algorithm>
#include <iostream>
#include <memory>
#include <string>

namespace fastsweep_tests {
namespace {

using Vector = std::vector<Complex>;
using Basis = std::vector<Vector>;
using Model = fem::fastsweep::GalerkinReducedModel;
using fem::fastsweep::bilinear;
using fem::fastsweep::denseSolve;
using fem::fastsweep::liftRealSparseVector;

template<class F>
void expectModalRejection(F&& action, const char* description) {
    try {
        action();
    } catch (const std::invalid_argument&) {
        return;
    }
    throw std::runtime_error(description);
}

void checkModalAction(const fem::tfe::ModalSystem& system, double frequency) {
    const auto matrix = system.matrix(frequency);
    Vector x(matrix.size());
    for (std::size_t i = 0; i < x.size(); ++i) x[i] = Complex(0.25 + i, 0.5 - 0.125 * i);
    const auto expected = matrix.multiply(x);
    Vector out(x.size() + 1, Complex(7., -4.));
    system.apply(frequency, x, out);
    require(out == expected, "Modal action differs from explicit symmetric CSR multiplication");
    system.apply(frequency, x, x);
    require(x == expected, "In-place modal action overwrote its input prematurely");
    expectModalRejection([&] { system.apply(frequency, {}, out); },
                         "Modal action accepted the wrong number of coordinates");
}

// Solve the augmented trace equation with both overlap variables retained.
// Returning them before elimination checks excitation and amplitude readout.
Vector auxiliary(const fem::SparseMatrix& volume, const Basis& basis, const Basis& p,
                 const Vector& y, const Vector& scale, Model::Projection projection) {
    const auto product = projection == Model::Projection::Transpose ? bilinear : fem::fastsweep::hdot;
    const auto q = basis.size();
    const auto n = q + p.size();
    Vector a(n * n), rhs(n);
    for (std::size_t col = 0; col < q; ++col) {
        const auto g = volume.multiply(basis[col]);
        for (std::size_t row = 0; row < q; ++row) {
            a[row * n + col] = product(basis[row], g);
        }
        for (std::size_t m = 0; m < p.size(); ++m) {
            a[col * n + q + m] = product(basis[col], p[m]) * y[m] * scale[m];
            a[(q + m) * n + col] = bilinear(p[m], basis[col]);
        }
        rhs[col] = 2. * a[col * n + q];
    }
    for (std::size_t m = 0; m < p.size(); ++m) a[(q + m) * n + q + m] = -scale[m];
    require(denseSolve(a, rhs, static_cast<int>(n)), "Singular trace auxiliary system");
    return rhs;
}

// v11 (2-30): replace all free port traces by the retained columns of B.
// The last two trial functions use unit paired E/H normalization, giving
// +j omega mu0 I and a unit incident modal wave at port one.
Vector restrictedModes(const fem::SparseMatrix& volume, const Basis& lift, double frequency) {
    const auto n = lift.size();
    Vector a(n * n), rhs(n);
    for (std::size_t col = 0; col < n; ++col) {
        const auto g = volume.multiply(lift[col]);
        for (std::size_t row = 0; row < n; ++row) a[row * n + col] = bilinear(lift[row], g);
    }
    const Complex iwmu(0., 2. * fem::pi * frequency * fem::mu0);
    for (std::size_t i = n - 2; i < n; ++i) a[i * n + i] += iwmu;
    rhs[n - 2] = 2. * iwmu;
    require(denseSolve(a, rhs, static_cast<int>(n)), "Singular v11 trace replacement system");
    return rhs;
}

// A trace restriction to retained modes is stronger than a rank-one load.
// The unretained trace component couples through the interior unknown.
void checkTraceRestriction() {
    const Complex j(0.0, 1.0);
    std::vector<Complex> loaded{4., 1., 1.,
                                1., 2. + j, 0.,
                                1., 0., 3.};
    std::vector<Complex> restricted{4., 1., 1., 2. + j};
    std::vector<Complex> rhs{0., 2. * j, 0.};
    std::vector<Complex> reducedRhs{0., 2. * j};
    require(fem::fastsweep::denseSolve(loaded, rhs, 3), "Trace test full solve");
    require(fem::fastsweep::denseSolve(restricted, reducedRhs, 2), "Trace test modal solve");
    require(std::abs(rhs[2]) > 1.e-3 && std::abs(rhs[1] - reducedRhs[1]) > 1.e-3,
            "Trace restriction witness must change the retained modal amplitude");
}

// Repeated tetrahedra exercise integration alone, not a physical mesh solve.
// Run with OMP_NUM_THREADS=1 and 4 to cover scalar and partitioned execution.
void checkIntegrationBlocks() {
    auto mesh = makeWavePortTestMesh();
    const auto cell = mesh.tetrahedra.front();
    mesh.tetrahedra.resize(8193, cell);
    mesh.bodies[2] = {2, "lossy"};
    mesh.tetrahedra.back().bodyId = 2;
    fem::ProjectDefinition project;
    project.materials["lossy"] = {"lossy", 2., 1., 0.01};
    const fem::EdgeTopology topology(mesh);
    const fem::ElementData data(mesh, project, topology);
    require(!data.lossless() && data[data.size() - 1].material.conductivity == 0.01,
            "Integration lost the last material on an uneven partition");
    const auto first = data[0];
    for (std::size_t i = 1; i < data.size(); ++i) {
        const auto current = data[i];
        require(std::equal(first.curlCurlGeo, first.curlCurlGeo + 21, current.curlCurlGeo) &&
                std::equal(first.massGeo, first.massGeo + 21, current.massGeo),
                "Integration changed a geometry entry or skipped a cell");
    }
    mesh.tetrahedra[1] = {2, 1, {-1, 2, 3, 4}};
    mesh.tetrahedra.back() = {8193, 1, {-1, 2, 3, 4}};
    try {
        const fem::ElementData invalid(mesh, project, topology);
    } catch (const std::runtime_error& error) {
        require(std::string(error.what()).find("tetrahedron 2 ") != std::string::npos,
                "Parallel integration must report the first bad tetrahedron in mesh order");
        return;
    }
    throw std::runtime_error("Integration accepted an invalid cell");
}

void checkHighOrderTrace(const fem::Mesh& mesh, const fem::ProjectDefinition& project) {
    const fem::EdgeTopology topology(mesh, 1);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {1});
    for (const auto& port : project.ports) {
        modes.setMultiMode(port.faceId, builder.build(port.faceId));
        // Three free edges with two DOFs and four triangles with two face DOFs each.
        require(modes.solve(port.faceId).traceDofs.size() == 14, "Missing high-order trace DOFs");
    }
    const fem::FEMAssembler assembler(mesh, project, topology, modes);
    const auto affine = assembler.buildAffineSystem();
    const fem::tfe::ModalSystem compact(affine, project, modes);
    require(compact.interiorSize() + 28 + affine.constrainedDofs.size() == topology.edgeCount(),
            "Unreplaced high-order trace DOFs");
    const double f = 10.e9;
    const auto solution = DenseReferenceSolver{}.solve(compact.matrix(f), compact.rhs(f, 0), {}).field;
    const auto full = compact.lift(f, solution);
    const auto sp = fem::ResultExtractor(project, modes).extract(f, full);
    require(std::abs(sp.s11 + 1. - solution[compact.interiorSize()]) < 1.e-9 &&
            std::abs(sp.s21 - solution.back()) < 1.e-9, "High-order trace lift mismatch");
}

// Compare the element-level transformation against two independent references:
// the full volume CSR reduction and a dense congruence of the outgoing TE
// boundary operator. In particular, evanescent diagonals must be real positive.
void checkEvanescentTrace(const fem::Mesh& mesh, const fem::ProjectDefinition& project, int order) {
    const fem::EdgeTopology topology(mesh, order);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {2});
    double lower = 0., upper = 1.e20;
    for (const auto& port : project.ports) {
        auto two = builder.build(port.faceId);
        require(two.modes.size() == 2, "Expected two retained numerical TE modes");
        lower = std::max(lower, two.modes[0].cutoffFrequencyHz());
        upper = std::min(upper, two.modes[1].cutoffFrequencyHz());
        modes.setMultiMode(port.faceId, std::move(two));
    }
    require(lower < upper, "Need a single-propagating-mode frequency interval");
    const double f = (lower + upper) / 2.;
    fem::FEMAssembler loaded(mesh, project, topology, modes);
    loaded.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    // The registered outgoing BC deliberately has no higher-mode affine path.
    auto snapshot = loaded.elementData();
    require(snapshot == loaded.elementData() && snapshot->size() == mesh.tetrahedra.size(),
            "Ordinary assembly must reuse the integrated elements");
    const auto stride = order == 0 ? 21 : 210;
    const auto first = (*snapshot)[0];
    const auto second = (*snapshot)[1];
    require(first.curlCurlGeo + stride == second.curlCurlGeo &&
            first.massGeo + stride == second.massGeo,
            "Packed local matrices must have a contiguous stride");
    const double firstMass = first.massGeo[0];
    const std::weak_ptr<const fem::ElementData> lease = snapshot;
    const fem::tfe::ModalSystem element(loaded, project, modes);
    require(first.massGeo[0] == firstMass && firstMass > 0.,
            "Modal assembly invalidated another reader's element view");
    snapshot.reset();
    require(lease.expired(), "Modal assembly retained the integrated element cache");
    const fem::tfe::ModalSystem rebuilt(loaded, project, modes);
    require(rebuilt.stiffness().values() == element.stiffness().values() &&
            rebuilt.mass().values() == element.mass().values(),
            "Rebuilding released elements changed the compact matrices");
    const fem::FEMAssembler bare(mesh, project, topology, modes);
    const auto affine = bare.buildAffineSystem();
    const fem::tfe::ModalSystem reference(affine, project, modes);
    checkModalAction(element, f);
    checkModalAction(reference, (f + upper) / 2.);
    Vector buffer;
    expectModalRejection([&] { element.apply(upper, Vector(element.stiffness().size()), buffer); },
                         "Modal action accepted a retained mode at cutoff");
    const auto ni = element.interiorSize();
    require(element.portCount() == 2 && element.modeCount() == 4 &&
            ni == reference.interiorSize(), "Incorrect propagating/evanescent partition");
    expectModalRejection([&] { element.matrix(upper); }, "Accepted cutoff in evanescent block");
    expectModalRejection([&] { element.matrix(upper * 1.01); }, "Accepted second propagating mode");
    expectModalRejection([&] { element.rhs(f, 2); }, "Accepted evanescent incident channel");
    auto crossing = project;
    crossing.sweep.startHz = f;
    crossing.sweep.endHz = 1.01 * upper;
    expectModalRejection([&] { fem::tfe::ModalSystem invalid(affine, crossing, modes); },
                         "Accepted a second mode crossing cutoff inside the specified band");
    const auto scales = element.scales(f);
    const auto lhs = element.matrix(f);
    const auto drive = element.rhs(f, 0);
    const auto n = topology.edgeCount();
    Basis basis;
    auto trace = topology.edgesOnFace(10);
    trace.merge(topology.edgesOnFace(20));
    for (int i = 0; i < static_cast<int>(n); ++i) {
        if (affine.constrainedDofs.count(i) || trace.count(i)) continue;
        basis.emplace_back(n);
        basis.back()[i] = 1.;
    }
    require(basis.size() == ni && scales.size() == 4, "Evanescent lift dimensions");
    for (int m : {0, 1}) {
        for (const auto& port : project.ports) {
            const auto& mode = modes.multiMode(port.faceId)->modes[m];
            const double omega = 2. * fem::pi * f;
            const double y = std::sqrt(std::abs(std::pow(omega / fem::c0, 2) -
                                                 mode.cutoffWavenumberSquared));
            const double s = std::sqrt(omega * fem::mu0 / y);
            require(std::abs(scales[basis.size() - ni] - s) < 1.e-10, "Wrong evanescent trace scale");
            basis.push_back(liftRealSparseVector(mode.edgeDofs, n));
            for (auto& value : basis.back()) value *= s;
        }
    }
    Vector rhs;
    const auto full = loaded.assemble(f, rhs);
    require(lhs.size() == basis.size(), "Wrong augmented matrix size");
    for (std::size_t col = 0; col < basis.size(); ++col) {
        Vector unit(basis.size());
        unit[col] = 1.;
        const auto projected = full.multiply(basis[col]);
        const auto compact = lhs.multiply(unit);
        const auto k = element.stiffness().multiply(unit), m = element.mass().multiply(unit);
        const auto kr = reference.stiffness().multiply(unit), mr = reference.mass().multiply(unit);
        require(std::abs(drive[col] - bilinear(basis[col], rhs) / std::sqrt(2.)) < 1.e-8,
                "Evanescent drive mismatch");
        for (std::size_t row = 0; row < basis.size(); ++row) {
            require(std::abs(k[row] - kr[row]) < 1.e-9 * (1. + std::abs(kr[row])) &&
                    std::abs(m[row] - mr[row]) < 1.e-11 * (1. + std::abs(mr[row])),
                    "Element-level and global modal transforms disagree");
            require(std::abs(compact[row] - bilinear(basis[row], projected)) <
                    1.e-8 * (1. + std::abs(compact[row])), "Outgoing higher-mode projection mismatch");
        }
    }
    const auto x = DenseReferenceSolver{}.solve(lhs, drive, {}).field;
    const auto field = element.lift(f, x);
    for (std::size_t i = 0; i < n; ++i) {
        Complex expected{};
        for (std::size_t c = 0; c < x.size(); ++c) expected += basis[c][i] * x[c];
        require(std::abs(field[i] - std::sqrt(2.) * expected) < 1.e-9, "Evanescent field lift");
    }
    require(std::abs(std::norm(x[ni] - 1.) + std::norm(x[ni + 1]) - 1.) < 1.e-9,
            "Evanescent mode carried active power");
    auto duplicate = *modes.multiMode(10);
    duplicate.modes[1] = duplicate.modes[0];
    duplicate.modes[1].cutoffWavenumberSquared *= 4.;
    modes.setMultiMode(10, std::move(duplicate));
    expectModalRejection([&] { fem::tfe::ModalSystem invalid(loaded, project, modes); },
                         "Accepted dependent numerical port modes");
}

void checkModalPortMap() {
    // Different upper patterns, a zero shape coefficient, a PEC DOF and a
    // permuted three-port list. The trace at 1 is assigned even with u_1=0.
    fem::FEMAssembler::AffineSystem affine;
    affine.K = fem::SparseMatrix(6);
    affine.M = fem::SparseMatrix(6);
    affine.constrainedDofs.insert(3);
    affine.K.add(0, 1, 4.);
    affine.K.add(0, 4, 7.);
    affine.M.add(2, 5, 9.);
    fem::Mesh mesh;
    const fem::EdgeTopology topology(mesh);
    const fem::PortModeSolver modes(mesh, topology);
    fem::ProjectDefinition project;
    project.ports = {{3, 30, 1}, {1, 10, 1}, {2, 20, 1}};
    for (const auto& port : project.ports) {
        const int dof = port.id == 3 ? 5 : port.id == 1 ? 0 : 2;
        auto mode = makePortMode(port.faceId, dof);
        mode.edgeDofs = {{dof, 1.}};
        mode.cutoffWavenumberSquared = 1.e4;
        mode.traceDofs = {dof};
        if (port.id == 1) mode.traceDofs.push_back(1);
        modes.setMultiMode(port.faceId, {port.faceId, {mode}, 0});
    }
    modes.setUniformMaterial(30, 2.5, 1.);
    const fem::tfe::ModalSystem system(affine, project, modes);
    require(system.interiorSize() == 1 && system.portCount() == 3, "Three-port DOF partition");
    const auto kx = system.stiffness().multiply({1., 2., 3., 4.});
    const auto mx = system.mass().multiply({1., 2., 3., 4.});
    require(kx == Vector{21., 0., 7., 0.} && mx == Vector{0., 36., 0., 18.},
            "Compact upper pattern or port order mismatch");
    const auto full = system.lift(10.e9, {1., 2., 3., 4.});
    require(full[1] == Complex{} && full[3] == Complex{} &&
            std::abs(full[5] - 2. * fem::powerNormalizationFactor(modes.solve(30), 10.e9)) < 1.e-10,
            "Zero trace, PEC or dielectric scale mismatch");
    auto bad = *modes.multiMode(20);
    bad.modes.front().traceDofs.push_back(1);
    modes.setMultiMode(20, bad);
    expectModalRejection([&] { fem::tfe::ModalSystem invalid(affine, project, modes); },
                         "Modal substitution accepted overlapping trace spaces");
    bad.modes.front().traceDofs.pop_back();
    bad.modes.front().couplingWeights.front().second = 0.5;
    modes.setMultiMode(20, bad);
    expectModalRejection([&] { fem::tfe::ModalSystem invalid(affine, project, modes); },
                         "Modal substitution accepted non-normalized trace");
}

}  // namespace

void testTfeEquivalence() {
    checkReferenceTetrahedron();
    checkIntegrationBlocks();
    checkTraceRestriction();
    const auto mesh = makeTfeGuide();
    const fem::EdgeTopology topology(mesh, 0);
    const fem::PortModeSolver modes(mesh, topology);
    const fem::tfe::TransfiniteElementBuilder builder(mesh, topology, modes, {1});
    fem::ProjectDefinition project;
    project.ports = {{1, 10, 1, true, 1., 0.}, {2, 20, 1}};
    checkModalPortMap();
    checkHighOrderTrace(mesh, project);
    checkEvanescentTrace(mesh, project, 0);
    checkEvanescentTrace(mesh, project, 1);
    for (const auto& port : project.ports) modes.setMultiMode(port.faceId, builder.build(port.faceId));
    fem::FEMAssembler bare(mesh, project, topology, modes);
    fem::FEMAssembler loaded(mesh, project, topology, modes);
    loaded.setBoundaryConditions({std::make_shared<fem::bc::WavePortBC>()});
    const auto affine = loaded.buildAffineSystem();
    constexpr double frequency = 10.e9;
    Vector rhs, volumeRhs;
    const auto volume = bare.assemble(frequency, volumeRhs);
    require(fem::fastsweep::norm2(volumeRhs) == 0., "Unexpected bulk excitation");
    const auto matrix = loaded.assemble(frequency, rhs);
    const auto n = matrix.size();
    auto trace = topology.edgesOnFace(10);
    trace.merge(topology.edgesOnFace(20));
    Basis free, lift, p;
    for (std::size_t i = 0; i < n; ++i) {
        if (affine.constrainedDofs.count(static_cast<int>(i))) continue;
        free.emplace_back(n);
        free.back()[i] = 1.;
        if (!trace.count(static_cast<int>(i))) lift.push_back(free.back());
    }
    require(free.size() == lift.size() + 6, "Expected six free port traces");
    const auto interior = lift.size();
    Vector y, scale;
    for (const auto& port : project.ports) {
        const auto& mode = modes.solve(port.faceId);
        require(mode.cutoffFrequencyHz() < frequency, "Expected propagating port modes");
        const double k = 2. * fem::pi * frequency / fem::c0;
        y.emplace_back(0., std::sqrt(k * k - mode.cutoffWavenumberSquared));
        scale.emplace_back(fem::powerNormalizationFactor(mode, frequency));
        p.push_back(liftRealSparseVector(mode.couplingWeights, n));
        lift.push_back(liftRealSparseVector(mode.edgeDofs, n));
        require(std::abs(bilinear(p.back(), lift.back()) - 1.) < 1.e-11, "Port mass normalization");
        for (auto& u : lift.back()) u *= scale.back() / std::sqrt(2.);
    }
    constexpr double tol = 1.e-9;
    // Compare the whole constrained operator, not only its action on the
    // incident field. A single successful solve could hide an untested column.
    double matrixError = 0., rhsError = 0.;
    for (std::size_t col = 0; col < n; ++col) {
        Vector unit(n);
        unit[col] = 1.;
        const auto g = volume.multiply(unit);
        const auto a = matrix.multiply(unit);
        for (std::size_t row = 0; row < n; ++row) {
            Complex predicted = g[row];
            for (std::size_t m = 0; m < p.size(); ++m) predicted += p[m][row] * y[m] * p[m][col];
            const double error = std::abs(a[row] - predicted);
            require(error < tol, "Rank-one port matrix mismatch");
            matrixError = std::max(matrixError, error);
        }
        const double error = std::abs(rhs[col] - 2. * y[0] * scale[0] * p[0][col]);
        require(error < tol, "Rank-one excitation mismatch");
        rhsError = std::max(rhsError, error);
    }
    const auto direct = DenseReferenceSolver{}.solve(matrix, rhs, {}).field;
    const auto sp = fem::ResultExtractor(project, modes).extract(frequency, direct);
    const auto aux = auxiliary(volume, free, p, y, scale, Model::Projection::Transpose);
    for (std::size_t i = 0; i < free.size(); ++i) {
        require(std::abs(aux[i] - bilinear(free[i], direct)) < tol, "Augmented edge field mismatch");
    }
    require(std::abs(aux[free.size()] - 1. - sp.s11) < tol &&
            std::abs(aux[free.size() + 1] - sp.s21) < tol, "Augmented scattering readout mismatch");

    // The same elimination commutes with a complex edge projection when
    // the two auxiliary variables remain independent and unreduced.
    require(interior > 0, "Expected nonempty interior");
    Basis trial{p[0], lift.front()};
    for (std::size_t i = 0; i < n; ++i) trial[0][i] += Complex(0., 0.4) * p[1][i];
    const auto norm = fem::fastsweep::norm2(trial[0]);
    for (auto& u : trial[0]) u /= norm;
    for (const auto projection : {Model::Projection::Transpose, Model::Projection::Hermitian}) {
        Model model;
        model.build(project, affine, modes, trial, p, projection);
        const auto reduced = model.solveReduced(frequency);
        const auto projected = auxiliary(volume, trial, p, y, scale, projection);
        for (std::size_t i = 0; i < trial.size(); ++i) {
            require(std::abs(projected[i] - reduced[i]) < tol, "Projected Schur complement mismatch");
        }
    }

    const auto restricted = restrictedModes(volume, lift, frequency);
    const fem::tfe::ModalSystem system(affine, project, modes);
    const fem::tfe::ModalSystem fromElements(loaded, project, modes);
    checkModalAction(fromElements, frequency);
    require(system.interiorSize() == interior && system.portCount() == 2,
            "Modal system must replace every free port trace");
    const auto compact = system.matrix(frequency);
    const auto assembled = fromElements.matrix(frequency);
    require(fromElements.interiorSize() == interior && fromElements.modeCount() == 2,
            "Single-mode element transform partition");
    const auto drive = system.rhs(frequency, 0);
    const auto second = system.rhs(frequency, 1, Complex(0., 2.));
    Vector reusable = drive;
    system.rhs(frequency, 1, Complex(0., 2.), reusable);
    require(reusable == second, "Reused modal RHS retained a previous incident amplitude");
    const Complex iwmu(0., 2. * fem::pi * frequency * fem::mu0);
    const auto factors = system.scales(frequency);
    const auto& k = system.stiffness();
    const auto& m = system.mass();
    require(k.rowOffsets() == m.rowOffsets() && k.columnIndices() == m.columnIndices() &&
            k.rowOffsets() == compact.rowOffsets() && k.columnIndices() == compact.columnIndices(),
            "Modal K, M and matrix must share the compact pattern");
    for (std::size_t c = 0; c < lift.size(); ++c) {
        require(drive[c] == (c == interior ? 2. * iwmu : Complex{}) &&
                second[c] == (c == interior + 1 ? Complex(0., 4.) * iwmu : Complex{}),
                "Compact modal drive has wrong position, phase or amplitude");
        Vector unit(lift.size());
        unit[c] = 1.;
        const auto ac = compact.multiply(unit);
        const auto ae = assembled.multiply(unit);
        const auto kc = k.multiply(unit);
        const auto mc = m.multiply(unit);
        const auto g = volume.multiply(lift[c]);
        const auto ku = affine.K.multiply(lift[c]);
        const auto mu = affine.M.multiply(lift[c]);
        for (std::size_t r = 0; r < lift.size(); ++r) {
            const auto d = (c < interior ? 1. : factors[c - interior])
                         * (r < interior ? 1. : factors[r - interior]);
            const auto target = bilinear(lift[r], g) + (c == r && c >= interior ? iwmu : Complex{});
            require(std::abs(ae[r] - target) < tol * (1. + std::abs(target)) &&
                    std::abs(ac[r] - target) < tol * (1. + std::abs(target)) &&
                    std::abs(kc[r] - bilinear(lift[r], ku) / d) < tol &&
                    std::abs(mc[r] - bilinear(lift[r], mu) / d) < tol,
                    "Compact matrix does not match two-sided trace restriction");
        }
    }
    const auto solution = DenseReferenceSolver{}.solve(compact, drive, {}).field;
    require(solution.size() == restricted.size(), "Modal system dimension mismatch");
    for (std::size_t i = 0; i < solution.size(); ++i) {
        require(std::abs(solution[i] - restricted[i]) < tol, "Compact modal system disagrees with direct lift");
    }
    const auto full = system.lift(frequency, solution);
    for (std::size_t r = 0; r < n; ++r) {
        Complex predicted{};
        for (std::size_t c = 0; c < lift.size(); ++c) predicted += lift[c][r] * solution[c];
        require(std::abs(full[r] - std::sqrt(2.) * predicted) < tol, "Original edge-field lift mismatch");
    }
    expectModalRejection([&] { system.matrix(modes.solve(10).cutoffFrequencyHz()); },
                         "Modal system accepted cutoff");
    expectModalRejection([&] { system.rhs(frequency, 2); }, "Modal system accepted nonexistent drive");
    expectModalRejection([&] { system.lift(frequency, {}); }, "Modal system accepted wrong coordinate length");
    auto invalid = affine;
    invalid.lossless = false;
    expectModalRejection([&] { fem::tfe::ModalSystem bad(invalid, project, modes); },
                         "Modal substitution accepted lossy media");
    invalid = affine;
    invalid.constrainedDofs.insert(modes.solve(10).edgeDofs.front().first);
    expectModalRejection([&] { fem::tfe::ModalSystem bad(invalid, project, modes); },
                         "Modal substitution accepted a PEC-constrained trace DOF");
    auto repeated = project;
    repeated.ports[1].faceId = 10;
    expectModalRejection([&] { fem::tfe::ModalSystem bad(affine, repeated, modes); },
                         "Modal substitution accepted repeated port face");
    const auto lifted = fem::ResultExtractor(project, modes).extract(frequency, full);
    require(std::abs(lifted.s11 - (restricted[interior] - 1.)) < tol
            && std::abs(lifted.s21 - restricted[interior + 1]) < tol, "Power-wave normalization mismatch");
    Model restrictedModel;
    restrictedModel.build(project, affine, modes, lift, p);
    const auto modal = restrictedModel.evaluate(frequency);
    require(std::abs(restricted[interior] - 1. - modal.s11) < tol &&
            std::abs(restricted[interior + 1] - modal.s21) < tol, "v11 lifted subspace mismatch");
    const double gap = std::max(std::abs(sp.s11 - modal.s11), std::abs(sp.s21 - modal.s21));
    require(gap > 1.e-6, "Unrestricted trace fixture must distinguish modal replacement");
    for (const auto& point : {sp, modal}) {
        require(std::abs(std::norm(point.s11) + std::norm(point.s21) - 1.) < tol,
                "Lossless guide lost energy");
    }
    std::cout << "TFE free traces=6 retained=2 max matrix error=" << matrixError
              << " max RHS error=" << rhsError << " max complex S difference=" << gap << '\n';
}

}  // namespace fastsweep_tests
