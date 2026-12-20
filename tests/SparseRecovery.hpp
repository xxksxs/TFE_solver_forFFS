#pragma once

// Included by sparse_solver_tests alongside the fixed-pattern contract tests.
void checkIluCycle() {
    using Complex = std::complex<double>;
    const Complex a{1., 1.}, b{2., -1.}, c{-.5, .25}, d{.75, .25};
    const Vector solution{{.1, .7}, {-.4, 1.}, {1., -1.}, {2., .3}};
    // Four-cycle with absent (1,3). ILU(0) drops the update -a*b/4.
    // Thus the product LU equals A with a*b/4 in the two missing slots.
    const auto extra = a * b / 4.;
    const Vector rhs{
        4. * solution[0] + a * solution[1] + b * solution[3],
        a * solution[0] + 5. * solution[1] + c * solution[2] + extra * solution[3],
        c * solution[1] + 6. * solution[2] + d * solution[3],
        b * solution[0] + extra * solution[1] + d * solution[2] + 7. * solution[3]};
    SparseMatrix fixed(SparseMatrix::createPattern(4, {{3, 0, 1}, {2, 1}, {3, 2}, {3}}));
    SparseMatrix dynamic(4);
    PreconIlu0 preconditioner;
    for (auto* matrix : {&fixed, &dynamic}) {
        matrix->add(3, 0, b);
        matrix->add(0, 1, a);
        matrix->add(3, 2, d);
        matrix->add(1, 2, c);
        for (int i = 0; i < 4; ++i) matrix->add(i, i, 4. + i);
        preconditioner.setup(*matrix);
        Vector output(4, -9.);
        preconditioner.apply(rhs, output);
        auto alias = rhs;
        preconditioner.apply(alias, alias);
        require(output == alias, "In-place ILU(0) destroyed a dependency");
        for (std::size_t i = 0; i < solution.size(); ++i) {
            require(std::abs(output[i] - solution[i]) < 1.e-13, "Wrong ILU(0) fill or complex transpose");
        }
    }
}

void checkSeededColumns(ISparseSolver& solver) {
    using Complex = std::complex<double>;
    std::mt19937 random(0x42504645u);
    const auto draw = [&]() { return (static_cast<int>(random() % 31u) - 15) / 32.; };
    for (const int n : {5, 11, 23}) {
        SparseMatrix matrix(n);
        std::vector<Vector> dense(n, Vector(n));
        for (int i = 0; i < n; ++i) {
            for (int j = i + 1; j < n; ++j) {
                if (j != i + 1 && random() % 3u != 0) continue;
                dense[i][j] = dense[j][i] = Complex{draw(), draw()};
            }
            double diagonal = 2.;
            for (auto v : dense[i]) diagonal += std::abs(v);
            dense[i][i] = {diagonal, draw()};
            for (int j = n - 1; j >= i; --j) {
                if (dense[i][j] != 0.) matrix.add(j, i, dense[i][j]);
            }
        }
        std::vector<Vector> known(4, Vector(n)), rhs(4, Vector(n));
        for (int k = 0; k < 4; ++k) {
            for (auto& v : known[k]) v = {draw(), draw()};
            for (int i = 0; i < n; ++i) {
                for (int j = 0; j < n; ++j) rhs[k][i] += dense[i][j] * known[k][j];
            }
        }
        FactorizedSolveSession session(solver, matrix, strict);
        auto batch = session.solveBatchWithProducts(matrix, rhs);
        require(batch.size() == rhs.size(), "Seeded solve lost an incident column");
        for (std::size_t k = 0; k < batch.size(); ++k) {
            const auto& field = batch[k].solution.field;
            check(batch[k].solution, known[k]);
            double error = 0., norm = 0.;
            for (int i = 0; i < n; ++i) {
                Complex actual{};
                for (int j = 0; j < n; ++j) actual += dense[i][j] * field[j];
                error += std::norm(actual - rhs[k][i]);
                norm += std::norm(rhs[k][i]);
                if (!batch[k].product.empty()) {
                    require(std::abs(batch[k].product.at(i) - actual) < 1.e-13,
                            "Checked product disagrees with dense reference");
                }
            }
            require(std::sqrt(error / norm) <= strict.tolerance, "Random system missed dense tolerance");
        }
    }
}

template<class Backend>
void checkBackendRecovery(Backend& backend) {
    using StateError = std::conditional_t<std::is_same_v<Backend, MumpsBackend>, std::logic_error, std::runtime_error>;
    const auto pattern = SparseMatrix::createPattern(3, {{0}, {1}, {2}});
    SparseMatrix valid(pattern), singular(pattern);
    valid.add(0, 0, 2.);
    valid.add(1, 1, 4.);
    valid.add(2, 2, 8.);
    singular.add(0, 0, 2.);
    singular.add(2, 2, 8.);
    const Vector rhs{2., 4., 8.};
    const auto recover = [&] {
        FactorizedSolveSession session(backend, valid, strict);
        check(session.solve(rhs), Vector(3, 1.));
    };
    recover();
    // A direct library may reject the factorization or perturb a zero pivot.
    // In the latter case the original equation 0*x[1]=4 must still fail.
    bool failedInLibrary = false;
    SolveResult result;
    try {
        FactorizedSolveSession session(backend, singular, strict);
        result = session.solve(rhs);
    } catch (const std::runtime_error&) {
        failedInLibrary = true;
    }
    if (failedInLibrary) {
        requireRejected<StateError>([&] { backend.solveFactorized(rhs); },
                                    "Failed factorization left usable stale factors");
    } else {
        require(result.status == SolveStatus::NonFinite ||
                (result.status == SolveStatus::ResidualTooLarge && result.residual >= .4),
                "Inconsistent singular system passed the true residual gate");
    }
    recover();
    backend.clearFactorization();
    backend.clearFactorization();
    requireRejected<StateError>([&] { backend.solveFactorized(rhs); },
                                "Repeated clear retained a stale solution");
    recover();
}

void checkSparseRecovery() {
    checkIluCycle();
    GmresBackend gmres;
    BiCGStabBackend bicg;
    checkSeededColumns(gmres);
    checkSeededColumns(bicg);
#ifdef BPFEM_USE_MKL
    PardisoBackend pardiso;
    checkSeededColumns(pardiso);
    checkBackendRecovery(pardiso);
#endif
#ifdef BPFEM_USE_MUMPS
    // Keep the native structure at a stable address, including while a
    // session holds references to its owning backend.
    static_assert(!std::is_copy_constructible_v<MumpsBackend> && !std::is_move_constructible_v<MumpsBackend>);
    auto owner = std::make_unique<MumpsBackend>(MumpsMode::InCore, 1.e-12);
    checkSeededColumns(*owner);
    checkBackendRecovery(*owner);
    const auto matrix = testMatrix();
    std::unique_ptr<MumpsBackend> transferred;
    {
        FactorizedSolveSession session(*owner, matrix, strict);
        transferred = std::move(owner);
        check(session.solve(matrix.multiply(expected)), expected);
    }
    owner = std::move(transferred);
    requireRejected<std::invalid_argument>([&] { owner->factorize(SparseMatrix{}); },
                                           "MUMPS accepted an empty matrix");
    requireRejected<std::logic_error>([&] { owner->solveFactorized(Vector(3)); },
                                      "Empty input reused MUMPS factors");
    check(owner->solve(matrix, matrix.multiply(expected), strict), expected);
#endif
}
