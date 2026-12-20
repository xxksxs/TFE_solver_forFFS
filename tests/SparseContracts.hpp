#pragma once

// Included inside the sparse_solver_tests namespace. Keep these tests usable
// with both vendor solvers disabled.
void checkCsrInput() {
    const auto reject = [](std::vector<int> offsets, std::vector<int> columns) {
        auto pattern = std::make_shared<SparsePattern>();
        pattern->n = 2;
        pattern->rowOffsets = std::move(offsets);
        pattern->columnIndices = std::move(columns);
        requireRejected<std::invalid_argument>([&] { SparseMatrix matrix(pattern); },
            "Malformed fixed CSR reached a matrix consumer");
    };
    reject({0, 1, 2}, {0, 1, 1});
    reject({1, 1, 2}, {0, 1});
    reject({0, 3, 2}, {0, 1});
    reject({0, -1, 2}, {0, 1});
    reject({0, 2}, {0, 1});
    reject({0, 1, 2}, {0, 0});
    reject({0, 1, 2}, {0, 2});
    reject({0, 2, 3}, {1, 0, 1});
    reject({0, 2, 3}, {0, 0, 1});
    reject({0, 1, 2}, {-1, 1});
    reject({}, {});
}

void checkCsrSlot() {
    SparsePattern bad;
    bad.n = 1;
    bad.rowOffsets = {0, 1, 1};
    bad.columnIndices = {0};
    requireRejected<std::invalid_argument>([&] { bad.slot(0, 0); }, "Slot accepted invalid CSR offsets");
    bad.rowOffsets = {0, -1};
    requireRejected<std::invalid_argument>([&] { bad.slot(0, 0); }, "Slot accepted a negative CSR bound");
    bad.n = static_cast<std::size_t>(std::numeric_limits<int>::max()) + 1;
    requireRejected<std::overflow_error>([&] { bad.slot(0, 0); }, "Slot accepted a dimension outside int range");
    bad.n = 2;
    bad.rowOffsets = {0, 1, 2};
    requireRejected<std::invalid_argument>([&] { bad.slot(0, 0); }, "Slot accepted truncated CSR storage");
}

void checkCsrDimension() {
    const auto maxIndex = static_cast<std::size_t>(std::numeric_limits<int>::max());
    require(fem::linalg::detail::csrIndex(maxIndex) == std::numeric_limits<int>::max(),
            "Largest valid CSR offset rejected");
    requireRejected<std::overflow_error>([&] { fem::linalg::detail::csrIndex(maxIndex + 1); },
                                         "Expanded row offset overflow accepted");
    // max(size_t) exceeds vector::max_size even without the CSR check, so
    // a regression cannot allocate a huge matrix before this test fails.
    requireRejected<std::overflow_error>([] { SparseMatrix matrix(std::numeric_limits<std::size_t>::max()); },
                                         "Dynamic matrix accepted an unrepresentable CSR dimension");
    auto pattern = std::make_shared<SparsePattern>();
    pattern->n = static_cast<std::size_t>(std::numeric_limits<int>::max()) + 1;
    requireRejected<std::overflow_error>([&] { SparseMatrix matrix(pattern); },
                                         "Fixed matrix accepted an unrepresentable CSR dimension");
}

void checkDirichletColumns() {
    SparseMatrix fixed(SparseMatrix::createPattern(3, {{0, 1, 2}, {1, 2}, {2}}));
    SparseMatrix dynamic(3);
    for (auto* matrix : {&fixed, &dynamic}) {
        matrix->add(0, 0, 2.);
        matrix->add(1, 0, {1., 2.});
        matrix->add(1, 1, 3.);
        matrix->add(0, 2, {0., 1.});
        matrix->add(1, 2, {5., 2.});
        matrix->add(2, 2, 7.);
        Vector rhs{4., 5., 6.};
        matrix->imposeZeroDirichlet({1}, rhs);
        require(rhs == Vector{4., 0., 6.} &&
                matrix->multiply({1., 2., 3.}) == Vector{{2., 3.}, 2., {21., 1.}},
                "Zero Dirichlet left a coupled row or column");
        matrix->imposeZeroDirichlet({0, 2}, rhs);
        require(rhs == Vector(3) && matrix->multiply({1., 2., 3.}) == Vector{1., 2., 3.},
                "Multiple zero constraints did not produce identity");
    }
    // A valid nonzero dynamic constraint still moves the known term to b.
    SparseMatrix coupled(2);
    coupled.add(0, 1, {1., 2.});
    Vector rhs{3., 4.};
    coupled.imposeDirichlet(1, {0., 2.}, rhs);
    require(rhs == Vector{{7., -2.}, {0., 2.}}, "Incorrect complex Dirichlet lifting");
    SparseMatrix alias(2);
    alias.add(0, 1, 3.);
    rhs = {2., 4.};
    alias.imposeDirichlet(1, rhs.front(), rhs);
    require(rhs == Vector{-4., 2.}, "Dirichlet lifting changed the prescribed value aliased in the RHS");
}

void checkDirichletRhs() {
    SparseMatrix fixed(SparseMatrix::createPattern(2, {{0, 1}, {1}}));
    SparseMatrix dynamic(2);
    for (auto* matrix : {&fixed, &dynamic}) {
        matrix->add(0, 0, 2.);
        matrix->add(0, 1, {3., 1.});
        const auto before = matrix->values();
        for (std::size_t length : {3, 1}) {
            Vector rhs(length, 7.);
            requireRejected<std::invalid_argument>([&] { matrix->imposeZeroDirichlet({0}, rhs); },
                "Zero Dirichlet accepted a mismatched RHS");
            requireRejected<std::invalid_argument>([&] { matrix->imposeDirichlet(0, 0., rhs); },
                "Single constraint accepted a mismatched RHS");
            require(matrix->values() == before && rhs == Vector(length, 7.),
                    "Invalid constraint modified the matrix or RHS");
        }
    }
    SparseMatrix missing(SparseMatrix::createPattern(2, {{0}, {}}));
    missing.add(0, 0, 3.);
    Vector rhs{4., 5.};
    for (const auto& rows : {std::unordered_set<int>{0, 1}, std::unordered_set<int>{1, 0}}) {
        requireRejected<std::runtime_error>([&] { missing.imposeZeroDirichlet(rows, rhs); },
                                             "Missing constrained diagonal accepted");
        require(missing.values() == Vector{3.} && rhs == Vector{4., 5.},
                "Invalid constraint partially modified values");
    }
}

void checkHiddenNonFiniteSolution() {
    SparseMatrix matrix(2);
    matrix.add(0, 0, 1.);
    for (const auto bad : Vector{{std::numeric_limits<double>::quiet_NaN(), 0.},
                                  {0., std::numeric_limits<double>::infinity()}}) {
        SolveResult solution;
        solution.field = {1., bad};
        const auto product = checkResidualWithProduct(matrix, {1., 0.}, strict.tolerance, solution);
        require(solution.status == SolveStatus::NonFinite && product == Vector{1., 0.},
                "Nonfinite solution in an empty column reported convergence");
    }
}

template<class Preconditioner>
void checkPreconditionerDimensions() {
    SparseMatrix matrix(2);
    matrix.add(0, 0, 2.);
    matrix.add(1, 1, 4.);
    Preconditioner preconditioner;
    preconditioner.setup(matrix);
    Vector pair{2., 8.};
    preconditioner.apply(pair, pair);
    require(pair == Vector{1., 2.}, "Valid preconditioner in-place solve changed");
    for (const auto length : {3, 1, 0}) {
        Vector output;
        requireRejected<std::invalid_argument>([&] { preconditioner.apply(Vector(length), output); },
                                               "Preconditioner accepted the wrong input length");
    }
    const SparseMatrix empty;
    preconditioner.setup(empty);
    requireRejected<std::invalid_argument>([&] { preconditioner.apply(pair, pair); },
                                           "Empty preconditioner accepted a nonempty input");
}

// A faulty extension can return too many entries on the solution update.
// The first GMRES application is valid, so SpMV cannot hide the second error.
class WrongSizePreconditioner final : public IPreconditioner {
public:
    void setup(const SparseMatrix&) override { calls_ = 0; }
    void apply(const Vector& x, Vector& y) const override {
        y = x;
        if (++calls_ == 2) y.push_back(0.);
    }
    const char* name() const override { return "wrong length"; }
private:
    mutable int calls_ = 0;
};

void checkGmresUpdateDimensions() {
    SparseMatrix matrix(1);
    matrix.add(0, 0, 1.);
    GmresBackend backend;
    backend.setPreconditioner(std::make_shared<WrongSizePreconditioner>());
    requireRejected<std::runtime_error>([&] { backend.solve(matrix, {1.}, strict); },
                                        "GMRES accepted a mismatched preconditioned update");
}

class LocalIdentity final : public IFactorizedSparseSolver {
public:
    LocalIdentity(int extra, SolveStatus status) : extra_(extra), status_(status) {}
    void factorize(const SparseMatrix&, const SolverConfig&) override {}
    SolveResult solveFactorized(const Vector& rhs, const SolverConfig&) override {
        SolveResult solution;
        solution.field = rhs;
        if (extra_ > 0) solution.field.push_back(1.);
        if (extra_ < 0) solution.field.pop_back();
        solution.status = status_;
        return solution;
    }
    void clearFactorization() override {}
    FactorizationStatistics factorizationStatistics() const override { return {}; }
private:
    int extra_;
    SolveStatus status_;
};

void checkSchwarzResults() {
    SparseMatrix matrix(1);
    matrix.add(0, 0, 1.);
    const auto apply = [&](int extra, SolveStatus status) {
        PreconSchwarz precon(1, 0, [=] { return std::make_unique<LocalIdentity>(extra, status); });
        precon.setup(matrix);
        Vector field{2.};
        precon.apply(field, field);
        return field;
    };
    for (auto status : {SolveStatus::Converged, SolveStatus::Unchecked}) {
        require(apply(0, status) == Vector{2.}, "Valid local result rejected");
    }
    for (auto status : {SolveStatus::IterationLimit, SolveStatus::Breakdown,
                        SolveStatus::ResidualTooLarge, SolveStatus::NonFinite}) {
        requireRejected<std::runtime_error>([&] { apply(0, status); }, "Failed local solve accepted");
    }
    for (int extra : {1, -1}) {
        requireRejected<std::runtime_error>([&] { apply(extra, SolveStatus::Unchecked); },
                                            "Schwarz accepted a mismatched local field");
    }
    PreconSchwarz nullSolver(1, 0, [] { return std::unique_ptr<IFactorizedSparseSolver>{}; });
    requireRejected<std::runtime_error>([&] { nullSolver.setup(matrix); }, "Null local solver accepted");
}

// The right-hand sides and independent residuals come from a dense complex
// symmetric matrix. Neither uses CSR multiplication or the solver norm.
void checkIndependentColumns(ISparseSolver& backend) {
    constexpr int n = 12;
    SparseMatrix matrix(n);
    std::vector<Vector> dense(n, Vector(n));
    for (int i = 0; i < n; ++i) {
        dense[i][i] = {8. + i, -.25 * i};
        if (i + 1 < n) dense[i][i + 1] = dense[i + 1][i] = {.125 * i, -.5};
        if (i + 4 < n) dense[i][i + 4] = dense[i + 4][i] = {-.375, .25};
        for (int j = i; j < n; ++j) {
            if (dense[i][j] != 0.) matrix.add(i, j, dense[i][j]);
        }
    }
    const auto product = [&](const Vector& field) {
        Vector rhs(n);
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) rhs[i] += dense[i][j] * field[j];
        }
        return rhs;
    };
    std::vector<Vector> known, columns;
    for (double scale : {1., 1.e-24, 1.e24, -.5}) {
        auto& field = known.emplace_back(n);
        const double k = static_cast<double>(known.size());
        for (int i = 0; i < n; ++i) {
            field[i] = scale * std::complex<double>(k + .25 * i, .5 - k * i);
        }
        columns.push_back(product(field));
    }
    FactorizedSolveSession session(backend, matrix, strict);
    for (int count : {1, 2, 3, 4}) {
        const auto results = session.solveBatch({columns.begin(), columns.begin() + count});
        require(results.size() == static_cast<std::size_t>(count), "Wrong RHS count");
        for (int k = 0; k < count; ++k) {
            const auto& result = results[k];
            require(result.status == SolveStatus::Converged && result.residual <= strict.tolerance &&
                    result.field.size() == n, "Bad batch status or dimension");
            const auto actual = product(result.field);
            double error = 0., reference = 0.;
            for (int i = 0; i < n; ++i) {
                require(std::abs(result.field[i] - known[k][i]) <= 1.e-9 * std::abs(known[k][i]),
                        "Complex symmetric solution differs from known field");
                error += std::norm(actual[i] - columns[k][i]);
                reference += std::norm(columns[k][i]);
            }
            require(std::sqrt(error / reference) <= strict.tolerance, "Dense residual exceeds tolerance");
        }
    }
}

void checkMatrixTransfers() {
    static_assert(std::is_nothrow_move_constructible_v<SparseMatrix>);
    static_assert(std::is_nothrow_move_assignable_v<SparseMatrix>);
    const auto checkEmpty = [](const SparseMatrix& a) {
        require(a.size() == 0, "Moved matrix kept a dimension without storage");
        require(a.rowOffsets() == std::vector<int>{0} && a.columnIndices().empty() &&
                a.values().empty() && a.multiply({}).empty(), "Invalid empty matrix after a move");
    };
    checkEmpty(SparseMatrix{});
    for (const bool fixed : {false, true}) {
        for (const bool compress : {false, true}) {
            SparseMatrix a = fixed ? SparseMatrix(SparseMatrix::createPattern(2, {{0, 1}, {1}}))
                                   : SparseMatrix(2);
            a.add(0, 0, 2.);
            a.add(0, 1, {1., 2.});
            a.add(1, 1, 3.);
            if (compress) a.compress();
            const Vector input{1., 2.}, product{{4., 4.}, {7., 2.}};
            const auto copy = a;
            SparseMatrix b(std::move(a));
            checkEmpty(a);
            a = copy;
            SparseMatrix c(4);
            c = std::move(b);
            checkEmpty(b);
            auto& alias = c;
            c = std::move(alias);
            c = alias;
            require(c.multiply(input) == product && a.multiply(input) == product,
                    "A copy, move or self-assignment lost sparse values");
            a.add(1, 1, 1.);
            require(a.multiply(input) != product && copy.multiply(input) == product &&
                    c.multiply(input) == product, "Copied matrices shared mutable values");
        }
    }
}

void checkOperatorDimensions(bool useMkl) {
    SparseMatrix matrix(3);
    for (int i = 0; i < 3; ++i) matrix.add(i, i, i + 1.);
    const IterativeOperator op(matrix, useMkl);
    require(op.multiply({1., 2., 3.}) == Vector{1., 4., 9.}, "Invalid initial product");
    for (const int size : {2, 4, 0}) {
        matrix = SparseMatrix(size);
        for (int i = 0; i < size; ++i) matrix.add(i, i, 4. + i);
        Vector inPlace(size, 5.);
        requireRejected<std::invalid_argument>([&] { op.multiply(inPlace, inPlace); },
            "SpMV accepted a matrix dimension changed after preparation");
        require(inPlace == Vector(size, 5.), "Rejected SpMV modified its input");
        requireRejected<std::invalid_argument>([&] { (void)op.multiply(Vector(3)); },
            "SpMV accepted its old input length after the source dimension changed");
    }
    // An empty operator uses the native fallback even when MKL is enabled.
    const IterativeOperator empty(matrix, useMkl);
    require(empty.multiply({}).empty(), "An unchanged zero-dimensional product must be valid");
    matrix = SparseMatrix(1);
    requireRejected<std::invalid_argument>([&] { (void)empty.multiply({1.}); },
        "An empty operator accepted a new matrix dimension");
}

void checkSparseContracts() {
    int failed = 0;
    const auto run = [&](const char* name, auto test) {
        try {
            test();
        } catch (const std::exception& error) {
            std::cerr << name << ": " << error.what() << '\n';
            ++failed;
        }
    };
    run("CSR storage", checkCsrInput);
    run("CSR slot", checkCsrSlot);
    run("CSR dimension", checkCsrDimension);
    run("Matrix transfers", checkMatrixTransfers);
    run("Dirichlet rows and columns", checkDirichletColumns);
    run("Dirichlet input", checkDirichletRhs);
    run("True residual", checkHiddenNonFiniteSolution);
    run("Jacobi", checkPreconditionerDimensions<PreconJacobi>);
    run("ILU(0)", checkPreconditionerDimensions<PreconIlu0>);
    run("GMRES update", checkGmresUpdateDimensions);
    run("Native SpMV dimensions", [] { checkOperatorDimensions(false); });
    run("Schwarz local solver", checkSchwarzResults);
    run("GMRES independent RHS", [] { GmresBackend solver; checkIndependentColumns(solver); });
    run("BiCGSTAB independent RHS", [] { BiCGStabBackend solver; checkIndependentColumns(solver); });
#ifdef BPFEM_USE_MKL
    run("MKL SpMV dimensions", [] { checkOperatorDimensions(true); });
    run("PARDISO independent RHS", [] { PardisoBackend solver; checkIndependentColumns(solver); });
#endif
#ifdef BPFEM_USE_MUMPS
    run("MUMPS independent RHS", [] {
        MumpsBackend solver(MumpsMode::InCore, 1.e-12);
        checkIndependentColumns(solver);
    });
#endif
    require(failed == 0, "Sparse contract checks failed");
}
