#pragma once

#include "bpfem/linalg/MumpsBackend.hpp"

#include <cmath>
#include <complex>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

inline void checkMumpsWorkspace() {
    using namespace fem;
    using namespace fem::linalg;
    using Column = std::vector<std::complex<double>>;
    MumpsBackend backend(MumpsMode::InCore, 1.e-12);
    // SparsePattern can also be supplied directly, bypassing createPattern.
    // Reject a CSR that would leave an unfilled triplet or write outside the buffer.
    const auto reject = [&](std::vector<int> offsets, std::vector<int> columns) {
        auto pattern = std::make_shared<SparsePattern>();
        pattern->n = 2;
        pattern->rowOffsets = std::move(offsets);
        pattern->columnIndices = std::move(columns);
        try {
            SparseMatrix invalid(pattern);
            invalid.addAt(0, 1.);
            invalid.addAt(1, 2.);
            backend.factorize(invalid);
        } catch (const std::invalid_argument&) {
            return;
        }
        throw std::runtime_error("Malformed MUMPS CSR reached symbolic analysis");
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
    if (backend.factorizationStatistics().symbolicAnalysisCount != 0) {
        throw std::runtime_error("MUMPS analyzed an invalid pattern");
    }

    // Keep a structural zero, grow the batch twice and then reuse a shorter prefix.
    SparseMatrix matrix(SparseMatrix::createPattern(3, {{0, 1, 2}, {1, 2}, {2}}));
    matrix.add(0, 0, {4., 1.});
    matrix.add(0, 1, {1., -1.});
    matrix.add(1, 1, {5., 2.});
    matrix.add(1, 2, {1., .5});
    matrix.add(2, 2, {6., -2.});
    const Column expected{{1., -.3}, {-.4, 2.}, {3., 1.}};
    const auto rhs = matrix.multiply(expected);
    const auto original = matrix.values();
    backend.factorize(matrix);
    if (matrix.values() != original || matrix.multiply(expected) != rhs) {
        throw std::runtime_error("MUMPS changed the original system used for residuals");
    }
    // The factorized API also supports a shorter-lived caller matrix. Neither
    // the solve nor finalization may borrow its coordinates or values.
    matrix = SparseMatrix{};
    for (int count : {1, 3, 4, 2, 1}) {
        std::vector<Column> batch(count, Column(3));
        batch.back() = rhs;
        const auto result = backend.solveFactorizedBatch(batch);
        for (int k = 0; k < count; ++k) {
            for (int i = 0; i < 3; ++i) {
                const auto target = k == count - 1 ? expected[i] : std::complex<double>{};
                if (!(std::abs(result.at(k).field.at(i) - target) < 1.e-11)) {
                    throw std::runtime_error("Stale MUMPS RHS or incorrect complex COO entry");
                }
            }
        }
    }
    SparseMatrix singular(2);
    singular.add(0, 0, 1.);
    try {
        backend.factorize(singular);
        throw std::logic_error("MUMPS accepted a singular replacement system");
    } catch (const std::runtime_error&) {
        // A failed replacement must not leave the old factors accessible.
    }
    try {
        backend.solveFactorized(rhs);
    } catch (const std::logic_error&) {
        return;
    }
    throw std::runtime_error("MUMPS retained stale factors after a failed replacement");
}
