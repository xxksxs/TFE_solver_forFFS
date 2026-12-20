#pragma once

#include "bpfem/linalg/SparseMatrix.hpp"

namespace fem::linalg {

class IterativeOperator {
public:
    // The operator borrows the matrix. Keep it alive and unchanged until
    // destruction. Equal-sized changes to entries or sparsity are not tracked.
    IterativeOperator(const SparseMatrix& matrix, bool useMkl);
    IterativeOperator(const SparseMatrix&&, bool) = delete;
    ~IterativeOperator();

    // Reuse the output between iterations. Input and output may alias.
    // Concurrent solves need separate operators (the MKL state owns scratch).
    void multiply(const std::vector<std::complex<double>>& input,
                  std::vector<std::complex<double>>& output) const;
    std::vector<std::complex<double>> multiply(
        const std::vector<std::complex<double>>& input) const;

private:
    struct State;
    const SparseMatrix& matrix_;
    const std::size_t dimension_;
    std::unique_ptr<State> state_;
};

}  // namespace fem::linalg
