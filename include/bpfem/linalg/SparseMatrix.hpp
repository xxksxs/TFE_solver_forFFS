#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace fem {

// Shared immutable upper triangle created by createPattern. CSR is zero-based,
// with strictly increasing columns in each row, including any explicit zeros.
struct SparsePattern {
    std::size_t n = 0;
    std::vector<int> rowOffsets;
    std::vector<int> columnIndices;

    // Lower-triangle coordinates map to the same slot, without conjugation.
    std::size_t slot(int row, int col) const;
};

struct SparseMatrix {
    explicit SparseMatrix(std::size_t n = 0);
    explicit SparseMatrix(std::shared_ptr<const SparsePattern> pattern);
    SparseMatrix(const SparseMatrix&) = default;
    SparseMatrix& operator=(const SparseMatrix& other);
    // A moved-from matrix behaves like a default zero-dimensional matrix.
    SparseMatrix(SparseMatrix&& other) noexcept;
    SparseMatrix& operator=(SparseMatrix&& other) noexcept;

    static std::shared_ptr<const SparsePattern> createPattern(std::size_t n, const std::vector<std::vector<int>>& columnsByRow);

    std::size_t size() const;
    void add(int r, int c, const std::complex<double>& v);
    // A zero-based CSR slot is valid only for the fixed pattern it came from.
    // Dynamic assembly can invalidate slots even after compress().
    void addAt(std::size_t slot, const std::complex<double>& value);
    void imposeDirichlet(int row, const std::complex<double>& value, std::vector<std::complex<double>>& rhs);
    void imposeZeroDirichlet(const std::unordered_set<int>& rows, std::vector<std::complex<double>>& rhs);
    std::vector<std::complex<double>> multiply(const std::vector<std::complex<double>>& x) const;
    // Overwrites out, reusing its storage. In-place calls use a temporary.
    void multiply(const std::vector<std::complex<double>>& x, std::vector<std::complex<double>>& out) const;
    void compress() const;
    bool isCompressed() const;
    const std::vector<int>& rowOffsets() const;
    const std::vector<int>& columnIndices() const;
    const std::vector<std::complex<double>>& values() const;

private:
    std::size_t n_ = 0;
    std::shared_ptr<const SparsePattern> pattern_;
    // With upper storage, an entry in an earlier row couples that row to
    // this column. FEM assembly normally removes all such constrained slots.
    std::vector<bool> coupledFromEarlierRow_;
    std::vector<std::unordered_map<int, std::complex<double>>> assemblyRows_;
    mutable bool compressed_ = false;
    mutable std::vector<int> rowOffsets_;
    mutable std::vector<int> columnIndices_;
    mutable std::vector<std::complex<double>> values_;
};

}  // namespace fem
