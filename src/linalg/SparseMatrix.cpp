#include "bpfem/linalg/SparseMatrix.hpp"
#include "bpfem/core/RunProfile.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fem {

SparseMatrix::SparseMatrix(std::size_t n) : n_(n), assemblyRows_(n) {}

SparseMatrix::SparseMatrix(std::shared_ptr<const SparsePattern> pattern)
    : n_(pattern ? pattern->n : 0), pattern_(std::move(pattern)), compressed_(true) {
    if (!pattern_) {
        throw std::runtime_error("SparseMatrix fixed pattern is null");
    }
    values_.assign(pattern_->columnIndices.size(), 0.0);
}

std::shared_ptr<const SparsePattern> SparseMatrix::createPattern(std::size_t n, const std::vector<std::vector<int>>& columnsByRow) {
    if (columnsByRow.size() != n) {
        throw std::runtime_error("SparseMatrix::createPattern row count mismatch");
    }
    constexpr auto maxIndex = static_cast<std::size_t>(std::numeric_limits<int>::max());
    if (n > maxIndex) {
        throw std::overflow_error("SparseMatrix::createPattern dimension exceeds CSR index range");
    }
    auto pattern = std::make_shared<SparsePattern>();
    pattern->n = n;
    pattern->rowOffsets.assign(n + 1, 0);
    std::size_t capacity = 0;
    for (const auto& row : columnsByRow) {
        if (row.size() > maxIndex - capacity) {
            capacity = 0;  // Duplicates may still compress to a valid pattern.
            break;
        }
        capacity += row.size();
    }
    auto& columns = pattern->columnIndices;
    columns.reserve(capacity);
    for (std::size_t r = 0; r < n; ++r) {
        const auto& row = columnsByRow[r];
        const auto begin = columns.insert(columns.end(), row.begin(), row.end());
        if (!std::is_sorted(begin, columns.end())) {
            std::sort(begin, columns.end());
        }
        if (!row.empty() && (*begin < static_cast<int>(r) || static_cast<std::size_t>(columns.back()) >= n)) {
            throw std::runtime_error("SparseMatrix::createPattern column out of upper-triangular range");
        }
        columns.erase(std::unique(begin, columns.end()), columns.end());
        if (columns.size() > maxIndex) {
            throw std::overflow_error("SparseMatrix::createPattern nonzero count exceeds CSR index range");
        }
        pattern->rowOffsets[r + 1] = static_cast<int>(columns.size());
    }
    return pattern;
}

std::size_t SparseMatrix::size() const {
    return n_;
}

std::size_t SparsePattern::slot(int row, int col) const {
    if (row < 0 || col < 0 || static_cast<std::size_t>(row) >= n || static_cast<std::size_t>(col) >= n) {
        throw std::out_of_range("SparseMatrix::add index out of range");
    }
    if (col < row) std::swap(row, col);
    const auto begin = columnIndices.begin() + rowOffsets[row];
    const auto end = columnIndices.begin() + rowOffsets[row + 1];
    const auto it = std::lower_bound(begin, end, col);
    if (it == end || *it != col) {
        throw std::runtime_error("SparseMatrix::add entry is outside the prebuilt sparsity pattern");
    }
    return static_cast<std::size_t>(it - columnIndices.begin());
}

void SparseMatrix::add(int r, int c, const std::complex<double>& v) {
    if (pattern_) {
        values_[pattern_->slot(r, c)] += v;
        return;
    }
    if (r < 0 || c < 0 || static_cast<std::size_t>(r) >= n_ || static_cast<std::size_t>(c) >= n_) {
        throw std::out_of_range("SparseMatrix::add index out of range");
    }
    if (c < r) {
        std::swap(r, c);
    }
    assemblyRows_[static_cast<std::size_t>(r)][c] += v;
    compressed_ = false;
}

void SparseMatrix::addAt(std::size_t slot, const std::complex<double>& value) {
    if (!pattern_) {
        throw std::logic_error("SparseMatrix::addAt requires a fixed sparsity pattern");
    }
    values_.at(slot) += value;
}

void SparseMatrix::imposeDirichlet(int row, const std::complex<double>& value, std::vector<std::complex<double>>& rhs) {
    if (pattern_) {
        if (value != std::complex<double>(0.0, 0.0)) {
            throw std::runtime_error("SparseMatrix::imposeDirichlet with a nonzero value is not supported for fixed patterns");
        }
        imposeZeroDirichlet(std::unordered_set<int>{row}, rhs);
        return;
    }
    if (row < 0 || static_cast<std::size_t>(row) >= n_) {
        throw std::out_of_range("SparseMatrix::imposeDirichlet index out of range");
    }
    for (std::size_t r = 0; r < n_; ++r) {
        if (static_cast<int>(r) == row) {
            continue;
        }
        int storedRow = static_cast<int>(r);
        int storedCol = row;
        if (storedCol < storedRow) {
            std::swap(storedRow, storedCol);
        }
        auto& values = assemblyRows_[static_cast<std::size_t>(storedRow)];
        const auto it = values.find(storedCol);
        if (it != values.end()) {
            rhs[r] -= it->second * value;
            values.erase(it);
        }
    }
    assemblyRows_[static_cast<std::size_t>(row)].clear();
    for (std::size_t r = 0; r < static_cast<std::size_t>(row); ++r) {
        assemblyRows_[r].erase(row);
    }
    assemblyRows_[static_cast<std::size_t>(row)][row] = 1.0;
    rhs[static_cast<std::size_t>(row)] = value;
    compressed_ = false;
}

void SparseMatrix::imposeZeroDirichlet(const std::unordered_set<int>& rows, std::vector<std::complex<double>>& rhs) {
    for (int row : rows) {
        if (row < 0 || static_cast<std::size_t>(row) >= n_) {
            throw std::out_of_range("SparseMatrix::imposeZeroDirichlet index out of range");
        }
    }
    if (pattern_) {
        for (int row : rows) {
            const auto rowIndex = static_cast<std::size_t>(row);
            const int begin = pattern_->rowOffsets[rowIndex];
            const int end = pattern_->rowOffsets[rowIndex + 1];
            // Fixed FEM assembly already skips constrained columns in earlier rows.
            if (begin == end || pattern_->columnIndices[begin] != row) {
                throw std::runtime_error("SparseMatrix::imposeZeroDirichlet missing diagonal in fixed pattern");
            }
            values_[begin] = 1.0;
            std::fill(values_.begin() + begin + 1, values_.begin() + end, 0.0);
            rhs[rowIndex] = 0.0;
        }
        return;
    }
    for (std::size_t r = 0; r < n_; ++r) {
        auto& values = assemblyRows_[r];
        if (rows.count(static_cast<int>(r)) != 0) {
            values.clear();
            continue;
        }
        for (auto it = values.begin(); it != values.end();) {
            if (rows.count(it->first) != 0) {
                it = values.erase(it);
            } else {
                ++it;
            }
        }
    }
    for (int row : rows) {
        assemblyRows_[static_cast<std::size_t>(row)][row] = 1.0;
        rhs[static_cast<std::size_t>(row)] = 0.0;
    }
    compressed_ = false;
}

std::vector<std::complex<double>> SparseMatrix::multiply(const std::vector<std::complex<double>>& x) const {
    std::vector<std::complex<double>> y;
    multiply(x, y);
    return y;
}

void SparseMatrix::multiply(const std::vector<std::complex<double>>& x, std::vector<std::complex<double>>& y) const {
    if (x.size() != n_) {
        throw std::runtime_error("SparseMatrix::multiply vector size mismatch");
    }
    if (&x == &y) {
        y = multiply(x);
        return;
    }
    const StageTimer timer(&RunProfile::sparseMultiply);
    compress();
    const auto& offsets = rowOffsets();
    const auto& columns = columnIndices();
    y.assign(n_, 0.0);
    for (std::size_t r = 0; r < n_; ++r) {
        int k = offsets[r];
        const int end = offsets[r + 1];
        if (k == end) continue;
        const auto xr = x[r];
        auto yr = y[r];  // Earlier rows already scattered the lower triangle here.
        if (columns[k] == static_cast<int>(r)) yr += values_[k++] * xr;
        // The remaining columns are strictly above the diagonal. Load two
        // independent inputs together, retaining the original summation order.
        for (; end - k >= 2; k += 2) {
            const int c0 = columns[k], c1 = columns[k + 1];
            const auto a0 = values_[k], a1 = values_[k + 1];
            const auto x0 = x[c0], x1 = x[c1];
            yr += a0 * x0;
            yr += a1 * x1;
            y[c0] += a0 * xr;
            y[c1] += a1 * xr;
        }
        if (k < end) {
            const int c = columns[k];
            const auto value = values_[k];
            yr += value * x[c];
            y[c] += value * xr;
        }
        y[r] = yr;
    }
}

void SparseMatrix::compress() const {
    if (pattern_) {
        return;
    }
    if (compressed_) {
        return;
    }
    rowOffsets_.assign(n_ + 1, 0);
    columnIndices_.clear();
    values_.clear();
    for (std::size_t r = 0; r < n_; ++r) {
        rowOffsets_[r] = static_cast<int>(values_.size());
        std::vector<std::pair<int, std::complex<double>>> entries(assemblyRows_[r].begin(), assemblyRows_[r].end());
        std::sort(entries.begin(), entries.end(), [](const auto& lhs, const auto& rhs) {
            return lhs.first < rhs.first;
        });
        for (const auto& [col, value] : entries) {
            if (std::abs(value) <= 0.0) {
                continue;
            }
            columnIndices_.push_back(col);
            values_.push_back(value);
        }
    }
    rowOffsets_[n_] = static_cast<int>(values_.size());
    compressed_ = true;
}

bool SparseMatrix::isCompressed() const {
    return compressed_;
}

const std::vector<int>& SparseMatrix::rowOffsets() const {
    if (pattern_) {
        return pattern_->rowOffsets;
    }
    compress();
    return rowOffsets_;
}

const std::vector<int>& SparseMatrix::columnIndices() const {
    if (pattern_) {
        return pattern_->columnIndices;
    }
    compress();
    return columnIndices_;
}

const std::vector<std::complex<double>>& SparseMatrix::values() const {
    compress();
    return values_;
}

}  // namespace fem
