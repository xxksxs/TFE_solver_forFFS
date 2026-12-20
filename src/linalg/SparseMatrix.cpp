#include "bpfem/linalg/SparseMatrix.hpp"
#include "bpfem/linalg/detail/CsrIndex.hpp"
#include "bpfem/core/RunProfile.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fem {

using linalg::detail::csrIndex;

SparseMatrix::SparseMatrix(std::size_t n) : n_(n), assemblyRows_(csrIndex(n)) {}

SparseMatrix& SparseMatrix::operator=(const SparseMatrix& other) {
    // Commit only a complete copy. A failed member-wise assignment could
    // expose the source dimension and pattern with the old numeric storage.
    if (this != &other) *this = SparseMatrix(other);
    return *this;
}

SparseMatrix::SparseMatrix(SparseMatrix&& other) noexcept
    : n_(std::exchange(other.n_, 0)), pattern_(std::move(other.pattern_)),
      coupledFromEarlierRow_(std::move(other.coupledFromEarlierRow_)),
      assemblyRows_(std::move(other.assemblyRows_)),
      compressed_(std::exchange(other.compressed_, false)),
      rowOffsets_(std::move(other.rowOffsets_)), columnIndices_(std::move(other.columnIndices_)),
      values_(std::move(other.values_)) {}

SparseMatrix& SparseMatrix::operator=(SparseMatrix&& other) noexcept {
    if (this == &other) return *this;
    n_ = std::exchange(other.n_, 0);
    pattern_ = std::move(other.pattern_);
    coupledFromEarlierRow_ = std::move(other.coupledFromEarlierRow_);
    assemblyRows_ = std::move(other.assemblyRows_);
    // Let the source rebuild its single empty CSR offset on first use.
    compressed_ = std::exchange(other.compressed_, false);
    rowOffsets_ = std::move(other.rowOffsets_);
    columnIndices_ = std::move(other.columnIndices_);
    values_ = std::move(other.values_);
    return *this;
}

SparseMatrix::SparseMatrix(std::shared_ptr<const SparsePattern> pattern)
    : n_(pattern ? pattern->n : 0), pattern_(std::move(pattern)), compressed_(true) {
    if (!pattern_) {
        throw std::runtime_error("SparseMatrix fixed pattern is null");
    }
    csrIndex(n_);
    const auto& offsets = pattern_->rowOffsets;
    const auto& columns = pattern_->columnIndices;
    if (offsets.size() != n_ + 1 || offsets.front() != 0 || offsets.back() != csrIndex(columns.size())) {
        throw std::invalid_argument("SparseMatrix requires complete zero-based CSR storage");
    }
    coupledFromEarlierRow_.assign(n_, false);
    for (std::size_t row = 0; row < n_; ++row) {
        const int begin = offsets[row], end = offsets[row + 1];
        if (end < begin || end > offsets.back()) {
            throw std::invalid_argument("SparseMatrix invalid CSR row offsets");
        }
        std::size_t minimum = row;
        for (int k = begin; k < end; ++k) {
            const auto column = static_cast<std::size_t>(columns[k]);
            if (column < minimum || column >= n_) {
                throw std::invalid_argument("SparseMatrix requires strictly increasing upper CSR columns");
            }
            if (column != row) coupledFromEarlierRow_[column] = true;
            minimum = column + 1;
        }
    }
    values_.assign(columns.size(), 0.0);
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
    csrIndex(n);
    if (row < 0 || col < 0 || static_cast<std::size_t>(row) >= n || static_cast<std::size_t>(col) >= n) {
        throw std::out_of_range("SparseMatrix::add index out of range");
    }
    if (col < row) std::swap(row, col);
    // slot() is public and can also be called on a standalone pattern.
    const auto r = static_cast<std::size_t>(row);
    if (rowOffsets.size() != n + 1 || rowOffsets.front() != 0 || rowOffsets.back() != csrIndex(columnIndices.size()) ||
        rowOffsets[r] < 0 || rowOffsets[r + 1] < rowOffsets[r] ||
        static_cast<std::size_t>(rowOffsets[r + 1]) > columnIndices.size()) {
        throw std::invalid_argument("SparsePattern::slot invalid CSR row bounds");
    }
    const auto begin = columnIndices.begin() + rowOffsets[r];
    const auto end = columnIndices.begin() + rowOffsets[r + 1];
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
    if (rhs.size() != n_) {
        throw std::invalid_argument("SparseMatrix::imposeDirichlet RHS dimension mismatch");
    }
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
    // The prescribed value may refer to an entry in rhs or the matrix.
    const auto prescribed = value;
    // Allocate a missing diagonal before lifting or erasing any coupling.
    // Erasing other entries keeps this reference valid.
    auto& diagonal = assemblyRows_[static_cast<std::size_t>(row)][row];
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
            rhs[r] -= it->second * prescribed;
            values.erase(it);
        }
    }
    diagonal = 1.0;
    rhs[static_cast<std::size_t>(row)] = prescribed;
    compressed_ = false;
}

void SparseMatrix::imposeZeroDirichlet(const std::unordered_set<int>& rows, std::vector<std::complex<double>>& rhs) {
    if (rhs.size() != n_) {
        throw std::invalid_argument("SparseMatrix::imposeZeroDirichlet RHS dimension mismatch");
    }
    for (int row : rows) {
        if (row < 0 || static_cast<std::size_t>(row) >= n_) {
            throw std::out_of_range("SparseMatrix::imposeZeroDirichlet index out of range");
        }
    }
    if (pattern_) {
        bool clearColumns = false;
        for (int row : rows) {
            const auto rowIndex = static_cast<std::size_t>(row);
            const int begin = pattern_->rowOffsets[rowIndex];
            const int end = pattern_->rowOffsets[rowIndex + 1];
            if (begin == end || pattern_->columnIndices[begin] != row) {
                throw std::runtime_error("SparseMatrix::imposeZeroDirichlet missing diagonal in fixed pattern");
            }
            clearColumns = clearColumns || coupledFromEarlierRow_[rowIndex];
        }
        // A general fixed pattern may still contain constrained entries in
        // earlier rows. Keep structural zeros so all shared slots stay valid.
        if (clearColumns) {
            for (std::size_t k = 0; k < values_.size(); ++k) {
                if (rows.count(pattern_->columnIndices[k]) != 0) values_[k] = 0.0;
            }
        }
        for (int row : rows) {
            const auto rowIndex = static_cast<std::size_t>(row);
            const int begin = pattern_->rowOffsets[rowIndex];
            const int end = pattern_->rowOffsets[rowIndex + 1];
            values_[begin] = 1.0;
            std::fill(values_.begin() + begin + 1, values_.begin() + end, 0.0);
            rhs[rowIndex] = 0.0;
        }
        return;
    }
    // Prepare every diagonal before modifying the matrix or RHS. If a later
    // insertion fails, earlier zero entries are invisible to dynamic CSR.
    for (int row : rows) {
        assemblyRows_[static_cast<std::size_t>(row)].try_emplace(row, 0.);
    }
    for (std::size_t r = 0; r < n_; ++r) {
        auto& values = assemblyRows_[r];
        const int row = static_cast<int>(r);
        const bool constrained = rows.count(row) != 0;
        for (auto it = values.begin(); it != values.end();) {
            if (constrained && it->first == row) {
                it->second = 1.0;
                ++it;
            } else if (constrained || rows.count(it->first) != 0) {
                it = values.erase(it);
            } else {
                ++it;
            }
        }
        if (constrained) rhs[r] = 0.0;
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
        rowOffsets_[r] = csrIndex(values_.size());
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
    rowOffsets_[n_] = csrIndex(values_.size());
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
