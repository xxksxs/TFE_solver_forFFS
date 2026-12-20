#pragma once

#include <cstddef>
#include <limits>
#include <stdexcept>

namespace fem::linalg::detail {

// The solver libraries may use 64-bit indices, but the shared CSR uses int.
inline int csrIndex(std::size_t value) {
    if (value > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
        throw std::overflow_error("Sparse matrix dimension or entry count exceeds the CSR index range");
    }
    return static_cast<int>(value);
}

}  // namespace fem::linalg::detail
