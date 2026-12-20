#pragma once

#include "bpfem/linalg/IPreconditioner.hpp"

#include <complex>
#include <stdexcept>
#include <vector>

namespace fem::linalg::detail {

// Only Krylov work buffers can bind here. Borrow the input for the identity
// case and the independent scratch vector otherwise, without a copy.
inline const std::vector<std::complex<double>>& rightPrecondition(
    const IPreconditioner* preconditioner, std::vector<std::complex<double>>& input,
    std::vector<std::complex<double>>& scratch) {
    if (!preconditioner) return input;
    preconditioner->apply(input, scratch);
    if (scratch.size() != input.size()) {
        throw std::runtime_error("Right preconditioner returned an incompatible vector dimension");
    }
    return scratch;
}

}  // namespace fem::linalg::detail
