#pragma once

#include <cstddef>
#include <utility>

namespace fem::detail {

// Upper-triangle packed index for an n x n symmetric matrix:
//   (a, b) with a <= b -> a * (2*n - a - 1) / 2 + b
// Storage size = n*(n+1)/2. Shared by volume and modal element assembly.
inline std::size_t upperTriIndex(int a, int b, int n) {
    if (a > b) {
        std::swap(a, b);
    }
    return static_cast<std::size_t>(a) * static_cast<std::size_t>(2 * n - a - 1) / 2u
         + static_cast<std::size_t>(b);
}

}  // namespace fem::detail
