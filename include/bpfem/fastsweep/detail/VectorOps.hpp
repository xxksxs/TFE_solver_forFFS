#pragma once

#include "bpfem/fastsweep/LinearAlgebra.hpp"

#include <algorithm>
#include <stdexcept>

#ifdef BPFEM_USE_MKL
#include <mkl_cblas.h>
#include <limits>
#endif

namespace fem::fastsweep::vectors {

using Vector = std::vector<Complex>;

// These full-order operands must have equal lengths. Keep the scalar kernels for
// small systems and for dimensions outside the configured BLAS integer ABI.
#ifdef BPFEM_USE_MKL
inline bool useBlas(std::size_t n) {
    return n >= 4096 && n <= static_cast<std::size_t>((std::numeric_limits<MKL_INT>::max)());
}
#endif

inline Complex hermitian(const Vector& v, const Vector& x) {
    if (v.size() != x.size()) throw std::invalid_argument("Hermitian product dimension mismatch");
#ifdef BPFEM_USE_MKL
    if (useBlas(v.size())) {
        Complex result;
        cblas_zdotc_sub(static_cast<MKL_INT>(v.size()), v.data(), 1, x.data(), 1, &result);
        return result;
    }
#endif
    return hdot(v, x);
}

inline Complex project(const Vector& v, const Vector& x) {
    if (v.size() != x.size()) throw std::invalid_argument("Transpose product dimension mismatch");
#ifdef BPFEM_USE_MKL
    if (useBlas(v.size())) {
        Complex result;
        cblas_zdotu_sub(static_cast<MKL_INT>(v.size()), v.data(), 1, x.data(), 1, &result);
        return result;
    }
#endif
    return bilinear(v, x);
}

// Each MGS update must complete before the next inner product is evaluated.
template<bool Subtract>
inline void accumulate(Vector& y, Complex coefficient, const Vector& x) {
    if (x.size() != y.size()) throw std::invalid_argument("Vector update dimension mismatch");
#ifdef BPFEM_USE_MKL
    if (useBlas(x.size())) {
        const auto alpha = Subtract ? -coefficient : coefficient;
        cblas_zaxpy(static_cast<MKL_INT>(x.size()), &alpha, x.data(), 1, y.data(), 1);
        return;
    }
#endif
    for (std::size_t row = 0; row < y.size(); ++row) {
        if constexpr (Subtract) y[row] -= coefficient * x[row];
        else y[row] += coefficient * x[row];
    }
}

inline double modifiedGramSchmidt(Vector& w, const std::vector<Vector>& basis, int passes = 2) {
    for (int pass = 0; pass < std::max(1, passes); ++pass) {
        for (const auto& v : basis) {
            accumulate<true>(w, hermitian(v, w), v);
        }
    }
    return norm2(w);
}

}  // namespace fem::fastsweep::vectors
