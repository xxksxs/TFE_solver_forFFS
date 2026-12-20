#pragma once

#include <cstddef>
#include <utility>
#include <vector>

namespace fem::port_eigen {

// Private dense kernels used by the portable numerical port solver.
using Matrix = std::vector<std::vector<double>>;
Matrix cholesky(const Matrix& mass);
std::size_t jacobiRotationLimit(std::size_t n);
std::pair<std::vector<double>, Matrix> jacobiEigen(Matrix a, std::size_t maxIterations);

}  // namespace fem::port_eigen
