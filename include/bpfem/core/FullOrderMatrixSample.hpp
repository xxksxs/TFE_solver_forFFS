#pragma once

#include "bpfem/core/Types.hpp"

namespace fem::sweep {

struct FullOrderMatrixSample {
    SParameterMatrixPoint point;
    SolveResult worst;
    double assembleSec = 0.0;
    double solveSec = 0.0;
    std::vector<std::complex<double>> dSdfPerHz;
    std::string derivativeStatus;
    double derivativeSec = 0.0;
};

}  // namespace fem::sweep
