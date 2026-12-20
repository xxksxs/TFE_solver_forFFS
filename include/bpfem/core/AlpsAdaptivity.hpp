#pragma once

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

namespace fem {
struct AlpsAdaptivity {
    bool fitPorts = false;
    bool selectEigen = false;
    bool responseGuard = false;
    double conditionLimit = 1.e12;
    int degreeCap = 21;
    double sTolerance = 1.e-7;
    bool enabled() const { return fitPorts || selectEigen; }
};

struct AlpsPortReport {
    int degree = 0;
    double limit = 0., maxRelativeError = 0.;
    std::string stop;
    std::vector<double> conditions;
    std::vector<std::vector<double>> coefficients;
};
struct AlpsBandReport {
    struct Pair {
        double real, imag, lambdaReal, lambdaImag, residual;
        bool inBand, selected;
    };
    struct Check {
        int step, size, inBand;
        double sChange;
        bool stable;
    };
    int eigenCount = 0, background = 0;
    double sTolerance = 0., selectionError = -1., onlineError = 0.;
    bool accepted = false, responseGuard = false;
    int edgeOverlapCount = 0;
    std::string status;
    std::vector<Pair> pairs;
    std::vector<Check> history;
    // Candidate re-projection, before optional fallback. These counts exclude
    // the final online sweep. Indices identify output channels, starting at 1.
    std::optional<double> preflightError, firstMismatchFrequencyHz;
    std::optional<std::size_t> firstMismatchResponse, firstMismatchIncident;
    std::size_t preflightFactorizationCount = 0, preflightRhsSolveCount = 0;
};
}  // namespace fem
