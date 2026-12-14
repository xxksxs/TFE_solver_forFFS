#pragma once

#include "bpfem/core/Types.hpp"

namespace fem::fastsweep {

struct VectorFittingOptions;

struct VectorFitRank {
    std::size_t rank = 0;
    std::size_t columns = 0;
};

struct VectorFitModel {
    // Stable poles in the normalized Laplace coordinate s = j*f/frequencyScaleHz().
    std::vector<std::complex<double>> poles;
    int iterations = 0;
    bool converged = false;
    VectorFitRank denominatorRank;  // System used for the last pole relocation.
    VectorFitRank residueRank;      // Final fixed-pole system.

    double frequencyScaleHz() const { return frequencyScaleHz_; }
    const std::vector<double>& directTerms() const { return direct_; }
    const std::vector<std::complex<double>>& residues() const { return residues_; }

    // The exact real-constant path needs neither least-squares system.
    bool hasFullNumericalRank() const;

    // Returns the complete matrix in SParameterMatrixPoint's column-major order.
    std::vector<std::complex<double>> evaluate(double frequencyHz) const;

private:
    double frequencyScaleHz_ = 0.0;
    std::vector<double> direct_;
    std::vector<std::complex<double>> residues_;  // Pole-major, then matrix entry.

    friend VectorFitModel fitVector(const std::vector<SParameterMatrixPoint>&,
                                    const VectorFittingOptions&,
                                    const std::vector<std::vector<std::complex<double>>>&, double);
};

}  // namespace fem::fastsweep
