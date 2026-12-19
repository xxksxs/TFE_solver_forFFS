#pragma once

#include "bpfem/linalg/FactorizedSolveSession.hpp"
#include "bpfem/sweep/mgawe/MgaweSweep.hpp"

namespace fem::sweep::mgawe {

using Series = fastsweep::PolynomialPortMomentBuilder::PortTaylorSeries;
using Vector = std::vector<std::complex<double>>;
using Basis = std::vector<Vector>;
using Affine = FEMAssembler::AffineSystem;

std::vector<double> lobattoPowers(const std::vector<double>& samples, int degree);
std::vector<double> shiftPowers(const std::vector<double>& powers, double xi, int count);

Series interpolateBand(const ProjectDefinition& project, const PortModeSolver& modes,
                       const Affine& affine, const std::vector<double>& grid,
                       const std::vector<double>& expansions, const MgaweOptions& options,
                       std::optional<std::size_t> unitIncident = std::nullopt);

Series localPolynomial(const Series& band, double expansionHz, int order);

void correctConstant(SparseMatrix& matrix, Vector& rhs, const Series& local,
                     const Affine& affine, const PortModeSolver& modes, const fastsweep::SparsePortVectors& ports);

Basis residualBasis(const Affine& affine, const Series& local, const fastsweep::SparsePortVectors& ports,
                    const SparseMatrix& a0, const Vector& b0, int order,
                    linalg::FactorizedSolveSession& session, double tolerance,
                    double& orthogonalizationSec);

}  // namespace fem::sweep::mgawe
