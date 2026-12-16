#pragma once

#include "bpfem/fastsweep/FastSweepDiagnostics.hpp"
#include "bpfem/sweep/vf/VfSweep.hpp"
#include "bpfem/sweep/vf/VfValidation.hpp"

#include <chrono>
#include <optional>
#include <string>
#include <vector>

namespace fem::sweep::vf {

using Clock = std::chrono::steady_clock;

inline double elapsed(Clock::time_point start) {
    return std::chrono::duration<double>(Clock::now() - start).count();
}

void requireDistinctFrequencies(const std::vector<double>& frequencies);
std::vector<double> trainingGrid(double low, double high, std::size_t count);
std::vector<double> validationGrid(double low, double high, std::size_t intervals, std::size_t count);
double nextTrainingFrequency(const fastsweep::VectorFitDiagnostics& fit,
                             const fastsweep::VectorFitModel& current,
                             const std::optional<fastsweep::VectorFitModel>& previous);
void recordModel(fastsweep::FastSweepDiagnostics& diagnostics, const fastsweep::VectorFitModel& model);

SweepResult runFullOrderDiagnostic(const std::vector<double>& frequencies, const SweepContext& ctx,
                                   const std::string& mode);
SweepResult runAdaptiveProbeSweep(const std::vector<double>& frequencies, const SweepContext& ctx,
                                  const VfOptions& options, const char* algorithm);

}  // namespace fem::sweep::vf
