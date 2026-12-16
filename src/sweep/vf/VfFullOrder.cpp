#include "VfOperations.hpp"
#include "bpfem/sweep/FullOrderPortSampler.hpp"

#include <array>
#include <map>
#include <stdexcept>
#include <utility>

namespace fem::sweep::vf {

SweepResult runFullOrderDiagnostic(const std::vector<double>& frequencies, const SweepContext& ctx,
                                   const std::string& mode) {
    constexpr std::array<double, 3> steps{20e6, 10e6, 5e6};
    const bool derivatives = mode == "derivative";
    std::map<double, bool> requested;
    for (const double f : frequencies) requested.emplace(f, derivatives);
    if (derivatives) {
        for (const double f : frequencies) {
            for (const double h : steps) {
                requested.try_emplace(f - h, false);
                requested.try_emplace(f + h, false);
            }
        }
    }
    std::vector<double> allFrequencies;
    for (const auto& entry : requested) allFrequencies.push_back(entry.first);
    ctx.extractor.validateMatrixPorts(allFrequencies);
    for (const double f : allFrequencies) {
        if (f < ctx.project.sweep.startHz || f > ctx.project.sweep.endHz
            || (derivatives && !fullOrderMatrixDerivativeEligible(ctx, f))) {
            throw std::invalid_argument("VF diagnostic sample is outside the sweep band or inside the cutoff guard");
        }
    }

    const auto start = Clock::now();
    std::map<double, FullOrderMatrixSample> samples;
    const auto ports = ctx.project.ports.size();
    for (const auto& [f, slope] : requested) {
        auto sample = solveFullOrderMatrixSample(ctx, f, {}, slope);
        if (slope && sample.dSdfPerHz.empty()) {
            throw std::runtime_error("VF diagnostic did not produce a finite frequency derivative");
        }
        samples.emplace(f, std::move(sample));
    }
    SweepResult result;
    result.offlineBuildSec = elapsed(start);
    result.lastFrequencyHz = frequencies.back();
    for (const double f : frequencies) {
        const auto& sample = samples.at(f);
        result.matrixPoints.push_back(sample.point);
        if (ctx.onFrequencyStat) ctx.onFrequencyStat(f, sample.assembleSec, sample.solveSec, sample.worst);
    }
    const auto sink = ctx.output();
    sink->fullOrder(samples, frequencies, steps, ports, derivatives);
    fastsweep::FastSweepDiagnostics diagnostics;
    diagnostics.algorithm = "vf";
    diagnostics.model = derivatives ? "full_order_frequency_derivative" : "full_order_frequency_reference";
    sink->diagnostics(diagnostics);
    return result;
}

}  // namespace fem::sweep::vf
