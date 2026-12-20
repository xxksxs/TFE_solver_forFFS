#pragma once

#include "bpfem/core/Logger.hpp"
#include "bpfem/core/SweepOutputSink.hpp"
#include "bpfem/core/Types.hpp"
#include "bpfem/fem/FEMAssembler.hpp"
#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/linalg/ISparseSolver.hpp"
#include "bpfem/post/ResultExtractor.hpp"

#include <complex>
#include <cstddef>
#include <filesystem>
#include <functional>
#include <vector>

namespace fem::sweep {

// SweepModel borrows the model. SweepContext adds per-call options, callbacks and output handles.
//
// solver 是应用层选定的线性求解后端。ALPS 与 AWE-family 通过能力接口
// 在离线阶段复用展开点分解，迭代后端则自动回退到普通 solve。
struct SweepModel {
    const ProjectDefinition& project;
    const FEMAssembler& assembler;
    const PortModeSolver& portModeSolver;
    const ResultExtractor& extractor;
};

struct SweepContext : SweepModel {
    linalg::ISparseSolver& solver;
    Logger& log;
    std::filesystem::path outputDirectory;

    // Per-frequency callback invoked by direct-style strategies after a
    // successful solve. Fast-sweep ROM strategies usually ignore it and only
    // publish SweepResult::lastEdgeDofs for field_last.vtu, avoiding one
    // reconstructed full-space field per frequency. Default empty closure =
    // no field output.
    using FieldSink = std::function<void(double frequencyHz,
                                         const std::vector<std::complex<double>>& edgeDofs)>;
    FieldSink onFieldSolved;

    // Direct and VF report actual full-order solves here. VF samples need
    // not coincide with output points. ROM-only evaluations are not solves.
    using ProgressSink = std::function<void(double frequencyHz,
                                            double assembleSec,
                                            double solveSec,
                                            const SolveResult& result)>;
    ProgressSink onFrequencyStat;

    // Linear-solver tolerance / iteration budget forwarded by Application.
    // Direct backends check the original residual against linearTolerance.
    // Only iterative solvers use linearMaxIterations.
    int linearMaxIterations = 400;
    double linearTolerance = 1.0e-7;
    bool fullSMatrix = false;

    // Matrix fields are selected by zero-based incident channel and frequency in Hz.
    std::function<void(std::size_t, double, const std::vector<std::complex<double>>&)> onMatrixFieldSolved;
    std::function<bool(std::size_t, double)> wantsMatrixField;
    bool modalTfe = false;

    // An injected sink supersedes outputDirectory. Fields still stream separately
    // through the per-frequency callbacks above, never through a retained queue.
    std::shared_ptr<const SweepOutputSink> outputSink;
    bool hasOutput() const { return outputSink || !outputDirectory.empty(); }
    std::shared_ptr<const SweepOutputSink> output() const {
        return outputSink ? outputSink : directoryOutput(outputDirectory);
    }

    // Explicit modal MGAWE can release its last expansion factors before
    // the online phase when the CLI owns the backend. Other strategies
    // manage their own factors independently of this option.
    bool releaseAfterLastFullOrderSolve = false;
};

// Output of a sweep run.
//
// `lastEdgeDofs` is populated when a strategy can provide a representative
// final full-space field so Application can write `field_last.vtu`.
struct SweepResult {
    std::vector<SParameterPoint> points;
    std::vector<std::complex<double>> lastEdgeDofs;
    double lastFrequencyHz = 0.0;

    // Fast-sweep 的细粒度性能统计；direct 等策略可保持为零。
    double offlineBuildSec = 0.0;
    double portLinearizationSec = 0.0;
    double lanczosOperatorSec = 0.0;
    double poleDecompositionSec = 0.0;
    double orthogonalizationSec = 0.0;
    double romProjectionSec = 0.0;
    double onlineSweepSec = 0.0;
    std::vector<SParameterMatrixPoint> matrixPoints;
    // Adaptive VF may complete with no controls. Remember actual samples so a
    // lost probe file cannot be mistaken for that valid zero-control case.
    std::size_t vfProbeSamples = 0;
};

// Direct and reduced strategies share the output grid and callbacks.
// Each strategy owns its choice of full-order samples, projection and stopping rule.
class ISweepStrategy {
public:
    virtual ~ISweepStrategy() = default;

    // Return points (legacy) or matrixPoints on the requested grid in
    // the same order. Internal adaptive samples do not change the grid.
    virtual SweepResult run(const std::vector<double>& frequencies,
                            const SweepContext& ctx) = 0;

    virtual const char* name() const = 0;
};

}  // namespace fem::sweep
