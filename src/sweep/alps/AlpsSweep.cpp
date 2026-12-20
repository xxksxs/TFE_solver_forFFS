#include "bpfem/sweep/alps/AlpsSweep.hpp"

#include "AlpsSupport.hpp"
#include "bpfem/core/Constants.hpp"
#include "bpfem/fastsweep/PolynomialPortMomentBuilder.hpp"
#include "bpfem/fastsweep/PortModeUtilities.hpp"
#include "bpfem/post/ResultExtractor.hpp"

#include <algorithm>
#include <chrono>
#include <limits>
#include <stdexcept>
#include <utility>

namespace fem::sweep {

// 保存依赖引用；大规模矩阵直到 run/buildOffline 时才装配。
AlpsSweep::AlpsSweep(const ProjectDefinition& project,
                     const FEMAssembler& assembler,
                     const PortModeSolver& portModeSolver,
                     AlpsOptions options)
    : project_(project), assembler_(assembler), portModeSolver_(portModeSolver), options_(options) {
    // Only the bilateral Padé path counts two independent q-column models.
    if (!projected() && options_.order > (std::numeric_limits<int>::max)() / 2) {
        throw std::overflow_error("ALPS: two-channel Pade column count exceeds the index range");
    }
}

// Build either the frequency-dependent projection or the bilateral P1 model.
SweepResult AlpsSweep::run(const std::vector<double>& frequencies, const SweepContext& ctx) {
    const auto offlineStarted = std::chrono::steady_clock::now();
    resetModel();
    if (options_.adapt.enabled() && !(ctx.fullSMatrix && ctx.modalTfe))
        throw std::invalid_argument("Adaptive ALPS requires modal TFE matrix output");
    if (ctx.fullSMatrix) {
        if (!options_.fullProjection || options_.projectedPade || options_.selectedRitz || options_.adaptiveEigen) {
            throw std::invalid_argument("ALPS S matrix requires the fixed block model");
        }
        return runMatrix(frequencies, ctx);
    }
    if (ctx.modalTfe) throw std::invalid_argument("Modal TFE ALPS requires an S matrix");
    if (projected() && frequencies.empty()) {
        throw std::invalid_argument("ALPS projection requires a nonempty legacy two-port sweep");
    }
    prepareAffineModel();
    expansionFrequencyHz_ = options_.expansionFrequencyHz > 0.0
        ? options_.expansionFrequencyHz
        : (frequencies.empty() ? 0.5 * (project_.sweep.startHz + project_.sweep.endHz)
                               : 0.5 * (frequencies.front() + frequencies.back()));
    const int localOrder = std::max(1, options_.order);
    ctx.log.info(options_.selectedRitz ? "ALPS model: in-band converged Ritz vectors with full-frequency projection"
        : options_.fullProjection ? "ALPS model: symmetric block Lanczos with full-frequency projection"
        : options_.projectedPade ? "ALPS model: input Pade right basis with full-frequency projection"
        : "ALPS model: standard single-point two-sided Lanczos-Pade with P1 port linearization");
    ctx.log.info((options_.fullProjection ? "ALPS block step limit: " : "ALPS scalar Padé order: ")
                 + std::to_string(localOrder));
    ctx.log.info("ALPS expansion frequency: "
                 + std::to_string(expansionFrequencyHz_ / 1.0e9) + " GHz");

    linalg::SolverConfig solverCfg;
    solverCfg.maxIterations = ctx.linearMaxIterations;
    solverCfg.tolerance = ctx.linearTolerance;
    if (projected()) {
        const auto ends = std::minmax_element(frequencies.begin(), frequencies.end());
        buildPrepared(*ends.first, *ends.second, ctx.solver, solverCfg, &ctx.log);
        ctx.log.info("ALPS termination: " + pencil_.reason + ", converged Ritz values: "
                     + std::to_string(pencil_.converged));
    } else {
        buildPrepared(expansionFrequencyHz_, expansionFrequencyHz_, ctx.solver, solverCfg, &ctx.log);
    }
    const double offlineBuildSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - offlineStarted).count();
    ctx.log.info((projected() ? "ALPS shared projected dimension: " : "ALPS total input Padé dimension: ")
                 + std::to_string(romDim_));
    ctx.log.info("ALPS retained Lanczos columns: " + std::to_string(retainedColumns_));
    ctx.log.info("ALPS deflated Lanczos columns: " + std::to_string(deflatedColumns_));

    SweepResult out;
    out.offlineBuildSec = offlineBuildSec;
    out.portLinearizationSec = portLinearizationSec_;
    out.lanczosOperatorSec = lanczosOperatorSec_;
    out.poleDecompositionSec = poleDecompositionSec_;
    out.orthogonalizationSec = orthogonalizationSec_;
    out.romProjectionSec = romProjectionSec_;
    out.points.reserve(frequencies.size());
    const auto onlineStarted = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < frequencies.size(); ++i) {
        const double frequencyHz = frequencies[i];
        if (i == 0 || (i + 1) % 50 == 0 || i + 1 == frequencies.size()) {
            ctx.log.info("ALPS evaluating point " + std::to_string(i + 1) + "/"
                         + std::to_string(frequencies.size()) + " @ "
                         + std::to_string(frequencyHz / 1.0e9) + " GHz");
        }
        out.points.push_back(evaluate(frequencyHz));
        out.lastFrequencyHz = frequencyHz;
    }
    out.onlineSweepSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - onlineStarted).count();
    if (!frequencies.empty()) {
        out.lastEdgeDofs = reconstructField(frequencies.back());
    }
    if (ctx.hasOutput()) writeDiagnostics(frequencies, out, ctx);
    return out;
}

void AlpsSweep::resetModel() {
    ready_ = false;
    projection_ = {};
    pencil_ = {};
    localModels_.clear();
    portVectors_.clear();
    affine_.reset();
    expansionFrequencyHz_ = 0.0;
    retainedColumns_ = 0;
    deflatedColumns_ = 0;
    romDim_ = 0;
    portLinearizationSec_ = 0.0;
    lanczosOperatorSec_ = 0.0;
    orthogonalizationSec_ = 0.0;
    poleDecompositionSec_ = 0.0;
    romProjectionSec_ = 0.0;
    backsolves_ = {};
}

// 装配公共仿射数据，并找出用于 S11/S21 的主导虚拟端口。
void AlpsSweep::prepareAffineModel(bool matrix) {
    if ((options_.fullProjection && options_.projectedPade)
        || ((options_.adaptiveEigen || options_.selectedRitz) && !options_.fullProjection)) {
        throw std::invalid_argument("ALPS incompatible projection and adaptive options");
    }
    numProjectPorts_ = static_cast<int>(project_.ports.size());
    if (!matrix && numProjectPorts_ < 2) {
        throw std::runtime_error("AlpsSweep: at least two ports are required for S11/S21");
    }
    affine_ = std::make_shared<FEMAssembler::AffineSystem>(assembler_.buildAffineSystem());
    fullDim_ = static_cast<int>(affine_->K.size());
    numVirtualPorts_ = static_cast<int>(affine_->portCoupling.size());
    if (numVirtualPorts_ == 0) {
        throw std::runtime_error("AlpsSweep: AffineSystem produced zero port entries");
    }
    if (!affine_->lossless) {
        throw std::runtime_error(
            "AlpsSweep: lossy materials are not supported; use --sweep direct");
    }
    if (matrix) {
        if (numProjectPorts_ != numVirtualPorts_) {
            throw std::invalid_argument("ALPS numerical S matrix requires one mode per port");
        }
        return;
    }
    portVectors_ = fastsweep::PolynomialPortMomentBuilder::buildPortVectors(
        *affine_, affine_->K.size());
    const auto dominant = fastsweep::dominantVirtualPortsByProject(
        portModeSolver_, *affine_, numProjectPorts_);
    inputVirtualPort_ = dominant.empty() ? -1 : dominant[0];
    outputVirtualPort_ = dominant.size() < 2 ? -1 : dominant[1];
    if (inputVirtualPort_ < 0 || outputVirtualPort_ < 0) {
        throw std::runtime_error("AlpsSweep: failed to resolve dominant input/output modes");
    }
    if (projected() && (numProjectPorts_ != 2 || numVirtualPorts_ != 2 ||
        !project_.ports[0].excited || project_.ports[0].magnitudeW <= 0. ||
        project_.ports[1].excited || project_.ports[0].parameters.lumpedResistanceOhm ||
        project_.ports[1].parameters.lumpedResistanceOhm)) {
        throw std::invalid_argument("ALPS projection requires two single-mode wave ports, port 1 excited only");
    }
}

// Both run() and buildOffline() use the same projection or paired P1 reduction.
void AlpsSweep::buildPrepared(double lower, double upper, linalg::ISparseSolver& solver,
                              const linalg::SolverConfig& config, Logger* log) {
    if (projected()) {
        buildProjection(lower, upper, solver, config, log);
        ready_ = projection_.ready();
        return;
    }
    const int localOrder = std::max(1, options_.order);
    auto local = buildLocalModel(expansionFrequencyHz_, localOrder, solver, config, log);
    retainedColumns_ = local.input.dimension() + local.output.dimension();
    deflatedColumns_ = 2 * localOrder - retainedColumns_;
    romDim_ = local.input.dimension();
    localModels_.push_back(std::move(local));
    ready_ = true;
}

// 构造一个显式单展开点模型，保持测试和离线调用接口稳定。
int AlpsSweep::buildOffline(double expansionFrequencyHz,
                            linalg::ISparseSolver& solver,
                            const linalg::SolverConfig& solverConfig) {
    resetModel();
    if (options_.adapt.enabled())
        throw std::invalid_argument("Adaptive ALPS requires run() with modal TFE matrix output");
    prepareAffineModel();
    expansionFrequencyHz_ = expansionFrequencyHz;
    buildPrepared(project_.sweep.startHz, project_.sweep.endHz, solver, solverConfig, nullptr);
    return romDim_;
}

// 评估最近局部 Padé 场投影，并按端口功率归一化定义提取 S11/S21。
SParameterPoint AlpsSweep::evaluate(double frequencyHz) const {
    SParameterPoint point;
    point.frequencyHz = frequencyHz;
    if (!ready()) {
        return point;
    }
    if (projected()) return projection_.evaluate(frequencyHz);
    const auto& local = nearestModel(frequencyHz);
    const double k0 = 2.0 * pi * frequencyHz / c0;
    const double lambda = k0 * k0;
    const Complex parameter((lambda - local.lambda0) / local.lambdaScale, 0.0);
    const Complex rawInput = local.input.evaluate(parameter);
    const Complex rawOutput = local.output.evaluate(parameter);

    const PortMode& inputMode = fastsweep::virtualPortMode(
        portModeSolver_, *affine_, inputVirtualPort_);
    const PortMode& outputMode = fastsweep::virtualPortMode(
        portModeSolver_, *affine_, outputVirtualPort_);
    const double inputNormalization = powerNormalizationFactor(inputMode, frequencyHz);
    const double outputNormalization = powerNormalizationFactor(outputMode, frequencyHz);
    if (inputNormalization <= 0.0 || outputNormalization <= 0.0) {
        return point;
    }
    // Preserve the ALPS convention above: either nonpropagating port suppresses both outputs.
    return ResultExtractor(project_, portModeSolver_).extractFromPortProjections(
        frequencyHz, rawInput, rawOutput, inputNormalization, outputNormalization);
}

// 重构最近输入模型的完整场；增广状态最后一个标量不写入 VTU。
std::vector<AlpsSweep::Complex> AlpsSweep::reconstructField(double frequencyHz) const {
    if (!ready()) throw std::runtime_error("AlpsSweep: field reconstruction requires a built model");
    if (projected()) return projection_.reconstructField(frequencyHz);
    const auto& local = nearestModel(frequencyHz);
    const double k0 = 2.0 * pi * frequencyHz / c0;
    const double lambda = k0 * k0;
    const Complex parameter((lambda - local.lambda0) / local.lambdaScale, 0.0);
    return alps::fieldPart(local.input.reconstruct(parameter), static_cast<std::size_t>(fullDim_));
}

}  // namespace fem::sweep
