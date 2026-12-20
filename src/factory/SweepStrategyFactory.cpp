#include "bpfem/factory/SweepStrategyFactory.hpp"
#include "bpfem/core/SweepNames.hpp"

#include "bpfem/sweep/alps/AlpsSweep.hpp"
#include "bpfem/sweep/awe/AweSweep.hpp"
#include "bpfem/sweep/direct/DirectSweep.hpp"
#include "bpfem/sweep/gawe/GaweSweep.hpp"
#include "bpfem/sweep/mgawe/MgaweSweep.hpp"
#include "bpfem/sweep/vf/VfSweep.hpp"
#include "bpfem/sweep/wcawe/WcaweSweep.hpp"

#include <utility>

namespace fem::factory {
namespace {

// Standalone ROM objects retain model references for buildOffline/evaluate.
// A factory-created strategy can be reused, but each run owns a fresh ROM.
template<class Algorithm, class Settings>
class PerModelSweep final : public sweep::ISweepStrategy {
public:
    PerModelSweep(const char* label, Settings settings) : label_(label), settings_(std::move(settings)) {}

    const char* name() const override { return label_; }

    sweep::SweepResult run(const std::vector<double>& frequencies, const sweep::SweepContext& ctx) override {
        Algorithm algorithm(ctx.project, ctx.assembler, ctx.portModeSolver, settings_);
        return algorithm.run(frequencies, ctx);
    }

private:
    const char* label_;
    Settings settings_;
};

}  // namespace

std::unique_ptr<sweep::ISweepStrategy> makeSweepStrategy(const Options& options) {
    const auto* label = namesFor(options.sweepStrategy).option;
    switch (options.sweepStrategy) {
        case SweepStrategy::Alps: {
            sweep::AlpsOptions alpsOpts;
            alpsOpts.order = options.alpsOrder;
            alpsOpts.selectedRitz = options.alpsModel == "ritz";
            alpsOpts.fullProjection = options.alpsModel == "block" || alpsOpts.selectedRitz;
            alpsOpts.projectedPade = options.alpsModel == "projected";
            alpsOpts.adaptiveEigen = options.alpsAdaptive;
            alpsOpts.adapt = options.alpsAdapt;
            alpsOpts.reportedTrueResidualTolerance = options.reportedTrueResidualTolerance;
            alpsOpts.expansionFrequencyHz = options.alpsExpansionFrequencyHz;
            return std::make_unique<PerModelSweep<sweep::AlpsSweep, sweep::AlpsOptions>>(label, std::move(alpsOpts));
        }
        case SweepStrategy::Awe: {
            sweep::AweOptions aweOpts;
            aweOpts.order = options.aweOrder;
            aweOpts.fieldPade = options.aweFieldPade;
            aweOpts.expansionFrequencyHz = options.aweExpansionFrequencyHz;
            return std::make_unique<PerModelSweep<sweep::AweSweep, sweep::AweOptions>>(label, std::move(aweOpts));
        }
        case SweepStrategy::Gawe: {
            sweep::GaweOptions gaweOpts;
            gaweOpts.order = options.gaweOrder;
            gaweOpts.expansionFrequencyHz = options.gaweExpansionFrequencyHz;
            gaweOpts.dropTolerance = options.gaweDropTolerance;
            return std::make_unique<PerModelSweep<sweep::GaweSweep, sweep::GaweOptions>>(label, std::move(gaweOpts));
        }
        case SweepStrategy::Mgawe: {
            sweep::MgaweOptions mgaweOpts;
            mgaweOpts.expansionPointCount = options.mgawePointCount;
            mgaweOpts.localOrder = options.mgaweOrder;
            mgaweOpts.adaptive = options.mgaweAdaptive || options.mgaweAdaptiveTrueResidual;
            mgaweOpts.adaptiveTrueResidual = options.mgaweAdaptiveTrueResidual;
            mgaweOpts.trueResidualTolerance = options.mgaweTrueResidualTolerance;
            mgaweOpts.reportedTrueResidualTolerance = options.reportedTrueResidualTolerance;
            mgaweOpts.useLastPolynomial = options.mgawe2001;
            mgaweOpts.chebyshev = options.mgaweModel != "taylor";
            mgaweOpts.residualMoments = options.mgaweModel == "residual" || options.mgaweModel == "paper";
            mgaweOpts.hermitianProjection = options.mgaweModel == "paper";
            mgaweOpts.matrixDegree = options.mgaweMatrixDegree;
            mgaweOpts.rhsDegree = options.mgaweRhsDegree;
            mgaweOpts.expansions = options.mgaweExpansions;
            mgaweOpts.polynomialProjection = true;
            mgaweOpts.dropTolerance = options.mgaweDropTolerance;
            return std::make_unique<PerModelSweep<sweep::MgaweSweep, sweep::MgaweOptions>>(label, std::move(mgaweOpts));
        }
        case SweepStrategy::Wcawe: {
            sweep::WcaweOptions wcaweOpts;
            wcaweOpts.order = options.wcaweOrder;
            wcaweOpts.checkMoments = options.wcaweCheckMoments;
            wcaweOpts.residualDiagnostics = options.wcaweResidualDiagnostics;
            wcaweOpts.reportedTrueResidualTolerance = options.reportedTrueResidualTolerance;
            wcaweOpts.dropTolerance = options.wcaweDropTolerance;
            return std::make_unique<PerModelSweep<sweep::WcaweSweep, sweep::WcaweOptions>>(label, std::move(wcaweOpts));
        }
        case SweepStrategy::Vf: {
            sweep::VfOptions vf;
            vf.fit.poleCount = options.vfPoleCount;
            vf.fit.maxIterations = options.vfMaxIterations;
            vf.trainingPoints = options.vfTrainingPoints;
            vf.validationPoints = options.vfValidationPoints;
            if (options.vfSampling == "adaptive") vf.samplingMode = sweep::VfSamplingMode::Adaptive;
            if (options.vfSampling == "adaptive-probe") vf.samplingMode = sweep::VfSamplingMode::AdaptiveProbe;
            vf.probe = {options.vfSeedCount, options.vfChebyshevSeeds, options.vfMaxGapHz, options.vfSolveBudget};
            vf.diagnostic = options.vfDiagnostic;
            vf.slopeMode = options.vfSlope;
            vf.absoluteTolerance = options.vfAbsoluteTolerance;
            vf.relativeTolerance = options.vfRelativeTolerance;
            return std::make_unique<sweep::VfSweep>(vf);
        }
        case SweepStrategy::Direct:
            // DirectSweep is parameterless; per-frequency assemble + solve
            // is driven entirely by SweepContext at run() time.
            return std::make_unique<sweep::DirectSweep>();
    }
    throw std::invalid_argument("Unsupported sweep strategy");
}

}  // namespace fem::factory
