#pragma once

#include "bpfem/core/Types.hpp"
#include "bpfem/core/RunProfile.hpp"

#include <cstdint>
#include <filesystem>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace fem {

struct RunEnvironment;
struct Options;

// Per-phase timing + memory record for the structured JSON sidecar. Mirrors
// what Logger::summary() prints, but in a machine-readable form so CI / the
// post-processor exe can parse runs without grepping text logs.
struct PhaseSummary {
    std::string name;
    double elapsedSec = 0.0;
    double endCurrentMb = 0.0;
    double endPeakMb = 0.0;
};

// Per-frequency-point stats: assemble + linear-solve sub-step timing in
// addition to S parameters. Populated by Application's sweep loop wrapper.
struct FrequencyStat {
    double frequencyHz = 0.0;
    double assembleSec = 0.0;
    double solveSec = 0.0;
    double residual = 0.0;
    double absoluteResidual = 0.0;
    std::string linearSolveStatus;
    int iterations = 0;
    // Linear statistics can be recorded before S extraction. An unavailable
    // measurement serializes as null, not the physical value 0 dB.
    double s11Db = std::numeric_limits<double>::quiet_NaN();
    double s21Db = std::numeric_limits<double>::quiet_NaN();
};

struct SMatrixPortReport {
    int aedtPortId;
    std::string name;
    int faceId;
    double cutoffHz;
    std::optional<double> lumpedResistanceOhm;
    bool polarityAligned = false;
    double deembedDistanceMeters = 0.0;
    std::optional<double> targetReferenceOhm;
};

struct MatrixFieldReport {
    int incidentChannel;
    double frequencyHz;
    std::string relativePath;
};

struct InputPortLine {
    int startEdgeId;
    int endEdgeId;
    Vec3 startMeters;
    Vec3 endMeters;
};

struct InputPairingReport {
    std::string manifestSha256;
    std::string design;
    std::string variation;
    std::string setup;
    std::string sweep;
    double startHz;
    double endHz;
    std::map<int, InputPortLine> portLines;
};

struct ProblemSize {
    std::size_t meshPoints, activeTetrahedra, surfaceTriangles, geometricEdges;
    std::size_t nedelecDofs, localDofs, ports;
    int fieldOutputOrder;
};

// Aggregate run report. Built incrementally over the run, then dumped to
// `<outDir>/run.json` near the end. Kept hand-written (no third-party JSON
// dep) -- the format is small enough.
struct RunReport {
    int schema = 3;
    std::string status = "fatal";
    std::string solverVersion;
    std::string buildString;
    std::string runtimeString;
    std::string hostName;
    std::string osDescription;
    std::string cpuDescription;
    std::string memoryDescription;
    std::string commandLine;
    std::string workingDirectory;
    std::string sweepStrategyName;
    std::string linearSolverBackend;
    std::string effectivePreconditioner; // Empty until the factory succeeds.
    std::string outputDirectory;
    std::string aedtSha256;
    std::string meshSha256;
    std::optional<InputPairingReport> inputPairing;
    std::string executableSha256;
    std::string sParametersSha256;
    std::string sMatrixSha256;
    std::string sMatrixPortsSha256;
    std::string sMatrixCalibratedSha256;
    std::string vfTrainingMatrixSha256;
    std::string vfValidationMatrixSha256;
    std::string vfProbeMatrixSha256;
    std::string vfDiagnosticsSha256;
    std::vector<std::pair<std::string, std::string>> vfExperimentHashes;
    std::vector<SMatrixPortReport> sMatrixPorts;
    std::vector<MatrixFieldReport> matrixFields;
    bool legacyLastField = false;
    int mklMaxThreads = 0;
    int mklPardisoMaxThreads = 0;
    std::string ompNumThreads;

    // Mirrors Options. Stringified to keep the JSON writer trivial; CI can
    // still grep / regex over these.
    std::vector<std::pair<std::string, std::string>> options;

    std::vector<PhaseSummary> phases;
    std::vector<FrequencyStat> sweep;

    double totalElapsedSec = 0.0;
    double peakMemoryMb = 0.0;

    double offlineBuildSec = 0.0;
    double portLinearizationSec = 0.0;
    double lanczosOperatorSec = 0.0;
    double poleDecompositionSec = 0.0;
    double orthogonalizationSec = 0.0;
    double romProjectionSec = 0.0;
    double onlineSweepSec = 0.0;

    std::uint64_t symbolicAnalysisCount = 0;
    std::uint64_t numericFactorizationCount = 0;
    std::uint64_t factorizedRhsSolveCount = 0;
    std::uint64_t factorizedSolveCallCount = 0;
    std::uint64_t batchRhsMax = 0;
    std::uint64_t estimatedSolverPeakKiB = 0;
    double symbolicAnalysisSec = 0.0;
    double numericFactorizationSec = 0.0;
    double factorizedRhsSolveSec = 0.0;
    RunProfile profile;
    std::optional<ProblemSize> problem;
    std::vector<std::string> arguments;
    std::map<std::string, std::string> threadEnvironment;
    std::map<std::string, std::string> sidecarHashes;
    std::vector<std::pair<double, std::string>> legacyFields; // actual Hz and relative path
};

// Populate the report's environment / options sections from a captured
// RunEnvironment plus the parsed Options. Does not touch phases / sweep.
void fillReportFromEnvironment(RunReport& report, const RunEnvironment& env, const Options& options);
void captureRunInputs(RunReport& report, const Options& options, const char* executable);
void captureInputPairing(RunReport& report, const Options& options);
void captureCalibratedMatrixRunOutput(RunReport& report, const std::filesystem::path& matrix);
void captureVfRunOutputs(RunReport& report, const std::filesystem::path& directory, bool hasValidation,
                         const std::string& diagnosticMode);
void verifyRunInputs(const RunReport& report, const Options& options);
void captureRunSidecars(RunReport& report, const std::filesystem::path& directory);
void captureRunOutputs(RunReport& report, const std::filesystem::path& sParameters);
void captureMatrixRunOutputs(RunReport& report, const std::filesystem::path& matrix,
                             const std::filesystem::path& portTable);
bool writeSMatrixPortTable(const std::filesystem::path& path,
                           const std::vector<SMatrixPortReport>& ports);

// Write the report to disk. Returns true on success. Hand-rolled JSON; no
// schema validation.
bool writeRunReport(const std::filesystem::path& path, const RunReport& report);

// Write a compact timing/memory report intended for algorithm comparisons.
// This duplicates only the metrics most useful for comparing direct / ALPS /
// AWE-family runs, while run.json remains the full run sidecar.
bool writeTimingReport(const std::filesystem::path& path, const RunReport& report);

}  // namespace fem
