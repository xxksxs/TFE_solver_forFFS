#include "RunPublisher.hpp"
#include "bpfem/core/SweepNames.hpp"
#include "ModelBuilder.hpp"

#include "bpfem/core/Constants.hpp"
#include "bpfem/fem/PortModeSolver.hpp"
#include "bpfem/post/OutputWriter.hpp"
#include "bpfem/post/SMatrixCalibration.hpp"
#include "bpfem/sweep/ISweepStrategy.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <random>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace fem {
namespace {

double bytesToMb(std::size_t bytes) {
    return static_cast<double>(bytes) / (1024.0 * 1024.0);
}

std::vector<PhaseSummary> collectPhaseSummaries(const Logger& log) {
    std::vector<PhaseSummary> out;
    const auto snapshots = log.phaseSnapshots();
    out.reserve(snapshots.size());
    for (const auto& p : snapshots) {
        PhaseSummary s;
        s.name = p.name;
        s.elapsedSec = p.elapsedSec;
        s.endCurrentMb = p.endMem.currentBytes > 0 ? bytesToMb(p.endMem.currentBytes) : 0.0;
        s.endPeakMb = p.endMem.peakBytes > 0 ? bytesToMb(p.endMem.peakBytes) : 0.0;
        out.push_back(std::move(s));
    }
    return out;
}

std::filesystem::path runOutputDirectory(const std::filesystem::path& root, const Options& options) {
    return root / (std::string("result_") + namesFor(options.sweepStrategy).directory
        + (options.fullSMatrix ? "_MATRIX" : ""));
}

std::vector<SParameterMatrixPoint> transformPortReferences(const std::vector<SParameterMatrixPoint>& native,
    const ProjectDefinition& project, const PortModeSolver& modes, const std::vector<double>& modeVoltages) {
    std::vector<SParameterMatrixPoint> transformed;
    transformed.reserve(native.size());
    for (const auto& point : native) {
        const double k0 = 2.0 * pi * point.frequencyHz / c0;
        std::vector<post::SMatrixPortCalibration> planes;
        std::vector<double> nativeImpedances, targetImpedances;
        for (std::size_t i = 0; i < project.ports.size(); ++i) {
            const auto& port = project.ports[i];
            const auto& parameters = port.parameters;
            const auto& mode = modes.solve(port.faceId);
            double phase = 0.0;
            if (parameters.deembedDistanceMeters != 0.0) {
                phase = std::sqrt(mode.relativePermittivity * mode.relativePermeability
                    * (k0 * k0 - mode.effectiveCutoffWavenumberSquared()));
            }
            planes.push_back({phase, parameters.deembedDistanceMeters, 1});
            double nativeOhms = 1.0;
            if (parameters.targetReferenceOhm) {
                if (parameters.lumpedResistanceOhm) {
                    nativeOhms = *parameters.lumpedResistanceOhm;
                } else {
                    if (parameters.characteristicImpedance != "Zpv" || modeVoltages[i] == 0.0) {
                        throw std::runtime_error("Wave port AEDT ID " + std::to_string(port.id)
                            + " requires a resolved integration line and native Zpv for renormalization");
                    }
                    nativeOhms = modeVoltages[i] * modeVoltages[i]
                        / (2.0 * poyntingPowerIntegral(mode, point.frequencyHz));
                }
            }
            nativeImpedances.push_back(nativeOhms);
            targetImpedances.push_back(parameters.targetReferenceOhm.value_or(nativeOhms));
        }
        auto shifted = post::calibrateSMatrixReferencePlanes(point.values, planes);
        transformed.push_back({point.frequencyHz, post::renormalizeSMatrix(shifted, nativeImpedances, targetImpedances)});
    }
    return transformed;
}

std::filesystem::path createRunStagingDirectory(const std::filesystem::path& root) {
    std::filesystem::create_directories(root);
    std::random_device random;
    for (;;) {
        std::ostringstream id;
        id << std::hex << std::chrono::system_clock::now().time_since_epoch().count()
           << '-' << random() << '-' << random();
        const auto staging = root / (".bpfem-pending-" + id.str());
        if (std::filesystem::create_directory(staging)) {
            return staging;
        }
    }
}

void requireOutput(const std::filesystem::path& path) {
    if (!std::filesystem::is_regular_file(path) || std::filesystem::file_size(path) == 0) {
        throw std::runtime_error("Missing or empty run output: " + path.u8string());
    }
}

void publishRun(std::filesystem::path& active, const std::filesystem::path& preferred,
                RunReport& report) {
    const auto suffix = active.filename().u8string().substr(std::string(".bpfem-pending-").size());
    const auto alternate = preferred.parent_path() / (preferred.filename().u8string() + "-" + suffix);
    // A completed directory contains files, so rename cannot replace it.
    for (const auto& target : {preferred, alternate}) {
        if (std::filesystem::exists(std::filesystem::symlink_status(target))) {
            continue;
        }
        report.outputDirectory = target.u8string();
        if (!writeRunReport(active / "run.json.pending", report)) {
            throw std::runtime_error("Failed to write run.json");
        }
        std::error_code error;
        std::filesystem::rename(active, target, error);
        if (!error) {
            active = target;
            std::filesystem::rename(active / "run.json.pending", active / "run.json");
            return;
        }
        if (!std::filesystem::exists(std::filesystem::symlink_status(target))) {
            throw std::filesystem::filesystem_error("Cannot publish run directory", active, target, error);
        }
    }
    throw std::runtime_error("Cannot claim a fresh run directory under " + preferred.parent_path().u8string());
}

}  // namespace

void RunPublisher::begin(Options& options) {
    if (options.outDir.empty()) {
        throw std::runtime_error("Output directory must not be empty");
    }
    options.outDir = std::filesystem::absolute(options.outDir).lexically_normal();
    outputRoot = options.outDir;
    activeDirectory = createRunStagingDirectory(outputRoot);
    options.outDir = activeDirectory;

    // Attach the tee log file before any further info() so every line is
    // captured in run.log.
    if (!log.attachLogFile(activeDirectory / "run.log")) {
        throw std::runtime_error("Cannot open run.log in " + activeDirectory.u8string());
    }
    log.info("Output root: " + outputRoot.u8string());
    log.info("Staging directory: " + activeDirectory.u8string());
}

void RunPublisher::recordResources() {
    report.phases = collectPhaseSummaries(log);
    const auto memFinal = queryProcessMemory();
    if (memFinal.peakBytes > 0) {
        report.peakMemoryMb = bytesToMb(memFinal.peakBytes);
    }
    report.totalElapsedSec = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - runStart).count();
}

void RunPublisher::writeResults(const Options& options, const SimulationModel& model, const sweep::SweepResult& swept) {
    const auto& frequencies = model.frequencies;
    auto& sweepStats = report.sweep;
    const std::vector<SParameterPoint>& sparams = swept.points;
    const std::vector<std::complex<double>>& lastEdgeDofs = swept.lastEdgeDofs;
    const double lastFrequency = swept.lastFrequencyHz;
    requireOutput(activeDirectory / "diagnostics.json");
    if (!options.fullSMatrix && options.sweepStrategy == SweepStrategy::Wcawe) {
        requireOutput(activeDirectory / "basis_condition.csv");
    }

    if (options.fullSMatrix) {
        if (options.matrixFieldsRequested
            && report.matrixFields.size() != (options.writeAllFields ? frequencies.size() : 1)) {
            throw std::runtime_error("S-matrix sweep did not provide all requested fields");
        }
        if (swept.matrixPoints.size() != frequencies.size() || frequencies.empty()) {
            throw std::runtime_error("S-matrix sweep did not return all requested frequency points");
        }
        if (sweepStats.size() != frequencies.size() && !sweepStats.empty()) {
            throw std::runtime_error("S-matrix sweep reported incomplete frequency statistics");
        }
        const bool hasStatistics = !sweepStats.empty();
        for (std::size_t i = 0; i < frequencies.size(); ++i) {
            const double frequency = frequencies[i];
            if (swept.matrixPoints[i].frequencyHz != frequency
                || (hasStatistics && sweepStats[i].frequencyHz != frequency)) {
                throw std::runtime_error("S-matrix frequency differs from the requested grid");
            }
            if (!hasStatistics) {
                FrequencyStat stat;
                stat.frequencyHz = frequency;
                sweepStats.push_back(stat);
            }
        }
        const auto channels = std::to_string(report.sMatrixPorts.size());
        log.info("S matrix: " + channels + " x " + channels
            + " at " + std::to_string(frequencies.size()) + " frequencies");
    } else {
        if (sparams.size() != frequencies.size() || sparams.empty()) {
            throw std::runtime_error("Sweep did not return all requested frequency points");
        }
        for (std::size_t i = 0; i < frequencies.size(); ++i) {
            if (sparams[i].frequencyHz != frequencies[i]) {
                throw std::runtime_error("Sweep returned a frequency that differs from the requested grid");
            }
        }
        // -------------------- S parameter recap table --------------------
        // Single-glance table for users skimming the log. Tagged "[s-params]"
        // so it is grep-able in scripts. The reported power covers only the displayed modes.
        log.info("S parameters (" + std::to_string(sparams.size())
                 + " rows; power sum covers the displayed modes):");
        log.stat("f(GHz)    |S11|dB     |S21|dB     |S11|^2+|S21|^2");
        for (std::size_t i = 0; i < sparams.size(); ++i) {
            const auto& p = sparams[i];
            const double s11mag = std::abs(p.s11);
            const double s21mag = std::abs(p.s21);
            const double s11Db = 20.0 * std::log10(std::max(s11mag, 1.0e-300));
            const double s21Db = 20.0 * std::log10(std::max(s21mag, 1.0e-300));
            const double passivity = s11mag * s11mag + s21mag * s21mag;
            std::ostringstream row;
            row << std::fixed << std::setprecision(3)
                << std::setw(8)  << (p.frequencyHz / 1.0e9)
                << "  "
                << std::setw(10) << s11Db
                << "  "
                << std::setw(10) << s21Db
                << "  "
                << std::setw(7)  << std::setprecision(4) << passivity;
            log.stat(row.str());
            // Mirror into the JSON FrequencyStat array we're already
            // building per-point; if the strategy didn't fill in a stat for
            // this point (e.g. AlpsSweep skips onFrequencyStat), add one
            // with timing zeroed.
            if (i < sweepStats.size()) {
                sweepStats[i].s11Db = s11Db;
                sweepStats[i].s21Db = s21Db;
            } else {
                FrequencyStat fs;
                fs.frequencyHz = p.frequencyHz;
                fs.s11Db = s11Db;
                fs.s21Db = s21Db;
                sweepStats.push_back(fs);
            }
        }
    }

    // -------------------- Result export --------------------
    log.phase("Result export");
    const std::filesystem::path csvPath = options.outDir / "s_parameters.csv";
    if (options.fullSMatrix) {
        const auto matrixPath = activeDirectory / "s_matrix.csv";
        const auto portPath = activeDirectory / "s_matrix_ports.json";
        const auto channels = report.sMatrixPorts.size();
        OutputWriter::writeSMatrix(matrixPath, swept.matrixPoints, channels);
        if (!writeSMatrixPortTable(portPath, report.sMatrixPorts)) {
            throw std::runtime_error("Failed to write S-matrix port metadata: " + portPath.u8string());
        }
        captureMatrixRunOutputs(report, matrixPath, portPath);
        if (options.sweepStrategy == SweepStrategy::Vf) {
            captureVfRunOutputs(report, activeDirectory,
                options.vfDiagnostic.empty() && options.vfValidationPoints > 0, options.vfDiagnostic);
            const bool hasProbeMatrix = !report.vfProbeMatrixSha256.empty();
            if (hasProbeMatrix != (swept.vfProbeSamples != 0)) {
                throw std::runtime_error("fit_probe_matrix.csv disagrees with the VF control sample count");
            }
        }
        if (model.referenceTransform) {
            const auto transformedPath = activeDirectory / "s_matrix_calibrated.csv";
            OutputWriter::writeSMatrix(transformedPath,
                transformPortReferences(swept.matrixPoints, model.project, model.portModeSolver, model.modeVoltages), channels);
            captureCalibratedMatrixRunOutput(report, transformedPath);
        }
        log.info("Wrote " + matrixPath.u8string());
        log.info("Wrote " + portPath.u8string());
        if (channels >= 2) {
            std::vector<SParameterPoint> compatibility;
            compatibility.reserve(swept.matrixPoints.size());
            for (const auto& point : swept.matrixPoints) {
                compatibility.push_back({point.frequencyHz, point.values[0], point.values[1]});
            }
            OutputWriter::writeSParameters(csvPath, compatibility);
            captureRunOutputs(report, csvPath);
            log.info("Wrote compatibility S11/S21 to " + csvPath.u8string());
        }
    } else {
        OutputWriter::writeSParameters(csvPath, sparams);
        captureRunOutputs(report, csvPath);
        log.info("Wrote " + csvPath.u8string());
    }
    if (!options.fullSMatrix && !lastEdgeDofs.empty()) {
        const std::filesystem::path vtuPath = options.outDir / "field_last.vtu";
        OutputWriter::writeVTU(vtuPath, model.mesh, model.project, model.topology, lastEdgeDofs, lastFrequency,
                               model.effectiveFieldOrder);
        report.legacyLastField = true;
        log.info("Wrote " + vtuPath.u8string());
    }

    // -------------------- Completed --------------------
    log.phase("Completed");
    log.info("Solver finished, writing run summary and JSON sidecar.");
    log.summary();

    recordResources();
}

void RunPublisher::complete(const Options& options) {
    if (!log.closeLogFile()) {
        throw std::runtime_error("Failed to close run.log");
    }
    report.status = "ok";
    if (!writeTimingReport(activeDirectory / "timing.json", report)) {
        throw std::runtime_error("Failed to write timing.json");
    }
    captureRunSidecars(report, activeDirectory);
    publishRun(activeDirectory, runOutputDirectory(outputRoot, options), report);
    // The directory is committed. A failed console notification must not
    // overwrite a complete result with a fatal run report.
    try {
        std::cout << "Output directory: " << report.outputDirectory << '\n';
    } catch (...) {
        std::fprintf(stderr, "Output directory: %s\n", report.outputDirectory.c_str());
    }
}

void RunPublisher::fail(const std::exception& ex) {
    // Fatal path: emit a [fatal] line to console + tee log, then dump
    // the last few hundred lines + active phase + active context to a
    // separate run.crash.log; flag the JSON sidecar with status "fatal"
    // and write whatever sweep stats we managed to collect.
    log.error(std::string("[fatal] ") + ex.what());
    std::cerr << "[fatal] " << ex.what() << '\n';
    if (!activeDirectory.empty()) {
        std::cerr << "Failed run directory: " << activeDirectory.u8string() << '\n';
        const auto crashLogPath = activeDirectory / "run.crash.log";
        if (log.writeCrashDump(crashLogPath.u8string(), ex.what())) {
            log.info("Crash details written to " + crashLogPath.u8string());
        }
        std::error_code ignored;
        std::filesystem::remove(activeDirectory / "run.json.pending", ignored);
        std::filesystem::remove(activeDirectory / "timing.json", ignored);
        report.status = "fatal";
        report.sidecarHashes.clear();
        report.outputDirectory = activeDirectory.u8string();
        recordResources();
        writeTimingReport(activeDirectory / "timing.json", report);
        writeRunReport(activeDirectory / "run.json", report);
    }
}

}  // namespace fem
