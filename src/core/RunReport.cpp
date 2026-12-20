#include "bpfem/core/RunReport.hpp"
#include "bpfem/core/SweepNames.hpp"
#include "ReportFormatting.hpp"

#include "bpfem/core/EnvironmentValue.hpp"
#include "bpfem/core/SimulationConfig.hpp"
#include "bpfem/core/RunEnvironment.hpp"
#include "bpfem/core/Utilities.hpp"
#include "bpfem/core/Utf8.hpp"

#include <array>
#include <cmath>
#include <fstream>
#include <ios>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

#ifdef BPFEM_USE_MKL
#include <mkl.h>
#endif
#ifdef _WIN32
#define NOMINMAX
#include <windows.h>
#include <bcrypt.h>
#pragma comment(lib, "bcrypt.lib")
#else
#include <openssl/evp.h>
#endif

namespace fem {

namespace {

struct VfFile {
    const char* filename;
    const char* key;
};

constexpr VfFile vfSamples{"vf_full_order_samples.csv", "vf_full_order_samples_sha256"};
constexpr VfFile vfSampleTiming{"vf_full_order_sample_timing.csv", "vf_full_order_sample_timing_sha256"};
constexpr VfFile vfDerivative{"vf_derivative_check.csv", "vf_derivative_check_sha256"};
constexpr VfFile vfModel{"vf_model.json", "vf_model_sha256"};
constexpr VfFile vfSlopes{"fit_slope_matrix.csv", "fit_slope_matrix_sha256"};
constexpr VfFile vfSlopeStats{"vf_slope_stats.csv", "vf_slope_stats_sha256"};

std::string sha256(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot read for SHA-256: " + path.u8string());
    std::array<char, std::size_t{64} * 1024> buffer{};
    std::array<unsigned char, 32> digest{};
    auto check = [&](bool ok) {
        if (!ok) throw std::runtime_error("Cannot compute SHA-256: " + path.u8string());
    };
#ifdef _WIN32
    struct Hash {
        BCRYPT_ALG_HANDLE algorithm = nullptr;
        BCRYPT_HASH_HANDLE handle = nullptr;
        ~Hash() {
            if (handle) BCryptDestroyHash(handle);
            if (algorithm) BCryptCloseAlgorithmProvider(algorithm, 0);
        }
    } hash;
    check(BCryptOpenAlgorithmProvider(&hash.algorithm, BCRYPT_SHA256_ALGORITHM, nullptr, 0) >= 0);
    check(BCryptCreateHash(hash.algorithm, &hash.handle, nullptr, 0, nullptr, 0, 0) >= 0);
#else
    std::unique_ptr<EVP_MD_CTX, decltype(&EVP_MD_CTX_free)> hash(EVP_MD_CTX_new(), EVP_MD_CTX_free);
    check(hash && EVP_DigestInit_ex(hash.get(), EVP_sha256(), nullptr) == 1);
#endif
    while (in.read(buffer.data(), buffer.size()) || in.gcount() > 0) {
#ifdef _WIN32
        check(BCryptHashData(hash.handle, reinterpret_cast<unsigned char*>(buffer.data()),
                             static_cast<ULONG>(in.gcount()), 0) >= 0);
#else
        check(EVP_DigestUpdate(hash.get(), buffer.data(), static_cast<std::size_t>(in.gcount())) == 1);
#endif
    }
    check(in.eof() && !in.bad());
#ifdef _WIN32
    check(BCryptFinishHash(hash.handle, digest.data(), static_cast<ULONG>(digest.size()), 0) >= 0);
#else
    unsigned int length = 0;
    check(EVP_DigestFinal_ex(hash.get(), digest.data(), &length) == 1 && length == digest.size());
#endif
    auto result = report::checkedStream();
    result << std::hex << std::setfill('0');
    for (const auto byte : digest) result << std::setw(2) << static_cast<unsigned int>(byte);
    return result.str();
}

}  // namespace

void captureRunInputs(RunReport& report, const Options& options, const char* executable) {
    report.aedtSha256 = sha256(options.aedt);
    report.meshSha256 = sha256(options.mesh);
    std::filesystem::path executablePath;
#ifdef _WIN32
    std::wstring path(32768, L'\0');
    const auto length = GetModuleFileNameW(nullptr, path.data(), static_cast<DWORD>(path.size()));
    if (length > 0 && length < path.size()) executablePath = path.substr(0, length);
#elif defined(__linux__)
    std::error_code error;
    executablePath = std::filesystem::read_symlink("/proc/self/exe", error);
#endif
    if (executablePath.empty()) executablePath = executable;
    if (std::filesystem::is_regular_file(executablePath)) {
        report.executableSha256 = sha256(executablePath);
    }
#ifdef BPFEM_USE_MKL
    report.mklMaxThreads = mkl_get_max_threads();
    report.mklPardisoMaxThreads = mkl_domain_get_max_threads(MKL_DOMAIN_PARDISO);
#endif
    report.ompNumThreads = detail::environmentValue("OMP_NUM_THREADS");
    for (const auto* name : {"MKL_NUM_THREADS", "MKL_DYNAMIC", "OMP_DYNAMIC", "BPFEM_WCAWE_BATCH_WIDTH",
                             "MKL_CBWR", "MKL_DOMAIN_NUM_THREADS", "OMP_THREAD_LIMIT"})
        report.threadEnvironment[name] = detail::environmentValue(name);
}

void verifyRunInputs(const RunReport& report, const Options& options) {
    if (report.aedtSha256 != sha256(options.aedt) || report.meshSha256 != sha256(options.mesh)) {
        throw std::runtime_error("AEDT or mesh changed during project import");
    }
    if (report.inputPairing && report.inputPairing->manifestSha256 != sha256(options.inputPairing)) {
        throw std::runtime_error("Input pairing manifest changed during project import");
    }
}

void captureInputPairing(RunReport& report, const Options& options) {
    if (options.inputPairing.empty()) return;
    const auto digest = sha256(options.inputPairing);
    std::istringstream text(readTextFile(options.inputPairing));
    text.exceptions(std::ios::badbit);
    std::map<std::string, std::string> fields;
    std::string line;
    while (std::getline(text, line)) {
        line = trim(std::move(line));
        if (line.empty() || line.front() == '#') continue;
        if (!fem::text::validUtf8(line)) throw std::runtime_error("Invalid UTF-8 in input pairing manifest");
        const auto equal = line.find('=');
        if (equal == std::string::npos) {
            throw std::runtime_error("Invalid input pairing manifest line: " + line);
        }
        const auto key = trim(line.substr(0, equal));
        const auto value = trim(line.substr(equal + 1));
        if (key.empty() || value.empty() || !fields.emplace(key, value).second) {
            throw std::runtime_error("Empty or repeated input pairing manifest field: " + key);
        }
    }
    if (!text.eof()) throw std::runtime_error("Failed to read the complete input pairing manifest");
    const auto get = [&](const std::string& key) -> const std::string& {
        const auto field = fields.find(key);
        if (field == fields.end()) throw std::runtime_error("Missing input pairing manifest field: " + key);
        return field->second;
    };
    if (get("format") != "bp-fem-input-pairing-1") {
        throw std::runtime_error("Unsupported input pairing manifest format");
    }
    if (get("aedt_sha256") != report.aedtSha256 || get("mesh_sha256") != report.meshSha256) {
        throw std::runtime_error("Input pairing manifest has an AEDT or NGMesh hash mismatch");
    }
    const auto frequency = [&](const std::string& key) {
        const auto& token = get(key);
        std::size_t end = 0;
        double value = 0.0;
        try {
            value = std::stod(token, &end);
        } catch (const std::exception&) {
            throw std::runtime_error("Invalid frequency in input pairing manifest field: " + key);
        }
        if (end != token.size() || !std::isfinite(value) || value <= 0.0) {
            throw std::runtime_error("Invalid frequency in input pairing manifest field: " + key);
        }
        return value;
    };
    const double startHz = frequency("start_hz");
    const double endHz = frequency("end_hz");
    if (startHz > endHz) throw std::runtime_error("Input pairing manifest frequency band is reversed");
    InputPairingReport pairing{digest, get("design"), get("variation"), get("setup"),
        get("sweep"), startHz, endHz, {}};
    const std::string linePrefix = "port_line.";
    for (const auto& [key, value] : fields) {
        if (key.compare(0, linePrefix.size(), linePrefix) != 0) continue;
        const auto idText = key.substr(linePrefix.size());
        std::istringstream idStream(idText);
        int id = -1;
        if (!(idStream >> id) || id < 0 || idStream.peek() != std::char_traits<char>::eof()) {
            throw std::runtime_error("Invalid AEDT port ID in input pairing manifest field: " + key);
        }
        std::istringstream entries(value);
        entries.imbue(std::locale::classic());
        InputPortLine portLine{};
        const auto comma = [&] {
            char separator = '\0';
            return (entries >> separator) && separator == ',';
        };
        const auto point = [&](Vec3& coordinates) {
            return (entries >> coordinates.x) && comma() && (entries >> coordinates.y)
                && comma() && (entries >> coordinates.z) && std::isfinite(coordinates.x)
                && std::isfinite(coordinates.y) && std::isfinite(coordinates.z);
        };
        if (!(entries >> portLine.startEdgeId) || !comma() || !(entries >> portLine.endEdgeId)
            || portLine.startEdgeId < 0 || portLine.endEdgeId < 0
            || !comma() || !point(portLine.startMeters) || !comma() || !point(portLine.endMeters)
            || !(entries >> std::ws).eof() || !pairing.portLines.emplace(id, portLine).second) {
            throw std::runtime_error("Invalid CAD edge integration line in input pairing manifest field: " + key);
        }
    }
    report.inputPairing = std::move(pairing);
}

void captureCalibratedMatrixRunOutput(RunReport& report, const std::filesystem::path& matrix) {
    report.sMatrixCalibratedSha256 = sha256(matrix);
}

void captureVfRunOutputs(RunReport& report, const std::filesystem::path& directory, bool hasValidation,
                         const std::string& diagnosticMode) {
    report.vfExperimentHashes.clear();
    report.vfTrainingMatrixSha256.clear();
    report.vfValidationMatrixSha256.clear();
    report.vfProbeMatrixSha256.clear();
    if (diagnosticMode.empty()) report.vfTrainingMatrixSha256 = sha256(directory / "fit_training_matrix.csv");
    if (hasValidation) report.vfValidationMatrixSha256 = sha256(directory / "fit_validation_matrix.csv");
    const auto probe = directory / "fit_probe_matrix.csv";
    if (std::filesystem::exists(probe)) report.vfProbeMatrixSha256 = sha256(probe);
    report.vfDiagnosticsSha256 = sha256(directory / "diagnostics.json");
    const auto capture = [&](VfFile file) {
        report.vfExperimentHashes.emplace_back(file.key, sha256(directory / file.filename));
    };
    if (!diagnosticMode.empty()) {
        capture(vfSamples);
        capture(vfSampleTiming);
        if (diagnosticMode == "derivative") capture(vfDerivative);
    }
    for (const auto file : {vfModel, vfSlopes, vfSlopeStats}) {
        if (std::filesystem::exists(directory / file.filename)) capture(file);
    }
}

void fillReportFromEnvironment(RunReport& report, const RunEnvironment& env, const Options& options) {
    // Invoked again after automatic matrix selection. Keep one value per key.
    report.schema = options.fullSMatrix ? 4 : 3;
    report.options.clear();
    report.solverVersion = env.solverVersion;
    report.buildString = env.buildString;
    report.runtimeString = env.runtimeString;
    report.hostName = env.hostName;
    report.osDescription = env.osDescription;
    report.cpuDescription = env.cpuDescription;
    report.memoryDescription = env.memoryDescription;
    report.commandLine = env.commandLine;
    report.arguments = env.arguments;
    report.workingDirectory = env.workingDirectory;

    auto add = [&](const char* k, const std::string& v) {
        report.options.emplace_back(k, v);
    };
    add("aedt", options.aedt.u8string());
    add("mesh", options.mesh.u8string());
    if (!options.inputPairing.empty()) add("inputPairing", options.inputPairing.u8string());
    add("outDir", options.outDir.u8string());
    add("maxSweepPoints", std::to_string(options.maxSweepPoints));
    if (options.sweepPoints) add("sweepPoints", std::to_string(*options.sweepPoints));
    add("maxIterations", std::to_string(options.maxIterations));
    add("basisOrder", std::to_string(options.basisOrder));
    add("fieldOutputOrder", std::to_string(options.fieldOutputOrder));
    add("tolerance", report::precise(options.tolerance));
    add("writeAllFields", options.writeAllFields ? "true" : "false");
    if (options.matrixFieldsRequested) add("matrixFieldsRequested", "true");
    if (options.fieldIncidentChannel) add("fieldIncidentChannel", std::to_string(*options.fieldIncidentChannel));
    add("sweepStrategy", namesFor(options.sweepStrategy).option);
    add("alpsOrder", std::to_string(options.alpsOrder));
    add("alpsModel", options.alpsModel);
    add("alpsAdaptive", options.alpsAdaptive ? "true" : "false");
    if (options.alpsAdapt.enabled()) {
        add("alpsPortAdaptive", options.alpsAdapt.fitPorts ? "true" : "false");
        add("alpsEigenAdaptive", options.alpsAdapt.selectEigen ? "true" : "false");
        add("alpsPortConditionLimit", report::precise(options.alpsAdapt.conditionLimit));
        add("alpsPortMaxOrder", std::to_string(options.alpsAdapt.degreeCap));
        add("alpsResponseGuard", options.alpsAdapt.responseGuard ? "true" : "false");
        add("alpsSTolerance", report::precise(options.alpsAdapt.sTolerance));
    }
    add("alpsExpansionFrequencyHz", report::precise(options.alpsExpansionFrequencyHz));
    add("aweOrder", std::to_string(options.aweOrder));
    add("aweExpansionFrequencyHz", report::precise(options.aweExpansionFrequencyHz));
    add("gaweOrder", std::to_string(options.gaweOrder));
    add("gaweExpansionFrequencyHz", report::precise(options.gaweExpansionFrequencyHz));
    add("gaweDropTolerance", report::precise(options.gaweDropTolerance));
    add("mgawePointCount", std::to_string(options.mgawePointCount));
    add("mgaweOrder", std::to_string(options.mgaweOrder));
    add("mgaweModel", options.mgaweModel);
    if (options.mgaweModel != "taylor") {
        add("mgaweMatrixDegree", std::to_string(options.mgaweMatrixDegree));
        add("mgaweRhsDegree", std::to_string(options.mgaweRhsDegree));
    }
    add("mgaweDropTolerance", report::precise(options.mgaweDropTolerance));
    add("wcaweOrder", std::to_string(options.wcaweOrder));
    add("wcaweExpansionFrequencyHz", report::precise(options.ignoredWcaweExpansionFrequencyHz));
    if (options.sweepStrategy == SweepStrategy::Vf) {
        add("vfSampling", options.vfSampling);
        if (!options.vfSlope.empty()) add("vfSlope", options.vfSlope);
        if (!options.vfDiagnostic.empty()) {
            add("vfDiagnostic", options.vfDiagnostic);
            std::string frequencies;
            for (double f : options.vfDiagnosticFrequenciesHz) {
                if (!frequencies.empty()) frequencies += ',';
                frequencies += report::precise(f);
            }
            add("vfDiagnosticFrequenciesHz", frequencies);
        }
        add("vfPoleCount", std::to_string(options.vfPoleCount));
        add("vfMaxIterations", std::to_string(options.vfMaxIterations));
        if (options.vfSampling == "adaptive-probe") {
            add("vfSeedCount", std::to_string(options.vfSeedCount));
            add("vfSeedLayout", options.vfChebyshevSeeds ? "chebyshev" : "uniform");
            add("vfMaxGapHz", report::precise(options.vfMaxGapHz));
            add("vfSolveBudget", std::to_string(options.vfSolveBudget));
        } else {
            add("vfTrainingPoints", std::to_string(options.vfTrainingPoints));
        }
        add("vfValidationPoints", std::to_string(options.vfValidationPoints));
        add("vfAbsoluteTolerance", report::precise(options.vfAbsoluteTolerance));
        add("vfRelativeTolerance", report::precise(options.vfRelativeTolerance));
    }
    add("wcaweDropTolerance", report::precise(options.wcaweDropTolerance));
    add("aweFieldPade", options.aweFieldPade ? "true" : "false");
    add("mgaweAdaptive", options.mgaweAdaptive ? "true" : "false");
    add("mgaweAdaptiveTrueResidual", options.mgaweAdaptiveTrueResidual ? "true" : "false");
    add("mgaweTrueResidualTolerance", report::precise(options.mgaweTrueResidualTolerance));
    add("mgawe2001", options.mgawe2001 ? "true" : "false");
    std::string expansions;
    for (const auto& [frequency, order] : options.mgaweExpansions) {
        if (!expansions.empty()) expansions += ',';
        expansions += report::precise(frequency) + ':' + std::to_string(order);
    }
    add("mgaweExpansions", expansions);
    add("wcaweCheckMoments", options.wcaweCheckMoments ? "true" : "false");
    add("wcaweResidualDiagnostics", options.wcaweResidualDiagnostics ? "true" : "false");
    if (options.reportedTrueResidualTolerance) {
        add("reportedTrueResidualTolerance", report::precise(*options.reportedTrueResidualTolerance));
    }
    add("portMethod",
        options.portMethod == PortMethod::Analytic    ? "analytic"
      : options.portMethod == PortMethod::Transfinite ? "tfe"
                                                       : "numerical");
    add("tfeModesPerPort", std::to_string(options.tfeModesPerPort));
    if (options.portMethod == PortMethod::Transfinite) {
        add("tfeFormulation", options.modalTfe ? "modal" : "legacy");
    }
    add("wavePortExtraModes", std::to_string(options.wavePortExtraModes));
    {
        std::string ls = "auto";
        switch (options.linearSolver) {
            case LinearSolverKind::Direct:   ls = "direct"; break;
            case LinearSolverKind::BiCGStab: ls = "bicgstab"; break;
            case LinearSolverKind::Gmres:    ls = "gmres"; break;
            case LinearSolverKind::Mumps:    ls = "mumps"; break;
            case LinearSolverKind::Auto:     ls = "auto"; break;
        }
        add("linearSolver", ls);
    }
    add("preconditioner", preconditionerName(options.preconditioner));
    add("gmresRestart", std::to_string(options.gmresRestart));
    add("iterativeSpmv", options.iterativeMklSpmv ? "mkl" : "native");
    add("pardisoMode", options.pardisoOutOfCore ? "ooc" : "incore");
    add("mumpsMode", options.mumpsMode);
    add("mumpsBlrTolerance", report::precise(options.mumpsBlrTolerance));
    add("schwarzSubdomains", std::to_string(options.schwarzSubdomains));
    add("schwarzOverlap", std::to_string(options.schwarzOverlap));
    add("schwarzLocalSolver", options.schwarzLocalMumps ? "mumps" : "pardiso");
}

void captureRunSidecars(RunReport& report, const std::filesystem::path& directory) {
    std::map<std::string, std::string> hashes;
    const auto requireFile = [&](const std::string& file) {
        const auto path = directory / file;
        if (!std::filesystem::is_regular_file(std::filesystem::symlink_status(path))
            || std::filesystem::file_size(path) == 0) {
            throw std::runtime_error("Missing, empty or invalid run output: " + path.u8string());
        }
    };
    const auto capture = [&](const std::string& file) {
        requireFile(file);
        hashes.emplace(file, sha256(directory / file));
    };
    // Earlier columns are written while the other ports are still solving.
    // Derive the required set from the completed task, not from files left on disk.
    requireFile("run.log");
    capture("timing.json");
    capture("diagnostics.json");
    if (!report.vfDiagnosticsSha256.empty() && report.vfDiagnosticsSha256 != hashes.at("diagnostics.json"))
        throw std::runtime_error("VF diagnostics changed before publication");
    const bool wcawe = report.sweepStrategyName == "wcawe";
    if (wcawe && report.sMatrixPorts.empty()) capture("basis_condition.csv");
    if (report.sweepStrategyName != "vf") {
        for (std::size_t i = 0; i < report.sMatrixPorts.size(); ++i) {
            const std::string prefix = "incident_" + std::to_string(i + 1) + "/";
            capture(prefix + "diagnostics.json");
            if (wcawe) capture(prefix + "basis_condition.csv");
        }
    }
    // A CSV or fitted model can be closed well before publication. Reject a
    // replacement, including a truncated file, while the result is still pending.
    const auto verify = [&](const char* file, const std::string& expected) {
        if (expected.empty()) return;
        requireFile(file);
        if (sha256(directory / file) != expected)
            throw std::runtime_error(std::string("Output changed before publication: ") + file);
    };
    verify("s_parameters.csv", report.sParametersSha256);
    verify("s_matrix.csv", report.sMatrixSha256);
    verify("s_matrix_ports.json", report.sMatrixPortsSha256);
    verify("s_matrix_calibrated.csv", report.sMatrixCalibratedSha256);
    if (report.sweepStrategyName == "vf") {
        verify("fit_training_matrix.csv", report.vfTrainingMatrixSha256);
        verify("fit_validation_matrix.csv", report.vfValidationMatrixSha256);
        verify("fit_probe_matrix.csv", report.vfProbeMatrixSha256);
        bool model = false, slopes = false;
        for (const auto& [key, value] : report.options) {
            if (key == "vfSlope") {
                // Even an explicit "off" requests a value-only frozen model.
                model = !value.empty();
                slopes = value == "all" || value == "cost";
            }
        }
        const auto experiment = [&](VfFile file, bool required = false) {
            for (const auto& entry : report.vfExperimentHashes) {
                if (entry.first == file.key && !entry.second.empty()) {
                    verify(file.filename, entry.second);
                    return;
                }
            }
            if (required) throw std::runtime_error(std::string("Missing VF output: ") + file.filename);
        };
        experiment(vfModel, model);
        experiment(vfSlopes, slopes);
        experiment(vfSlopeStats, slopes);
        experiment(vfSamples);
        experiment(vfSampleTiming);
        experiment(vfDerivative);
    }
    if (report.legacyLastField) requireFile("field_last.vtu");
    for (const auto& field : report.legacyFields) requireFile(field.second);
    for (const auto& field : report.matrixFields) requireFile(field.relativePath);
    report.sidecarHashes = std::move(hashes);
}

void captureRunOutputs(RunReport& report, const std::filesystem::path& sParameters) {
    report.sParametersSha256 = sha256(sParameters);
}

void captureMatrixRunOutputs(RunReport& report, const std::filesystem::path& matrix,
                             const std::filesystem::path& portTable) {
    report.sMatrixSha256 = sha256(matrix);
    report.sMatrixPortsSha256 = sha256(portTable);
}

}  // namespace fem
