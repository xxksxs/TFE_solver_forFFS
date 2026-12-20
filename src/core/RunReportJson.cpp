#include "bpfem/core/RunReport.hpp"
#include "ReportFormatting.hpp"
#include "bpfem/core/JsonFormatting.hpp"

#include <cmath>
#include <fstream>
#include <limits>

#if __has_include("BpfemBuildProvenance.hpp")
#include "BpfemBuildProvenance.hpp"
#else
#define BPFEM_GIT_REVISION "unknown"
#define BPFEM_GIT_STATE "unknown"
#define BPFEM_SOURCE_SHA256 ""
#endif

namespace fem {
namespace {

using report::jsonEscape;

class JsonWriter {
public:
    explicit JsonWriter(std::ostream& os) : os_(os) {}

    void beginObject() {
        if (!suppressIndent_) sep();
        maybeIndent();
        os_ << "{";
        needComma_.push_back(false);
        indent_++;
        nl();
    }
    void endObject() {
        indent_--;
        nl();
        for (int i = 0; i < indent_; ++i) os_ << "  ";
        os_ << "}";
        needComma_.pop_back();
    }
    void beginArray() {
        if (!suppressIndent_) sep();
        maybeIndent();
        os_ << "[";
        needComma_.push_back(false);
        indent_++;
        nl();
    }
    void endArray() {
        indent_--;
        nl();
        for (int i = 0; i < indent_; ++i) os_ << "  ";
        os_ << "]";
        needComma_.pop_back();
    }

    void key(const std::string& k) {
        sep();
        for (int i = 0; i < indent_; ++i) os_ << "  ";
        os_ << "\"" << jsonEscape(k) << "\": ";
        suppressIndent_ = true;
    }
    void value(const std::string& s) { write_("\"" + jsonEscape(s) + "\""); }
    void value(int v)                { write_(std::to_string(v)); }
    void value(std::size_t v)        { write_(std::to_string(v)); }
    void value(double v)             {
        if (!std::isfinite(v)) {
            write_("null");
            return;
        }
        write_(report::precise(v));
    }
    void valueRaw(const std::string& v) { write_(v); }

private:
    void maybeIndent() {
        if (suppressIndent_) {
            suppressIndent_ = false;
            return;
        }
        for (int i = 0; i < indent_; ++i) os_ << "  ";
    }
    void sep() {
        if (!needComma_.empty() && needComma_.back()) {
            os_ << ",";
            nl();
        }
        if (!needComma_.empty()) {
            needComma_.back() = true;
        }
    }
    void write_(const std::string& s) {
        if (!suppressIndent_) {
            sep();
            for (int i = 0; i < indent_; ++i) os_ << "  ";
        }
        suppressIndent_ = false;
        os_ << s;
    }
    void nl() { os_ << "\n"; }

    std::ostream& os_;
    std::vector<bool> needComma_;
    int indent_ = 0;
    bool suppressIndent_ = false;
};

std::string optionValue(const RunReport& report, const std::string& key) {
    for (const auto& [k, v] : report.options) {
        if (k == key) {
            return v;
        }
    }
    return {};
}

void writeProfile(JsonWriter& w, const RunProfile& p) {
    const auto stage = [&](const char* name, const RunProfile::Stage& metric) {
        w.key(name);
        if (!metric.calls) {
            w.valueRaw("null");
            return;
        }
        w.beginObject();
        w.key("calls"); w.valueRaw(std::to_string(metric.calls));
        w.key("elapsed_s"); w.value(metric.seconds);
        w.endObject();
    };
    w.key("profile");
    w.beginObject();
    w.key("scope");
    w.value("Inclusive wall seconds on the run thread, summed across calls and columns. "
            "Null means unobserved. Do not add to phase or offline/online totals. "
            "Assembly can include element integration. Corrected RHS includes triangular actions. "
            "SparseMatrix::multiply overlaps linear residual checks, RHS construction, projection "
            "and diagnostics. Recurrence residual may reuse the linear check's product. "
            "Sample residual excludes field lifting. Copy bytes count only MGS candidate-to-work copies.");
    stage("project_import", p.projectImport);
    stage("mesh_import", p.meshImport);
    stage("edge_topology", p.edgeTopology);
    stage("port_eigensolve", p.portEigensolve);
    stage("element_integration", p.elementIntegration);
    stage("affine_assembly", p.affineAssembly);
    stage("frequency_assembly", p.frequencyAssembly);
    stage("modal_element_assembly", p.modalElementAssembly);
    stage("modal_matrix", p.modalMatrix);
    stage("linear_residual", p.linearResidual);
    stage("sparse_multiply", p.sparseMultiply);
    stage("wcawe_taylor", p.wcaweTaylor);
    stage("wcawe_corrected_rhs", p.wcaweCorrectedRhs);
    stage("wcawe_triangular_action", p.wcaweTriangularAction);
    stage("wcawe_recurrence_residual", p.wcaweRecurrenceResidual);
    stage("wcawe_sample_residual", p.wcaweSampleResidual);
    w.key("wcawe_mgs_candidate_copy_bytes");
    w.valueRaw(p.wcaweCorrectedRhs.calls ? std::to_string(p.wcaweMgsCandidateCopyBytes) : "null");
    w.endObject();
}

void writeSweepMetrics(JsonWriter& w, const RunReport& report) {
    if (report.problem) {
        const auto& problem = *report.problem;
        const auto& systems = report.profile.systems;
        w.key("problem");
        w.beginObject();
        w.key("mesh_points"); w.value(problem.meshPoints);
        w.key("active_tetrahedra"); w.value(problem.activeTetrahedra);
        w.key("surface_triangles"); w.value(problem.surfaceTriangles);
        w.key("geometric_edges"); w.value(problem.geometricEdges);
        w.key("nedelec_dofs"); w.value(problem.nedelecDofs);
        w.key("local_dofs"); w.value(problem.localDofs);
        w.key("ports"); w.value(problem.ports);
        w.key("field_output_order"); w.value(problem.fieldOutputOrder);
        w.key("system_count"); w.value(systems.count);
        if (systems.count) {
            w.key("system_rows_min"); w.value(systems.minRows);
            w.key("system_rows_max"); w.value(systems.maxRows);
            w.key("stored_upper_entries_min"); w.value(systems.minEntries);
            w.key("stored_upper_entries_max"); w.value(systems.maxEntries);
        }
        w.endObject();
    }
    writeProfile(w, report.profile);
    w.key("offline_build_s"); w.value(report.offlineBuildSec);
    w.key("port_linearization_s"); w.value(report.portLinearizationSec);
    w.key("lanczos_operator_s"); w.value(report.lanczosOperatorSec);
    w.key("pole_decomposition_s"); w.value(report.poleDecompositionSec);
    w.key("orthogonalization_s"); w.value(report.orthogonalizationSec);
    w.key("rom_projection_s"); w.value(report.romProjectionSec);
    w.key("online_sweep_s"); w.value(report.onlineSweepSec);
    w.key("symbolic_analysis_count");
    w.value(static_cast<std::size_t>(report.symbolicAnalysisCount));
    w.key("symbolic_analysis_s"); w.value(report.symbolicAnalysisSec);
    w.key("numeric_factorization_count");
    w.value(static_cast<std::size_t>(report.numericFactorizationCount));
    w.key("numeric_factorization_s"); w.value(report.numericFactorizationSec);
    w.key("factorized_rhs_solve_count");
    w.value(static_cast<std::size_t>(report.factorizedRhsSolveCount));
    w.key("factorized_rhs_solve_s"); w.value(report.factorizedRhsSolveSec);
    w.key("factorized_solve_call_count");
    w.value(static_cast<std::size_t>(report.factorizedSolveCallCount));
    w.key("batch_rhs_max");
    w.value(static_cast<std::size_t>(report.batchRhsMax));
}

void writePhases(JsonWriter& w, const RunReport& report) {
    w.key("phases");
    w.beginArray();
      for (const auto& p : report.phases) {
          w.beginObject();
            w.key("name");           w.value(p.name);
            w.key("elapsed_s");      w.value(p.elapsedSec);
            w.key("end_current_mb"); w.value(p.endCurrentMb);
            w.key("end_peak_mb");    w.value(p.endPeakMb);
          w.endObject();
      }
    w.endArray();
}

// Keep publication identity, field manifests and frequency statistics independent.
// Both reports emit the same actual backend, including a null preconditioner before setup.
void writeFieldManifest(JsonWriter& w, const RunReport& report) {
    if (report.schema == 4) {
        w.key("s_output");              w.value("matrix");
        w.key("s_matrix_port_count");   w.value(report.sMatrixPorts.size());
        if (!report.matrixFields.empty()) {
            w.key("matrix_fields");
            w.beginArray();
            for (const auto& field : report.matrixFields) {
                w.beginObject();
                w.key("incident_channel"); w.value(field.incidentChannel);
                w.key("freq_hz");          w.value(field.frequencyHz);
                w.key("path");             w.value(field.relativePath);
                w.endObject();
            }
            w.endArray();
        }
    }
    if (report.schema == 3 && report.legacyLastField) {
        w.key("legacy_last_field"); w.value("field_last.vtu");
    }
    if (report.schema == 3 && !report.legacyFields.empty()) {
        w.key("legacy_fields"); w.beginArray();
        for (const auto& [frequency, relative] : report.legacyFields) {
            w.beginObject();
            w.key("freq_hz"); w.value(frequency);
            w.key("path"); w.value(relative);
            w.endObject();
        }
        w.endArray();
    }
}

void writeInvocation(JsonWriter& w, const RunReport& report) {
    w.key("solver_version");   w.value(report.solverVersion);
    w.key("build");            w.value(report.buildString);
    w.key("runtime");          w.value(report.runtimeString);
    w.key("host");             w.value(report.hostName);
    w.key("os");               w.value(report.osDescription);
    w.key("cpu");              w.value(report.cpuDescription);
    w.key("memory");           w.value(report.memoryDescription);
    w.key("cmdline");          w.value(report.commandLine);
    w.key("argv"); w.beginArray();
    for (const auto& arg : report.arguments) w.value(arg);
    w.endArray();
    w.key("cwd");              w.value(report.workingDirectory);
    w.key("result_directory"); w.value(report.outputDirectory);
}

void writeInputIdentity(JsonWriter& w, const RunReport& report) {
    w.key("inputs");
    w.beginObject();
      w.key("aedt_sha256"); w.value(report.aedtSha256);
      w.key("mesh_sha256"); w.value(report.meshSha256);
    w.endObject();
    w.key("input_pairing");
    w.beginObject();
    if (report.inputPairing) {
        const auto& pairing = *report.inputPairing;
        w.key("status");          w.value("matched_manifest");
        w.key("manifest_sha256"); w.value(pairing.manifestSha256);
        w.key("design");          w.value(pairing.design);
        w.key("variation");       w.value(pairing.variation);
        w.key("setup");           w.value(pairing.setup);
        w.key("sweep");           w.value(pairing.sweep);
        w.key("start_hz");        w.value(pairing.startHz);
        w.key("end_hz");          w.value(pairing.endHz);
    } else {
        w.key("status");          w.value("unverified");
    }
    w.endObject();
}

void writeOutputIdentity(JsonWriter& w, const RunReport& report) {
    if (!report.sidecarHashes.empty()) {
        w.key("sidecars_sha256"); w.beginObject();
        for (const auto& [file, digest] : report.sidecarHashes) {
            w.key(file); w.value(digest);
        }
        w.endObject();
    }
    w.key("outputs");
    w.beginObject();
      if (report.schema == 4) {
          w.key("s_matrix_sha256"); w.value(report.sMatrixSha256);
          w.key("s_matrix_ports_sha256"); w.value(report.sMatrixPortsSha256);
          if (!report.sMatrixCalibratedSha256.empty()) {
              w.key("s_matrix_calibrated_sha256"); w.value(report.sMatrixCalibratedSha256);
          }
      }
      if (report.schema == 3 || !report.sParametersSha256.empty()) {
          w.key("s_parameters_sha256"); w.value(report.sParametersSha256);
      }
      if (!report.vfTrainingMatrixSha256.empty()) {
          w.key("fit_training_matrix_sha256"); w.value(report.vfTrainingMatrixSha256);
      }
      if (!report.vfValidationMatrixSha256.empty()) {
          w.key("fit_validation_matrix_sha256"); w.value(report.vfValidationMatrixSha256);
      }
      if (!report.vfProbeMatrixSha256.empty()) {
          w.key("fit_probe_matrix_sha256"); w.value(report.vfProbeMatrixSha256);
      }
      if (!report.vfDiagnosticsSha256.empty()) {
          w.key("vf_diagnostics_sha256"); w.value(report.vfDiagnosticsSha256);
      }
      for (const auto& [key, digest] : report.vfExperimentHashes) {
          w.key(key); w.value(digest);
      }
    w.endObject();
    if (!report.sMatrixCalibratedSha256.empty()) {
        w.key("s_matrix_calibration");
        w.beginArray();
        for (std::size_t i = 0; i < report.sMatrixPorts.size(); ++i) {
            const auto& port = report.sMatrixPorts[i];
            w.beginObject();
            w.key("channel"); w.value(i + 1);
            w.key("shift_toward_device_m"); w.value(port.deembedDistanceMeters);
            w.key("target_reference_ohm");
            if (port.targetReferenceOhm) w.value(*port.targetReferenceOhm);
            else w.value(std::numeric_limits<double>::quiet_NaN());
            w.endObject();
        }
        w.endArray();
    }
}

void writeBuildAndThreads(JsonWriter& w, const RunReport& report) {
    w.key("provenance");
    w.beginObject();
      w.key("git_revision"); w.value(BPFEM_GIT_REVISION);
      w.key("git_worktree_state"); w.value(BPFEM_GIT_STATE);
      w.key("source_sha256"); w.value(BPFEM_SOURCE_SHA256);
      w.key("executable_sha256"); w.value(report.executableSha256);
    w.endObject();
    w.key("threads");
    w.beginObject();
      w.key("mkl_max_threads");
      if (report.mklMaxThreads > 0) w.value(report.mklMaxThreads);
      else w.value(std::numeric_limits<double>::quiet_NaN());
      w.key("mkl_pardiso_max_threads");
      if (report.mklPardisoMaxThreads > 0) w.value(report.mklPardisoMaxThreads);
      else w.value(std::numeric_limits<double>::quiet_NaN());
      w.key("omp_num_threads_env"); w.value(report.ompNumThreads);
      w.key("environment"); w.beginObject();
      for (const auto& [name, value] : report.threadEnvironment) {
          w.key(name); w.value(value);
      }
      w.endObject();
    w.endObject();
}

void writeEffectiveSolver(JsonWriter& w, const RunReport& report) {
    w.key("linear_solver_backend"); w.value(report.linearSolverBackend);
    w.key("effective_preconditioner");
    if (report.effectivePreconditioner.empty()) w.valueRaw("null");
    else w.value(report.effectivePreconditioner);
}

void writeFrequencyStats(JsonWriter& w, const RunReport& report) {
    w.key("sweep");
    w.beginArray();
      for (const auto& fp : report.sweep) {
          w.beginObject();
            w.key("freq_hz");     w.value(fp.frequencyHz);
            w.key("assemble_s");  w.value(fp.assembleSec);
            w.key("solve_s");     w.value(fp.solveSec);
            w.key("has_linear_solve_statistics");
            w.valueRaw(fp.linearSolveStatus.empty() ? "false" : "true");
            if (report.schema == 3 || !fp.linearSolveStatus.empty()) {
                w.key("residual"); w.value(fp.residual);
            }
            if (!fp.linearSolveStatus.empty()) {
                w.key("absolute_residual"); w.value(fp.absoluteResidual);
                w.key("linear_solve_status"); w.value(fp.linearSolveStatus);
            }
            w.key("iterations");  w.value(fp.iterations);
            if (report.schema == 3) {
                w.key("s11_db"); w.value(fp.s11Db);
                w.key("s21_db"); w.value(fp.s21Db);
            }
          w.endObject();
      }
    w.endArray();
}

}  // namespace

bool writeSMatrixPortTable(const std::filesystem::path& path,
                           const std::vector<SMatrixPortReport>& ports) {
    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out) return false;
    JsonWriter w(out);
    w.beginObject();
      w.key("schema");          w.value(1);
      w.key("normalization");   w.value("modal_power_wave");
      w.key("reference_plane"); w.value("ngmesh_port_face");
      w.key("incident_power_w"); w.value(1);
      w.key("incident_phase_deg"); w.value(0);
      w.key("channels");
      w.beginArray();
        for (std::size_t index = 0; index < ports.size(); ++index) {
            const auto& port = ports[index];
            w.beginObject();
              w.key("channel");      w.value(index + 1);
              w.key("aedt_port_id"); w.value(port.aedtPortId);
              w.key("port_name");    w.value(port.name);
              w.key("face_id");      w.value(port.faceId);
              w.key("mode_index");   w.value(1);
              w.key("cutoff_hz");    w.value(port.cutoffHz);
              w.key("port_type");    w.value(port.lumpedResistanceOhm ? "lumped" : "wave");
              w.key("polarity");     w.value(port.lumpedResistanceOhm || port.polarityAligned
                  ? "integration_line" : "solver_native");
              if (port.lumpedResistanceOhm) {
                  w.key("native_reference_ohm"); w.value(*port.lumpedResistanceOhm);
              }
            w.endObject();
        }
      w.endArray();
    w.endObject();
    out << '\n';
    out.close();
    return out.good();
}

bool writeRunReport(const std::filesystem::path& path, const RunReport& report) {
    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out.good()) {
        return false;
    }
    JsonWriter w(out);
    w.beginObject();
      w.key("schema");           w.value(report.schema);
      w.key("status");           w.value(report.status);
      writeFieldManifest(w, report);
      writeInvocation(w, report);
      writeInputIdentity(w, report);
      writeOutputIdentity(w, report);
      writeBuildAndThreads(w, report);
      w.key("sweep_strategy");   w.value(report.sweepStrategyName);
      writeEffectiveSolver(w, report);
      writeSweepMetrics(w, report);
      w.key("estimated_solver_peak_kib");
      w.value(static_cast<std::size_t>(report.estimatedSolverPeakKiB));

      w.key("options");
      w.beginObject();
        for (const auto& [k, v] : report.options) {
            w.key(k);
            w.value(k == "outDir" && !report.outputDirectory.empty() ? report.outputDirectory : v);
        }
      w.endObject();

      writePhases(w, report);

      writeFrequencyStats(w, report);

      w.key("total_elapsed_s"); w.value(report.totalElapsedSec);
      w.key("peak_memory_mb");  w.value(report.peakMemoryMb);
    w.endObject();
    out << "\n";
    out.close();
    return out.good();
}

bool writeTimingReport(const std::filesystem::path& path, const RunReport& report) {
    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out.good()) {
        return false;
    }

    double totalAssembleSec = 0.0;
    double totalSolveSec = 0.0;
    for (const auto& fp : report.sweep) {
        totalAssembleSec += fp.assembleSec;
        totalSolveSec += fp.solveSec;
    }

    JsonWriter w(out);
    w.beginObject();
      w.key("schema");              w.value(1);
      w.key("status");              w.value(report.status);
      w.key("algorithm");           w.value(report.sweepStrategyName.empty()
                                              ? optionValue(report, "sweepStrategy")
                                              : report.sweepStrategyName);
      w.key("basis_order");         w.value(optionValue(report, "basisOrder"));
      w.key("max_sweep_points");    w.value(optionValue(report, "maxSweepPoints"));
      w.key("linear_solver");       w.value(optionValue(report, "linearSolver"));
      w.key("pardiso_mode");        w.value(optionValue(report, "pardisoMode"));
      w.key("mumps_mode");          w.value(optionValue(report, "mumpsMode"));
      w.key("iterative_spmv");      w.value(optionValue(report, "iterativeSpmv"));
      w.key("schwarz_local_solver"); w.value(optionValue(report, "schwarzLocalSolver"));
      writeEffectiveSolver(w, report);
      w.key("preconditioner");      w.value(optionValue(report, "preconditioner"));
      writeSweepMetrics(w, report);
      w.key("total_elapsed_s");     w.value(report.totalElapsedSec);
      w.key("peak_memory_mb");      w.value(report.peakMemoryMb);
      w.key("frequency_points");    w.value(report.sweep.size());
      w.key("total_assemble_s");    w.value(totalAssembleSec);
      w.key("total_solve_s");       w.value(totalSolveSec);
      w.key("estimated_solver_peak_kib");
      w.value(static_cast<std::size_t>(report.estimatedSolverPeakKiB));
      writePhases(w, report);
    w.endObject();
    out << "\n";
    out.close();
    return out.good();
}

}  // namespace fem
