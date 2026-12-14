#include "bpfem/post/VfOutput.hpp"

#include "bpfem/post/OutputWriter.hpp"

#include <fstream>
#include <iomanip>
#include <locale>
#include <stdexcept>

namespace fem::post {

void VfOutput::writeSamples(const std::filesystem::path& directory, Samples kind,
                            const std::vector<SParameterMatrixPoint>& data, std::size_t ports) {
    if (directory.empty() || data.empty()) return;
    const char* name = kind == Samples::Training ? "fit_training_matrix.csv"
        : kind == Samples::Probe ? "fit_probe_matrix.csv" : "fit_validation_matrix.csv";
    OutputWriter::writeSMatrix(directory / name, data, ports);
}

void VfOutput::writeFullOrder(const std::filesystem::path& directory,
                              const std::map<double, sweep::FullOrderMatrixSample>& samples,
                              const std::vector<double>& frequencies, const std::array<double, 3>& steps,
                              std::size_t ports, bool derivatives) {
    if (directory.empty()) return;
    std::vector<SParameterMatrixPoint> raw;
    raw.reserve(samples.size());
    for (const auto& entry : samples) raw.push_back(entry.second.point);
    OutputWriter::writeSMatrix(directory / "vf_full_order_samples.csv", raw, ports);
    std::ofstream timing(directory / "vf_full_order_sample_timing.csv");
    timing.imbue(std::locale::classic());
    timing << std::setprecision(17) << "frequency_hz,assemble_s,solve_s,derivative_s,relative_residual\n";
    for (const auto& [f, sample] : samples) {
        timing << f << ',' << sample.assembleSec << ',' << sample.solveSec << ',' << sample.derivativeSec
               << ',' << sample.worst.residual << '\n';
    }
    timing.close();
    if (!timing) throw std::runtime_error("Failed to write VF diagnostic timings");

    if (derivatives) {
        std::ofstream slopes(directory / "vf_derivative_check.csv");
        slopes.imbue(std::locale::classic());
        slopes << std::setprecision(17)
               << "frequency_hz,receive_port,incident_port,step_hz,re_per_hz,im_per_hz,fd_re_per_hz,fd_im_per_hz\n";
        for (const double f : frequencies) {
            const auto& ds = samples.at(f).dSdfPerHz;
            for (const double h : steps) {
                const auto& low = samples.at(f - h).point.values;
                const auto& high = samples.at(f + h).point.values;
                for (std::size_t i = 0; i < ds.size(); ++i) {
                    const auto difference = (high[i] - low[i]) / (2.0 * h);
                    slopes << f << ',' << (i % ports + 1) << ',' << (i / ports + 1) << ',' << h
                           << ',' << ds[i].real() << ',' << ds[i].imag()
                           << ',' << difference.real() << ',' << difference.imag() << '\n';
                }
            }
        }
        slopes.close();
        if (!slopes) throw std::runtime_error("Failed to write VF derivative comparisons");
    }
}

void VfOutput::writeSlopeObservations(const std::filesystem::path& directory,
                            const std::map<double, SlopeObservation>& observations, std::size_t ports) {
    if (directory.empty()) return;
    std::ofstream slopes(directory / "fit_slope_matrix.csv");
    std::ofstream stats(directory / "vf_slope_stats.csv");
    slopes.imbue(std::locale::classic());
    stats.imbue(std::locale::classic());
    slopes << std::setprecision(17) << "frequency_hz,receive_port,incident_port,re_per_hz,im_per_hz\n";
    stats << std::setprecision(17) << "frequency_hz,status,derivative_s,decision,next_value_hz,"
                                     "slope_cost_s,new_value_cost_s,slope_score,new_value_score,scoring_s\n";
    for (const auto& [f, slope] : observations) {
        stats << f << ',' << slope.status << ',' << slope.seconds << ',' << slope.decision << ',';
        if (slope.nextValueHz) stats << *slope.nextValueHz;
        stats << ',' << slope.slopeCost << ',' << slope.newValueCost << ',' << slope.slopeScore
              << ',' << slope.newValueScore << ',' << slope.scoringSec << '\n';
        for (std::size_t i = 0; i < slope.values.size(); ++i) {
            slopes << f << ',' << (i % ports + 1) << ',' << (i / ports + 1) << ','
                   << slope.values[i].real() << ',' << slope.values[i].imag() << '\n';
        }
    }
    slopes.close();
    stats.close();
    if (!slopes || !stats) throw std::runtime_error("Failed to write VF slope observations");
}

void VfOutput::writeFrozenModel(const std::filesystem::path& directory, const fastsweep::VectorFitModel& model,
                      const ProjectDefinition& project) {
    if (directory.empty()) return;
    std::ofstream out(directory / "vf_model.json");
    out.imbue(std::locale::classic());
    out << std::setprecision(17) << "{\n  \"frequency_scale_hz\": " << model.frequencyScaleHz()
        << ",\n  \"matrix_order\": \"incident_column_major\",\n  \"aedt_port_ids\": [";
    for (std::size_t i = 0; i < project.ports.size(); ++i) {
        if (i != 0) out << ", ";
        out << project.ports[i].id;
    }
    const auto writeComplex = [&](const auto& values) {
        for (std::size_t i = 0; i < values.size(); ++i) {
            if (i != 0) out << ", ";
            out << '[' << values[i].real() << ", " << values[i].imag() << ']';
        }
    };
    out << "],\n  \"poles\": [";
    writeComplex(model.poles);
    out << "],\n  \"direct\": [";
    for (std::size_t i = 0; i < model.directTerms().size(); ++i) {
        if (i != 0) out << ", ";
        out << model.directTerms()[i];
    }
    out << "],\n  \"pole_major_residues\": [";
    writeComplex(model.residues());
    out << "]\n}\n";
    out.close();
    if (!out) throw std::runtime_error("Failed to write the frozen VF model");
}

}  // namespace fem::post
