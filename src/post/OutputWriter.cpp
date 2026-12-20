#include "bpfem/post/OutputWriter.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <stdexcept>

namespace fem {

void OutputWriter::writeSParameters(const std::filesystem::path& path, const std::vector<SParameterPoint>& data) {
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Cannot write S-parameter file: " + path.u8string());
    }
    auto db = [](const std::complex<double>& value) {
        return 20.0 * std::log10(std::max(std::abs(value), 1.0e-300));
    };
    out.imbue(std::locale::classic());
    out << "freq_Hz,S11_real,S11_imag,S11_dB,S21_real,S21_imag,S21_dB\n";
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto& row : data) {
        if (!std::isfinite(row.frequencyHz) || !std::isfinite(std::abs(row.s11))
            || !std::isfinite(std::abs(row.s21))) {
            throw std::runtime_error("Non-finite frequency or S parameter: " + path.u8string());
        }
        out << row.frequencyHz << ','
            << row.s11.real() << ',' << row.s11.imag() << ',' << db(row.s11) << ','
            << row.s21.real() << ',' << row.s21.imag() << ',' << db(row.s21) << '\n';
    }
    out.close();
    if (!out) throw std::runtime_error("Incomplete S-parameter write: " + path.u8string());
}

void OutputWriter::writeSMatrix(const std::filesystem::path& path,
                                const std::vector<SParameterMatrixPoint>& data,
                                std::size_t channelCount) {
    if (data.empty() || channelCount == 0
        || channelCount > std::numeric_limits<std::size_t>::max() / channelCount) {
        throw std::runtime_error("Invalid S-matrix dimensions: " + path.u8string());
    }
    double previousFrequency = 0.0;
    for (const auto& point : data) {
        if (!std::isfinite(point.frequencyHz) || point.frequencyHz <= previousFrequency
            || point.values.size() != channelCount * channelCount) {
            throw std::runtime_error("Invalid frequency or incomplete S matrix: " + path.u8string());
        }
        for (const auto value : point.values) {
            if (!std::isfinite(value.real()) || !std::isfinite(value.imag())) {
                throw std::runtime_error("Non-finite S-matrix element: " + path.u8string());
            }
        }
        previousFrequency = point.frequencyHz;
    }

    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write S-matrix file: " + path.u8string());
    out.imbue(std::locale::classic());
    out << "freq_Hz,receive_channel,incident_channel,S_real,S_imag\n";
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto& point : data) {
        for (std::size_t incident = 0; incident < channelCount; ++incident) {
            for (std::size_t receive = 0; receive < channelCount; ++receive) {
                const auto value = point.values[incident * channelCount + receive];
                out << point.frequencyHz << ',' << receive + 1 << ',' << incident + 1 << ','
                    << value.real() << ',' << value.imag() << '\n';
            }
        }
    }
    out.close();
    if (!out) throw std::runtime_error("Incomplete S-matrix write: " + path.u8string());
}

}  // namespace fem
