#include "bpfem/core/Utilities.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <fstream>
#include <regex>
#include <stdexcept>
#include <unordered_map>

namespace fem {

std::string readTextFile(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    if (!in) {
        throw std::runtime_error("Cannot open file: " + path.u8string());
    }
    // ostream << streambuf can absorb an allocation failure and silently drop
    // part of an AEDT boundary. Append complete binary chunks directly.
    std::string text;
    std::array<char, 16384> chunk;
    while (in) {
        in.read(chunk.data(), static_cast<std::streamsize>(chunk.size()));
        text.append(chunk.data(), static_cast<std::size_t>(in.gcount()));
    }
    if (in.bad() || !in.eof()) throw std::runtime_error("I/O error while reading: " + path.u8string());
    return text;
}

std::string trim(std::string s) {
    auto notSpace = [](unsigned char ch) { return !std::isspace(ch); };
    s.erase(s.begin(), std::find_if(s.begin(), s.end(), notSpace));
    s.erase(std::find_if(s.rbegin(), s.rend(), notSpace).base(), s.end());
    return s;
}

double parseEngineeringValue(std::string value, EngineeringQuantity expected, std::optional<double> bareScale) {
    value = trim(value);
    if (value.size() >= 2 && (value.front() == '\'' || value.front() == '"') && value.front() == value.back()) {
        value = value.substr(1, value.size() - 2);
    }

    static const std::regex pattern(R"(^\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*([A-Za-z]*)\s*$)");
    std::smatch match;
    if (!std::regex_match(value, match, pattern)) {
        throw std::runtime_error("Unable to parse engineering value: " + value);
    }

    const double numeric = std::stod(match[1].str());
    const std::string unit = match[2].str();

    using Q = EngineeringQuantity;
    struct Unit { Q quantity; double multiplier; };
    static const std::unordered_map<std::string, Unit> units = {
        {"m", {Q::Length, 1.0}}, {"cm", {Q::Length, 1.0e-2}}, {"mm", {Q::Length, 1.0e-3}},
        {"um", {Q::Length, 1.0e-6}}, {"nm", {Q::Length, 1.0e-9}},
        {"in", {Q::Length, 0.0254}}, {"mil", {Q::Length, 2.54e-5}},
        {"Hz", {Q::Frequency, 1.0}}, {"kHz", {Q::Frequency, 1.0e3}}, {"MHz", {Q::Frequency, 1.0e6}},
        {"GHz", {Q::Frequency, 1.0e9}}, {"THz", {Q::Frequency, 1.0e12}},
        {"ohm", {Q::Resistance, 1.0}}, {"Ohm", {Q::Resistance, 1.0}}, {"Ohms", {Q::Resistance, 1.0}},
        {"deg", {Q::Angle, 1.0}}, {"W", {Q::Power, 1.0}}, {"cel", {Q::Temperature, 1.0}}, {"ps", {Q::Time, 1.0e-12}}
    };

    double scale = bareScale.value_or(1.0);
    if (!unit.empty()) {
        const auto found = units.find(unit);
        if (found == units.end()) throw std::runtime_error("Unsupported engineering unit: " + unit);
        if (expected != Q::Any && expected != found->second.quantity) {
            throw std::runtime_error("Incompatible engineering unit in " + value);
        }
        scale = found->second.multiplier;
    } else if (!bareScale && numeric != 0.0) {
        throw std::runtime_error("Explicit unit required for " + value);
    }
    if (!std::isfinite(numeric * scale)) throw std::runtime_error("Non-finite engineering value: " + value);
    return numeric * scale;
}

std::vector<double> buildFrequencies(const SweepDefinition& sweep, int maxPoints,
                                     std::optional<int> requestedPoints) {
    const int count = requestedPoints.value_or(maxPoints > 0 ? std::min(maxPoints, sweep.count) : sweep.count);
    if (count < 1 || !std::isfinite(sweep.startHz) || !std::isfinite(sweep.endHz)
        || sweep.startHz <= 0.0 || sweep.endHz < sweep.startHz || (count > 1 && sweep.startHz == sweep.endHz)) {
        throw std::runtime_error("Expected a finite positive sweep band and a valid point count");
    }
    std::vector<double> frequencies;
    frequencies.reserve(static_cast<std::size_t>(count));
    if (count == 1) {
        frequencies.push_back(requestedPoints ? 0.5 * sweep.startHz + 0.5 * sweep.endHz
            : (sweep.setupFrequencyHz > 0.0 ? sweep.setupFrequencyHz : sweep.startHz));
        return frequencies;
    }
    for (int i = 0; i < count; ++i) {
        const double t = static_cast<double>(i) / static_cast<double>(count - 1);
        const double frequency = (1.0 - t) * sweep.startHz + t * sweep.endHz;
        if (!std::isfinite(frequency) || (!frequencies.empty() && frequency <= frequencies.back())) {
            throw std::runtime_error("Requested grid does not produce distinct frequencies in this band");
        }
        frequencies.push_back(frequency);
    }
    return frequencies;
}

}  // namespace fem
