#pragma once

#include "bpfem/core/Types.hpp"

#include <filesystem>
#include <optional>
#include <string>
#include <vector>

namespace fem {

std::string readTextFile(const std::filesystem::path& path);
std::string trim(std::string s);
enum class EngineeringQuantity { Any, Scalar, Length, Frequency, Power, Angle, Resistance, Temperature, Time };

// Bare values use the caller's scale. Without a scale, only zero may omit the unit.
double parseEngineeringValue(std::string value, EngineeringQuantity expected = EngineeringQuantity::Any,
                             std::optional<double> bareScale = 1.0);
std::vector<double> buildFrequencies(const SweepDefinition& sweep, int maxPoints,
                                     std::optional<int> requestedPoints = std::nullopt);

}  // namespace fem
