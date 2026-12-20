#pragma once

#include "bpfem/core/Types.hpp"

#include <cstddef>
#include <optional>
#include <regex>
#include <string>
#include <string_view>
#include <vector>

namespace fem::aedt {

// All offsets belong to the original byte buffer, never a re-encoded project.
inline constexpr auto noSection = std::string_view::npos;

struct AedtSection {
    std::string label;
    std::size_t parent;
    std::size_t markerBegin;
    std::size_t bodyBegin;
    std::size_t bodyEnd = noSection;
    std::size_t afterEnd = noSection;
};

std::vector<AedtSection> indexSections(std::string_view text);
std::string directFields(std::string_view text, const std::vector<AedtSection>& sections, std::size_t index);
std::optional<std::string> firstField(const std::string& fields, const std::regex& pattern);
void readMaterials(std::string_view text, const std::vector<AedtSection>& sections,
                   std::size_t design, ProjectDefinition& project);

}  // namespace fem::aedt
