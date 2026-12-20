#include "AedtSections.hpp"
#include "bpfem/core/Utilities.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace fem::aedt {
namespace {

// Only scalar material laws are implemented. An explicit but malformed or
// tensor-valued property must not fall back to vacuum or zero loss.
std::optional<double> readScalar(const std::string& fields, const std::string& name,
                                 const std::string& key, bool loss) {
    const std::regex assignment("(?:^|\\s)" + key + "[ \\t]*=[ \\t]*");
    std::smatch occurrence;
    if (!std::regex_search(fields, occurrence, assignment)) return std::nullopt;
    const auto diagnostic = "AEDT material '" + name + "' requires a finite "
        + (loss ? "nonnegative " : "") + "scalar " + key;
    const auto begin = occurrence[0].second;
    if (begin == fields.end() || *begin != '\'') throw std::runtime_error(diagnostic);
    const auto end = std::find(begin + 1, fields.end(), '\'');
    if (end == fields.end() || std::regex_search(end + 1, fields.end(), assignment))
        throw std::runtime_error(diagnostic);
    try {
        const double value = parseEngineeringValue(std::string(begin + 1, end), EngineeringQuantity::Scalar);
        if (!loss || value >= 0.) return value;
    } catch (const std::runtime_error& error) {
        throw std::runtime_error(diagnostic + ": " + error.what());
    } catch (const std::out_of_range&) {
        throw std::runtime_error(diagnostic);
    }
    throw std::runtime_error(diagnostic);
}

void readMaterial(std::string_view text, const std::vector<AedtSection>& sections,
                  std::size_t index, ProjectDefinition& project) {
    const auto& section = sections[index];
    const auto& name = section.label;
    const auto fields = directFields(text, sections, index);
    for (auto i = index + 1; i < sections.size() && sections[i].markerBegin < section.bodyEnd; ++i) {
        if (sections[i].parent != index) continue;
        const auto& key = sections[i].label;
        if (key == "permittivity" || key == "permeability" || key == "conductivity" ||
            key == "dielectric_loss_tangent" || key == "magnetic_loss_tangent") {
            throw std::runtime_error("AEDT material '" + name + "' requires scalar " + key);
        }
    }
    const auto eps = readScalar(fields, name, "permittivity", false);
    const auto mu = readScalar(fields, name, "permeability", false);
    const auto sigma = readScalar(fields, name, "conductivity", false);
    const auto dielectric = readScalar(fields, name, "dielectric_loss_tangent", true);
    const auto magnetic = readScalar(fields, name, "magnetic_loss_tangent", true);
    if (!eps && !mu && !sigma && !dielectric && !magnetic) return;
    Material value{name, eps.value_or(1.), mu.value_or(1.), sigma.value_or(0.),
                   dielectric.value_or(0.), magnetic.value_or(0.)};
    if (!project.materials.emplace(name, std::move(value)).second)
        throw std::runtime_error("Duplicate AEDT material definition '" + name + "'");
}

void readAssignment(const std::string& fields, ProjectDefinition& project) {
    // Skip quoted metadata before looking for bare field names, including
    // compact files with several properties on a single line.
    static const std::regex assignment(R"('[^'\r\n]*'|(?:^|\s)(Name|MaterialValue)[ \t]*=[ \t]*)");
    static const std::regex excluded(R"((?:^|\s)SolveInside\s*=\s*false(?:\s|$))");
    std::optional<std::string> name, material;
    bool invalidName = false;
    for (std::sregex_iterator it(fields.begin(), fields.end(), assignment), end; it != end; ++it) {
        if (!(*it)[1].matched) continue;
        const bool isName = (*it)[1] == "Name";
        const auto begin = static_cast<std::size_t>(it->position() + it->length());
        const auto close = fields.find_first_of("'\r\n", begin + 1);
        if (begin == fields.size() || fields[begin] != '\'' || close == std::string::npos || fields[close] != '\''
            || (close + 1 < fields.size() && fields.find_first_of(" \t\r\n", close + 1) != close + 1)) {
            if (!isName) throw std::runtime_error("Invalid AEDT MaterialValue for object '" + name.value_or("") + "'");
            invalidName = true;
            continue;
        }
        auto value = fields.substr(begin + 1, close - begin - 1);
        if (isName) {
            invalidName |= value.empty() || (name && *name != value);
            name = std::move(value);
            continue;
        }
        // Native projects wrap the literal in double quotes. Preserve their
        // empty sheet/operand marker, and compact inputs without that wrapper.
        if (value.size() >= 2 && value.front() == '"' && value.back() == '"')
            value = value.substr(1, value.size() - 2);
        if (value.find('"') != std::string::npos) throw std::runtime_error("Invalid AEDT MaterialValue quotes");
        if (material && *material != value) throw std::runtime_error("Conflicting AEDT MaterialValue assignments");
        material = std::move(value);
    }
    if (!material || material->empty()) return;  // groups and sheets need not have a volume material
    if (!name || invalidName) throw std::runtime_error("Missing or conflicting AEDT object Name for MaterialValue assignment");
    if (*material == "pec" && std::regex_search(fields, excluded)) project.excludedPecObjects.push_back(*name);
    const auto [entry, inserted] = project.bodyMaterials.emplace(*name, *material);
    if (!inserted && entry->second != *material)
        throw std::runtime_error("Conflicting AEDT material assignments for object '" + *name + "'");
}

}  // namespace

void readMaterials(std::string_view text, const std::vector<AedtSection>& sections,
                   std::size_t design, ProjectDefinition& project) {
    const auto selected = [&](const AedtSection& entry) {
        return design == noSection || (entry.markerBegin >= sections[design].bodyBegin &&
                                       entry.markerBegin < sections[design].bodyEnd);
    };
    const bool compact = std::none_of(sections.begin(), sections.end(), [](const auto& s) {
        return s.label == "Materials";
    });
    for (std::size_t i = 0; i < sections.size(); ++i) {
        const auto& s = sections[i];
        if (s.label == "Attributes" && selected(s)) readAssignment(directFields(text, sections, i), project);
        if (s.parent == noSection) {
            // Compact legacy inputs can put named materials at the top level.
            if (compact && design == noSection) readMaterial(text, sections, i, project);
            continue;
        }
        if (sections[s.parent].label != "Materials") continue;
        auto owner = s.parent;
        while (owner != noSection && sections[owner].label != "HFSSModel") owner = sections[owner].parent;
        if (owner == noSection || owner == design) readMaterial(text, sections, i, project);
    }
    if (project.materials.empty()) project.materials.emplace("vacuum", Material{"vacuum"});
}

}  // namespace fem::aedt
