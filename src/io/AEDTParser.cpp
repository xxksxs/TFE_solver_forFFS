#include "bpfem/io/AEDTParser.hpp"
#include "AedtSections.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "bpfem/core/Utilities.hpp"
#include "bpfem/core/Utf8.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <map>
#include <new>
#include <regex>
#include <stdexcept>
#include <unordered_set>
#include <utility>
#include <vector>

namespace fem {
namespace aedt {

std::vector<AedtSection> indexSections(std::string_view text) {
    static const std::regex sectionMarker(R"(^[ \t]*\$(begin|end)[ \t]+'([^'\r\n]+)'[ \t\r]*$)");
    std::vector<AedtSection> sections;
    std::size_t current = noSection;
    for (std::size_t begin = 0; begin < text.size();) {
        const std::size_t end = std::min(text.find('\n', begin), text.size());
        const std::size_t next = end < text.size() ? end + 1 : end;
        const auto line = text.substr(begin, end - begin);
        const auto first = line.find_first_not_of(" \t");
        std::match_results<std::string_view::const_iterator> match;
        if (first != std::string_view::npos && line[first] == '$'
            && std::regex_match(line.begin(), line.end(), match, sectionMarker)) {
            if (match[1] == "begin") {
                sections.push_back({match[2].str(), current, begin, next});
                current = sections.size() - 1;
            } else if (current != noSection && match[2] == sections[current].label) {
                sections[current].bodyEnd = begin;
                sections[current].afterEnd = next;
                current = sections[current].parent;
            }
        }
        begin = next;
    }
    return sections;
}

std::string directFields(std::string_view text, const std::vector<AedtSection>& sections, std::size_t index) {
    const auto& scope = sections[index];
    if (scope.bodyEnd == noSection) throw std::runtime_error("Unclosed AEDT section '" + scope.label + "'");
    std::string fields;
    auto cursor = scope.bodyBegin;
    for (std::size_t child = index + 1; child < sections.size() && sections[child].markerBegin < scope.bodyEnd; ++child) {
        if (sections[child].parent != index) continue;
        fields += text.substr(cursor, sections[child].markerBegin - cursor);
        cursor = sections[child].afterEnd;
    }
    fields += text.substr(cursor, scope.bodyEnd - cursor);
    return fields;
}

std::optional<std::string> firstField(const std::string& fields, const std::regex& pattern) {
    std::smatch match;
    if (std::regex_search(fields, match, pattern)) return match[1].str();
    return std::nullopt;
}

}  // namespace aedt

namespace {
using aedt::AedtSection;
using aedt::directFields;
using aedt::firstField;
using aedt::indexSections;
using aedt::noSection;

int integerField(std::string token, const std::string& key, int minimum) {
    token = trim(std::move(token));
    const auto* last = token.data() + token.size();
    int result{};
    const auto parsed = std::from_chars(token.data(), last, result);
    if (parsed.ec != std::errc{} || parsed.ptr != last || result < minimum) {
        throw std::runtime_error("Invalid AEDT " + key + ": " + token);
    }
    return result;
}

std::size_t selectDesign(std::string_view text, const std::vector<AedtSection>& sections, std::string_view design) {
    static const std::regex nameField(R"((?:^|\n)[ \t]*Name[ \t]*=[ \t]*'([^'\r\n]+)')");
    bool anyModel = false;
    std::size_t selection = noSection;
    for (std::size_t index = 0; index < sections.size(); ++index) {
        const auto& section = sections[index];
        if (section.label != "HFSSModel" || (section.parent != noSection && sections[section.parent].label != "AnsoftProject")) {
            continue;
        }
        anyModel = true;
        if (section.bodyEnd == noSection) throw std::runtime_error("Unclosed AEDT HFSSModel section");
        if (!design.empty() && firstField(directFields(text, sections, index), nameField).value_or("") != design) continue;
        if (selection != noSection) {
            throw std::runtime_error(design.empty() ? "Multiple AEDT HFSSModel designs require an explicit design selection"
                                                  : "Ambiguous AEDT HFSSModel design name '" + std::string(design) + "'");
        }
        selection = index;
    }
    if (anyModel && selection == noSection) {
        throw std::runtime_error("AEDT HFSSModel design '" + std::string(design) + "' was not found");
    }
    return selection;
}

std::size_t requireChild(const std::vector<AedtSection>& sections, std::size_t parent, std::string_view label) {
    const auto& scope = sections[parent];
    std::size_t selection = noSection;
    for (std::size_t index = parent + 1; index < sections.size() && sections[index].markerBegin < scope.bodyEnd; ++index) {
        if (sections[index].parent != parent || sections[index].label != label) continue;
        if (selection != noSection) {
            throw std::runtime_error("Ambiguous AEDT section '" + std::string(label) + "' under '" + scope.label + "'");
        }
        selection = index;
    }
    if (selection == noSection) {
        throw std::runtime_error("AEDT section '" + std::string(label) + "' was not found under '" + scope.label + "'");
    }
    return selection;
}

template<class Consume>
void forEachBoundary(const std::string& text, const std::vector<AedtSection>& sections, Consume consume) {
    for (std::size_t index = 0; index < sections.size(); ++index) {
        const auto& section = sections[index];
        const bool compact = section.parent == noSection && section.label.find_first_not_of("0123456789") == std::string::npos;
        const bool inBoundaries = section.parent != noSection && sections[section.parent].label == "Boundaries"
            && (sections[section.parent].parent == noSection || sections[sections[section.parent].parent].label == "BoundarySetup");
        if (compact || inBoundaries) {
            consume(section.label, directFields(text, sections, index),
                text.substr(section.bodyBegin, section.bodyEnd - section.bodyBegin));
        }
    }
}

// Only inspect geometry directly assigned to this boundary. Lists on walls
// can span several lines. A wave port has a single face OR a single sheet.
std::string boundaryList(const std::string& fields, const std::string& key) {
    const std::regex marker("(?:^|\\n)[ \\t]*" + key + "[ \\t]*\\(");
    std::optional<std::string> result;
    for (std::sregex_iterator it(fields.begin(), fields.end(), marker), end; it != end; ++it) {
        const auto begin = static_cast<std::size_t>(it->position() + it->length());
        const auto close = fields.find(')', begin);
        if (close == std::string::npos ||
            fields.find_first_not_of(" \t\r", close + 1) < fields.find('\n', close + 1)) {
            throw std::runtime_error("Malformed AEDT " + key + " list");
        }
        auto value = trim(fields.substr(begin, close - begin));
        if (result && *result != value) throw std::runtime_error("Conflicting AEDT " + key + " lists");
        result = std::move(value);
    }
    return result.value_or("");
}

// An absent switch is off. A malformed or ambiguous assignment cannot
// silently choose a different reference plane, impedance or polarity.
std::optional<std::string> portAssignment(const std::string& text, const std::string& field) {
    const std::regex line("(?:^|\\n)[ \\t]*" + field + "[ \\t]*=([^\\r\\n]*)");
    std::optional<std::string> value;
    for (std::sregex_iterator it(text.begin(), text.end(), line), end; it != end; ++it) {
        const auto token = trim((*it)[1].str());
        if (value && *value != token) throw std::runtime_error("Conflicting AEDT " + field + " values");
        value = token;
    }
    return value;
}

std::optional<std::string> portValue(const std::string& text, const std::string& field) {
    const auto value = portAssignment(text, field);
    if (!value) return std::nullopt;
    if (value->size() < 2 || value->front() != '\'' || value->find('\'', 1) != value->size() - 1) {
        throw std::runtime_error("Expected a single quoted AEDT " + field + " value");
    }
    return value->substr(1, value->size() - 2);
}

bool portFlag(const std::string& text, const std::string& field) {
    const auto value = portAssignment(text, field);
    if (!value || *value == "false") return false;
    if (*value == "true") return true;
    throw std::runtime_error("Expected true or false for AEDT " + field);
}

PortParameters readPortParameters(const std::string& direct, const std::string& body, bool lumped) {
    PortParameters parameters;
    const auto sections = indexSections(body);
    std::string modeFields;
    std::size_t mode = noSection;
    for (std::size_t index = 0; index < sections.size(); ++index) {
        const auto& section = sections[index];
        if (section.label != "Mode1" || section.parent == noSection
            || sections[section.parent].label != "Modes" || sections[section.parent].parent != noSection) continue;
        if (mode != noSection) throw std::runtime_error("Repeated port Mode1");
        mode = index;
        modeFields = directFields(body, sections, index);
    }
    parameters.usesIntegrationLine = portFlag(modeFields, "UseIntLine");
    parameters.characteristicImpedance = portValue(modeFields, "CharImp").value_or("");
    if (parameters.usesIntegrationLine) {
        const auto line = requireChild(sections, mode, "IntLine");
        std::vector<std::size_t> positions;
        for (std::size_t index = 0; index < sections.size(); ++index) {
            if (sections[index].parent == line && sections[index].label == "GeometryPosition") {
                positions.push_back(index);
            }
        }
        if (positions.size() != 2) throw std::runtime_error("Port integration line requires two AEDT positions");
        const std::array<std::string, 3> coordinates{"XPosition", "YPosition", "ZPosition"};
        for (std::size_t point = 0; point < positions.size(); ++point) {
            const auto data = directFields(body, sections, positions[point]);
            if (portFlag(data, "IsAttachedToEntity")) {
                if (portValue(data, "PositionType") != "EdgeCenter") {
                    throw std::runtime_error("Unsupported attached port integration-line position");
                }
                parameters.integrationEdgeIds[point] = integerField(
                    portAssignment(data, "EntityID").value_or(""), "integration-line EntityID", 0);
                continue;
            }
            for (std::size_t axis = 0; axis < coordinates.size(); ++axis) {
                const auto token = portValue(data, coordinates[axis]);
                if (!token || token->empty()) throw std::runtime_error("Incomplete integration-line coordinates");
                parameters.integrationCoordinates[point * 3 + axis] = *token;
            }
        }
    }
    if (portFlag(direct, "DoDeembed")) {
        if (lumped) throw std::runtime_error("Lumped port deembedding calibration is unsupported");
        const auto distance = portValue(direct, "DeembedDist");
        if (!distance) throw std::runtime_error("Wave port deembedding requires a distance");
        parameters.deembedDistanceMeters = parseEngineeringValue(*distance, EngineeringQuantity::Length, std::nullopt);
    }
    if (lumped) {
        auto resistance = portValue(direct, "Impedance");
        if (!resistance) resistance = portValue(direct, "FullResistance");
        if (!resistance || !parameters.usesIntegrationLine) {
            throw std::runtime_error("Driven Modal lumped port requires impedance and an integration line");
        }
        if (const auto reactance = portValue(direct, "FullReactance");
            reactance && parseEngineeringValue(*reactance, EngineeringQuantity::Resistance) != 0.0) {
            throw std::runtime_error("Reactive lumped port impedances are unsupported");
        }
        parameters.lumpedResistanceOhm = parseEngineeringValue(*resistance, EngineeringQuantity::Resistance);
        if (*parameters.lumpedResistanceOhm <= 0.0) {
            throw std::runtime_error("Lumped port requires positive real impedance");
        }
    }
    if (portFlag(direct, "DoRenorm") || (lumped && portFlag(direct, "RenormalizeAllTerminals")
        && portValue(modeFields, "RenormImp"))) {
        auto value = portValue(direct, "RenormValue");
        if (!value) value = portValue(modeFields, "RenormImp");
        if (!value) throw std::runtime_error("Port renormalization requires an explicit reference impedance");
        parameters.targetReferenceOhm = parseEngineeringValue(*value, EngineeringQuantity::Resistance);
        if (*parameters.targetReferenceOhm <= 0.0) {
            throw std::runtime_error("Port renormalization requires positive real reference impedance");
        }
    }
    return parameters;
}

SweepDefinition sweepDefinition(const std::string& setupFields, const std::string& sweepFields, bool selected) {
    const auto field = [](const std::string& fields, const std::string& key) {
        return firstField(fields, std::regex("(?:^|\\n)[ \\t]*" + key + "[ \\t]*=([^\\r\\n]*)"));
    };
    const auto frequency = [&](const std::string& fields, const std::string& key, double fallback) {
        const auto value = field(fields, key);
        if (!value) {
            if (selected) throw std::runtime_error("AEDT selected sweep scope requires a scalar " + key);
            return fallback;
        }
        try {
            const double hz = parseEngineeringValue(*value, EngineeringQuantity::Frequency);
            if (hz > 0.0) return hz;
        } catch (const std::exception& error) {
            throw std::runtime_error("Invalid AEDT " + key + ": " + error.what());
        }
        throw std::runtime_error("Invalid AEDT " + key + ": expected a positive frequency");
    };
    SweepDefinition result;
    result.setupFrequencyHz = frequency(setupFields, "Frequency", 41.5e9);
    result.startHz = frequency(sweepFields, "RangeStart", result.setupFrequencyHz);
    result.endHz = frequency(sweepFields, "RangeEnd", result.setupFrequencyHz);
    if (result.endHz < result.startHz) throw std::runtime_error("AEDT RangeEnd precedes RangeStart");
    if (const auto count = field(sweepFields, "RangeCount")) {
        result.count = integerField(*count, "RangeCount", 1);
    }
    return result;
}

SweepDefinition selectedSweepDefinition(const std::string& text, const std::vector<AedtSection>& sections,
                                        std::size_t model, std::string_view setup, std::string_view sweep) {
    const auto analysis = requireChild(sections, model, "AnalysisSetup");
    const auto setups = requireChild(sections, analysis, "SolveSetups");
    const auto selectedSetup = requireChild(sections, setups, setup);
    const auto sweeps = requireChild(sections, selectedSetup, "Sweeps");
    const auto selectedSweep = requireChild(sections, sweeps, sweep);
    return sweepDefinition(directFields(text, sections, selectedSetup), directFields(text, sections, selectedSweep), true);
}

// A saved report or a nested context can contain its own source settings.
// Only consume the selected design's live Solutions or compact input fields.
bool sourceScope(const std::vector<AedtSection>& sections, std::size_t offset) {
    const auto next = std::upper_bound(sections.begin(), sections.end(), offset,
        [](auto pos, const auto& section) { return pos < section.markerBegin; });
    if (next == sections.begin()) return true;
    auto index = static_cast<std::size_t>(next - sections.begin() - 1);
    while (index != noSection && sections[index].afterEnd <= offset) index = sections[index].parent;
    if (index == noSection) return true;
    const auto& scope = sections[index];
    if (scope.parent == noSection) return scope.label == "Solutions" || scope.label == "Boundaries";
    return scope.label == "Boundaries" && sections[scope.parent].label == "BoundarySetup";
}

// Keep quoted commas and parentheses inside the value: an unsupported
// power expression must reach the unit parser, not erase the whole drive.
std::map<std::string, std::string> sourceFields(const std::string& text, std::size_t& cursor) {
    std::map<std::string, std::string> fields;
    bool quoted = false;
    std::size_t depth = 0;
    auto start = cursor;
    for (auto pos = start; pos < text.size(); ++pos) {
        const char c = text[pos];
        if (c == '\'') quoted = !quoted;
        if (quoted) continue;
        if (c == '(') ++depth;
        if (c == ')' && depth) { --depth; continue; }
        if (depth || (c != ',' && c != ')')) continue;
        const auto field = trim(text.substr(start, pos - start));
        const auto equal = field.find('=');
        const auto key = trim(field.substr(0, equal));
        if (key == "ID" || key == "Index" || key == "Magnitude" || key == "Phase") {
            if (equal == std::string::npos) throw std::runtime_error("Missing AEDT source value for " + key);
            auto value = trim(field.substr(equal + 1));
            if (key == "Magnitude" || key == "Phase") {
                if (value.size() < 2 || value.front() != '\'' || value.find('\'', 1) != value.size() - 1)
                    throw std::runtime_error("Invalid AEDT source " + key);
                value = value.substr(1, value.size() - 2);
            }
            const auto [it, inserted] = fields.emplace(key, value);
            if (!inserted && it->second != value) throw std::runtime_error("Conflicting AEDT source " + key);
        }
        if (c == ')') {
            cursor = pos + 1;
            return fields;
        }
        start = pos + 1;
    }
    throw std::runtime_error("Unclosed AEDT SourceEntry");
}

void readSources(const std::string& text, const std::vector<AedtSection>& sections, ProjectDefinition& project) {
    // SourceEntry.Index identifies the mode on a physical port. The
    // single-column contract drives the primary mode only. A passive
    // auxiliary entry must not overwrite that source (in either order).
    constexpr std::string_view marker = "SourceEntry";
    std::unordered_set<int> primarySources;
    for (std::size_t cursor = 0; cursor < text.size();) {
        const auto pos = text.find(marker, cursor);
        if (pos == std::string::npos) break;
        // Match at a line start or immediately after the preceding record,
        // never in an arbitrary binary fragment or quoted property.
        const auto newline = text.rfind('\n', pos);
        const auto begin = newline == std::string::npos ? cursor : std::max(cursor, newline + 1);
        cursor = pos + marker.size();
        const auto open = text.find_first_not_of(" \t", cursor);
        if (text.find_first_not_of(" \t", begin) != pos || open == std::string::npos
            || text[open] != '(' || !sourceScope(sections, pos)) continue;
        cursor = open + 1;
        const auto fields = sourceFields(text, cursor);
        if (!fields.count("ID")) throw std::runtime_error("Missing AEDT source port ID");
        const int id = integerField(fields.at("ID"), "source port ID", 0);
        const auto label = "AEDT source on port ID " + std::to_string(id);
        const auto index = fields.count("Index") ? integerField(fields.at("Index"), label + " mode index", 0) : 0;
        const auto quantity = [&](const std::string& key, EngineeringQuantity unit) {
            if (!fields.count(key)) throw std::runtime_error(label + " requires " + key);
            try {
                return parseEngineeringValue(fields.at(key), unit);
            } catch (const std::runtime_error& error) {
                throw std::runtime_error(label + " " + key + ": " + error.what());
            } catch (const std::out_of_range&) {
                throw std::runtime_error(label + " " + key + " is out of range");
            }
        };
        const double mag = quantity("Magnitude", EngineeringQuantity::Power);
        const double phase = quantity("Phase", EngineeringQuantity::Angle);
        if (mag < 0.0) throw std::runtime_error(label + " has negative power");
        const auto port = std::find_if(project.ports.begin(), project.ports.end(),
                                      [id](const auto& p) { return p.id == id; });
        if (port == project.ports.end()) {
            if (mag > 0.0) throw std::runtime_error(label + " has no corresponding port");
            continue;
        }
        if (index != 0) {
            if (mag > 0.0) throw std::runtime_error(label + " uses unsupported active mode index " + std::to_string(index));
            continue;
        }
        if (!primarySources.insert(id).second && (port->magnitudeW != mag || port->phaseDeg != phase)) {
            throw std::runtime_error("Conflicting primary definitions for " + label);
        }
        port->magnitudeW = mag;
        port->phaseDeg = phase;
        port->excited = mag > 0.0;
    }
}

}  // namespace

ProjectDefinition AEDTParser::parse(const std::filesystem::path& path, std::string_view design,
                                    std::string_view setup, std::string_view sweep) const {
    const StageTimer timer(&RunProfile::projectImport);
    const std::string text = readTextFile(path);
    const auto sections = indexSections(text);
    const auto scope = selectDesign(text, sections, design);
    const std::string designText = scope == noSection ? text
        : text.substr(sections[scope].bodyBegin, sections[scope].bodyEnd - sections[scope].bodyBegin);
    if (scope != noSection) {
        const auto settings = directFields(text, sections, scope);
        const auto solution = portValue(settings, "SolutionType");
        if (solution && *solution != "DrivenModal") {
            throw std::runtime_error("Unsupported AEDT solution type: " + *solution + " (expected DrivenModal)");
        }
    }
    ProjectDefinition project;
    parseVariables(designText, project);
    aedt::readMaterials(text, sections, scope, project);
    project.hasScopedBodyAssignments = scope != noSection && !project.bodyMaterials.empty();
    project.sweep = scope != noSection && (!setup.empty() || !sweep.empty())
        ? selectedSweepDefinition(text, sections, scope, setup, sweep)
        : sweepDefinition(designText, designText, false);
    parsePorts(designText, project);
    return project;
}

std::optional<AedtSweepRange> AEDTParser::readSweepRange(const std::filesystem::path& path, std::string_view design,
                                                       std::string_view setup, std::string_view sweep) const {
    const auto text = readTextFile(path);
    const auto sections = indexSections(text);
    const auto model = selectDesign(text, sections, design);
    if (model == noSection) return std::nullopt;
    const auto range = selectedSweepDefinition(text, sections, model, setup, sweep);
    return AedtSweepRange{range.setupFrequencyHz, range.startHz, range.endHz};
}

void AEDTParser::parseVariables(const std::string& text, ProjectDefinition& project) {
    const std::regex variablePattern(R"(VariableProp\('([^']+)'\s*,\s*'[^']*'\s*,\s*'[^']*'\s*,\s*'([^']+)'\))");
    for (std::sregex_iterator it(text.begin(), text.end(), variablePattern), end; it != end; ++it) {
        const std::string name = (*it)[1].str();
        try {
            project.variablesSI[name] = parseEngineeringValue((*it)[2].str());
        } catch (const std::bad_alloc&) {
            throw;
        } catch (...) {
            project.variablesSI[name] = 0.0;
        }
    }
}

void AEDTParser::parsePorts(const std::string& text, ProjectDefinition& project) {
    static const std::regex faceListPattern(R"(^\s*\d+\s*(?:,\s*\d+\s*)*$)");
    static const std::regex digits(R"(\d+)");
    const auto sections = indexSections(text);
    forEachBoundary(text, sections, [&](const std::string& label, const std::string& body, const std::string& fullBoundary) {
        const auto type = portValue(body, "BoundType");
        const auto faces = boundaryList(body, "Faces");
        const auto objects = boundaryList(body, "Objects");
        if (!type) {
            if (!faces.empty() || !objects.empty() || portAssignment(body, "NumModes"))
                throw std::runtime_error("Missing AEDT BoundType for boundary '" + label + "'");
            return;
        }
        const auto name = portValue(body, "Name").value_or(label);
        const auto rawId = portAssignment(body, "ID");
        const auto id = trim(rawId.value_or(""));
        const std::string description = "AEDT boundary type '" + *type + "' on '" + name + "'"
            + (id.empty() ? "" : " (ID=" + id + ')');
        if (*type == "Perfect E" || *type == "Perfect H") {
            if (!std::regex_match(faces, faceListPattern) || !objects.empty()) {
                throw std::runtime_error(description + " requires an explicit Faces(...) list");
            }
            std::vector<int> faceIds;
            for (std::sregex_iterator face(faces.begin(), faces.end(), digits), last; face != last; ++face) {
                try {
                    faceIds.push_back(std::stoi(face->str()));
                } catch (const std::out_of_range&) {
                    throw std::runtime_error(description + " has an out-of-range face ID");
                }
            }
            if (*type == "Perfect H") project.perfectHBoundaries.push_back({name, id, std::move(faceIds)});
            else project.explicitPecFaces.insert(project.explicitPecFaces.end(), faceIds.begin(), faceIds.end());
            return;
        }
        const bool lumped = *type == "Lumped Port";
        if (*type != "Wave Port" && !lumped) {
            throw std::runtime_error("Unsupported " + description
                + (!faces.empty() ? " Faces(" + faces + ')' : "")
                + (!objects.empty() ? " Objects(" + objects + ')' : ""));
        }
        PortDefinition port;
        port.name = name;
        if (rawId) port.id = integerField(id, "port ID", 0);
        // Validate the exported label only. AEDT may embed arbitrary binary data.
        if (!fem::text::validUtf8(port.name)) {
            throw std::runtime_error("Invalid UTF-8 in AEDT port ID " + std::to_string(port.id) + " name");
        }
        if (!faces.empty() && !objects.empty()) throw std::runtime_error(description + " has both Faces and Objects");
        if (!faces.empty()) port.faceId = integerField(faces, description + " Faces", 0);
        if (!objects.empty()) port.objectId = integerField(objects, description + " Objects", 0);
        if (const auto modes = portAssignment(body, "NumModes"))
            port.modes = integerField(*modes, description + " NumModes", 1);
        try {
            port.parameters = readPortParameters(body, fullBoundary, lumped);
            if (lumped && port.modes != 1) throw std::runtime_error("Only single-mode lumped ports are supported");
        } catch (const std::exception& error) {
            throw std::runtime_error(description + ": " + error.what());
        }
        if (std::any_of(project.ports.begin(), project.ports.end(),
                        [&](const auto& previous) { return previous.id == port.id; })) {
            throw std::runtime_error("Duplicate or missing AEDT port ID " + std::to_string(port.id));
        }
        project.ports.push_back(std::move(port));
    });

    readSources(text, sections, project);
    std::sort(project.ports.begin(), project.ports.end(), [](const auto& a, const auto& b) { return a.id < b.id; });
}

}  // namespace fem
