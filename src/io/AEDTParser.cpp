#include "bpfem/io/AEDTParser.hpp"
#include "bpfem/core/RunProfile.hpp"

#include "bpfem/core/Utilities.hpp"

#include <algorithm>
#include <charconv>
#include <cmath>
#include <regex>
#include <stdexcept>
#include <utility>
#include <vector>

namespace fem {
namespace {

constexpr auto noSection = std::string_view::npos;

struct AedtSection {
    std::string label;
    std::size_t parent;
    std::size_t markerBegin;
    std::size_t bodyBegin;
    std::size_t bodyEnd = noSection;
    std::size_t afterEnd = noSection;
};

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
void forEachBoundary(const std::string& text, Consume consume) {
    const auto sections = indexSections(text);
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

std::optional<std::string> portValue(const std::string& text, const std::string& field) {
    return firstField(text, std::regex("(?:^|\\n)[ \\t]*" + field + "[ \\t]*=[ \\t]*'([^'\\r\\n]*)'"));
}

bool portFlag(const std::string& text, const std::string& field) {
    return firstField(text, std::regex("(?:^|\\n)[ \\t]*" + field + "[ \\t]*=[ \\t]*(true|false)\\b"))
        .value_or("false") == "true";
}

PortParameters readPortParameters(const std::string& direct, const std::string& body, bool lumped) {
    PortParameters parameters;
    const auto sections = indexSections(body);
    std::string modeFields;
    std::size_t mode = noSection;
    for (std::size_t index = 0; index < sections.size(); ++index) {
        const auto& section = sections[index];
        if (section.label != "Mode1" || section.parent == noSection
            || sections[section.parent].label != "Modes") continue;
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
                const auto id = firstField(data, std::regex(R"((?:^|\n)[ \t]*EntityID[ \t]*=[ \t]*([0-9]+)\b)"));
                if (!id || portValue(data, "PositionType") != "EdgeCenter") {
                    throw std::runtime_error("Unsupported attached port integration-line position");
                }
                parameters.integrationEdgeIds[point] = std::stoi(*id);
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
        const auto token = trim(*count);
        const auto end = token.data() + token.size();
        const auto parsed = std::from_chars(token.data(), end, result.count);
        if (parsed.ec != std::errc{} || parsed.ptr != end || result.count < 1) {
            throw std::runtime_error("Invalid AEDT RangeCount: " + token);
        }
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
    parseMaterials(text, designText, project);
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
        } catch (...) {
            project.variablesSI[name] = 0.0;
        }
    }
}

void AEDTParser::parseMaterials(const std::string& text, const std::string& designText, ProjectDefinition& project) {
    const std::string beginMarker = "$begin 'Materials'";
    const std::string endMarker = "$end 'Materials'";
    const std::size_t begin = text.find(beginMarker);
    const std::size_t end = text.find(endMarker, begin == std::string::npos ? 0 : begin);
    const std::string materialText = begin == std::string::npos || end == std::string::npos
                                   ? text
                                   : text.substr(begin + beginMarker.size(), end - begin - beginMarker.size());
    const std::regex blockPattern(R"(\$begin '([^']+)'([\s\S]*?)\$end '\1')");
    static const std::regex scalarLiteral(R"(^\s*[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s*$)");
    for (std::sregex_iterator it(materialText.begin(), materialText.end(), blockPattern), last; it != last; ++it) {
        Material material;
        material.name = (*it)[1].str();
        const std::string body = (*it)[2].str();
        const auto eps = captureValue(body, R"((?:^|\s)permittivity='([^']+)')");
        const auto mu = captureValue(body, R"((?:^|\s)permeability='([^']+)')");
        const auto sigma = captureValue(body, R"((?:^|\s)conductivity='([^']+)')");
        const auto lossTangent = [&](const std::string& key) -> std::optional<double> {
            const auto value = captureValue(body, "(?:^|\\s)" + key + "[ \\t]*=[ \\t]*'([^']*)'");
            if (!value && !std::regex_search(body, std::regex("(?:^|\\s)" + key + "[ \\t]*=|\\$begin[ \\t]+'" + key + "'"))) {
                return std::nullopt;
            }
            const std::string diagnostic = "AEDT material '" + material.name + "' requires a finite nonnegative scalar " + key;
            if (!value || !std::regex_match(*value, scalarLiteral)) throw std::runtime_error(diagnostic);
            double tangent;
            try {
                tangent = parseEngineeringValue(*value);
            } catch (const std::exception&) {
                throw std::runtime_error(diagnostic);
            }
            if (!std::isfinite(tangent) || tangent < 0.0) throw std::runtime_error(diagnostic);
            return tangent;
        };
        const auto dielectricLoss = lossTangent("dielectric_loss_tangent");
        const auto magneticLoss = lossTangent("magnetic_loss_tangent");
        if (!eps && !mu && !sigma && !dielectricLoss && !magneticLoss) continue;
        if (eps) material.relativePermittivity = parseEngineeringValue(*eps, EngineeringQuantity::Scalar);
        if (mu) material.relativePermeability = parseEngineeringValue(*mu, EngineeringQuantity::Scalar);
        if (sigma) material.conductivity = parseEngineeringValue(*sigma, EngineeringQuantity::Scalar);
        material.dielectricLossTangent = dielectricLoss.value_or(0.0);
        material.magneticLossTangent = magneticLoss.value_or(0.0);
        project.materials[material.name] = material;
    }
    if (project.materials.empty()) {
        project.materials["vacuum"] = Material{"vacuum", 1.0, 1.0, 0.0};
    }
    const std::regex attributesPattern(R"(\$begin 'Attributes'([\s\S]*?)\$end 'Attributes')");
    for (std::sregex_iterator it(designText.begin(), designText.end(), attributesPattern), last; it != last; ++it) {
        const std::string attributes = (*it)[1].str();
        const auto name = captureValue(attributes, R"((?:^|\s)Name='([^']+)')");
        const auto material = captureValue(attributes, R"mat((?:^|\s)MaterialValue='"?([^'"]+)"?')mat");
        if (name && material) {
            static const std::regex excluded(R"((?:^|\s)SolveInside\s*=\s*false(?:\s|$))");
            if (*material == "pec" && std::regex_search(attributes, excluded)) {
                project.excludedPecObjects.push_back(*name);
            }
            const auto [entry, inserted] = project.bodyMaterials.emplace(*name, *material);
            if (!inserted && entry->second != *material) {
                throw std::runtime_error("Conflicting AEDT material assignments for object '" + *name + "'");
            }
        }
    }
}

void AEDTParser::parsePorts(const std::string& text, ProjectDefinition& project) {
    static const std::regex typePattern(R"((?:^|\n)[ \t]*BoundType[ \t]*=[ \t]*'([^'\r\n]*)')");
    static const std::regex namePattern(R"((?:^|\n)[ \t]*Name[ \t]*=[ \t]*'([^'\r\n]+)')");
    static const std::regex idPattern(R"((?:^|\n)[ \t]*ID[ \t]*=[ \t]*([0-9]+))");
    static const std::regex facesPattern(R"((?:^|\n)[ \t]*Faces[ \t]*\(([^)]*)\))");
    static const std::regex objectsPattern(R"((?:^|\n)[ \t]*Objects[ \t]*\(([^)]*)\))");
    static const std::regex faceListPattern(R"(^\s*\d+\s*(?:,\s*\d+\s*)*$)");
    static const std::regex digits(R"(\d+)");
    forEachBoundary(text, [&](const std::string& label, const std::string& body, const std::string& fullBoundary) {
        const auto field = [&body](const std::regex& pattern) { return firstField(body, pattern); };
        const auto type = field(typePattern);
        if (!type) return;
        const auto name = field(namePattern).value_or(label);
        const auto id = field(idPattern).value_or("");
        const auto faces = field(facesPattern);
        const auto objects = field(objectsPattern);
        const std::string description = "AEDT boundary type '" + *type + "' on '" + name + "'"
            + (id.empty() ? "" : " (ID=" + id + ')');
        if (*type == "Perfect E" || *type == "Perfect H") {
            if (!faces || !std::regex_match(*faces, faceListPattern) || (objects && !trim(*objects).empty())) {
                throw std::runtime_error(description + " requires an explicit Faces(...) list");
            }
            std::vector<int> faceIds;
            for (std::sregex_iterator face(faces->begin(), faces->end(), digits), last; face != last; ++face) {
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
                + (faces ? " Faces(" + trim(*faces) + ')' : "")
                + (objects ? " Objects(" + trim(*objects) + ')' : ""));
        }
        PortDefinition port;
        port.name = name;
        if (!id.empty()) port.id = std::stoi(id);
        if (faces && std::regex_match(trim(*faces), digits)) port.faceId = std::stoi(*faces);
        if (objects && std::regex_match(trim(*objects), digits)) port.objectId = std::stoi(*objects);
        port.modes = static_cast<int>(valueOr(body, R"(NumModes=([0-9]+))", 1.0));
        try {
            port.parameters = readPortParameters(body, fullBoundary, lumped);
            if (lumped && port.modes != 1) throw std::runtime_error("Only single-mode lumped ports are supported");
        } catch (const std::exception& error) {
            throw std::runtime_error(description + ": " + error.what());
        }
        project.ports.push_back(port);
    });

    const std::regex sourcePattern(R"(SourceEntry\(ID=([0-9]+),[^\)]*Magnitude='([^']+)'\s*,\s*Phase='([^']+)')");
    for (std::sregex_iterator it(text.begin(), text.end(), sourcePattern), end; it != end; ++it) {
        const int id = std::stoi((*it)[1].str());
        const double mag = parseEngineeringValue((*it)[2].str(), EngineeringQuantity::Power);
        const double phase = parseEngineeringValue((*it)[3].str(), EngineeringQuantity::Angle);
        for (auto& port : project.ports) {
            if (port.id == id) {
                port.magnitudeW = mag;
                port.phaseDeg = phase;
                port.excited = mag > 0.0;
            }
        }
    }

    std::sort(project.ports.begin(), project.ports.end(), [](const auto& a, const auto& b) { return a.id < b.id; });
}

std::optional<std::string> AEDTParser::captureValue(const std::string& text, const std::string& pattern) {
    std::smatch match;
    if (std::regex_search(text, match, std::regex(pattern))) {
        return match[1].str();
    }
    return std::nullopt;
}

double AEDTParser::valueOr(const std::string& text, const std::string& pattern, double fallback) {
    const auto value = captureValue(text, pattern);
    if (!value) {
        return fallback;
    }
    try {
        return parseEngineeringValue(*value);
    } catch (...) {
        return fallback;
    }
}

}  // namespace fem
