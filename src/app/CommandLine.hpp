#pragma once

#include "bpfem/core/SimulationConfig.hpp"

#include <iosfwd>
#include <optional>
#include <string>

namespace fem::cli {

// The callable parser returns no options when help has already been delivered.
// Only the public executable-facing wrapper terminates the process for help.
std::optional<Options> parse(int argc, char** argv, std::ostream& help);
void writeHelp(std::ostream& out);

class Parser {
public:
    Parser(int count, char** args) : argc(count), argv(args) {}
    std::optional<Options> run(std::ostream& help);

private:
    int argc;
    char** argv;
    int i = 1;
    Options options;
    bool alpsOrderSpecified = false;
    bool alpsLegacyOrderSpecified = false;
    bool alpsModelSpecified = false;
    bool alpsPortControlSpecified = false, alpsBandControlSpecified = false;
    bool mgaweModelSpecified = false;
    bool degreeSpecified = false;
    bool fieldWritingSpecified = false;
    bool sOutputSpecified = false;
    bool tfeFormulationSpecified = false;
    bool vfOptionsSpecified = false;
    bool vfSamplesSpecified = false;
    bool vfProbeOptionsSpecified = false;

    std::string requireValue(const std::string& name);
    int requireInteger(const std::string& name);
    double requireReal(const std::string& name);
    bool readInput(const std::string& arg);
    bool readOutput(const std::string& arg);
    bool readSolver(const std::string& arg);
    bool readSweep(const std::string& arg);
    bool readAlps(const std::string& arg);
    bool readAwe(const std::string& arg);
    bool readMgawe(const std::string& arg);
    void readVf(const std::string& arg);
    void validate();
    void validateVf();
};

}  // namespace fem::cli
