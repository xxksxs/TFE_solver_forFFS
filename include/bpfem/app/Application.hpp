#pragma once

#include "bpfem/core/SimulationConfig.hpp"

namespace fem {

Options parseOptions(int argc, char** argv);
int runApplication(int argc, char** argv);

}  // namespace fem
