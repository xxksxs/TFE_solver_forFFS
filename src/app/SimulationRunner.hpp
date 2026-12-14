#pragma once

namespace fem {
struct Options;
class RunPublisher;

void runSimulation(Options& options, RunPublisher& publisher, int argc, char** argv);

}  // namespace fem
