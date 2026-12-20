#include "bpfem/app/Application.hpp"

#include "RunPublisher.hpp"
#include "SimulationRunner.hpp"

#include <cstdio>
#include <exception>
#include <iostream>

namespace fem {

int runApplication(int argc, char** argv) try {
    RunPublisher publisher(std::cout);
    try {
        publisher.log.banner();
        Options options = parseOptions(argc, argv);
        publisher.begin(options);
        runSimulation(options, publisher, argc, argv);
        publisher.complete(options);
        return 0;
    } catch (const std::exception& error) {
        try {
            publisher.fail(error);
        } catch (...) {
            // This boundary also serves callers with throwing iostreams.
            // Never replace the original failure with a diagnostic error.
            std::fprintf(stderr, "[fatal] %s\n", error.what());
        }
        return 1;
    }
} catch (const std::exception& error) {
    // Construction of the logger and publisher can itself run out of
    // memory. No staging directory or usable logger exists in that case.
    std::fprintf(stderr, "[fatal] %s\n", error.what());
    return 1;
}

}  // namespace fem
