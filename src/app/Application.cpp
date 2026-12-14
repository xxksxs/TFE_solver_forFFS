#include "bpfem/app/Application.hpp"

#include "RunPublisher.hpp"
#include "SimulationRunner.hpp"

#include <exception>
#include <iostream>

namespace fem {

int runApplication(int argc, char** argv) {
    RunPublisher publisher(std::cout);
    try {
        publisher.log.banner();
        Options options = parseOptions(argc, argv);
        publisher.begin(options);
        runSimulation(options, publisher, argc, argv);
        publisher.complete(options);
        return 0;
    } catch (const std::exception& error) {
        publisher.fail(error);
        return 1;
    }
}

}  // namespace fem
