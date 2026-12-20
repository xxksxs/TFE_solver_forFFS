target_sources(bpfem_application PRIVATE
    src/app/Application.cpp
    src/app/CommandLine.cpp
    src/app/CommandLineHelp.cpp
    src/app/CommandLineSweep.cpp
    src/app/CommandLineValidation.cpp
    src/app/ModelBuilder.cpp
    src/app/PortSetup.cpp
    src/app/RunPublisher.cpp
    src/app/SimulationRunner.cpp
    src/factory/SparseSolverFactory.cpp
    src/factory/SweepStrategyFactory.cpp
)
