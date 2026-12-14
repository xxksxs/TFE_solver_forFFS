target_sources(bpfem_application PRIVATE
    src/app/Application.cpp
    src/app/CommandLine.cpp
    src/app/ModelBuilder.cpp
    src/app/RunPublisher.cpp
    src/app/SimulationRunner.cpp
    src/factory/SparseSolverFactory.cpp
    src/factory/SweepStrategyFactory.cpp
)
