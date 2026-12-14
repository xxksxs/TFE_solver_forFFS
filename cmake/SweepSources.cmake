target_sources(bpfem_algorithms PRIVATE
    src/fastsweep/GalerkinReducedModel.cpp
    src/fastsweep/LinearAlgebra.cpp
    src/fastsweep/PolynomialMomentRecurrence.cpp
    src/fastsweep/PolynomialPortMomentBuilder.cpp
    src/fastsweep/PortModeUtilities.cpp
    src/sweep/FullOrderPortSampler.cpp

    src/sweep/alps/AlpsSweep.cpp
    src/sweep/alps/LanczosPadeModel.cpp

    src/sweep/awe/AweSweep.cpp
    src/sweep/awe/PadeApproximant.cpp

    src/sweep/direct/DirectSweep.cpp

    src/sweep/gawe/GaweSweep.cpp

    src/sweep/mgawe/MgaweSweep.cpp

    src/sweep/vf/VectorFitting.cpp
    src/sweep/vf/VfProbeSampling.cpp
    src/sweep/vf/VfSweep.cpp

    src/sweep/wcawe/PolynomialWcaweRecurrence.cpp
    src/sweep/wcawe/UpperTriangularBlockAction.cpp
    src/sweep/wcawe/WcaweSweep.cpp
    src/sweep/wcawe/WellConditionedBasisBuilder.cpp
)
