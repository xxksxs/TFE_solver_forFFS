target_sources(bpfem_algorithms PRIVATE
    src/fastsweep/GalerkinReducedModel.cpp
    src/fastsweep/LinearAlgebra.cpp
    src/fastsweep/PolynomialMomentRecurrence.cpp
    src/fastsweep/PolynomialPortMomentBuilder.cpp
    src/fastsweep/PortModeUtilities.cpp
    src/sweep/FullOrderPortSampler.cpp

    src/sweep/alps/AlpsSweep.cpp
    src/sweep/alps/AlpsMatrix.cpp
    src/sweep/alps/ModalAlps.cpp
    src/sweep/alps/PortFit.cpp
    src/sweep/alps/AlpsBandSelector.cpp
    src/sweep/alps/AlpsProjection.cpp
    src/sweep/alps/AlpsPade.cpp
    src/sweep/alps/AlpsDiagnostics.cpp
    src/sweep/alps/BlockLanczos.cpp
    src/sweep/alps/LanczosPadeModel.cpp
    src/sweep/alps/LanczosPadeResponse.cpp

    src/sweep/awe/AweSweep.cpp
    src/sweep/awe/PadeApproximant.cpp

    src/sweep/direct/DirectSweep.cpp
    src/sweep/direct/ModalDirect.cpp

    src/sweep/gawe/GaweSweep.cpp

    src/sweep/mgawe/MgaweSweep.cpp
    src/sweep/mgawe/MgaweOffline.cpp
    src/sweep/mgawe/MgaweMoments.cpp
    src/sweep/mgawe/MgaweAdaptive.cpp
    src/sweep/mgawe/MgaweMatrix.cpp
    src/sweep/mgawe/MgawePaper.cpp
    src/sweep/mgawe/ModalMgawe.cpp

    src/sweep/vf/VectorFitting.cpp
    src/sweep/vf/VfProbeSampling.cpp
    src/sweep/vf/VfSweep.cpp
    src/sweep/vf/VfAdaptiveProbe.cpp
    src/sweep/vf/VfFullOrder.cpp
    src/sweep/vf/VfValidation.cpp

    src/sweep/wcawe/PolynomialWcaweRecurrence.cpp
    src/sweep/wcawe/UpperTriangularBlockAction.cpp
    src/sweep/wcawe/WcaweSweep.cpp
    src/sweep/wcawe/WcaweOffline.cpp
    src/sweep/wcawe/WcaweProjection.cpp
    src/sweep/wcawe/WcaweMatrix.cpp
    src/sweep/wcawe/WellConditionedBasisBuilder.cpp
)
