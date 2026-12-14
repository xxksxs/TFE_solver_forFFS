target_sources(bpfem_post PRIVATE
    src/post/FastSweepDiagnostics.cpp
    src/post/OutputWriter.cpp
    src/post/VtuWriter.cpp
    src/post/FieldReconstruction.cpp
    src/post/SweepOutput.cpp
    src/post/SweepDiagnosticsJson.cpp
    src/post/VfOutput.cpp
    src/post/ResultExtractor.cpp
    src/post/SMatrixCalibration.cpp
)
