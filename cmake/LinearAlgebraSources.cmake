target_sources(bpfem_linalg PRIVATE
    src/linalg/BiCGStabBackend.cpp
    src/linalg/BiCGStabSolver.cpp
    src/linalg/GmresBackend.cpp
    src/linalg/GmresSolver.cpp
    src/linalg/IterativeOperator.cpp
    src/linalg/MklPardisoSolver.cpp
    src/linalg/MumpsBackend.cpp
    src/linalg/PardisoBackend.cpp
    src/linalg/PreconIlu0.cpp
    src/linalg/PreconJacobi.cpp
    src/linalg/PreconSchwarz.cpp
    src/linalg/SparseMatrix.cpp
)
