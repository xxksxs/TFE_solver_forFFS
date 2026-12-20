# All compiled tests use the same configuration and runtime as the application.
function(bpfem_unit name)
    add_executable(${name} ${ARGN})
    target_link_libraries(${name} PRIVATE bp_fem_core)
    if(name STREQUAL "application_tests")
        add_test(NAME ${name} COMMAND ${name} "${CMAKE_CURRENT_SOURCE_DIR}/tests/fixtures/rectangular-waveguide")
    else()
        add_test(NAME ${name} COMMAND ${name})
    endif()
    set_tests_properties(${name} PROPERTIES LABELS "quick;unit"
        ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1")
    list(APPEND _bpfem_executables ${name})
    set(_bpfem_executables "${_bpfem_executables}" PARENT_SCOPE)
endfunction()

bpfem_unit(application_tests tests/application_tests.cpp)
# Keep allocation-failure injection outside the solver and normal test processes.
bpfem_unit(input_allocation_tests tests/input_allocation_tests.cpp)
if(WIN32)
    add_test(NAME runtime_staging COMMAND "${CMAKE_COMMAND}" -P
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/RuntimeStaging.cmake")
    set_tests_properties(runtime_staging PROPERTIES LABELS "quick;tools")
endif()
bpfem_unit(fastsweep_tests
    tests/fastsweep_tests.cpp
    tests/fastsweep/SolverLifecycle.cpp
    tests/fastsweep/MomentsAndPade.cpp
    tests/fastsweep/Lanczos.cpp
    tests/fastsweep/MgawePaper.cpp
    tests/fastsweep/TfeEquivalence.cpp
    tests/fastsweep/ModalDirect.cpp
    tests/fastsweep/WcaweRecurrence.cpp
    tests/fastsweep/GalerkinProjection.cpp
    tests/fastsweep/WavePorts.cpp
    tests/fastsweep/ScatteringMatrix.cpp
    tests/fastsweep/Diagnostics.cpp
)
# Exercise the multi-block path independently of the caller's shell settings.
add_test(NAME fastsweep_parallel COMMAND fastsweep_tests)
set_tests_properties(fastsweep_parallel PROPERTIES LABELS "integration;parallel"
    PROCESSORS 4 ENVIRONMENT "OMP_NUM_THREADS=4;MKL_NUM_THREADS=1")
foreach(_test IN ITEMS vector_fitting_tests vf_probe_sampling_tests io_parser_tests
                       s_matrix_calibration_tests sparse_solver_tests)
    bpfem_unit(${_test} tests/${_test}.cpp)
endforeach()
if(BPFEM_USE_MKL AND MKL_FOUND)
    set_tests_properties(vector_fitting_tests PROPERTIES LABELS "quick;unit;vf;fit-onemkl")
    set_tests_properties(vf_probe_sampling_tests PROPERTIES LABELS "quick;unit;vf;sampling;notch-onemkl")
else()
    set_tests_properties(vector_fitting_tests PROPERTIES LABELS "quick;unit;vf;fit-unavailable")
    set_tests_properties(vf_probe_sampling_tests PROPERTIES LABELS "quick;unit;vf;sampling")
endif()

option(BPFEM_PYTHON_TESTS "Register tool and CLI checks when Python 3.10+ is installed" ON)
option(BPFEM_INTEGRATION_TESTS "Register the Node.js oneMKL end-to-end tests" OFF)
if(BPFEM_PYTHON_TESTS)
    find_package(Python3 3.10 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        function(bpfem_python name labels script)
            add_test(NAME ${name} COMMAND "${Python3_EXECUTABLE}" -B -X utf8
                "${CMAKE_CURRENT_SOURCE_DIR}/${script}" ${ARGN})
            set_tests_properties(${name} PROPERTIES LABELS "${labels}"
                ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;PYTHONDONTWRITEBYTECODE=1")
        endfunction()
        bpfem_python(module_dependencies "quick;tools" scripts/check_module_dependencies.py)
        bpfem_python(module_dependency_tests "quick;tools" tests/module_dependencies_tests.py)
        bpfem_python(s_matrix_io "quick;tools" scripts/s_matrix_io_smoke.py)
        bpfem_python(cli_reference "quick;tools" scripts/check_cli_reference.py --exe $<TARGET_FILE:bp_fem_solver>)
        bpfem_python(cli_reference_tests "quick;tools" tests/cli_reference_tests.py)
        bpfem_python(document_links "quick;tools" scripts/check_doc_links.py)
        bpfem_python(document_link_tests "quick;tools" tests/doc_links_tests.py)
        bpfem_python(touchstone_headers "quick;tools" tests/compare_s_matrix_tests.py)
        bpfem_python(hfss_csv "quick;tools" tests/compare_with_hfss_tests.py)
        bpfem_python(run_comparisons "quick;tools" tests/compare_runs_tests.py)
        bpfem_python(runner_identity "quick;tools" tests/runner_identity_tests.py)
        bpfem_python(archive_fields "quick;tools" tests/archive_fields_tests.py)
        bpfem_python(workspace_manager "quick;tools" tools/workspace/test_manager.py)
        bpfem_python(workspace_transfer "quick;tools" tests/workspace_transfer_tests.py)
        set_tests_properties(workspace_transfer PROPERTIES SKIP_RETURN_CODE 77)
        set(_cli_backends gmres)
        if(BPFEM_USE_MKL AND MKL_FOUND)
            list(APPEND _cli_backends direct)
            bpfem_python(near_cutoff "integration;physics" tests/near_cutoff_smoke.py $<TARGET_FILE:bp_fem_solver>)
            bpfem_python(run_profile "integration;profile" tests/run_profile_tests.py $<TARGET_FILE:bp_fem_solver>)
        endif()
        if(BPFEM_USE_MUMPS)
            list(APPEND _cli_backends mumps)
        endif()
        if(BPFEM_USE_MKL AND MKL_FOUND)
            set(_oracle_backend direct)
        else()
            set(_oracle_backend gmres)
        endif()
        bpfem_python(dense_waveguide "integration;physics" scripts/verify_dense_waveguide.py
                     --solver $<TARGET_FILE:bp_fem_solver> --backend ${_oracle_backend}
                     --out "${CMAKE_CURRENT_BINARY_DIR}/dense-waveguide")
        set_tests_properties(dense_waveguide PROPERTIES SKIP_RETURN_CODE 77)
        if(WIN32 OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
            # Validate scheduling, identities, units and limits with the same
            # binary on both sides. Performance budgets belong to quiet runs.
            bpfem_python(benchmark_pair "integration;profile" tests/benchmark_pair_tests.py
                         $<TARGET_FILE:bp_fem_solver> ${_oracle_backend})
            set_tests_properties(benchmark_pair PROPERTIES RUN_SERIAL TRUE)
        endif()
        foreach(_backend IN LISTS _cli_backends)
            bpfem_python(cli_${_backend} "integration;cli" tests/cli_smoke.py
                         $<TARGET_FILE:bp_fem_solver> --backend ${_backend})
        endforeach()
    else()
        message(STATUS "No Python 3.10+ interpreter. Python tool and CLI checks are not registered.")
    endif()
endif()

if(BPFEM_INTEGRATION_TESTS)
    if(NOT BPFEM_USE_MKL OR NOT MKL_FOUND)
        message(FATAL_ERROR "BPFEM_INTEGRATION_TESTS requires oneMKL. Native CLI checks use BPFEM_PYTHON_TESTS.")
    endif()
    find_program(BPFEM_NODE NAMES node nodejs REQUIRED)
    add_test(NAME fastsweep_sidecars COMMAND "${BPFEM_NODE}"
             "${CMAKE_CURRENT_SOURCE_DIR}/tests/compare_fastsweeps_tests.mjs")
    set_tests_properties(fastsweep_sidecars PROPERTIES LABELS "quick;tools;node")
    set(BPFEM_NATIVE_SOLVER "" CACHE FILEPATH "Optional matching native executable for the VF smoke test")
    set(BPFEM_BENCHMARK_ROOT "" CACHE PATH "Optional external benchmark directory for the port assembly test")
    function(bpfem_smoke name)
        add_test(NAME ${name}_smoke COMMAND "${CMAKE_COMMAND}"
            "-Dnode=${BPFEM_NODE}" "-Dscript=${CMAKE_CURRENT_SOURCE_DIR}/scripts/${name}_smoke.mjs"
            "-Dsolver=$<TARGET_FILE:bp_fem_solver>" "-Dextra=${ARGN}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/RunNodeTest.cmake")
        set_tests_properties(${name}_smoke PROPERTIES LABELS "integration;node" RUN_SERIAL TRUE
            ENVIRONMENT "OMP_NUM_THREADS=1;MKL_NUM_THREADS=1;PYTHONDONTWRITEBYTECODE=1")
    endfunction()
    bpfem_smoke(apm_winding)
    bpfem_smoke(s_matrix)
    bpfem_smoke(true_residual_acceptance)
    if(BPFEM_NATIVE_SOLVER)
        if(NOT EXISTS "${BPFEM_NATIVE_SOLVER}" OR IS_DIRECTORY "${BPFEM_NATIVE_SOLVER}")
            message(FATAL_ERROR "Missing BPFEM_NATIVE_SOLVER: ${BPFEM_NATIVE_SOLVER}")
        endif()
        bpfem_smoke(vector_fitting --native-solver "${BPFEM_NATIVE_SOLVER}")
    endif()
    if(BPFEM_BENCHMARK_ROOT)
        if(NOT IS_DIRECTORY "${BPFEM_BENCHMARK_ROOT}")
            message(FATAL_ERROR "Missing BPFEM_BENCHMARK_ROOT: ${BPFEM_BENCHMARK_ROOT}")
        endif()
        bpfem_smoke(port_assembly --probe $<TARGET_FILE:io_parser_tests> --benchmark "${BPFEM_BENCHMARK_ROOT}")
        set_property(TEST port_assembly_smoke APPEND PROPERTY LABELS benchmark)
    endif()
endif()
