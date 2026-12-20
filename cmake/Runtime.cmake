set(_solver_runtime_files)
if(WIN32 AND BPFEM_USE_MKL AND MKL_FOUND AND NOT MKL_LINK STREQUAL "static")
    # MKL loads architecture-specific kernels at runtime. They are not all
    # visible in the executable's import table.
    set(_mkl_runtime_stems
        mkl_core mkl_def mkl_mc3 mkl_avx2 mkl_avx512
        mkl_vml_def mkl_vml_mc3 mkl_vml_avx2 mkl_vml_avx512 mkl_vml_cmpt)
    if(MKL_LINK STREQUAL "sdl")
        list(APPEND _mkl_runtime_stems mkl_rt mkl_sequential mkl_intel_thread mkl_tbb_thread)
    else()
        list(APPEND _mkl_runtime_stems "mkl_${MKL_THREADING}")
    endif()
    foreach(_stem IN LISTS _mkl_runtime_stems)
        file(GLOB _matches "${MKL_DLL_DIR}/${_stem}.*.dll")
        if(_matches)
            list(SORT _matches COMPARE NATURAL ORDER DESCENDING)
            list(GET _matches 0 _runtime)
            list(APPEND _solver_runtime_files "${_runtime}")
        endif()
    endforeach()
    if(OMP_DLL_DIR AND EXISTS "${OMP_DLL_DIR}/libiomp5md.dll")
        list(APPEND _solver_runtime_files "${OMP_DLL_DIR}/libiomp5md.dll")
    endif()
    if(TARGET TBB::tbb)
        list(APPEND _solver_runtime_files "$<TARGET_FILE:TBB::tbb>")
    endif()
endif()
if(WIN32 AND BPFEM_USE_MUMPS)
    list(APPEND _solver_runtime_files ${BPFEM_MUMPS_RUNTIME_DLLS})
endif()
# Keep checking previously staged DLLs when the last dynamic backend is
# switched off. A clean native build needs no extra build step.
set(_runtime_dir "${CMAKE_CURRENT_BINARY_DIR}/generated/bpfem-runtime")
if(WIN32 AND (_solver_runtime_files OR IS_DIRECTORY "${_runtime_dir}"))
    set(_runtime_inputs "${_runtime_dir}/inputs-$<CONFIG>.txt")
    # Resolve imported targets (e.g. TBB) per configuration before validation.
    file(GENERATE OUTPUT "${_runtime_inputs}" CONTENT "${_solver_runtime_files}")
    add_custom_target(bpfem_solver_runtime
        COMMAND "${CMAKE_COMMAND}" "-DINPUTS=${_runtime_inputs}"
            "-DDESTINATION=$<TARGET_FILE_DIR:bp_fem_solver>"
            -P "${CMAKE_CURRENT_LIST_DIR}/StageRuntime.cmake"
        VERBATIM)
    foreach(_target IN LISTS _bpfem_executables)
        add_dependencies(${_target} bpfem_solver_runtime)
    endforeach()
endif()
