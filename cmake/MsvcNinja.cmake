if(CMAKE_CXX_COMPILER_ID STREQUAL "MSVC" AND CMAKE_GENERATOR MATCHES "^Ninja")
    # Ninja compares the raw /showIncludes bytes. CMake's compiler-ID probe
    # can transcode them using a different code page on localized Windows.
    set(_include_probe_dir "${CMAKE_CURRENT_BINARY_DIR}/CMakeFiles/bpfem-showincludes")
    file(MAKE_DIRECTORY "${_include_probe_dir}")
    file(WRITE "${_include_probe_dir}/probe.h" "")
    file(WRITE "${_include_probe_dir}/probe.cpp" "#include \"probe.h\"\n")
    execute_process(
        COMMAND "${CMAKE_CXX_COMPILER}" /nologo /utf-8 /showIncludes /Zs probe.cpp
        WORKING_DIRECTORY "${_include_probe_dir}"
        OUTPUT_VARIABLE _include_probe_output
        ERROR_VARIABLE _include_probe_error
        RESULT_VARIABLE _include_probe_status
        ENCODING NONE)
    if(NOT _include_probe_status STREQUAL "0" OR NOT _include_probe_output MATCHES
        "(^|\n)([^\r\n]+[ \t])([A-Za-z]:[/\\\\]|\\./|\\.\\\\)[^\r\n]*probe\\.h")
        message(FATAL_ERROR "Cannot detect the MSVC /showIncludes prefix for Ninja.\n"
            "${_include_probe_output}${_include_probe_error}")
    endif()
    set(CMAKE_CL_SHOWINCLUDES_PREFIX "${CMAKE_MATCH_2}")
endif()
