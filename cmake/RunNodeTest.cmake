# Each invocation must have a previously nonexistent output directory.
# Keep its logs even on failure so repeated CTest runs cannot mask a stale result.
string(RANDOM LENGTH 12 ALPHABET 0123456789abcdef run_id)
set(out "${CMAKE_CURRENT_BINARY_DIR}/it/${run_id}")
message(STATUS "${script} output: ${out}")
execute_process(COMMAND "${node}" "${script}" --solver "${solver}" --out "${out}" ${extra}
    RESULT_VARIABLE status)
if(NOT "${status}" STREQUAL "0")
    message(FATAL_ERROR "Integration test failed (${status}). Inspect ${out}")
endif()
