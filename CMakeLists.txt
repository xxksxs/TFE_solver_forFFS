cmake_minimum_required(VERSION 3.20)
project(bp_frequency_fem_solver LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

include(cmake/MsvcNinja.cmake)

option(BPFEM_USE_MKL "Use Intel oneMKL PARDISO sparse direct solver" ON)
option(BPFEM_REQUIRE_MKL "Fail configuration if oneMKL is unavailable" OFF)
option(BPFEM_USE_MUMPS "Enable the double-complex MUMPS backend" OFF)
option(BPFEM_OUTPUT_PARAVIEW
       "Emit ParaView-style VTK Lagrange tetrahedron VTUs (cell type 71). \
When OFF (default), emit VisIt-friendly cells: VTK_TETRA (type 10) at order 1 \
and VTK_QUADRATIC_TETRA (type 24) at order 2. Order 3 is ParaView-only."
       OFF)
option(BUILD_TESTING "Build and register the BP-FEM test suite" ON)

# Each internal object is compiled once. Consumers still link one static bp_fem_core archive.
add_library(bpfem_config INTERFACE)
target_include_directories(bpfem_config INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}/include")
set(_bpfem_modules bpfem_base bpfem_linalg bpfem_fem bpfem_post bpfem_algorithms bpfem_application)
add_library(bp_fem_core STATIC)
target_link_libraries(bp_fem_core PUBLIC bpfem_config)
foreach(_module IN LISTS _bpfem_modules)
    add_library(${_module} OBJECT)
    target_link_libraries(${_module} PRIVATE bpfem_config)
    target_sources(bp_fem_core PRIVATE $<TARGET_OBJECTS:${_module}>)
endforeach()

include(cmake/CoreSources.cmake)
include(cmake/LinearAlgebraSources.cmake)
include(cmake/ModelSources.cmake)
include(cmake/PostSources.cmake)
include(cmake/SweepSources.cmake)
include(cmake/ApplicationSources.cmake)

target_link_libraries(bpfem_linalg PRIVATE bpfem_base)
target_link_libraries(bpfem_fem PRIVATE bpfem_base bpfem_linalg)
target_link_libraries(bpfem_post PRIVATE bpfem_base bpfem_fem)
target_link_libraries(bpfem_algorithms PRIVATE bpfem_base bpfem_linalg bpfem_fem bpfem_post)
target_link_libraries(bpfem_application PRIVATE bpfem_base bpfem_linalg bpfem_fem bpfem_post bpfem_algorithms)

find_package(Git QUIET)
set(_provenance_dir "${CMAKE_CURRENT_BINARY_DIR}/generated")
add_custom_target(bpfem_build_provenance
    COMMAND "${CMAKE_COMMAND}" "-DSOURCE_DIR=${CMAKE_CURRENT_SOURCE_DIR}"
            "-DOUTPUT_DIR=${_provenance_dir}" "-DGIT=${GIT_EXECUTABLE}"
            -P "${CMAKE_CURRENT_SOURCE_DIR}/cmake/BuildProvenance.cmake"
    BYPRODUCTS "${_provenance_dir}/BpfemBuildProvenance.hpp"
    VERBATIM)
add_dependencies(bpfem_base bpfem_build_provenance)
target_include_directories(bpfem_base PRIVATE "${_provenance_dir}")
if(NOT WIN32)
    find_package(OpenSSL REQUIRED COMPONENTS Crypto)
    target_link_libraries(bpfem_base PRIVATE OpenSSL::Crypto)
    target_link_libraries(bp_fem_core PRIVATE OpenSSL::Crypto)
endif()

if(BPFEM_OUTPUT_PARAVIEW)
    target_compile_definitions(bpfem_config INTERFACE BPFEM_OUTPUT_PARAVIEW)
endif()

find_package(Threads REQUIRED)
target_link_libraries(bpfem_fem PRIVATE Threads::Threads)
target_link_libraries(bp_fem_core PUBLIC Threads::Threads)
include(cmake/Backends.cmake)

add_executable(bp_fem_solver src/main.cpp)
target_link_libraries(bp_fem_solver PRIVATE bp_fem_core)

# Offline ablation, explicitly built only for the two archived section 4.6 bands.
add_executable(exp46_spot_check EXCLUDE_FROM_ALL tests/exp46_spot_check.cpp)
target_link_libraries(exp46_spot_check PRIVATE bp_fem_core)

set(_bpfem_executables bp_fem_solver exp46_spot_check)
# Regenerate an empty CTestTestfile when a reused build disables testing.
enable_testing()
if(BUILD_TESTING)
    include(cmake/Tests.cmake)
endif()
include(cmake/Runtime.cmake)

# Logger uses GetProcessMemoryInfo (Psapi) on Windows for the working-set /
# peak-memory counters in the run summary. Link the import library that
# provides those symbols. Modern Windows merges psapi into kernel32 at
# runtime, but the import library is still required.
if(WIN32)
    target_link_libraries(bp_fem_core PRIVATE psapi bcrypt)
endif()

foreach(_target IN LISTS _bpfem_modules _bpfem_executables)
    if(MSVC)
        target_compile_options(${_target} PRIVATE /W4 /permissive- /EHsc /utf-8)
    else()
        target_compile_options(${_target} PRIVATE -Wall -Wextra -pedantic)
    endif()
endforeach()
