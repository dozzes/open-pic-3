cmake_minimum_required(VERSION 3.13)
project(open-pic LANGUAGES CXX C)

# Refuse a 32-bit toolchain here, at configure time. Production cases need
# more memory than a 32-bit address space holds, and the only runtime symptom
# of a silently-wrong configure (a CMake Tools kit without amd64, an x86
# developer console feeding Ninja) is "bad allocation" at simulation start.
# The run header's "OS Windows 32-bit/64-bit" line reports this compile-time
# bitness, not the actual OS.
if(CMAKE_SIZEOF_VOID_P EQUAL 4)
    message(FATAL_ERROR
        "32-bit toolchain detected. Configure for x64 instead: a Visual "
        "Studio generator (default platform is x64), an amd64 kit in VS Code "
        "CMake Tools, or an x64 Native Tools console for Ninja.")
endif()

set(CMAKE_CONFIGURATION_TYPES "Debug;Release;RelWithDebInfo" CACHE STRING "" FORCE)

# 1. GLOBAL SETTINGS
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Mute "unsafe" function warnings in MSVC
if(MSVC)
    add_definitions(-D_CRT_SECURE_NO_WARNINGS)
endif()

# 2. ADD SUBDIRECTORIES
add_subdirectory(3rdparty/lua-5.4.8)

option(OPENPIC_BUILD_TESTS "Build OpenPIC verification tests" OFF)
option(OPENPIC_PARTICLE_STATIC_SCHEDULE "Use OpenMP static schedule in move_particles_half_time" OFF)
option(OPENPIC_PARTICLE_AUTO_SCHEDULE "Use guided particle scheduling below 24 threads and static at 24+" ON)
option(OPENPIC_BENCHMARK_TIMINGS "Print low-overhead machine-readable simulation stage timings" OFF)
set(OPENPIC_LLVM_OPENMP_LIBRARY "libomp" CACHE STRING
    "LLVM OpenMP import library name or absolute path (the DLL must be from the same toolset)")

# 3. DEFINE THE EXECUTABLE
# Explicit source list (no GLOB): a new file that is not registered here must
# fail the build loudly instead of being silently compiled against a stale
# CMake cache.
set(SOURCES
    src/config/config.cpp
    src/core/check_particle.cpp
    src/core/electron_model.cpp
    src/core/field_solver.cpp
    src/core/field_energy_budget.cpp
    src/core/ohm_edge_adjoint.cpp
    src/core/hall_spectral_correction.cpp
    src/core/compatible_hall_curl.cpp
    src/core/pair10_ohm.cpp
    src/core/field_stage_diagnostics.cpp
    src/core/magnetic_diagnostics.cpp
    src/core/filters.cpp
    src/core/gather_scatter.cpp
    src/core/grid_moments.cpp
    src/core/particle_mass_coupling.cpp
    src/core/particle_energy_budget.cpp
    src/core/particle_mover.cpp
    src/core/particle_push.cpp
    src/core/run_diagnostics.cpp
    src/core/sim_loop.cpp
    src/grid/boundary_sync.cpp
    src/grid/grid.cpp
    src/grid/grid_filters.cpp
    src/io/checkpoint.cpp
    src/io/io_utilities.cpp
    src/io/save_grid.cpp
    src/io/save_particles.cpp
    src/lua/bind_to_lua.cpp
    src/lua/call_lua_function.cpp
    src/lua/use_lua.cpp
    src/mpi/mpi_runtime.cpp
    src/particles/marker_particles.cpp
    src/particles/particle_groups.cpp
    src/particles/particle_placement.cpp
    src/particles/particles.cpp
)
set(HEADERS
    src/config/config.h
    src/config/constants.h
    src/config/diagnostics.h
    src/core/benchmark_timings.h
    src/core/cell_stencil.h
    src/core/check_particle.h
    src/core/electron_model.h
    src/core/field_solver.h
    src/core/field_energy_budget.h
    src/core/ohm_edge_adjoint.h
    src/core/hall_spectral_correction.h
    src/core/compatible_hall_curl.h
    src/core/pair10_ohm.h
    src/core/particle_energy_budget.h
    src/core/field_stage_diagnostics.h
    src/core/magnetic_diagnostics.h
    src/core/filters.h
    src/core/gather_scatter.h
    src/core/grid_moments.h
    src/core/heat_solver.h
    src/core/particle_mover.h
    src/core/particle_push.h
    src/core/run_diagnostics.h
    src/core/simulate.h
    src/core/solver_workspace.h
    src/grid/boundary_sync.h
    src/grid/grid.h
    src/grid/grid_filters.h
    src/grid/vector_3d.h
    src/grid/vector_3d.inl
    src/io/binary_io.h
    src/io/checkpoint.h
    src/io/io_utilities.h
    src/io/save_grid.h
    src/io/save_particles.h
    src/lua/bind_to_lua.h
    src/lua/call_lua_function.h
    src/lua/inc_lua.h
    src/lua/use_lua.h
    src/mpi/mpi_runtime.h
    src/particles/marker_particles.h
    src/particles/particle_groups.h
    src/particles/particle_placement.h
    src/particles/particles.h
    src/util/aligned_alloc.h
    src/util/cache_line.h
    src/util/msvc.h
    src/util/opic_fwd.h
    src/util/utility.h
)

add_library(openpic_core OBJECT ${SOURCES} ${HEADERS})
add_executable(${PROJECT_NAME} "src/main.cpp" $<TARGET_OBJECTS:openpic_core>)
source_group(TREE "${CMAKE_SOURCE_DIR}/src" FILES ${SOURCES} ${HEADERS})

# 4. PATHS
set(SOL2_INCLUDE_DIR "${CMAKE_SOURCE_DIR}/3rdparty/sol2-3.3.0/include")

# 5. OPTIMIZATION AND COMPILER FLAGS
# Single carrier for flags/includes/definitions: every target that compiles
# project headers must build under identical semantics, or tests validate
# different codegen than production (this drift already happened once).
add_library(openpic_build_flags INTERFACE)

if(MSVC)
    target_compile_options(openpic_build_flags INTERFACE
        /W3 /GR /EHsc /permissive- /Zc:__cplusplus /Zc:twoPhase- /arch:AVX2 /bigobj
    )

    # Debug: no optimizations, full checks
    target_compile_options(openpic_build_flags INTERFACE
        "$<$<CONFIG:Debug>:/Od;/Zi;/RTC1;/D_DEBUG>"
    )

    # Release: maximum performance
    target_compile_options(openpic_build_flags INTERFACE
        "$<$<CONFIG:Release>:/Ox;/GL;/fp:precise;/DNDEBUG>"
    )

    # RelWithDebInfo: optimized but debuggable (NO /GL!)
    target_compile_options(openpic_build_flags INTERFACE
        "$<$<CONFIG:RelWithDebInfo>:/Ox;/Oy-;/fp:precise;/DNDEBUG;/Zi>"
    )

    # /GL objects require /LTCG on every executable that links them.
    target_link_options(openpic_build_flags INTERFACE
        "$<$<CONFIG:Release>:/LTCG>"
        "$<$<CONFIG:RelWithDebInfo>:/DEBUG>"
    )

else()
    # GCC/Clang
    target_compile_options(openpic_build_flags INTERFACE -Wall -Wextra)

    target_compile_options(openpic_build_flags INTERFACE
        "$<$<CONFIG:Debug>:-Og;-g>"
    )

    # -march=native maximizes throughput but makes results machine-dependent;
    # V&V runs that must reproduce across hosts disable it.
    option(OPENPIC_NATIVE_ARCH "Compile with -march=native (machine-dependent codegen)" ON)
    if(OPENPIC_NATIVE_ARCH)
        set(OPENPIC_ARCH_FLAG "-march=native")
    else()
        set(OPENPIC_ARCH_FLAG "")
    endif()

    # Release: max perf
    target_compile_options(openpic_build_flags INTERFACE
        "$<$<CONFIG:Release>:-O3;${OPENPIC_ARCH_FLAG};-DNDEBUG>"
    )

    # RelWithDebInfo: optimized + debuggable (NO fast-math!)
    target_compile_options(openpic_build_flags INTERFACE
        "$<$<CONFIG:RelWithDebInfo>:-O3;${OPENPIC_ARCH_FLAG};-g;-DNDEBUG>"
    )
endif()

# 6. INCLUDE DIRECTORIES
target_include_directories(openpic_build_flags INTERFACE
    "${CMAKE_SOURCE_DIR}/src"
    "${SOL2_INCLUDE_DIR}"
    "${CMAKE_SOURCE_DIR}/3rdparty/lua-5.4.8/src"
    "${CMAKE_SOURCE_DIR}/3rdparty/pocketfft"
    "${CMAKE_SOURCE_DIR}/3rdparty/fmt-10.2.1/include"
)
target_compile_definitions(openpic_build_flags INTERFACE FMT_HEADER_ONLY)

target_link_libraries(openpic_core PRIVATE openpic_build_flags)

if(OPENPIC_PARTICLE_STATIC_SCHEDULE)
    target_compile_definitions(openpic_core PRIVATE OPENPIC_PARTICLE_STATIC_SCHEDULE)
endif()
if(OPENPIC_PARTICLE_AUTO_SCHEDULE)
    target_compile_definitions(openpic_core PRIVATE OPENPIC_PARTICLE_AUTO_SCHEDULE)
endif()

if(OPENPIC_BENCHMARK_TIMINGS)
    target_compile_definitions(openpic_core PRIVATE OPENPIC_BENCHMARK_TIMINGS)
endif()


# 7. LINK LIBRARIES
target_link_libraries(${PROJECT_NAME} PRIVATE
    liblua
    openpic_build_flags
)

# 8. OPENMP SUPPORT (Using LLVM backend for MSVC 2022)
find_package(OpenMP REQUIRED)
if(OpenMP_CXX_FOUND)
    if(MSVC)
        # Keep one OpenMP frontend on VS 2022 and newer. In particular, native
        # /openmp does not support several constructs used by the solvers.
        target_compile_options(openpic_build_flags INTERFACE /openmp:llvm)
        target_link_libraries(openpic_build_flags INTERFACE "${OPENPIC_LLVM_OPENMP_LIBRARY}")
    else()
        target_link_libraries(openpic_build_flags INTERFACE OpenMP::OpenMP_CXX)
    endif()
endif()

# 8b. OPTIONAL MPI SUPPORT
option(OPENPIC_ENABLE_MPI "Enable MPI distributed execution mode" OFF)
if(OPENPIC_ENABLE_MPI)
    find_package(MPI REQUIRED)
    target_link_libraries(openpic_build_flags INTERFACE MPI::MPI_CXX)
    target_compile_definitions(openpic_build_flags INTERFACE OPENPIC_ENABLE_MPI)

    # Distinguish the MPI binary from the serial one so both can coexist in
    # the same bin/<Config> directory without one overwriting the other.
    set_target_properties(${PROJECT_NAME} PROPERTIES OUTPUT_NAME "${PROJECT_NAME}_mpi")
endif()

if(OPENPIC_BUILD_TESTS)
    enable_testing()

    add_executable(openpic_tests "tests/openpic_tests.cpp" $<TARGET_OBJECTS:openpic_core>)
    target_link_libraries(openpic_tests PRIVATE liblua openpic_build_flags)
    target_compile_definitions(openpic_tests PRIVATE OPENPIC_TEST_SOURCE_DIR="${CMAKE_CURRENT_SOURCE_DIR}")

    add_test(NAME openpic_tests COMMAND openpic_tests)
endif()

# 9. OUTPUT AND DEBUGGER PROPERTIES
# The explicit $<CONFIG> pins the executable to bin/<Config> under every
# generator: multi-config (Visual Studio) appends the subdirectory on its own
# only when the property has no generator expression, and single-config
# (Ninja) never appends one — without this, the same project emits
# bin/Release/open-pic.exe or bin/open-pic.exe depending on who configured,
# and PATH/scripts point at bin/Release.
set_target_properties(${PROJECT_NAME} PROPERTIES
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin/$<CONFIG>"
)
if(OPENPIC_BUILD_TESTS)
    # Keep both executables in the same bin/<Config> directory so run
    # instructions and scripts need only one path convention.
    set_target_properties(openpic_tests PROPERTIES
        RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin/$<CONFIG>"
    )
endif()

if(MSVC)
    set_target_properties(${PROJECT_NAME} PROPERTIES
        VS_DEBUGGER_COMMAND_ARGUMENTS "main.lua"
        VS_DEBUGGER_WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}"
        # KMP_BLOCKTIME=0: OpenMP worker threads yield immediately when idle instead
        # of spinning. Eliminates CPU burn in sequential sections between parallel
        # regions. May add ~1us wake-up latency per parallel region but avoids
        # hundreds of seconds of wasted spin time seen in profiling.
        VS_DEBUGGER_ENVIRONMENT "KMP_BLOCKTIME=0\nOMP_WAIT_POLICY=passive"
    )
endif()
