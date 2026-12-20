cmake_minimum_required(VERSION 3.16)
project(cchem VERSION 2.0.0 LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

# Detect architecture
if(CMAKE_SYSTEM_PROCESSOR MATCHES "arm64|aarch64|ARM64")
    set(CCHEM_ARCH_ARM64 TRUE)
    message(STATUS "Architecture: ARM64")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
    set(CCHEM_ARCH_X64 TRUE)
    message(STATUS "Architecture: x86_64")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "i[3-6]86|x86")
    set(CCHEM_ARCH_X86 TRUE)
    message(STATUS "Architecture: x86")
else()
    message(STATUS "Architecture: ${CMAKE_SYSTEM_PROCESSOR} (generic)")
endif()

# Platform-specific definitions
if(WIN32)
    # Windows: Enable POSIX-like functions and large file support
    add_compile_definitions(_CRT_SECURE_NO_WARNINGS _USE_MATH_DEFINES)
    if(MSVC)
        add_compile_definitions(_CRT_NONSTDC_NO_DEPRECATE)
    endif()
elseif(APPLE)
    # macOS: Darwin provides POSIX by default
    add_compile_definitions(_DARWIN_C_SOURCE)
else()
    # Linux/BSD: Enable GNU extensions for POSIX functions
    add_compile_definitions(_GNU_SOURCE)
endif()

# Enable Link Time Optimization (LTO) for Release builds
include(CheckIPOSupported)
check_ipo_supported(RESULT LTO_SUPPORTED OUTPUT LTO_OUTPUT)
if(LTO_SUPPORTED AND NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION TRUE)
    message(STATUS "LTO enabled")
else()
    if(NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
        message(STATUS "LTO not supported: ${LTO_OUTPUT}")
    endif()
endif()

# Option to enable sanitizers (Debug only)
option(ENABLE_SANITIZERS "Enable AddressSanitizer and UBSan (Debug only)" OFF)

# Option to build for native CPU (disable for portable binaries)
option(ENABLE_NATIVE_ARCH "Optimize for native CPU architecture" ON)

# Compiler-specific flags
if(MSVC)
    # Microsoft Visual C++
    message(STATUS "Compiler: MSVC ${MSVC_VERSION}")

    # Enable C11 atomics support
    add_compile_options(/std:c11)

    # Base warnings (W4 is high warning level)
    add_compile_options(/W4)

    # Disable specific noisy warnings
    add_compile_options(/wd4100)  # unreferenced formal parameter
    add_compile_options(/wd4244)  # conversion, possible loss of data
    add_compile_options(/wd4267)  # size_t to int conversion

    if(CMAKE_BUILD_TYPE STREQUAL "Debug")
        add_compile_options(/Od /Zi /RTC1)
    else()
        # Release optimizations
        add_compile_options(
            /O2           # Maximize speed
            /Oi           # Enable intrinsic functions
            /Ot           # Favor fast code
            /GL           # Whole program optimization
            /fp:precise   # Preserve finite-value checks and descriptor precision
        )
        add_link_options(/LTCG)  # Link-time code generation

        # Architecture-specific optimizations
        if(CCHEM_ARCH_X64 AND ENABLE_NATIVE_ARCH)
            add_compile_options(/arch:AVX2)
        elseif(CCHEM_ARCH_X86 AND ENABLE_NATIVE_ARCH)
            add_compile_options(/arch:SSE2)
        endif()
    endif()

elseif(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    # GCC, Clang, AppleClang
    message(STATUS "Compiler: ${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}")

    # Base warnings
    add_compile_options(-Wall -Wextra -Wpedantic)

    # Additional useful warnings
    add_compile_options(
        -Wformat=2
        -Wno-unused-parameter
        -Wno-sign-compare
    )

    if(CMAKE_BUILD_TYPE STREQUAL "Debug")
        # Debug build
        add_compile_options(-g -O0)

        if(ENABLE_SANITIZERS)
            message(STATUS "Sanitizers enabled (ASan + UBSan)")
            add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer)
            add_link_options(-fsanitize=address,undefined)
        endif()
    else()
        # Release/default build: aggressive optimizations
        add_compile_options(
            -O3                    # Aggressive optimization
            -fno-strict-aliasing   # Allow type punning patterns
            -funroll-loops         # Unroll small loops
            -ftree-vectorize       # Enable vectorization
        )

        # Architecture-specific optimizations
        if(ENABLE_NATIVE_ARCH)
            # Native architecture - best performance on build machine
            add_compile_options(-march=native -mtune=native)
        else()
            # Portable binaries with reasonable baseline
            if(CCHEM_ARCH_ARM64)
                if(APPLE)
                    # Apple Silicon baseline (M1+)
                    add_compile_options(-mcpu=apple-m1)
                else()
                    # Generic ARMv8.2-A with common extensions
                    add_compile_options(-march=armv8.2-a+fp16+dotprod)
                endif()
            elseif(CCHEM_ARCH_X64)
                # x86_64 baseline: SSE4.2 is universal on modern CPUs
                add_compile_options(-march=x86-64-v2)
            elseif(CCHEM_ARCH_X86)
                add_compile_options(-march=i686 -msse2)
            endif()
        endif()

        # Clang-specific optimizations
        if(CMAKE_C_COMPILER_ID MATCHES "Clang|AppleClang")
            add_compile_options(-fvectorize -fslp-vectorize)
        endif()

        # GCC-specific optimizations
        if(CMAKE_C_COMPILER_ID STREQUAL "GNU")
            add_compile_options(-fipa-pta -fgraphite-identity)
        endif()
    endif()

    # Platform-specific linker flags
    if(APPLE)
        # Suppress Homebrew LLVM libunwind reexport warnings
        add_link_options(-Wl,-w)
    elseif(UNIX AND NOT APPLE)
        # Linux: Enable relro and now for security, disable for performance if needed
        if(NOT CMAKE_BUILD_TYPE STREQUAL "Debug")
            add_link_options(-Wl,-O1 -Wl,--as-needed)
        endif()
    endif()

elseif(CMAKE_C_COMPILER_ID STREQUAL "Intel" OR CMAKE_C_COMPILER_ID STREQUAL "IntelLLVM")
    # Intel compilers (icc/icx)
    message(STATUS "Compiler: Intel ${CMAKE_C_COMPILER_VERSION}")

    add_compile_options(-Wall)

    if(CMAKE_BUILD_TYPE STREQUAL "Debug")
        add_compile_options(-g -O0)
    else()
        add_compile_options(
            -O3
            -xHost              # Optimize for host CPU
            -ipo                # Interprocedural optimization
            -fp-model=precise
            -qopt-zmm-usage=high
        )
    endif()
endif()

# Print build configuration summary
message(STATUS "Build type: ${CMAKE_BUILD_TYPE}")
message(STATUS "Native arch optimization: ${ENABLE_NATIVE_ARCH}")

# Find required libraries
if(WIN32)
    # On Windows with vcpkg, use pthreads-win32
    find_package(PThreads4W CONFIG)
    if(PThreads4W_FOUND)
        set(THREADS_LIBRARIES PThreads4W::PThreads4W)
        message(STATUS "Found pthreads-win32 (PThreads4W)")
    else()
        # Fallback to Threads package
        find_package(Threads REQUIRED)
        set(THREADS_LIBRARIES Threads::Threads)
    endif()

    # On Windows, we need getopt from vcpkg
    find_package(unofficial-getopt-win32 CONFIG)
    if(unofficial-getopt-win32_FOUND)
        set(GETOPT_LIBRARIES unofficial::getopt-win32::getopt)
        message(STATUS "Found getopt-win32")
    else()
        # Try alternative package name
        find_library(GETOPT_LIBRARY NAMES getopt)
        if(GETOPT_LIBRARY)
            set(GETOPT_LIBRARIES ${GETOPT_LIBRARY})
            message(STATUS "Found getopt: ${GETOPT_LIBRARY}")
        else()
            message(WARNING "getopt not found - CLI may not work on Windows")
            set(GETOPT_LIBRARIES "")
        endif()
    endif()
else()
    find_package(Threads REQUIRED)
    set(THREADS_LIBRARIES Threads::Threads)
    set(GETOPT_LIBRARIES "")  # getopt is built-in on Unix
endif()

# Find Cairo - use different methods per platform
option(WITH_CAIRO "Build with Cairo support for 2D rendering" ON)
if(WITH_CAIRO)
    if(WIN32)
        # On Windows with vcpkg, use find_package directly
        find_package(unofficial-cairo CONFIG)
        if(unofficial-cairo_FOUND)
            set(CAIRO_FOUND TRUE)
            set(CAIRO_LIBRARIES unofficial::cairo::cairo)
            set(CAIRO_INCLUDE_DIRS "")  # vcpkg handles this via target
        else()
            # Fallback: try cairo directly
            find_package(Cairo CONFIG)
            if(Cairo_FOUND)
                set(CAIRO_FOUND TRUE)
                set(CAIRO_LIBRARIES Cairo::Cairo)
                set(CAIRO_INCLUDE_DIRS "")
            endif()
        endif()
    else()
        # On Unix, use pkg-config
        find_package(PkgConfig REQUIRED)
        pkg_check_modules(CAIRO REQUIRED cairo)
    endif()

    if(NOT CAIRO_FOUND)
        message(WARNING "Cairo not found - 2D rendering will be disabled")
        set(WITH_CAIRO OFF)
    endif()
endif()

# Find JPEG - only needed when Cairo is enabled (for image output)
if(WITH_CAIRO)
    find_package(JPEG REQUIRED)
    set(HAVE_JPEG TRUE)
else()
    set(HAVE_JPEG FALSE)
endif()

# Fetch and build carquet library for Parquet support
include(FetchContent)
FetchContent_Declare(
    carquet
    GIT_REPOSITORY https://github.com/Vitruves/carquet.git
    # Unreleased main (2026-12-16), including bounded reader page retention.
    GIT_TAG        de33c85c320ccff1b9a90d4fb2af33a4f6d87513
)

# Configure carquet build options (disable tests/examples/benchmarks)
set(CARQUET_BUILD_CLI OFF CACHE BOOL "" FORCE)
set(CARQUET_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(CARQUET_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
set(CARQUET_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)

message(STATUS "Fetching carquet from GitHub...")
FetchContent_MakeAvailable(carquet)
message(STATUS "carquet available for Parquet support")
if(ENABLE_SANITIZERS AND CMAKE_BUILD_TYPE STREQUAL "Debug" AND CMAKE_C_COMPILER_ID MATCHES "GNU|Clang|AppleClang")
    target_compile_options(carquet PRIVATE -fno-sanitize=nonnull-attribute)
endif()

# Include directories
include_directories(${CMAKE_SOURCE_DIR}/include)
if(HAVE_JPEG)
    include_directories(${JPEG_INCLUDE_DIR})
endif()
if(WITH_CAIRO AND CAIRO_INCLUDE_DIRS)
    include_directories(${CAIRO_INCLUDE_DIRS})
endif()
if(WITH_CAIRO AND CAIRO_LIBRARY_DIRS)
    link_directories(${CAIRO_LIBRARY_DIRS})
endif()

# Library sources
set(CCHEM_SOURCES
    src/cchem_api.c
    src/canonicalizer/atom.c
    src/canonicalizer/bond.c
    src/canonicalizer/molecule.c
    src/canonicalizer/lexer.c
    src/canonicalizer/parser.c
    src/canonicalizer/invariant.c
    src/canonicalizer/canon.c
    src/canonicalizer/smiles_writer.c
    src/canonicalizer/ring_finder.c
    src/canonicalizer/aromaticity.c
    src/canonicalizer/stereo.c
    src/canonicalizer/sanitize.c
    src/utils/memory.c
    src/utils/threading.c
    src/utils/csv.c
    src/utils/output.c
    src/utils/progress.c
    src/splitter/splitter.c
    src/descriptors/registry.c
    src/descriptors/chemistry.c
    src/descriptors/properties.c
    src/descriptors/stereocenters.c
    src/descriptors/distances.c
    src/descriptors/charges.c
    src/descriptors/qsar.c
    src/descriptors/counts.c
    src/descriptors/logp.c
    src/descriptors/ratios.c
    src/descriptors/electronic.c
    src/descriptors/steric.c
    src/descriptors/energetics.c
    src/descriptors/bitstring.c
    src/descriptors/acidbase.c
    src/descriptors/solubility.c
    src/descriptors/topology.c
    src/descriptors/fractional.c
    src/descriptors/hash.c
    src/descriptors/graph.c
    src/descriptors/autocorrelations.c
    src/descriptors/logd74.c
    src/descriptors/functional.c
    src/descriptors/pharmacophore.c
    src/descriptors/mqn.c
    src/descriptors/mlfer.c
    src/descriptors/pharm2d.c
    src/descriptors/wavefp.c
    src/descriptors/autocorr2d_fp.c
    src/descriptors/fast_linalg.c
    src/descriptors/medchem.c
    src/descriptors/general_ext.c
    src/descriptors/adme_ext.c
    src/descriptors/physchem_graph.c
    src/descriptors/pi_response.c
    src/descriptors/noncovalent.c
    src/descriptors/qsar_classic.c
    src/descriptors/qsar_classic2.c
    src/descriptors/qsar_simd.c
    src/descriptors/qsar_orig.c
    src/descriptors/qsar_bitopic.c
    src/descriptors/qsar_tensor.c
    src/descriptors/qsar_physics.c
    src/descriptors/qsar_infogeo.c
    src/descriptors/qsar_binding.c
    src/descriptors/qsar_topo_fields.c
    src/descriptors/qsar_frontier.c
    src/descriptors/qsar_context.c
    src/descriptors/qsar_frontier2.c
    src/descriptors/qsar_chemphys.c
    src/descriptors/rdkit_classic.c
    src/descriptors/rdkit_fragments.c
    src/descriptors/qsar_bitgraph.c
    src/descriptors/qed.c
    src/descriptors/estate.c
    src/descriptors/vsa.c
    src/descriptors/chi.c
    src/descriptors/atompairs.c
    src/descriptors/spectrum.c
    src/descriptors/bcut.c
    src/descriptors/zagreb.c
    src/descriptors/infocontent.c
    src/descriptors/walkcounts.c
    src/descriptors/estate_sums.c
    src/descriptors/eta.c
    src/descriptors/ringcomplexity.c
    src/descriptors/cpsa.c
    src/descriptors/moments.c
    src/descriptors/aromatic.c
    src/descriptors/atompairs_ext.c
    src/descriptors/framework.c
    src/descriptors/constitutional.c
    # Depictor sources - only include when Cairo is available
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/types.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/colors.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/coords2d.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/layout_utils.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/ring_systems.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/ring_templates.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/ring_placement.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/chain_placement.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/collision.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/force_directed.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/coords3d.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/render.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/depictor.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/mmff94_typing.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/mmff94_charges.c>
    $<$<BOOL:${WITH_CAIRO}>:src/depictor/mmff94_energy.c>
)

# Create static library
add_library(cchem_lib STATIC ${CCHEM_SOURCES})
# Use PUBLIC for THREADS_LIBRARIES so pthread include directories propagate to consumers
target_link_libraries(cchem_lib PUBLIC ${THREADS_LIBRARIES})

if(HAVE_JPEG)
    target_link_libraries(cchem_lib PRIVATE ${JPEG_LIBRARIES})
endif()
if(WITH_CAIRO)
    target_link_libraries(cchem_lib PRIVATE ${CAIRO_LIBRARIES})
endif()
if(NOT WIN32)
    target_link_libraries(cchem_lib PRIVATE m)
endif()
if(CAIRO_LIBRARY_DIRS)
    target_link_directories(cchem_lib PRIVATE ${CAIRO_LIBRARY_DIRS})
endif()

# Helper variable for test libraries (m on Unix, nothing on Windows)
if(WIN32)
    set(MATH_LIBRARY "")
else()
    set(MATH_LIBRARY m)
endif()

# Main executable
add_executable(cchem
    src/main.c
    src/commands/cli_style.c
    src/commands/table.c
    src/commands/cmd_canonicalize.c
    src/commands/cmd_validate.c
    src/commands/cmd_compute.c
    $<$<BOOL:${WITH_CAIRO}>:src/commands/cmd_depict.c>
    src/commands/cmd_split.c
    src/commands/cmd_mol.c
    src/commands/cmd_fp.c
    src/commands/cmd_completions.c
)
target_link_libraries(cchem PRIVATE cchem_lib carquet ${THREADS_LIBRARIES})
if(HAVE_JPEG)
    target_link_libraries(cchem PRIVATE ${JPEG_LIBRARIES})
endif()
if(WITH_CAIRO)
    target_link_libraries(cchem PRIVATE ${CAIRO_LIBRARIES})
    target_compile_definitions(cchem PRIVATE HAVE_CAIRO=1)
    target_compile_definitions(cchem_lib PRIVATE HAVE_CAIRO=1)
endif()
if(NOT WIN32)
    target_link_libraries(cchem PRIVATE m)
endif()
if(WIN32 AND GETOPT_LIBRARIES)
    target_link_libraries(cchem PRIVATE ${GETOPT_LIBRARIES})
endif()

# Tests
enable_testing()
find_package(Python3 QUIET COMPONENTS Interpreter)
if(Python3_Interpreter_FOUND)
    add_test(NAME test_compute COMMAND ${Python3_EXECUTABLE}
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_compute.py $<TARGET_FILE:cchem>)
    add_test(NAME test_split COMMAND ${Python3_EXECUTABLE}
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_split.py $<TARGET_FILE:cchem>)
    add_test(NAME test_cli COMMAND ${Python3_EXECUTABLE}
             ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_cli.py $<TARGET_FILE:cchem>)
endif()

add_executable(test_lexer tests/test_lexer.c)
target_link_libraries(test_lexer PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_lexer COMMAND test_lexer)

add_executable(test_parser tests/test_parser.c)
target_link_libraries(test_parser PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_parser COMMAND test_parser)

add_executable(test_molecule tests/test_molecule.c)
target_link_libraries(test_molecule PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_molecule COMMAND test_molecule)

add_executable(test_canon tests/test_canon.c)
target_link_libraries(test_canon PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_canon COMMAND test_canon)

add_executable(test_integration tests/test_integration.c)
target_link_libraries(test_integration PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_integration COMMAND test_integration)

add_executable(test_stereo tests/test_stereo.c)
target_link_libraries(test_stereo PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_stereo COMMAND test_stereo)

add_executable(test_debug tests/test_debug.c)
target_link_libraries(test_debug PRIVATE cchem_lib ${MATH_LIBRARY})

add_executable(test_descriptors tests/test_descriptors.c)
target_link_libraries(test_descriptors PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_descriptors COMMAND test_descriptors)

add_executable(test_qsar tests/test_qsar.c)
target_link_libraries(test_qsar PRIVATE cchem_lib ${MATH_LIBRARY} ${THREADS_LIBRARIES})
add_test(NAME test_qsar COMMAND test_qsar)

add_executable(test_mlfer tests/test_mlfer.c)
target_link_libraries(test_mlfer PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_mlfer COMMAND test_mlfer)

add_executable(test_fingerprints tests/test_fingerprints.c)
target_link_libraries(test_fingerprints PRIVATE cchem_lib ${MATH_LIBRARY} ${THREADS_LIBRARIES})
add_test(NAME test_fingerprints COMMAND test_fingerprints)

add_executable(test_medchem tests/test_medchem.c)
target_link_libraries(test_medchem PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_medchem COMMAND test_medchem)

add_executable(test_general_ext tests/test_general_ext.c)
target_link_libraries(test_general_ext PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_general_ext COMMAND test_general_ext)

add_executable(test_adme_ext tests/test_adme_ext.c)
target_link_libraries(test_adme_ext PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_adme_ext COMMAND test_adme_ext)

add_executable(test_physchem_graph tests/test_physchem_graph.c)
target_link_libraries(test_physchem_graph PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_physchem_graph COMMAND test_physchem_graph)

add_executable(test_noncovalent tests/test_noncovalent.c)
target_link_libraries(test_noncovalent PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_noncovalent COMMAND test_noncovalent)

add_executable(test_qsar_classic tests/test_qsar_classic.c)
target_link_libraries(test_qsar_classic PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_classic COMMAND test_qsar_classic)

add_executable(test_qsar_classic2 tests/test_qsar_classic2.c)
target_link_libraries(test_qsar_classic2 PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_classic2 COMMAND test_qsar_classic2)

add_executable(test_qsar_simd tests/test_qsar_simd.c)
target_link_libraries(test_qsar_simd PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_simd COMMAND test_qsar_simd)

add_executable(test_qsar_orig tests/test_qsar_orig.c)
target_link_libraries(test_qsar_orig PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_orig COMMAND test_qsar_orig)

add_executable(test_qsar_bitopic tests/test_qsar_bitopic.c)
target_link_libraries(test_qsar_bitopic PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_bitopic COMMAND test_qsar_bitopic)

add_executable(test_qsar_tensor tests/test_qsar_tensor.c)
target_link_libraries(test_qsar_tensor PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_tensor COMMAND test_qsar_tensor)

add_executable(test_qsar_physics tests/test_qsar_physics.c)
target_link_libraries(test_qsar_physics PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_physics COMMAND test_qsar_physics)

add_executable(test_qsar_infogeo tests/test_qsar_infogeo.c)
target_link_libraries(test_qsar_infogeo PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_infogeo COMMAND test_qsar_infogeo)

add_executable(test_qsar_binding tests/test_qsar_binding.c)
target_link_libraries(test_qsar_binding PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_binding COMMAND test_qsar_binding)

add_executable(test_qsar_topo_fields tests/test_qsar_topo_fields.c)
target_link_libraries(test_qsar_topo_fields PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_topo_fields COMMAND test_qsar_topo_fields)

add_executable(test_qsar_frontier tests/test_qsar_frontier.c)
target_link_libraries(test_qsar_frontier PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_frontier COMMAND test_qsar_frontier)

add_executable(test_qsar_frontier2 tests/test_qsar_frontier2.c)
target_link_libraries(test_qsar_frontier2 PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_frontier2 COMMAND test_qsar_frontier2)

add_executable(test_qsar_chemphys tests/test_qsar_chemphys.c)
target_link_libraries(test_qsar_chemphys PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_chemphys COMMAND test_qsar_chemphys)

add_executable(test_qsar_context tests/test_qsar_context.c)
target_link_libraries(test_qsar_context PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_context COMMAND test_qsar_context)

add_executable(test_pi_response tests/test_pi_response.c)
target_link_libraries(test_pi_response PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_pi_response COMMAND test_pi_response)

add_executable(test_rdkit_classic tests/test_rdkit_classic.c)
target_link_libraries(test_rdkit_classic PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_rdkit_classic COMMAND test_rdkit_classic)

add_executable(test_qsar_bitgraph tests/test_qsar_bitgraph.c)
target_link_libraries(test_qsar_bitgraph PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_qsar_bitgraph COMMAND test_qsar_bitgraph)

add_executable(test_descriptors_extended tests/test_descriptors_extended.c)
target_link_libraries(test_descriptors_extended PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_descriptors_extended COMMAND test_descriptors_extended)

if(WITH_CAIRO)
    add_executable(test_mmff94 tests/test_mmff94.c)
    target_link_libraries(test_mmff94 PRIVATE cchem_lib ${MATH_LIBRARY})
    add_test(NAME test_mmff94 COMMAND test_mmff94)

    add_executable(test_depictor tests/test_depictor.c)
    target_link_libraries(test_depictor PRIVATE cchem_lib ${MATH_LIBRARY})
    add_test(NAME test_depictor COMMAND test_depictor)
endif()

add_executable(test_sanitize tests/test_sanitize.c)
target_link_libraries(test_sanitize PRIVATE cchem_lib ${MATH_LIBRARY})
add_test(NAME test_sanitize COMMAND test_sanitize)

# Install
install(TARGETS cchem RUNTIME DESTINATION bin)
install(FILES LICENSE pycchem/LICENSE-RDKit.txt pycchem/LICENSE-Mordred.txt pycchem/LICENSE-xxHash.txt DESTINATION share/licenses/cchem)
install(DIRECTORY include/cchem DESTINATION include)
