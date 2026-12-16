# SPDX-License-Identifier: MIT
#
# GXZ: domain-specialized XZ encoders for genomic data.
#
#   cmake .
#   make -j 4                         # ./gxz; helper programs in aux/
#   ctest                             # edge suites (need python3, xz, bzip2, tar)
#
# Only gxz is built at the top of the build directory; the diagnostic tools,
# the test program and the scratch files of the tests go to aux/.
#
# The build type defaults to Release (-O2 -DNDEBUG).

cmake_minimum_required(VERSION 3.16...4.0)

# The published measurements were made with -O2 (the Release flags of the
# XZ Utils build): use -O2 instead of CMake's default -O3 unless the user
# sets CMAKE_C_FLAGS_RELEASE. project() defines the default, so the user's
# setting is checked before it, as in XZ Utils.
if(NOT DEFINED CMAKE_C_FLAGS_RELEASE)
    set(GXZ_DEFAULT_RELEASE_FLAGS TRUE)
endif()

project(gxz VERSION 0.1.0 LANGUAGES C)

if(GXZ_DEFAULT_RELEASE_FLAGS)
    string(REPLACE "-O3" "-O2" _gxz_release_flags "${CMAKE_C_FLAGS_RELEASE}")
    set(CMAKE_C_FLAGS_RELEASE "${_gxz_release_flags}" CACHE STRING
        "Flags used by the C compiler during Release builds." FORCE)
endif()
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF)

include(GNUInstallDirs)

option(GXZ_TOOLS "Build the diagnostic tools lzstat and kcov" ON)
option(GXZ_BMS "Build `gxz bms` (requires libbz2)" ON)

set(GXZ_AUX_DIR "${CMAKE_CURRENT_BINARY_DIR}/aux")

# liblzma: pkg-config first, so that header and library come from the same
# installation (macOS ships liblzma without its header, which may then be
# found elsewhere); otherwise CMake's FindLibLZMA.
find_package(PkgConfig QUIET)
if(PKG_CONFIG_FOUND)
    pkg_check_modules(LZMA_PC QUIET IMPORTED_TARGET liblzma>=5.2)
endif()
if(LZMA_PC_FOUND)
    set(GXZ_LZMA PkgConfig::LZMA_PC)
    message(STATUS "gxz: liblzma ${LZMA_PC_VERSION} (pkg-config)")
else()
    find_package(LibLZMA 5.2 REQUIRED)
    set(GXZ_LZMA LibLZMA::LibLZMA)
endif()
find_package(ZLIB REQUIRED)
set(THREADS_PREFER_PTHREAD_FLAG TRUE)
find_package(Threads REQUIRED)

add_executable(gxz
    src/gxz.c
    src/gxz.h
    src/gxz_bz2.c
    src/gxz_crc.c
    src/gxz_enc.c
    src/gxz_in.c
    src/gxz_ms.c
    src/gxz_out.c
    src/gxz_seqkit.c
    src/gxz_stock.c
    src/gxz_tune.c
)
target_compile_definitions(gxz PRIVATE
    GXZ_VERSION="${PROJECT_VERSION}"
    GXZ_HAVE_GENOME_ENGINE
    # POSIX and large-file interfaces, as in the XZ Utils build.
    _GNU_SOURCE
    _FILE_OFFSET_BITS=64
)
target_link_libraries(gxz PRIVATE ${GXZ_LZMA} ZLIB::ZLIB Threads::Threads)

# `gxz bms` writes the mask and the other bit vectors of a BMS archive as
# bzip2 streams with the unmodified libbz2 (bzip2 licence, BSD-style).
if(GXZ_BMS)
    find_package(BZip2 REQUIRED)
    target_compile_definitions(gxz PRIVATE GXZ_HAVE_BZIP2)
    target_link_libraries(gxz PRIVATE BZip2::BZip2)
endif()

install(TARGETS gxz RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")

if(GXZ_TOOLS)
    # lzstat: where the bits of a single-block .xz file go (symbol classes,
    # match lengths, dictionary and state resets).
    add_executable(lzstat tools/lzstat.c)
    find_library(MATH_LIBRARY m)
    if(MATH_LIBRARY)
        target_link_libraries(lzstat PRIVATE ${MATH_LIBRARY})
    endif()

    # kcov: from where the sequence of an ordered genome list could be copied.
    add_executable(kcov tools/kcov.c)
    target_link_libraries(kcov PRIVATE ZLIB::ZLIB)

    set_target_properties(lzstat kcov PROPERTIES
                          RUNTIME_OUTPUT_DIRECTORY "${GXZ_AUX_DIR}")
endif()


#############################################################################
# Tests
#############################################################################

# enable_testing() rather than include(CTest): no CDash files in the build
# directory.
option(BUILD_TESTING "Build the tests" ON)

if(BUILD_TESTING)
    enable_testing()

    # gxz_crc64 (PMULL on arm64) against liblzma's lzma_crc64.
    add_executable(crc_test tests/crc_test.c src/gxz_crc.c)
    target_include_directories(crc_test PRIVATE src)
    target_compile_definitions(crc_test PRIVATE _GNU_SOURCE)
    target_link_libraries(crc_test PRIVATE ${GXZ_LZMA})
    set_target_properties(crc_test PROPERTIES
                          RUNTIME_OUTPUT_DIRECTORY "${GXZ_AUX_DIR}")
    add_test(NAME crc64 COMMAND crc_test)

    find_package(Python3 COMPONENTS Interpreter)
    find_program(XZ_PROGRAM xz)
    find_program(BZIP2_PROGRAM bzip2)

    if(Python3_Interpreter_FOUND AND XZ_PROGRAM)
        add_test(NAME phylo_edge
                 COMMAND ${Python3_EXECUTABLE} -I
                         ${CMAKE_CURRENT_SOURCE_DIR}/tests/edge_suite.py
                         $<TARGET_FILE:gxz> ${XZ_PROGRAM}
                         ${GXZ_AUX_DIR}/edge 1 4)
        add_test(NAME raw_edge
                 COMMAND ${Python3_EXECUTABLE} -I
                         ${CMAKE_CURRENT_SOURCE_DIR}/tests/raw_edge.py
                         $<TARGET_FILE:gxz> ${XZ_PROGRAM})
        add_test(NAME output_safety
                 COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/out_edge.sh
                            $<TARGET_FILE:gxz>)
        set_tests_properties(output_safety PROPERTIES
                             ENVIRONMENT "XZ=${XZ_PROGRAM}")
        # Settings: --show-settings, named and numeric --tune, refusals.
        add_test(NAME settings
                 COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/tune_edge.sh
                            $<TARGET_FILE:gxz>)
        set_tests_properties(settings PROPERTIES
                             ENVIRONMENT "XZ=${XZ_PROGRAM}")
    else()
        message(STATUS "gxz: python3 or xz not found, Phylo edge tests disabled")
    endif()

    if(GXZ_BMS AND Python3_Interpreter_FOUND AND XZ_PROGRAM AND BZIP2_PROGRAM)
        set(_bms_env "XZ=${XZ_PROGRAM}")
        if(GXZ_TOOLS)
            list(APPEND _bms_env "LZSTAT=$<TARGET_FILE:lzstat>")
        endif()
        add_test(NAME bms_edge
                 COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/ms_edge.sh
                            $<TARGET_FILE:gxz>)
        add_test(NAME bzip2_parallel
                 COMMAND sh ${CMAKE_CURRENT_SOURCE_DIR}/tests/bz2_edge.sh
                            $<TARGET_FILE:gxz>)
        set_tests_properties(bms_edge bzip2_parallel PROPERTIES
                             ENVIRONMENT "${_bms_env}")
    elseif(GXZ_BMS)
        message(STATUS "gxz: python3, xz or bzip2 not found, BMS edge tests disabled")
    endif()
endif()
