cmake_minimum_required(VERSION 3.27)

# Default the compilers to the newest GCC found (g++-15 down to g++-12,
# i.e. Homebrew GCC on macOS). Apple Clang lacks
# __float128 / libquadmath, and Apple-shipped LLVM Flang on Apple Silicon
# does not enable REAL(KIND=16). Override on the command line with
# -DCMAKE_CXX_COMPILER=... / -DCMAKE_Fortran_COMPILER=...
if(NOT DEFINED CMAKE_CXX_COMPILER)
    find_program(_MF_GXX NAMES g++-15 g++-14 g++-13 g++-12
        PATHS /opt/homebrew/bin /usr/local/bin /usr/bin)
    if(_MF_GXX)
        set(CMAKE_CXX_COMPILER ${_MF_GXX})
    endif()
endif()
if(NOT DEFINED CMAKE_Fortran_COMPILER)
    find_program(_MF_GFORTRAN NAMES gfortran-15 gfortran-14 gfortran-13 gfortran-12
        PATHS /opt/homebrew/bin /usr/local/bin /usr/bin)
    if(_MF_GFORTRAN)
        set(CMAKE_Fortran_COMPILER ${_MF_GFORTRAN})
    endif()
endif()

# Semantic (release) version — single source of truth in the VERSION file at
# the repository root, read here so the project version, the generated
# multifloats/version.h, and the docs all derive from one place. The C-ABI
# compatibility number (MULTIFLOATS_ABI_VERSION, parsed from the header below)
# is a separate axis and drives SOVERSION, not this.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" MULTIFLOATS_VERSION LIMIT_COUNT 1)
string(STRIP "${MULTIFLOATS_VERSION}" MULTIFLOATS_VERSION)
if(NOT MULTIFLOATS_VERSION MATCHES "^[0-9]+\\.[0-9]+\\.[0-9]+")
    message(FATAL_ERROR "multifloats: VERSION file must contain a semantic version (got '${MULTIFLOATS_VERSION}')")
endif()
string(REPLACE "." ";" _mf_ver_parts "${MULTIFLOATS_VERSION}")
list(GET _mf_ver_parts 0 MULTIFLOATS_VERSION_MAJOR)
list(GET _mf_ver_parts 1 MULTIFLOATS_VERSION_MINOR)
list(GET _mf_ver_parts 2 MULTIFLOATS_VERSION_PATCH)
unset(_mf_ver_parts)

project(multifloats-dev VERSION ${MULTIFLOATS_VERSION} LANGUAGES CXX Fortran)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Test executables and `add_test()` registrations are all gated on
# BUILD_TESTING. We default it OFF so a plain `cmake -S . -B build`
# only builds the library — opt in with `-DBUILD_TESTING=ON` to get
# the cpp_test / cpp_fuzz / fortran_* tests, or with the focused
# options below (MULTIFLOATS_BUILD_BENCH, MULTIFLOATS_BUILD_BOOST_COMPARE,
# BUILD_MPFR_TESTS) for the optional surfaces.
#
# Pre-declaring BUILD_TESTING before include(CTest) overrides the
# CTest module's default-ON; include(CTest) still wires up the test
# infrastructure (enable_testing, DartConfiguration) when the user
# flips it on, and `add_subdirectory(multifloats)` consumers can also
# pass `-DBUILD_TESTING=OFF` to disable in aggregate.
option(BUILD_TESTING "Build the testing tree." OFF)
include(CTest)

# Default build type. CMake leaves CMAKE_BUILD_TYPE empty for single-config
# generators (Ninja, Make), which then skips CMAKE_<LANG>_FLAGS_RELEASE
# entirely — the library would be built unoptimized. Multi-config generators
# (Xcode, Visual Studio) use CMAKE_CONFIGURATION_TYPES and pick the build
# config at build time; never override there.
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING
        "Build type (Debug, Release, RelWithDebInfo, MinSizeRel)" FORCE)
    set_property(CACHE CMAKE_BUILD_TYPE PROPERTY STRINGS
        Debug Release RelWithDebInfo MinSizeRel)
endif()

list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
find_program(FYPP_EXECUTABLE fypp REQUIRED)

# The floating-point contract the DD error-free transformations require.
# Included here rather than in src/ and fsrc/ separately so both language
# surfaces are pinned from one definition.
include(FloatingPointSemantics)

# ON (default) — attach the strict-FP options PUBLIC-ly, so consumers that
# compile the header-inline DD operators do so under the same contraction
# rules as this build and get bit-identical results on any target ISA.
#
# OFF — attach nothing. Accuracy is unaffected either way (both settings
# land within ~2 DD-eps; contraction is marginally *more* accurate for
# multiply), so this trades cross-ISA bit-identity for leaving the
# consumer's own translation units alone: `-ffp-contract=off` applies to a
# whole TU, not just to our headers, so a consumer whose file mixes our
# operators with their own FMA-heavy loops pays for it in their code too.
# Nothing in this project's documented behavior promises cross-ISA
# bit-identity, so turning this off breaks no published contract.
#
# Caveat when OFF: on an FMA-capable target the C++ and Fortran front ends
# may contract differently, which can perturb the three-way bit-identity
# that `precision_abi_equivalence` asserts.
option(MULTIFLOATS_PIN_FP_SEMANTICS
    "Pin strict FP semantics (no contraction) for this build and its consumers" ON)

# Optional micro-benchmarks (cpp_bench, fortran_bench, fortran_bench_abi).
# Not registered as ctests; not installed. Default OFF — opt in with
# -DMULTIFLOATS_BUILD_BENCH=ON. The bench Fortran source uses
# `!GCC$ ATTRIBUTES NOINLINE` which only works on gfortran ≥ 13.
option(MULTIFLOATS_BUILD_BENCH
    "Build microbenchmark executables (cpp_bench / fortran_bench[_abi])"
    OFF)

# MPFR precision tests — off by default; on-demand high-precision
# reference (mpreal/MPFR) for comparing against quadmath and DD. Does
# not affect the installed library. Implies BUILD_TESTING.
option(BUILD_MPFR_TESTS "Build MPFR-based precision tests (mpreal + libmpfr)" OFF)

# Boost cpp_double_double comparison — fetches Boost via FetchContent and
# builds two extra targets (boost_dd_fuzz, boost_dd_bench) that run the same
# precision/timing harness as cpp_fuzz / cpp_bench but with the boost DD
# backend. OFF by default so default builds and CI don't pull boost.
option(MULTIFLOATS_BUILD_BOOST_COMPARE
    "Build Boost.Multiprecision cpp_double_double comparison test/bench" OFF)

# Link-time optimization for the installed libraries. ON (default)
# enables LTO + fat-LTO objects in src/ and fsrc/ so the static
# archives can be linked by an LTO-aware *or* a non-LTO toolchain. Turn
# OFF to slim builds, debug LTO-induced miscompiles, or work around
# toolchains where the LTO probe lies. Probed support and per-config
# gating happen inside src/ and fsrc/ — this option is purely the
# opt-in switch.
option(MULTIFLOATS_USE_LTO "Build the libraries with LTO (-flto + fat objects)" ON)

# Fortran module distribution model. OFF (default) — ship the fypp-expanded
# `.f90` source under <prefix>/share/multifloatsf/src/ and let consumers
# compile the module with their own Fortran compiler at find_package() time.
# This sidesteps the .mod-file-format and derived-type-mangling
# incompatibilities between compilers (and between versions of the same
# compiler). ON — *additionally* install a compiler-tagged `.mod` + tagged
# static archive for distro packagers who want to ship pre-compiled
# artifacts for the system compiler. Consumer-side find_package() uses the
# precompiled artifacts when the consumer's compiler tag matches a shipped
# one exactly, and falls back to the source-build path otherwise.
option(MULTIFLOATSF_INSTALL_PRECOMPILED_MOD
    "Install compiler-tagged pre-compiled Fortran .mod + archive (opt-in)" OFF)

# =============================================================================
# Library subprojects
# =============================================================================
# Parse MULTIFLOATS_ABI_VERSION from the header here, at the top level, so BOTH
# the src/ and fsrc/ sibling subprojects inherit it (a plain variable set inside
# one add_subdirectory() does NOT reach its siblings — that previously left the
# Fortran package's ConfigVersion as ".0.0", breaking find_package version
# gating). The header #define remains the single source of truth.
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/include/multifloats/float64x2.h"
     _mf_abi_line REGEX "^#define[ \t]+MULTIFLOATS_ABI_VERSION[ \t]+[0-9]+")
if(NOT _mf_abi_line)
    message(FATAL_ERROR "multifloats: could not find MULTIFLOATS_ABI_VERSION in include/multifloats/float64x2.h")
endif()
string(REGEX REPLACE "^#define[ \t]+MULTIFLOATS_ABI_VERSION[ \t]+([0-9]+).*$"
       "\\1" MULTIFLOATS_ABI_VERSION "${_mf_abi_line}")

add_subdirectory(src)   # project(multifloats)  → libmultifloats.a
add_subdirectory(fsrc)  # project(multifloatsf) → libmultifloatsf.a (installed precompiled as
                        #   libmultifloatsf-<lto|nolto>-<compiler>.a)

# Fortran library uses C++ DD kernels via bind(C) (extern "C" in
# multifloats_math.cc). Always wired (not test-only).
target_link_libraries(multifloatsf PUBLIC multifloats)

# =============================================================================
# Tests and benchmarks (not installed)
# =============================================================================
# Everything below the library — the test/bench executables and every
# add_test() registration — lives in test/CMakeLists.txt. Added
# unconditionally: the gating is per-block inside (BUILD_TESTING,
# MULTIFLOATS_BUILD_BENCH, MULTIFLOATS_BUILD_BOOST_COMPARE), because those
# three switches are independent and a couple of targets are wanted under
# more than one of them.
add_subdirectory(test)
