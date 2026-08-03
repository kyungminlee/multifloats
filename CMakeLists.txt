cmake_minimum_required(VERSION 3.27)

# Pin the compilers to Homebrew GCC 15 by default. Apple Clang lacks
# __float128 / libquadmath, and Apple-shipped LLVM Flang on Apple Silicon
# does not enable REAL(KIND=16). Override on the command line with
# -DCMAKE_CXX_COMPILER=... / -DCMAKE_Fortran_COMPILER=...
if(NOT DEFINED CMAKE_CXX_COMPILER)
    find_program(_MF_GXX NAMES g++-15 g++-14 g++-13
        PATHS /opt/homebrew/bin /usr/local/bin /usr/bin)
    if(_MF_GXX)
        set(CMAKE_CXX_COMPILER ${_MF_GXX})
    endif()
endif()
if(NOT DEFINED CMAKE_Fortran_COMPILER)
    find_program(_MF_GFORTRAN NAMES gfortran-15 gfortran-14 gfortran-13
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

# Source-only ctests (no compiled executable). Both check that committed
# generated artifacts (dd_constants.hh, the Fortran ABI module) haven't
# drifted from their generators. Gated on BUILD_TESTING so downstream
# subdirectory builds with tests off don't pull in the ctest scaffolding.
if(BUILD_TESTING)
    # Guard against stale src/dd_constants.hh. The header is generated by
    # codegen/gen_constants.py (mpmath) and committed. Running --check diffs
    # the current header against what the script would produce right now —
    # if codegen/gen_constants.py was edited without rerunning it, this
    # surfaces that drift as a ctest failure. Prefer `uv run --with mpmath`
    # so the check works even on systems where mpmath is not installed
    # globally; fall back to plain python3 if uv is unavailable (user must
    # then have mpmath installed, or the test will fail).
    find_program(UV_EXECUTABLE uv)
    find_package(Python3 COMPONENTS Interpreter QUIET)
    if(UV_EXECUTABLE)
        add_test(NAME dd_constants_up_to_date
            COMMAND ${UV_EXECUTABLE} run --with mpmath python3
                    codegen/gen_constants.py --check
            WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    elseif(Python3_Interpreter_FOUND)
        add_test(NAME dd_constants_up_to_date
            COMMAND ${Python3_EXECUTABLE}
                    ${CMAKE_CURRENT_SOURCE_DIR}/codegen/gen_constants.py --check
            WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    endif()

    # Fortran <-> C ABI sync: every `bind(c, name=*dd*)` declaration in the
    # generated Fortran module must match a MULTIFLOATS_API entry in the
    # public header include/multifloats/float64x2.h — which is what gets
    # passed below; include/multifloats.h is only a forwarding shim and
    # declares nothing. See scripts/check_fortran_abi_sync.sh for the rule and
    # the (intentional) asymmetry — the C header is a superset because
    # Fortran reimplements basic arithmetic natively.
    add_test(NAME fortran_abi_sync
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_fortran_abi_sync.sh
                ${CMAKE_CURRENT_SOURCE_DIR}/include/multifloats/float64x2.h
                ${CMAKE_CURRENT_BINARY_DIR}/fsrc/generated/multifloats.f90)

    # C23 `*f64x2` alias parity: every `*f64x2` declaration in the public
    # header must have a hand-written forwarder (f64x2_aliases.inc, plus
    # to_charsf64x2 in multifloats_io.cc) and vice versa. See
    # scripts/check_f64x2_aliases.sh.
    add_test(NAME f64x2_alias_parity
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_f64x2_aliases.sh
                ${CMAKE_CURRENT_SOURCE_DIR}/include/multifloats/float64x2.h
                ${CMAKE_CURRENT_SOURCE_DIR}/src/float64x2/f64x2_aliases.inc
                ${CMAKE_CURRENT_SOURCE_DIR}/src/multifloats_io.cc)
endif()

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
# artifacts for the system compiler. Consumer-side find_package() still
# prefers the source-build path regardless; the precompiled artifacts are
# available for opt-in use.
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
add_subdirectory(fsrc)  # project(multifloatsf) → libmultifloatsf-<compiler>.a

# Fortran library uses C++ DD kernels via bind(C) (extern "C" in
# multifloats_math.cc). Always wired (not test-only).
target_link_libraries(multifloatsf PUBLIC multifloats)

# =============================================================================
# Tests and benchmarks (not installed)
# =============================================================================
# Helpers to cut boilerplate for the ~10 test/bench executables below.
# The compile flags and library set are identical per-language, so a
# helper is strictly easier to maintain than a dozen copies.
# -O level comes from CMAKE_<LANG>_FLAGS_<CONFIG> (Release default is
# -O3 -DNDEBUG on GNU/Clang). -fext-numeric-literals is a *correctness*
# flag for GCC: it enables `1.0q` __float128 literals used by the
# quadmath oracle in test/unit/fuzz.cc and bench.cc. Not optional on GCC;
# Clang/icpx don't accept the flag at all (and don't need it — they
# parse `1.0q` literals natively when __float128 is enabled).
function(mf_add_cpp_executable name source)
    add_executable(${name} ${source})
    target_compile_options(${name} PRIVATE
        $<$<CXX_COMPILER_ID:GNU>:-fext-numeric-literals>)
    # Tests are privileged consumers — they exercise src/ implementation
    # helpers (multifloats_td.hh) that aren't part of the installed API.
    target_include_directories(${name} PRIVATE ${CMAKE_CURRENT_SOURCE_DIR}/src)
    target_link_libraries(${name} PRIVATE multifloats quadmath)
endfunction()

function(mf_add_fortran_executable name source)
    cmake_parse_arguments(PARSE_ARGV 2 ARG "" "" "LINK")
    add_executable(${name} ${source})
    target_link_libraries(${name} PRIVATE multifloatsf ${ARG_LINK})
endfunction()

# Shared bind(c) mirror of the scalar-DD C ABI (dd_c layout twin +
# kernel interface block), consumed by fortran_abi_equivalence,
# fortran_bench_abi and crosscheck-bindings so the declarations exist
# in exactly one place. OBJECT library; the INTERFACE include dir
# publishes the .mod to consumers.
if(BUILD_TESTING OR MULTIFLOATS_BUILD_BENCH)
    add_library(c-abi-bindings OBJECT ./test/support/c_abi_bindings.f90)
    set_target_properties(c-abi-bindings PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/fmod/test)
    target_include_directories(c-abi-bindings INTERFACE ${CMAKE_BINARY_DIR}/fmod/test)
endif()

# ----------------------------------------------------------------------
# Test executables and ctest registrations — gated on BUILD_TESTING.
# ----------------------------------------------------------------------
# C++ tests — use __float128 / libquadmath as reference (GCC only).
# Test names are prefixed precision_* / fuzz_* / perf_* so that
# `ctest -R precision_` or `ctest -R fuzz_` picks one category at a
# time. Executable target names are unchanged (no rename cost for
# downstream tooling / CI configs).
if(BUILD_TESTING)
    mf_add_cpp_executable(cpp_test ./test/unit/test.cc)
    add_test(NAME precision_cpp COMMAND cpp_test)

    mf_add_cpp_executable(cpp_fuzz ./test/unit/fuzz.cc)
    add_test(NAME fuzz_cpp COMMAND cpp_fuzz)

    # Seed-determinism: the fuzz RNG must be byte-identical across runs
    # given the same (iterations, seed). Catches any non-deterministic
    # state (e.g. a rogue static, uninitialized scratch, or reliance on
    # system entropy). Uses small iteration count to keep ctest fast.
    add_test(NAME fuzz_cpp_determinism
        COMMAND bash -c
        "diff <($<TARGET_FILE:cpp_fuzz> 2000 0xc0ffee) <($<TARGET_FILE:cpp_fuzz> 2000 0xc0ffee)")

    # FP-contraction contract. Two builds of the same probe — one plain, one
    # explicitly asking for contraction — must agree, because the strict-FP
    # options multifloats attaches PUBLIC-ly come after the target's own
    # options on the command line and neutralize the request. Catches the
    # pinning being dropped or narrowed back to PRIVATE, which no other test
    # would notice: baseline x86-64 has no FMA to fuse into, so the rest of
    # the suite passes either way. See test/support/fp_contract_probe.cc.
    #
    # Only meaningful when the pinning is actually on, and only when the
    # compiler understands the flags used to request contraction.
    if(MULTIFLOATS_PIN_FP_SEMANTICS)
        include(CheckCXXCompilerFlag)
        check_cxx_compiler_flag(-ffp-contract=fast MULTIFLOATS_CXX_HAS_FP_CONTRACT)
        # x86-64 needs FMA enabled before there is anything to contract into;
        # on AArch64 FMA is in the base ISA and -mfma does not exist.
        check_cxx_compiler_flag(-mfma MULTIFLOATS_CXX_HAS_MFMA)
        if(MULTIFLOATS_CXX_HAS_FP_CONTRACT)
            set(_mf_contract_flags -ffp-contract=fast)
            if(MULTIFLOATS_CXX_HAS_MFMA)
                list(APPEND _mf_contract_flags -mfma)
            endif()

            mf_add_cpp_executable(fp_contract_plain
                ./test/support/fp_contract_probe.cc)
            mf_add_cpp_executable(fp_contract_contracted
                ./test/support/fp_contract_probe.cc)
            target_compile_options(fp_contract_contracted
                PRIVATE ${_mf_contract_flags})

            add_test(NAME fp_contract_pinned
                COMMAND bash -c
                "diff <($<TARGET_FILE:fp_contract_plain>) <($<TARGET_FILE:fp_contract_contracted>)")
            unset(_mf_contract_flags)
        endif()
    endif()

    # Fortran tests
    mf_add_fortran_executable(fortran_precision ./test/unit/precision.f90)
    add_test(NAME precision_fortran COMMAND fortran_precision)

    mf_add_fortran_executable(fortran_test ./test/unit/test.f90)
    add_test(NAME precision_fortran_unit COMMAND fortran_test)

    # fortran_fuzz is generated from a fypp template. The .fypp file uses
    # CHK1 / CHK2 / CHK_OP / CHKC1 / CHKC_OP macros to collapse per-op
    # scaffolding (same pattern as test/unit/bench.fypp).
    set(_FUZZ_F90 ${CMAKE_CURRENT_BINARY_DIR}/test/unit/fuzz.f90)
    add_custom_command(
        OUTPUT ${_FUZZ_F90}
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/test/unit
        COMMAND ${FYPP_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test/unit/fuzz.fypp
            ${_FUZZ_F90}
        DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/test/unit/fuzz.fypp
        VERBATIM)
    mf_add_fortran_executable(fortran_fuzz ${_FUZZ_F90})
    add_test(NAME fuzz_fortran COMMAND fortran_fuzz)

    # Fortran-side seed determinism (seed is hardcoded to 42 inside fuzz.f90;
    # two runs must produce identical precision tables).
    add_test(NAME fuzz_fortran_determinism
        COMMAND bash -c
        "diff <($<TARGET_FILE:fortran_fuzz>) <($<TARGET_FILE:fortran_fuzz>)")

    # ABI equivalence: the two DD entry points (native operator / C wrapper)
    # must produce bit-identical HI and near-identical LO (4 dp ULPs) on
    # the same inputs. Catches ABI drift between the Fortran-native operator
    # path and the C-ABI kernels in multifloats_math.cc.
    mf_add_fortran_executable(fortran_abi_equivalence ./test/integration/abi_equivalence.f90
        LINK c-abi-bindings)
    add_test(NAME precision_abi_equivalence COMMAND fortran_abi_equivalence)

    # Cross-language differential fuzz. Drives the C++ and Fortran kernels
    # of add/sub/mul/div/neg/abs/sqrt/{==,!=,<} from a single C++ binary on
    # matched random inputs and requires bit-for-bit agreement on both
    # limbs. Exists because MPFR / libquadmath oracles only certify each
    # side within DD precision independently — they cannot catch sub-ULP
    # algorithmic drift between the two production code paths. Transcendentals
    # delegate to C++ on the Fortran side (see C_DELEGATE_UNARY_MAP in
    # fsrc/multifloats.fypp) and are covered by test/integration/abi_equivalence.f90.
    add_library(crosscheck-bindings OBJECT ./test/integration/crosscheck_bindings.f90)
    target_link_libraries(crosscheck-bindings PRIVATE multifloatsf c-abi-bindings)
    set_target_properties(crosscheck-bindings PROPERTIES
        Fortran_MODULE_DIRECTORY ${CMAKE_BINARY_DIR}/fmod/test)

    add_executable(cpp_crosscheck ./test/integration/crosscheck.cc)
    target_compile_options(cpp_crosscheck PRIVATE
        $<$<CXX_COMPILER_ID:GNU>:-fext-numeric-literals>)
    # test_common.hh lives with the unit tests; crosscheck reuses it.
    target_include_directories(cpp_crosscheck PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/src
        ${CMAKE_CURRENT_SOURCE_DIR}/test/unit)
    target_link_libraries(cpp_crosscheck PRIVATE
        multifloats crosscheck-bindings multifloatsf quadmath)
    # Mixed C++/Fortran link. Main is .cc (so g++ is the default linker
    # driver) but the executable embeds Fortran object code via
    # crosscheck-bindings / multifloatsf, which pulls in the gfortran
    # runtime. Switching to the Fortran linker driver handles -lgfortran /
    # -lquadmath automatically; libstdc++ is added explicitly since the
    # Fortran driver doesn't link it by default.
    set_target_properties(cpp_crosscheck PROPERTIES LINKER_LANGUAGE Fortran)
    target_link_libraries(cpp_crosscheck PRIVATE stdc++)
    add_test(NAME crosscheck_cpp_fortran COMMAND cpp_crosscheck 5000 0xc0ffee)

    # Consumer smoke for the source-distributed Fortran package. Drives
    # an `install --prefix <scratch>` + a fresh find_package(multifloatsf)
    # + build + run of a minimal Fortran consumer. Catches install-tree
    # regressions (missing .f90 variants, broken Config.cmake, toolchain
    # tag drift). Not part of the regular build; needs an already-built
    # tree which is what ctest consumes anyway.
    add_test(NAME consumer_fortran_smoke
        COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_consumer_fortran.sh
                ${CMAKE_CURRENT_BINARY_DIR})

    # Consumer smoke for the C ABI, from a `project(... LANGUAGES C)` project.
    # Separate from consumer_fortran_smoke on purpose: the whole content of
    # each test is its language list, and the defects these guard are all
    # about a language being *absent* from the consumer (see the header
    # comment in test/integration/consumer-c/CMakeLists.txt). A single
    # project enabling both languages would catch neither.
    add_test(NAME consumer_c_smoke
        COMMAND ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_consumer_c.sh
                ${CMAKE_CURRENT_BINARY_DIR})

    # Namespace hygiene: the installed archive must export ONLY the declared
    # public API as strong-global symbols. Non-destructive audit (replaces the
    # old localize_symbols.sh strip) — fails the build naming any TU-internal
    # helper that escaped with external linkage. See scripts/check_exported_symbols.sh.
    add_test(NAME check_exported_symbols
        COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_exported_symbols.sh
                $<TARGET_FILE:multifloats>
                ${CMAKE_CURRENT_SOURCE_DIR}/include/multifloats/float64x2.h)

    # Shared-library ABI is stricter than the archive: the .so dynsym must
    # export ONLY the extern "C" C ABI (the multifloats:: C++ API is GLOBAL
    # HIDDEN, header inlines are WEAK HIDDEN). Gated on the shared target
    # existing and on ELF (nm -D) — the Mach-O .dylib surface is enforced by
    # ld64's default handling of hidden visibility. See scripts/check_shared_exports.sh.
    if(MULTIFLOATS_BUILD_SHARED AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
        add_test(NAME check_shared_exports
            COMMAND bash ${CMAKE_CURRENT_SOURCE_DIR}/scripts/check_shared_exports.sh
                    $<TARGET_FILE:multifloats_shared>
                    ${CMAKE_CURRENT_SOURCE_DIR}/include/multifloats/float64x2.h)
    endif()
endif()  # BUILD_TESTING

# ----------------------------------------------------------------------
# Microbenchmarks — gated on MULTIFLOATS_BUILD_BENCH (default ON when
# top-level). Not registered as ctests. The Fortran bench source uses
# `!GCC$ ATTRIBUTES NOINLINE` (gfortran ≥ 13 only); CI passes
# -DMULTIFLOATS_BUILD_BENCH=OFF on every matrix entry.
# ----------------------------------------------------------------------
if(MULTIFLOATS_BUILD_BENCH)
    mf_add_cpp_executable(cpp_bench ./test/unit/bench.cc)

    set(_BENCH_F90 ${CMAKE_CURRENT_BINARY_DIR}/test/unit/bench.f90)
    add_custom_command(
        OUTPUT ${_BENCH_F90}
        COMMAND ${CMAKE_COMMAND} -E make_directory ${CMAKE_CURRENT_BINARY_DIR}/test/unit
        COMMAND ${FYPP_EXECUTABLE}
            ${CMAKE_CURRENT_SOURCE_DIR}/test/unit/bench.fypp
            ${_BENCH_F90}
        DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/test/unit/bench.fypp
        VERBATIM)
    mf_add_fortran_executable(fortran_bench ${_BENCH_F90})
    mf_add_fortran_executable(fortran_bench_abi ./test/unit/bench_abi.f90
        LINK c-abi-bindings)
endif()

# BLAS extensions (not installed). Compile-only smoke target, useful for
# downstream consumers that want to wire BLAS-style entry points; gated
# on BUILD_TESTING since nothing in the default-build target graph
# depends on it (it exists to exercise the Fortran ABI surface).
if(BUILD_TESTING)
    add_library(blas-multifloat STATIC
        ./test/integration/blas/wgemm.f90
        ./test/integration/blas/wtrsm.f90)
    target_link_libraries(blas-multifloat PRIVATE multifloatsf)
endif()

# =============================================================================
# Optional MPFR-based precision tests
# =============================================================================
if(MULTIFLOATS_BUILD_BOOST_COMPARE)
    include(FetchContent)
    set(BOOST_INCLUDE_LIBRARIES "multiprecision;math")
    FetchContent_Declare(Boost
        URL https://github.com/boostorg/boost/releases/download/boost-1.89.0/boost-1.89.0-cmake.tar.xz
        DOWNLOAD_EXTRACT_TIMESTAMP TRUE)
    FetchContent_MakeAvailable(Boost)

    mf_add_cpp_executable(boost_dd_fuzz  ./test/unit/test_boost_dd.cc)
    target_link_libraries(boost_dd_fuzz  PRIVATE Boost::multiprecision Boost::math)

    mf_add_cpp_executable(boost_dd_bench ./test/unit/bench_boost_dd.cc)
    target_link_libraries(boost_dd_bench PRIVATE Boost::multiprecision Boost::math)

    mf_add_cpp_executable(bjn_probe ./test/unit/probe_bjn.cc)
    target_link_libraries(bjn_probe PRIVATE Boost::multiprecision Boost::math)

    if(BUILD_TESTING)
        add_test(NAME fuzz_boost_dd COMMAND boost_dd_fuzz 100000 0x42)
    endif()
endif()

if(BUILD_MPFR_TESTS AND BUILD_TESTING)
    find_package(MPFR REQUIRED)

    # mpreal — single-header C++ wrapper around MPFR. Try system install
    # first; fall back to fetching from GitHub if the header is missing.
    find_path(MPREAL_INCLUDE_DIR mpreal.h)
    if(NOT MPREAL_INCLUDE_DIR)
        include(FetchContent)
        FetchContent_Declare(mpreal
            GIT_REPOSITORY https://github.com/advanpix/mpreal.git
            GIT_TAG        mpfrc++-3.7.0
            GIT_SHALLOW    TRUE)
        FetchContent_MakeAvailable(mpreal)
        set(MPREAL_INCLUDE_DIR ${mpreal_SOURCE_DIR})
    endif()

    # cpp_fuzz_mpfr reuses test/unit/fuzz.cc with USE_MPFR defined — the single
    # source file carries an MPFR oracle in one compile mode and the
    # quadmath-only fast regression gate in the other.
    add_executable(cpp_fuzz_mpfr ./test/unit/fuzz.cc)
    target_compile_options(cpp_fuzz_mpfr PRIVATE
        $<$<CXX_COMPILER_ID:GNU>:-fext-numeric-literals>)
    target_compile_definitions(cpp_fuzz_mpfr PRIVATE USE_MPFR)
    target_include_directories(cpp_fuzz_mpfr PRIVATE ${MPREAL_INCLUDE_DIR})
    target_link_libraries(cpp_fuzz_mpfr PRIVATE multifloats quadmath MPFR::MPFR)
    add_test(NAME precision_mpfr_cpp COMMAND cpp_fuzz_mpfr 10000 42)
endif()
