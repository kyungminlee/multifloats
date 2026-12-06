project(multifloats LANGUAGES CXX)

include(GNUInstallDirs)
include(CxxCompilerTag)   # → MULTIFLOATS_CXX_TAG, _MF_CXX_DETECT_CODE

set(MULTIFLOATS_PUBLIC_INCLUDE_DIR ${CMAKE_CURRENT_LIST_DIR}/../include)

# Generated version header. configure_file() substitutes the
# MULTIFLOATS_VERSION_* values (set at the top level from the VERSION file, and
# inherited here) into version.h.in, writing the result into the build tree. It
# is added to the public include path below and installed with the hand-written
# headers, so consumers can `#include <multifloats/version.h>`.
set(MULTIFLOATS_GENERATED_INCLUDE_DIR ${CMAKE_CURRENT_BINARY_DIR}/generated/include)
configure_file(
    ${MULTIFLOATS_PUBLIC_INCLUDE_DIR}/multifloats/version.h.in
    ${MULTIFLOATS_GENERATED_INCLUDE_DIR}/multifloats/version.h
    @ONLY)

# ABI bookkeeping — MULTIFLOATS_ABI_VERSION is parsed out of
# include/multifloats/float64x2.h by the top-level CMakeLists.txt (which has to
# do it there so the fsrc/ sibling inherits it too) and reaches this scope
# through add_subdirectory. The header #define is the single source of truth;
# it drives SOVERSION below, so a bump there can't drift from the shipped
# soname. SOVERSION is only honored on shared libraries, but the static archive
# carries it too so `BUILD_SHARED_LIBS=ON` records the right one.
if(NOT MULTIFLOATS_ABI_VERSION)
    message(FATAL_ERROR
        "multifloats: MULTIFLOATS_ABI_VERSION is unset. src/ is not a "
        "standalone project — add it via the top-level CMakeLists.txt.")
endif()

# Hide all C++ symbols; only extern "C" dd_* functions are exported.
# Optional because some consumers want full visibility for debugging,
# profiling tools that resolve inline-helper addresses, or when embedding
# the archive into a library that re-exports a wider surface.
option(MULTIFLOATS_HIDDEN_VISIBILITY
       "Hide non-API C++ symbols (-fvisibility=hidden) in libmultifloats" ON)

# Runtime FMA dispatch for the matmul kernels (see multifloats_math.cc). ON: the
# matmul implementation is compiled twice — a portable baseline and an AVX2+FMA
# copy whose panels vectorize to packed FMA (vfmadd…pd) — and the public entries
# pick one by CPUID at runtime, so a single binary uses packed FMA where present
# and runs on any CPU otherwise. OFF: a single baseline build (no second copy,
# no runtime branch). Effective only on x86-64 GCC — only GCC's vectorizer packs
# this compensated DD loop; a no-op on Clang/icx (they use the baseline), on
# AArch64 (FMA is baseline), and on Apple/Mach-O.
option(MULTIFLOATS_MM_DISPATCH
       "Runtime FMA-dispatch the matmul kernels (x86-64 GCC)" ON)

# Also build a versioned shared library (libmultifloats.so.<ABI> / .dylib)
# alongside the static archive, from the same compiled objects. OFF by default
# so an ordinary build produces only the static archive; the release turns it
# on in its non-LTO jobs to ship one portable shared object per platform.
option(MULTIFLOATS_BUILD_SHARED
       "Also build a versioned shared library (libmultifloats.so.N / .dylib)" OFF)

# NOTE on hardware FMA: the library deliberately does NOT compile with -mfma
# (or any FMA-enabling -march). Every DD multiply bottoms out in std::fma,
# which the compiler lowers to a call to glibc's `fma` — and that symbol is a
# GNU IFUNC: its resolver runs CPUID at load time and binds to the hardware
# FMA (vfmadd) implementation on capable CPUs, or a software fallback
# otherwise. So a single portable binary already uses hardware FMA at runtime
# where present and NEVER executes an illegal instruction on an older CPU.
# Statically inlining vfmadd (via -mfma) would only save the call/ifunc
# indirection (~12% on the transcendental kernels) but would SIGILL on any CPU
# without FMA — unacceptable for a library that must run anywhere. A consumer
# who fully controls their target CPUs can still pass -mfma/-march via
# CMAKE_CXX_FLAGS at their own risk.

# _mf_configure_objects(<target>): apply every setting that shapes the compiled
# objects. Called for BOTH the static archive and the optional shared library
# so their code is byte-identical (same fp semantics, visibility, and matmul
# dispatch) — this is the single source of truth for object-level config, so a
# new option added here automatically reaches both. Purely link-level and
# packaging differences (soname, hardening flags, LTO archiver) stay on the
# individual targets below.
function(_mf_configure_objects tgt)
    target_compile_features(${tgt} PUBLIC cxx_std_17)
    target_include_directories(${tgt}
        PUBLIC $<BUILD_INTERFACE:${MULTIFLOATS_PUBLIC_INCLUDE_DIR}>
               $<BUILD_INTERFACE:${MULTIFLOATS_GENERATED_INCLUDE_DIR}>
               $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
        PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

    # PIC unconditionally so consumers can embed the static archive into
    # a downstream shared library (the `.so` linker requires every input
    # .o to be PIC) and so our own shared library can link. Negligible cost
    # on x86_64 / arm64.
    set_target_properties(${tgt} PROPERTIES POSITION_INDEPENDENT_CODE ON)

    if(MULTIFLOATS_HIDDEN_VISIBILITY)
        set_target_properties(${tgt} PROPERTIES
            CXX_VISIBILITY_PRESET     hidden
            VISIBILITY_INLINES_HIDDEN ON)
    endif()

    # Correctness — strict FP semantics, PUBLIC so consumers compiling the
    # header-inline error-free transformations get them too. Rationale and
    # measurements: cmake/FloatingPointSemantics.cmake.
    multifloats_pin_fp_semantics(${tgt} LANG CXX)

    if(NOT MULTIFLOATS_MM_DISPATCH)
        target_compile_definitions(${tgt} PRIVATE MULTIFLOATS_NO_MM_DISPATCH)
    endif()

    # No exception tables. The library never throws or catches, but with
    # exceptions enabled the compiler still emits unwind tables that reference
    # the C++ personality routine (__gxx_personality_v0) — a libstdc++ /
    # libgcc_s dependency for nothing. PRIVATE: consumers compiling the header
    # keep whatever exception setting they use.
    if(NOT MSVC)
        target_compile_options(${tgt} PRIVATE -fno-exceptions)
    endif()
endfunction()

# ===========================================================================
# Static archive — the default artifact.
# ===========================================================================
add_library(multifloats STATIC multifloats_math.cc multifloats_io.cc)
_mf_configure_objects(multifloats)
set_target_properties(multifloats PROPERTIES
    VERSION   ${MULTIFLOATS_ABI_VERSION}.0.0
    SOVERSION ${MULTIFLOATS_ABI_VERSION})

# Public link interface: libm only. multifloats_math.cc calls fma / sqrt /
# ilogb / hypot, so `m` belongs in the *exported* interface no matter who
# links: a `project(... LANGUAGES C)` consumer of the C ABI — an advertised
# shape, see "C (via the C ABI)" in doc/user/usage.md — links with the C
# driver, which does not add it.
#
# The C++ runtime library is deliberately NOT here, because the compiled
# objects reference nothing from it (no libstdc++ / libc++, no unwinder from
# libgcc_s): -fno-exceptions in _mf_configure_objects drops the EH
# personality, the stream inserter is header-inline, and no local static
# needs a __cxa_guard. The `check_exported_symbols` ctest fails if such a
# reference comes back.
if(UNIX)
    # Windows CRTs fold libm into the C library and have no `m` to link.
    target_link_libraries(multifloats PUBLIC m)
endif()

# Namespace hygiene is enforced NON-destructively: the `check_exported_symbols`
# ctest (see test/CMakeLists.txt) asserts that the archive's only
# strong-global (T) symbols are the declared C ABI, the multifloats:: /
# multifloats::detail:: C++ API, and std::NAME<float64x2> specializations —
# failing the build (naming the offender) if a TU-internal helper escapes with
# external linkage. This replaced an earlier post-build strip (objcopy
# --keep-global-symbols + strip --strip-unneeded) that mutated the archive:
# that strip removed zero real leaks yet localized the weak COMDAT namespace
# copies, which GNU ld then discarded ("relocation refers to discarded
# section") — forcing STRIP_SYMBOLS=OFF on every non-LTO release. The audit
# keeps the guarantee without touching the archive, so it works identically
# for LTO and non-LTO builds. The primary source-level defense is unchanged:
# TU-internal helpers live in anonymous namespaces / `static` / detail::.

# LTO via CMake's standard abstraction, gated on the project-wide
# MULTIFLOATS_USE_LTO option (defined in the top-level CMakeLists.txt).
# Per-config so a Debug build leaves IPO off (LTO destroys debuggability
# and noticeably slows the link). check_ipo_supported errors out by
# default on toolchains that don't do IPO; LANGUAGES CXX scopes the
# probe to the language we care about.
set(MULTIFLOATS_LTO_ON FALSE)
if(MULTIFLOATS_USE_LTO)
    include(CheckIPOSupported)
    check_ipo_supported(RESULT MULTIFLOATS_IPO_SUPPORTED LANGUAGES CXX)
    if(MULTIFLOATS_IPO_SUPPORTED)
        set_target_properties(multifloats PROPERTIES
            INTERPROCEDURAL_OPTIMIZATION_RELEASE        TRUE
            INTERPROCEDURAL_OPTIMIZATION_RELWITHDEBINFO TRUE
            INTERPROCEDURAL_OPTIMIZATION_MINSIZEREL     TRUE)
        set(MULTIFLOATS_LTO_ON TRUE)
    endif()
endif()

# Fat LTO: emit both LTO bitcode and ordinary object code so the archive
# remains linkable by a non-LTO linker or a different-vendor toolchain
# (e.g. a GCC-built libmultifloats.a consumed by a Clang-driven link).
# CMake doesn't model fat-LTO directly, so we probe + add the flag manually,
# scoped to the optimized configs that actually enable IPO.
#
# Apple Clang is excluded explicitly: its `-ffat-lto-objects` probe
# returns success (the driver accepts the flag silently in trivial
# try_compile contexts) but the real compile errors with
# "unsupported option '-ffat-lto-objects' for target 'arm64-apple-darwin*'".
# The probe-vs-actual mismatch isn't worth working around — Apple Clang
# users get a non-fat LTO archive (consumable by Apple Clang at the same
# major version).
if(MULTIFLOATS_LTO_ON AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "AppleClang")
    include(CheckCXXCompilerFlag)
    check_cxx_compiler_flag(-ffat-lto-objects MULTIFLOATS_CXX_HAS_FAT_LTO)
    if(MULTIFLOATS_CXX_HAS_FAT_LTO)
        target_compile_options(multifloats PRIVATE
            $<$<CONFIG:Release,RelWithDebInfo,MinSizeRel>:-ffat-lto-objects>)
    endif()
endif()

# When LTO is on, the static archive embeds compiler-version-locked
# bytecode (GCC GIMPLE / Clang BC). Tag the OUTPUT_NAME so two builds
# from different compilers — or different majors of the same compiler —
# can install side by side under the same prefix without overwriting
# each other. Mirrors the Fortran library's `libmultifloatsf-<lto|nolto>-gfortran-15.a`
# pattern (see cmake/FortranCompiler.cmake), on a different ABI axis
# (LTO bytecode here, .mod format there). MULTIFLOATS_CXX_TAG comes from
# cmake/CxxCompilerTag.cmake, which also explains why the two tag
# vocabularies are deliberately not unified.
if(MULTIFLOATS_LTO_ON)
    set_target_properties(multifloats PROPERTIES
        OUTPUT_NAME "multifloats-lto-${MULTIFLOATS_CXX_TAG}")
    message(STATUS
        "multifloats: LTO on — archive will be libmultifloats-lto-${MULTIFLOATS_CXX_TAG}.a")
else()
    # Non-LTO archive is plain machine code, portable across compilers of the
    # same platform ABI, so it carries no compiler tag — only the `-nolto-`
    # axis label that keeps it distinct from the per-compiler LTO archives
    # when both are installed into one prefix.
    set_target_properties(multifloats PROPERTIES
        OUTPUT_NAME "multifloats-nolto")
    message(STATUS
        "multifloats: LTO off — archive will be libmultifloats-nolto.a")
endif()

# ===========================================================================
# Optional shared library — same compiled objects as the static archive,
# built as a versioned .so/.dylib.
#
# Its dynamic symbol table exports ONLY the extern "C" C ABI: hidden
# visibility keeps the multifloats:: C++ API and the weak COMDAT header
# inlines out of the dynsym, so the DSO surface is exactly the stable C ABI
# (SOVERSION == MULTIFLOATS_ABI_VERSION). One shared object per platform is
# built by the release's non-LTO jobs (plain machine code, compiler-agnostic).
# The `check_shared_exports` ctest audits the resulting dynsym.
# ===========================================================================
if(MULTIFLOATS_BUILD_SHARED)
    add_library(multifloats_shared SHARED multifloats_math.cc multifloats_io.cc)
    _mf_configure_objects(multifloats_shared)
    set_target_properties(multifloats_shared PROPERTIES
        OUTPUT_NAME multifloats
        VERSION   ${MULTIFLOATS_ABI_VERSION}.0.0
        SOVERSION ${MULTIFLOATS_ABI_VERSION})

    # Match the static archive's LTO setting when both are requested together.
    # (In the release the shared library is built only in the non-LTO jobs, so
    # this is normally a no-op; it keeps a hand `-DMULTIFLOATS_BUILD_SHARED=ON
    # -DMULTIFLOATS_USE_LTO=ON` build consistent.)
    if(MULTIFLOATS_LTO_ON)
        set_target_properties(multifloats_shared PROPERTIES
            INTERPROCEDURAL_OPTIMIZATION_RELEASE        TRUE
            INTERPROCEDURAL_OPTIMIZATION_RELWITHDEBINFO TRUE
            INTERPROCEDURAL_OPTIMIZATION_MINSIZEREL     TRUE)
    endif()

    # Link-time hardening + a fully self-contained shared object:
    #   ELF   : -z relro,-z now → full RELRO + immediate binding (BIND_NOW), so
    #           the GOT is read-only after load and there is no lazy-PLT
    #           surface; --no-undefined fails the link if any symbol is
    #           unresolved, forcing libstdc++/libm to be recorded NEEDED.
    #   Mach-O: -bind_at_load is the -z now analog (bind everything at load);
    #           ld64 already errors on undefined symbols by default.
    #
    # The objects reference nothing from the C++ runtime, but the C++ linker
    # driver names it on the link line anyway. -nostdlib++ (Clang, icpx,
    # GCC >= 13) stops the driver adding it; --as-needed / -dead_strip_dylibs
    # cover the drivers without that flag by not recording an unused library.
    # Either way the shared object needs only libm and libc at run time (plus
    # the vendor's own math runtime under icpx).
    include(CheckLinkerFlag)
    check_linker_flag(CXX "-nostdlib++" MULTIFLOATS_CXX_HAS_NOSTDLIBXX)
    if(MULTIFLOATS_CXX_HAS_NOSTDLIBXX)
        target_link_options(multifloats_shared PRIVATE -nostdlib++)
    endif()
    if(APPLE)
        target_link_options(multifloats_shared PRIVATE
            LINKER:-bind_at_load LINKER:-dead_strip_dylibs)
    elseif(UNIX)
        target_link_options(multifloats_shared PRIVATE
            LINKER:-z,relro LINKER:-z,now LINKER:--no-undefined
            LINKER:--as-needed)
        target_link_libraries(multifloats_shared PRIVATE m)
    endif()

    # Installed into libdir with the usual versioned soname + dev symlinks
    # (libmultifloats.so.N.0.0 ← .so.N ← .so). Deliberately NOT added to the
    # multifloatsTargets export set: find_package(multifloats) keeps routing
    # to the static archive via its LTO/nolto selector, and the shared object
    # is for direct `-lmultifloats` / dlopen binary consumers.
    install(TARGETS multifloats_shared
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR})
    message(STATUS
        "multifloats: shared library on — will build libmultifloats.so.${MULTIFLOATS_ABI_VERSION} / .dylib")
endif()

# Install: library + header + export targets + Config.cmake
install(TARGETS multifloats
    EXPORT multifloatsTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR})
install(FILES
    ${MULTIFLOATS_PUBLIC_INCLUDE_DIR}/multifloats.h
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
install(FILES
    ${MULTIFLOATS_PUBLIC_INCLUDE_DIR}/multifloats/float64x2.h
    ${MULTIFLOATS_GENERATED_INCLUDE_DIR}/multifloats/version.h
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/multifloats)

# Targets file: LTO builds are per-compiler-tagged (`-lto-<tag>`) so several
# can coexist under one prefix; the non-LTO build carries the compiler-agnostic
# `-nolto` label (its archive is plain machine code, portable across compilers).
if(MULTIFLOATS_LTO_ON)
    set(_mf_targets_filename "multifloatsTargets-lto-${MULTIFLOATS_CXX_TAG}.cmake")
else()
    set(_mf_targets_filename "multifloatsTargets-nolto.cmake")
endif()
install(EXPORT multifloatsTargets
    FILE ${_mf_targets_filename}
    NAMESPACE multifloats::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/multifloats)

# Config.cmake: best-fit selector. Always generated the same way (whether
# this build is LTO-on or LTO-off) so multiple builds installed into the
# same prefix don't overwrite each other's Config with a less-capable
# variant. The selector at consumer find_package() time:
#   1. Derives the consumer's compiler tag (gcc-15 / clang-19 / ...).
#   2. Looks for an exact-match `multifloatsTargets-lto-<tag>.cmake` (an LTO
#      build keyed to that exact compiler).
#   3. Falls back to `multifloatsTargets-nolto.cmake` (the compiler-agnostic
#      non-LTO build, which contains plain machine code and is portable).
#   4. Errors out only if neither exists.
#
# Generated with plain configure_file(@ONLY) rather than
# configure_package_config_file(): the selector resolves everything relative
# to CMAKE_CURRENT_LIST_DIR, so it needs neither PATH_VARS nor the
# @PACKAGE_INIT@ relocation preamble. (The Fortran Config does use the
# helper — it has a PATH_VARS dependency on MULTIFLOATSF_SHARE_DIR.) @ONLY
# also leaves the template's own ${…} references alone, which is what lets
# the template be written as ordinary CMake instead of an escaped heredoc.
include(CMakePackageConfigHelpers)
set(MF_CXX_DETECT_CODE "${_MF_CXX_DETECT_CODE}")
configure_file(
    ${CMAKE_CURRENT_LIST_DIR}/../cmake/multifloatsConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/multifloatsConfig.cmake
    @ONLY)
unset(MF_CXX_DETECT_CODE)
# Version file so `find_package(multifloats <N> REQUIRED)` actually
# enforces the requested major. SameMajorVersion: any installed N.x.x
# satisfies a request for N (matching what MULTIFLOATS_ABI_VERSION ==
# SOVERSION encodes — bump on any C-ABI break).
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/multifloatsConfigVersion.cmake"
    VERSION ${MULTIFLOATS_ABI_VERSION}.0.0
    COMPATIBILITY SameMajorVersion)
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/multifloatsConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/multifloatsConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/multifloats)

# User-facing documentation ships with every install (and therefore every
# release tarball): the top-level project docs plus the Markdown user guide.
# Rendered HTML (Sphinx + Doxygen, built by ./doc/build.sh) is published to
# GitHub Pages by .github/workflows/docs.yml, not an install component.
install(FILES
    ${CMAKE_CURRENT_SOURCE_DIR}/../README.md
    ${CMAKE_CURRENT_SOURCE_DIR}/../LICENSE
    ${CMAKE_CURRENT_SOURCE_DIR}/../CHANGELOG.md
    DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/doc/multifloats)
install(DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR}/../doc/user/
    DESTINATION ${CMAKE_INSTALL_DATAROOTDIR}/doc/multifloats/user
    FILES_MATCHING PATTERN "*.md")
# (DATAROOTDIR/doc/multifloats spelled out rather than CMAKE_INSTALL_DOCDIR:
# DOCDIR is keyed to the calling project() name, which differs when this
# directory is consumed via add_subdirectory from a parent project.)
