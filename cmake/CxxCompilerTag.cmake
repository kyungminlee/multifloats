# CxxCompilerTag.cmake
#
# Derives the C++ side's compiler tag — the label that keeps LTO archives from
# different toolchains apart under one install prefix.
#
# After include(CxxCompilerTag), the following are set:
#
#   MULTIFLOATS_CXX_TAG   - Compiler tag for LTO artifacts (e.g. gcc-15)
#   _MF_CXX_DETECT_CODE   - The snippet that computes it, as a string
#
# _MF_CXX_DETECT_CODE is evaluated here (producer side, at this build's
# configure time) and expanded verbatim into the generated multifloatsConfig
# .cmake from cmake/multifloatsConfig.cmake.in (consumer side, at
# find_package() time), so both compute identical tags. Without that sharing,
# the consumer would derive a different name than the installed archive
# carries and find_package would silently miss the build.
#
# WHY THIS TAG IS NOT THE FORTRAN ONE
#
# The two vocabularies look near-identical — `gcc-15` here versus `gfortran-15`
# in FortranCompiler.cmake — and are deliberately NOT unified. They partition
# compilers by different equivalence relations:
#
#   * This tag names the *bytecode producer*, so it merges front ends that
#     emit the same IR: LLVMFlang is tagged `clang-<major>` below, because an
#     LLVM 19 flang and an LLVM 19 clang produce interchangeable bitcode.
#   * FORTRAN_COMPILER_TAG names the *front end*, because it labels `.mod`
#     files and module-mangled symbols, which are front-end-specific. There
#     LLVMFlang is `flang-<major>`, distinct from clang.
#
# The Fortran archive carries the stricter front-end tag even for its LTO
# variant (`libmultifloatsf-lto-gfortran-15.a`) — over-constraining is safe
# there and required by the .mod locking, whereas applying the same strictness
# to the C++ archive would split builds that are genuinely interchangeable.
# Collapsing the two would break one side or the other.

if(_MULTIFLOATS_CXX_TAG_INCLUDED)
  return()
endif()
set(_MULTIFLOATS_CXX_TAG_INCLUDED TRUE)

# ---------------------------------------------------------------------------
# The shared detection snippet
#
# Kept as a string rather than a function because the consumer side needs its
# *source*, not a call: the generated Config.cmake stands alone in the install
# tree with no access to this module. Sets _mf_cxx_tag.
# ---------------------------------------------------------------------------
set(_MF_CXX_DETECT_CODE [[
# Which language's compiler identity keys the tag. CXX first — it is the
# language that produced the archive, so it is the exact match — then C, then
# Fortran. The fallback matters because a consumer of the `extern "C"` C ABI
# has no reason to enable CXX at all: `project(app LANGUAGES C)` leaves
# CMAKE_CXX_COMPILER_ID empty, which previously collapsed the tag to a bare
# "-" that matched no installed build, so find_package failed outright and
# blamed the install ("no build matching compiler '-'"). find_package(
# multifloatsf) inherited the same failure through its find_dependency.
#
# Falling back is sound because the tag tracks the toolchain's LTO bytecode
# format, which is a property of the compiler *version*, not of the language
# front end: gcc-15, g++-15 and gfortran-15 all emit GCC 15 GIMPLE, and
# clang/flang of one LLVM major all emit that major's bitcode. A tag that
# still fails to match simply falls through to the portable non-LTO archive.
set(_mf_cxx_id "")
set(_mf_cxx_version "")
foreach(_mf_cxx_lang CXX C Fortran)
    if(CMAKE_${_mf_cxx_lang}_COMPILER_LOADED)
        set(_mf_cxx_id      "${CMAKE_${_mf_cxx_lang}_COMPILER_ID}")
        set(_mf_cxx_version "${CMAKE_${_mf_cxx_lang}_COMPILER_VERSION}")
        break()
    endif()
endforeach()
unset(_mf_cxx_lang)

if(_mf_cxx_id STREQUAL "GNU")
    string(REGEX MATCH "^([0-9]+)" _mf_cxx_ver "${_mf_cxx_version}")
    set(_mf_cxx_tag "gcc-${_mf_cxx_ver}")
elseif(_mf_cxx_id STREQUAL "Clang" OR _mf_cxx_id STREQUAL "LLVMFlang")
    # LLVMFlang shares clang's LLVM major and therefore its bitcode format.
    string(REGEX MATCH "^([0-9]+)" _mf_cxx_ver "${_mf_cxx_version}")
    set(_mf_cxx_tag "clang-${_mf_cxx_ver}")
elseif(_mf_cxx_id STREQUAL "AppleClang")
    # Apple Clang's version numbers are independent of upstream LLVM
    # Clang's, so tag them distinctly. (Apple Clang 16 ≠ LLVM Clang 16.)
    string(REGEX MATCH "^([0-9]+)" _mf_cxx_ver "${_mf_cxx_version}")
    set(_mf_cxx_tag "appleclang-${_mf_cxx_ver}")
elseif(_mf_cxx_id STREQUAL "IntelLLVM")
    string(REGEX MATCH "^([0-9]+\\.[0-9]+)" _mf_cxx_ver "${_mf_cxx_version}")
    set(_mf_cxx_tag "intel-${_mf_cxx_ver}")
else()
    string(TOLOWER "${_mf_cxx_id}" _mf_cxx_id_lower)
    set(_mf_cxx_tag "${_mf_cxx_id_lower}-${_mf_cxx_version}")
    unset(_mf_cxx_id_lower)
endif()
unset(_mf_cxx_id)
unset(_mf_cxx_version)
unset(_mf_cxx_ver)
]])

cmake_language(EVAL CODE "${_MF_CXX_DETECT_CODE}")
set(MULTIFLOATS_CXX_TAG "${_mf_cxx_tag}")
unset(_mf_cxx_tag)
