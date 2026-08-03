# FortranCompiler.cmake
#
# Detects the Fortran compiler's .mod file format version and provides
# functions for compiler-aware installation of Fortran modules and libraries.
#
# After include(FortranCompiler), the following variables are set:
#
#   FORTRAN_COMPILER_FAMILY   - Normalized compiler family (gfortran, intel, flang, nvhpc, nag, cray)
#   FORTRAN_COMPILER_VERSION  - Full compiler version string
#   FORTRAN_MOD_VERSION       - Internal .mod format version integer (or "unknown")
#   FORTRAN_MOD_COMPAT_TAG    - Module compat tag for .mod dirs (e.g. gfortran-mod15)
#   FORTRAN_COMPILER_TAG      - Compiler version tag for libraries (e.g. gfortran-14)
#
# Functions provided:
#
#   fortran_module_layout(<target>)
#     Sets up build-time and install-time module directories for the target.
#     Must be called before fortran_install_modules().
#
#   fortran_install_modules(<target> [DESTINATION <base>])
#     Installs .mod/.smod files to <base>/fmod/<mod-tag>/.
#     Requires fortran_module_layout() to have been called on the target first.
#
# Installing the library archive itself is left to the caller: this project
# needs a Config.cmake that falls back to a source build when no shipped
# compiler tag matches, which a generic helper here cannot express. See
# fsrc/CMakeLists.txt, which inlines the tagged-archive + tagged-export
# install and drives Config generation from cmake/multifloatsfConfig.cmake.in.

if(_FORTRAN_COMPILER_INCLUDED)
  return()
endif()
set(_FORTRAN_COMPILER_INCLUDED TRUE)

# ---------------------------------------------------------------------------
# Verify Fortran is enabled
# ---------------------------------------------------------------------------
get_property(_fc_languages GLOBAL PROPERTY ENABLED_LANGUAGES)
if(NOT "Fortran" IN_LIST _fc_languages)
  message(FATAL_ERROR "FortranCompiler: Fortran language must be enabled before including this module.")
endif()
unset(_fc_languages)

include(GNUInstallDirs)

# ---------------------------------------------------------------------------
# Detect compiler family and ABI version tag
#
# The snippet below reads CMAKE_Fortran_COMPILER_ID / *_VERSION and sets
# _fc_family and _fc_abi_version. It is used here at configure time (for
# this build's producer tag) and embedded verbatim into the generated
# Config.cmake below (for the consumer's tag at find_package() time). The
# shared source keeps producer- and consumer-side family/version mapping
# from drifting.
#
# Compiler IDs used by CMake:
#   GNU       - gfortran
#   Intel     - ifort (classic)
#   IntelLLVM - ifx
#   LLVMFlang - LLVM Flang (flang-new, the official LLVM Fortran compiler)
#   Flang     - Classic Flang (PGI-derived, incompatible with LLVM Flang)
#   NVHPC     - NVIDIA nvfortran (PGI lineage, shares classic Flang .mod format)
#   NAG       - NAG Fortran
#   Cray      - Cray Fortran (CCE)
# ---------------------------------------------------------------------------
set(_FC_DETECT_CODE [[
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  set(_fc_family "gfortran")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
  set(_fc_family "intel")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
  set(_fc_family "intel")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "LLVMFlang")
  set(_fc_family "flang")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Flang")
  set(_fc_family "flang-classic")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NVHPC")
  set(_fc_family "nvhpc")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "NAG")
  set(_fc_family "nag")
elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Cray")
  set(_fc_family "cray")
else()
  set(_fc_family "${CMAKE_Fortran_COMPILER_ID}")
  string(TOLOWER "${_fc_family}" _fc_family)
endif()

# Version truncation per family:
#   gfortran / flang -> major only (ABI stable within a release series)
#   intel            -> major.minor (ABI can change at minor releases)
#   others           -> full version (conservative)
if(_fc_family STREQUAL "gfortran" OR _fc_family STREQUAL "flang")
  string(REGEX MATCH "^([0-9]+)" _fc_abi_version "${CMAKE_Fortran_COMPILER_VERSION}")
elseif(_fc_family STREQUAL "intel")
  string(REGEX MATCH "^([0-9]+\\.[0-9]+)" _fc_abi_version "${CMAKE_Fortran_COMPILER_VERSION}")
else()
  set(_fc_abi_version "${CMAKE_Fortran_COMPILER_VERSION}")
endif()
]])

set(FORTRAN_COMPILER_VERSION "${CMAKE_Fortran_COMPILER_VERSION}")
cmake_language(EVAL CODE "${_FC_DETECT_CODE}")
set(FORTRAN_COMPILER_FAMILY "${_fc_family}")
unset(_fc_family)

# ---------------------------------------------------------------------------
# Determine .mod format version from compiler family + version
# ---------------------------------------------------------------------------
set(FORTRAN_MOD_VERSION "unknown")

if(FORTRAN_COMPILER_FAMILY STREQUAL "gfortran")
  # GCC major version -> MOD_VERSION
  # GCC < 4.4: unversioned .mod format (unsupported)
  #
  # The ladder is closed at the top on purpose. An open-ended
  # `VERSION_GREATER_EQUAL 15` arm would assert mod format 16 for every
  # GCC major that ever ships, and the first one that bumps the format
  # would silently install its .mod files into the gfortran-mod16
  # directory alongside incompatible ones — the consumer then fails deep
  # inside its own compile with an unreadable-module error. Falling
  # through to "unknown" instead tags by full compiler version, so a
  # newer GCC simply finds no matching prebuilt and takes the
  # source-build fallback. Raise _FC_GFORTRAN_MAX_KNOWN (and add an arm
  # if the format changed) once a new GCC's .mod version is verified.
  set(_FC_GFORTRAN_MAX_KNOWN 15)
  string(REGEX MATCH "^([0-9]+)" _fc_gcc_major "${FORTRAN_COMPILER_VERSION}")
  if(_fc_gcc_major VERSION_GREATER _FC_GFORTRAN_MAX_KNOWN)
    message(STATUS
      "FortranCompiler: gfortran ${_fc_gcc_major} is newer than the last "
      "verified .mod mapping (${_FC_GFORTRAN_MAX_KNOWN}); tagging modules by "
      "full compiler version instead of a mod-format tag.")
  elseif(_fc_gcc_major VERSION_GREATER_EQUAL 15)
    set(FORTRAN_MOD_VERSION "16")
  elseif(_fc_gcc_major VERSION_GREATER_EQUAL 8)
    set(FORTRAN_MOD_VERSION "15")
  elseif(_fc_gcc_major VERSION_GREATER_EQUAL 5)
    set(FORTRAN_MOD_VERSION "14")
  elseif(_fc_gcc_major EQUAL 4)
    string(REGEX MATCH "^4\\.([0-9]+)" _fc_gcc_4minor "${FORTRAN_COMPILER_VERSION}")
    set(_fc_minor "${CMAKE_MATCH_1}")
    if(_fc_minor EQUAL 9)
      set(FORTRAN_MOD_VERSION "12")
    elseif(_fc_minor EQUAL 8)
      set(FORTRAN_MOD_VERSION "10")
    elseif(_fc_minor EQUAL 7)
      set(FORTRAN_MOD_VERSION "9")
    elseif(_fc_minor EQUAL 6)
      set(FORTRAN_MOD_VERSION "6")
    elseif(_fc_minor EQUAL 5)
      set(FORTRAN_MOD_VERSION "4")
    elseif(_fc_minor EQUAL 4)
      set(FORTRAN_MOD_VERSION "0")
    endif()
    unset(_fc_minor)
    unset(_fc_gcc_4minor)
  endif()
  unset(_fc_gcc_major)
  unset(_FC_GFORTRAN_MAX_KNOWN)

elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
  # Note: unlike the gfortran ladder above, the two Intel ladders are left
  # open-ended at the top. They carry the same risk in principle, but ifort
  # is discontinued (no future release can invalidate its top arm) and ifx
  # has held mod format 13 across the whole year-based oneAPI line, so
  # closing it would force a source rebuild on every current release for a
  # hazard that has not materialized. Revisit if ifx ever bumps the format.
  #
  # Classic ifort versioning
  # Version numbering jumped from 19.x to 2021.x (year-based oneAPI scheme).
  # All versions 18.x through 2021.x compare correctly with VERSION_GREATER_EQUAL
  # because 18 < 2020 < 2021 numerically.
  if(FORTRAN_COMPILER_VERSION VERSION_GREATER_EQUAL "2021.10")
    set(FORTRAN_MOD_VERSION "13")
  elseif(FORTRAN_COMPILER_VERSION VERSION_GREATER_EQUAL "18.0")
    set(FORTRAN_MOD_VERSION "12")
  elseif(FORTRAN_COMPILER_VERSION VERSION_GREATER_EQUAL "17.0")
    set(FORTRAN_MOD_VERSION "11")
  elseif(FORTRAN_COMPILER_VERSION VERSION_GREATER_EQUAL "16.0")
    set(FORTRAN_MOD_VERSION "10")
  endif()

elseif(CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM")
  # ifx versioning (also uses year-based oneAPI scheme)
  if(FORTRAN_COMPILER_VERSION VERSION_GREATER_EQUAL "2023.2")
    set(FORTRAN_MOD_VERSION "13")
  elseif(FORTRAN_COMPILER_VERSION VERSION_GREATER_EQUAL "2021.0")
    set(FORTRAN_MOD_VERSION "12")
  endif()

elseif(FORTRAN_COMPILER_FAMILY STREQUAL "flang")
  # LLVM Flang: text-based .mod files with !mod$ v1 header
  set(FORTRAN_MOD_VERSION "1")

# flang-classic, nvhpc, nag, cray: no known .mod version mapping.
# They fall through to FORTRAN_MOD_VERSION = "unknown" and get tagged
# by full compiler version (conservative but safe).
endif()

# ---------------------------------------------------------------------------
# Build tags:
#   FORTRAN_MOD_COMPAT_TAG  - for .mod directories (by format compatibility)
#   FORTRAN_COMPILER_TAG    - for library files (by ABI-relevant version)
#
# Both name the *front end* (gfortran-15, flang-19), because what they label
# is front-end-specific: .mod format and module-mangled symbols. Do not fold
# them together with MULTIFLOATS_CXX_TAG in src/CMakeLists.txt, which looks
# like the same thing spelled `gcc-15` but is not — that one names the LTO
# bytecode producer and therefore merges LLVMFlang into `clang`, a merge that
# is wrong for anything .mod-locked. See the comment above _MF_CXX_DETECT_CODE.
# ---------------------------------------------------------------------------
set(FORTRAN_COMPILER_TAG "${FORTRAN_COMPILER_FAMILY}-${_fc_abi_version}")
unset(_fc_abi_version)

if(FORTRAN_MOD_VERSION STREQUAL "unknown")
  set(FORTRAN_MOD_COMPAT_TAG "${FORTRAN_COMPILER_TAG}")
else()
  set(FORTRAN_MOD_COMPAT_TAG "${FORTRAN_COMPILER_FAMILY}-mod${FORTRAN_MOD_VERSION}")
endif()

message(STATUS "FortranCompiler: compiler=${CMAKE_Fortran_COMPILER_ID} ${FORTRAN_COMPILER_VERSION}")
message(STATUS "FortranCompiler: family=${FORTRAN_COMPILER_FAMILY}, mod_version=${FORTRAN_MOD_VERSION}")
message(STATUS "FortranCompiler: mod_tag=${FORTRAN_MOD_COMPAT_TAG}, lib_tag=${FORTRAN_COMPILER_TAG}")

# ---------------------------------------------------------------------------
# Helper: ensure INSTALL_INTERFACE paths are relative (required for
# relocatable packages). GNUInstallDirs can produce absolute paths on
# some platforms.
# ---------------------------------------------------------------------------
function(_fc_make_relative_installdir outvar path)
  if(IS_ABSOLUTE "${path}")
    file(RELATIVE_PATH _fc_relpath "${CMAKE_INSTALL_PREFIX}" "${path}")
    set(${outvar} "${_fc_relpath}" PARENT_SCOPE)
  else()
    set(${outvar} "${path}" PARENT_SCOPE)
  endif()
endfunction()

# ---------------------------------------------------------------------------
# fortran_module_layout(<target>)
#
# Configures the target's module output directory and include paths.
# Uses FORTRAN_MOD_COMPAT_TAG for module directories.
# Must be called before fortran_install_modules().
# ---------------------------------------------------------------------------
function(fortran_module_layout target)
  set(_moddir "${PROJECT_BINARY_DIR}/fmod/${FORTRAN_MOD_COMPAT_TAG}")

  set_target_properties(${target} PROPERTIES
    Fortran_MODULE_DIRECTORY "${_moddir}"
  )

  # Ensure the install interface path is relative for relocatable packages
  _fc_make_relative_installdir(_fc_rel_libdir "${CMAKE_INSTALL_LIBDIR}")

  target_include_directories(${target} PUBLIC
    $<BUILD_INTERFACE:${_moddir}>
    $<INSTALL_INTERFACE:${_fc_rel_libdir}/fmod/${FORTRAN_MOD_COMPAT_TAG}>
  )
endfunction()

# ---------------------------------------------------------------------------
# fortran_install_modules(<target> [DESTINATION <base>])
#
# Installs .mod and .smod files to <base>/fmod/<mod-tag>/
# Default DESTINATION is ${CMAKE_INSTALL_LIBDIR}.
# Requires fortran_module_layout() to have been called on the target first.
# ---------------------------------------------------------------------------
function(fortran_install_modules target)
  cmake_parse_arguments(PARSE_ARGV 1 ARG "" "DESTINATION" "")
  if(ARG_UNPARSED_ARGUMENTS)
    message(FATAL_ERROR "fortran_install_modules: unexpected arguments: ${ARG_UNPARSED_ARGUMENTS}")
  endif()

  # Validate that fortran_module_layout was called
  get_target_property(_fc_moddir ${target} Fortran_MODULE_DIRECTORY)
  if(NOT _fc_moddir)
    message(FATAL_ERROR
      "fortran_install_modules(${target}): Fortran_MODULE_DIRECTORY is not set. "
      "Call fortran_module_layout(${target}) first.")
  endif()

  if(NOT ARG_DESTINATION)
    set(ARG_DESTINATION "${CMAKE_INSTALL_LIBDIR}")
  endif()

  set(_install_moddir "${ARG_DESTINATION}/fmod/${FORTRAN_MOD_COMPAT_TAG}")

  install(
    DIRECTORY "${_fc_moddir}/"
    DESTINATION "${_install_moddir}"
    FILES_MATCHING
      PATTERN "*.mod"
      PATTERN "*.smod"
  )
endfunction()
