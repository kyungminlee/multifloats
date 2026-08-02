# Minimal consumer project that exercises the installed multifloatsf
# package via find_package(). Drive from scripts/check_consumer_fortran.sh,
# which:
#   1. cmake --install the in-tree build into a scratch prefix.
#   2. Configure this project pointing CMAKE_PREFIX_PATH at that prefix.
#   3. Build, run, diff output against expected.
#
# The point is to prove that a fresh CMake project, with no knowledge of
# the multifloats build tree, can find the Fortran module and use both
# the bind(c) backend (through an intrinsic call) and an inline elemental
# operator. Output lines are compared verbatim by the driver script.

cmake_minimum_required(VERSION 3.18)
# Fortran and nothing else — the shape multifloatsfConfig.cmake's own usage
# block advertises (`enable_language(Fortran)` then `find_package`). Keep it
# single-language: the Fortran module's bind(c) interfaces link against
# libmultifloats, a C++-compiled archive whose Config selects a
# compiler-tagged variant, and that selector used to key on
# CMAKE_CXX_COMPILER_ID alone. With only Fortran enabled it saw an empty tag
# and failed to match any installed build, so this project had to enable CXX
# to work around it. It no longer does — the selector falls back to the C and
# then Fortran compiler identity — and enabling CXX here again would silently
# stop testing that. The C-only half of the same defect is covered by the
# sibling project in test/integration/consumer-c.
project(multifloats_fortran_consumer LANGUAGES Fortran)

find_package(multifloatsf REQUIRED)

add_executable(consumer main.f90)
target_link_libraries(consumer PRIVATE multifloats::fortran_module)
