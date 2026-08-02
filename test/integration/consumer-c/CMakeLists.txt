# Minimal consumer project that exercises the installed multifloats
# package from **C only**. Drive from scripts/check_consumer_c.sh.
#
# The entire content of this test is the language list below. `LANGUAGES C`
# — no CXX, no Fortran — is the shape doc/user/usage.md advertises under
# "C (via the C ABI)", and it is precisely the shape that used to be broken
# in two independent ways, each of which hid the next:
#
#   1. multifloatsConfig.cmake keyed its archive-selection tag on
#      CMAKE_CXX_COMPILER_ID, which is empty in a project that never
#      enabled CXX. The tag collapsed to "-", matched no installed build,
#      and find_package failed while blaming the install tree.
#   2. Past that, the link failed: the exported target named neither libm
#      (fma / sqrt / ilogb / hypot) nor the C++ runtime that the archive
#      was compiled against (std::ostream::write, __cxa_guard_acquire),
#      both of which the C driver — unlike the C++ or Fortran driver —
#      does not add on its own.
#
# Keep this project single-language. A project that also enabled CXX would
# catch neither defect, since both are about CXX being *absent*; that is
# why this is a separate project from test/integration/consumer-fortran
# rather than one project enabling both.

cmake_minimum_required(VERSION 3.18)
project(multifloats_c_consumer LANGUAGES C)

find_package(multifloats REQUIRED)

add_executable(consumer main.c)
target_link_libraries(consumer PRIVATE multifloats::multifloats)
