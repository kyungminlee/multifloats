#!/usr/bin/env bash
# Drive the test/integration/consumer-c smoke test against a staged install of
# the in-tree build. Proves that the installed multifloats package is
# consumable by a `project(... LANGUAGES C)` project — the shape
# doc/user/usage.md advertises under "C (via the C ABI)" — with no C++ and
# no Fortran compiler enabled anywhere in the consumer.
#
# The Fortran sibling (check_consumer_fortran.sh) cannot cover this: it
# enables Fortran, whose linker driver hides the missing libm / C++ runtime
# in the exported interface, and until recently it enabled CXX too, which
# hid the archive-selection tag defect. See test/integration/consumer-c/
# CMakeLists.txt for both.
#
# Usage: scripts/check_consumer_c.sh [<main-build-dir>]
#   main-build-dir defaults to `build` relative to the repo root.
#
# Exit codes:
#   0 — success.
#   non-zero — anything that failed (install, consumer configure, build,
#              run, or output check).
set -euo pipefail

REPO="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
MAIN_BUILD="${1:-$REPO/build}"
STAGE="$(mktemp -d -t multifloats-c-consumer-install.XXXXXX)"
CONSUMER_BUILD="$(mktemp -d -t multifloats-c-consumer-build.XXXXXX)"
cleanup() { rm -rf "$STAGE" "$CONSUMER_BUILD"; }
trap cleanup EXIT

echo "==> Installing from $MAIN_BUILD into $STAGE"
cmake --install "$MAIN_BUILD" --prefix "$STAGE"

# Pick a C compiler from the same toolchain as the main build's C++ one.
# An LTO install ships a compiler-tagged archive, and the tag is keyed to
# the toolchain version (gcc-15 / clang-19 / ...), which the C and C++
# drivers of one installation share — so gcc-15 matches a g++-15 build.
# If the name can't be mapped (or the mapped binary is absent) we leave the
# choice to CMake; the selector then falls back to the portable non-LTO
# archive when one is installed, and fails loudly when it isn't.
# CMAKE_CXX_COMPILER is not exposed in CMakeCache.txt — pull it from the
# per-version CMakeFiles/<ver>/CMakeCXXCompiler.cmake instead.
get_compiler() {
    local lang="$1"
    local files
    files=( "$MAIN_BUILD"/CMakeFiles/*/CMake"${lang}"Compiler.cmake )
    [[ -f "${files[0]}" ]] || { echo "!! cannot locate $lang compiler info"; exit 1; }
    sed -n "s|^set(CMAKE_${lang}_COMPILER \"\\(.*\\)\")$|\\1|p" "${files[0]}" | head -n1
}
MAIN_CXX="$(get_compiler CXX)"
CXX_DIR="$(dirname "$MAIN_CXX")"
CXX_BASE="$(basename "$MAIN_CXX")"
case "$CXX_BASE" in
    g++*)     C_BASE="gcc${CXX_BASE#g++}" ;;
    clang++*) C_BASE="clang${CXX_BASE#clang++}" ;;
    icpx)     C_BASE="icx" ;;
    c++)      C_BASE="cc" ;;
    *)        C_BASE="" ;;
esac

CC_ARGS=()
if [[ -n "$C_BASE" && -x "$CXX_DIR/$C_BASE" ]]; then
    CC_ARGS=(-DCMAKE_C_COMPILER="$CXX_DIR/$C_BASE")
    echo "    using C=$CXX_DIR/$C_BASE (paired with CXX=$MAIN_CXX)"
else
    echo "    no C compiler paired with $MAIN_CXX — letting CMake choose"
fi

echo "==> Configuring consumer project"
cmake -S "$REPO/test/integration/consumer-c" -B "$CONSUMER_BUILD" \
    -DCMAKE_PREFIX_PATH="$STAGE" \
    -DCMAKE_BUILD_TYPE=Release \
    "${CC_ARGS[@]}" \
    -Wno-dev

echo "==> Building consumer"
cmake --build "$CONSUMER_BUILD" -j

echo "==> Running consumer"
OUT="$("$CONSUMER_BUILD/consumer")"
echo "$OUT"

# The "ok" marker proves the program reached the final print.
if ! grep -q '^ok$' <<<"$OUT"; then
    echo "!! consumer missing 'ok' marker — failure"
    exit 1
fi

# Match the first 6–8 significant digits only; the full ULP pattern depends
# on the C library's print formatter. The in-tree precision_* ctests already
# pin the exact values.
if ! grep -Eq 'z *= *[[:space:]]*3\.0{5,}e\+00' <<<"$OUT"; then
    echo "!! z hi limb did not print 3.0 as expected"
    exit 1
fi
# sqrtdd is the libm-dependent path: reaching a correct value here is what
# proves libm made it onto the link line via the exported interface.
if ! grep -Eq 'sqrt2 *= *[[:space:]]*1\.41421356[0-9]*e\+00' <<<"$OUT"; then
    echo "!! sqrt(2) hi limb did not print the libm result"
    exit 1
fi
# to_charsdd lives in the TU that needs the C++ runtime; a correct pi here
# proves that runtime made it onto the link line too.
if ! grep -Eq 'pi *= *3\.14159265358979[0-9]*e\+00' <<<"$OUT"; then
    echo "!! pi did not format as expected via to_charsdd"
    exit 1
fi

echo "==> C consumer smoke PASSED"
