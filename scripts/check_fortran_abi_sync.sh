#!/bin/bash
# Verify that every `bind(c, name=<sym>)` binding in the generated Fortran
# module whose target ends in `dd` (or `dd_<suffix>`, e.g. matmuldd_mm)
# has a matching MULTIFLOATS_API declaration in the public header
# include/multifloats/float64x2.h. (include/multifloats.h is only a shim
# that forwards to it and declares nothing itself.)
# This catches one class of drift: if someone
# adds or renames an extern "C" entry point in the C header without
# updating the hand-mirrored Fortran interfaces, the binding would become
# a link-time UNDEF that surfaces only when Fortran code actually calls
# the renamed function. This check surfaces it as a ctest failure.
#
# The converse is intentionally NOT checked: Fortran reimplements basic
# arithmetic (adddd / subdd / muldd / divdd / fmadd, comparison ops,
# complex helpers) natively for speed, so the C header is a superset of
# the Fortran bindings.
#
# Usage:
#   check_fortran_abi_sync.sh <path/to/multifloats/float64x2.h> <path/to/generated.f90>
set -e
. "$(dirname "$0")/lib/c_abi_symbols.sh"
HEADER="$1"
GENERATED_F90="$2"
if [ -z "$HEADER" ] || [ -z "$GENERATED_F90" ]; then
    echo "usage: $0 <header> <generated-f90>" >&2
    exit 2
fi
if [ ! -f "$HEADER" ] || [ ! -f "$GENERATED_F90" ]; then
    echo "check_fortran_abi_sync.sh: missing input file" >&2
    echo "  header=$HEADER" >&2
    echo "  fortran=$GENERATED_F90" >&2
    exit 2
fi

C_API=$(mktemp)
F_DD=$(mktemp)
trap 'rm -f "$C_API" "$F_DD"' EXIT

list_c_abi_symbols "$HEADER" > "$C_API"

grep -oE "bind\(c,\s*name\s*=\s*['\"][^'\"]+['\"]\)" "$GENERATED_F90" \
    | sed -E "s/.*name\s*=\s*['\"]([^'\"]+)['\"].*/\1/" \
    | grep -E 'dd($|_)' | sort -u > "$F_DD"

if [ ! -s "$F_DD" ]; then
    echo "check_fortran_abi_sync.sh: no bind(c) dd-bindings found in $GENERATED_F90" >&2
    exit 1
fi

MISSING=$(comm -23 "$F_DD" "$C_API")
if [ -n "$MISSING" ]; then
    echo "check_fortran_abi_sync: Fortran bindings target symbols not declared in $HEADER:" >&2
    echo "$MISSING" >&2
    exit 1
fi
echo "check_fortran_abi_sync: OK ($(wc -l < "$F_DD") Fortran dd-bindings, all present in header)"
