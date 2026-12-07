// Strict IEEE floating-point semantics for a whole library translation unit.
//
// Include this FIRST, before any other header. The kernels in src/ rely on
// error-free transformations and on inf/NaN/signed-zero tests, all of which
// -ffast-math (or any of its components) breaks. The CMake build cancels such
// flags on the command line; this header makes a hand-rolled build of the
// sources, or one where that cancellation is defeated, come out the same.
//
// Unlike the region in <multifloats/float64x2.h>, nothing is pushed or
// popped: the setting is meant to cover the rest of the translation unit,
// standard headers included (GCC infers return ranges for the <cmath>
// wrappers from the options they are compiled under).
#pragma once

#if defined(__clang__)
// Clang (and icpx) derive `nofpclass(nan inf)` on every floating-point
// parameter and return value from the command line alone; no pragma undoes
// it, and returning an inf/NaN through such a signature is undefined. The
// other fast-math components are handled by the pragmas below.
// icpx always reports __FINITE_MATH_ONLY__ as 0; there (as on Clang)
// __FAST_MATH__ is defined exactly when finite-math-only is in effect.
#  if defined(__FAST_MATH__) ||                                              \
      (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#    error "multifloats: with Clang/icpx the library sources cannot be "    \
           "compiled under -ffinite-math-only (implied by -ffast-math); "   \
           "add -fno-finite-math-only after it."
#  endif
#  pragma float_control(precise, on)
// No speculation that could raise an exception the source would not have
// (the pragma form of -ffp-exception-behavior=strict).
#  pragma float_control(except, on)
#  pragma clang fp contract(off)
#elif defined(__GNUC__)
#  if defined(__FAST_MATH__) || defined(__ASSOCIATIVE_MATH__) ||             \
      defined(__RECIPROCAL_MATH__) || defined(__NO_SIGNED_ZEROS__) ||        \
      (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#    pragma GCC optimize("no-fast-math")
#    pragma GCC optimize("no-unsafe-math-optimizations")
#    pragma GCC optimize("no-associative-math")
#    pragma GCC optimize("no-reciprocal-math")
#    pragma GCC optimize("no-finite-math-only")
#    pragma GCC optimize("signed-zeros")
#    pragma GCC optimize("math-errno")
#  endif
#  pragma GCC optimize("fp-contract=off")
#endif
