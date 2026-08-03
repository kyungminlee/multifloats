# FloatingPointSemantics.cmake — the one definition of the floating-point
# contract every multifloats target is built under.
#
# Double-double arithmetic is a stack of error-free transformations (2Sum,
# Fast2Sum, Dekker two_prod). Each one is only "error-free" because the
# compiler rounds every intermediate exactly where the algorithm says it
# does. Two default compiler behaviours break that:
#
#   * FMA contraction. `-ffp-contract=fast` is the GCC/Clang default, and it
#     fuses an incidental `a*b + c` into a single-rounded FMA. That is not a
#     hypothetical for this library: float64x2::operator* computes
#     `p01 = one_prod(x, y); p01 += p10;` and operator/ computes
#     `qlo = e00 + one_prod(q1, rhs.limbs[1])` — both are mul-then-add over
#     inline code, so both contract. It happens with no special flag at all
#     on AArch64 (FMA is in the base ISA) and under any -march= that implies
#     FMA on x86_64.
#
#   * Fast math models. icx/ifx default to -fp-model=fast at -O2 and above,
#     which additionally reassociates, destroying the compensation limb.
#
# The explicit std::fma inside two_prod is unaffected either way — it is an
# FMA by name, still lowered to the hardware instruction — so pinning
# contraction off costs no speed here (measured equal-or-faster).
#
# Scope matters as much as the flags. float64x2.h carries the arithmetic
# operators inline, so a consumer compiles the error-free transformations
# into its *own* translation units. Applying these options PRIVATE would
# pin the library and leave every consumer — including this project's own
# test executables — on the default contract, silently computing different
# low limbs. They are therefore applied PUBLIC, so the requirement travels
# with the target through both the build tree and the installed export set.
#
# Measured: a consumer TU doing header-inline DD multiply/divide over 200k
# random pairs hashes to 55e2065186e14a71 under -ffp-contract=off and to
# b686cb3e8ffb7507 under either -ffp-contract=fast -mfma or -march=native.
#
# The C++ header additionally hard-errors on __FAST_MATH__ (float64x2.h),
# which catches the case a consumer adds -ffast-math on their own command
# line, where no target property of ours can intervene.

# multifloats_pin_fp_semantics(<target> LANG <CXX|Fortran>)
#
# Attaches the strict-FP options for <lang> to <target> as PUBLIC compile
# options. Both flags are guarded by COMPILE_LANG_AND_ID generator
# expressions, so a target that mixes languages, or a consumer building with
# a different compiler, only ever sees the flags that apply to it.
#
# A no-op when MULTIFLOATS_PIN_FP_SEMANTICS is OFF; see the option's
# rationale in the top-level CMakeLists.txt for what that costs.
function(multifloats_pin_fp_semantics tgt)
    cmake_parse_arguments(PARSE_ARGV 1 ARG "" "LANG" "")
    if(NOT ARG_LANG)
        message(FATAL_ERROR "multifloats_pin_fp_semantics: LANG is required")
    endif()

    if(NOT MULTIFLOATS_PIN_FP_SEMANTICS)
        return()
    endif()

    if(ARG_LANG STREQUAL "CXX")
        set(_gnuish "GNU,Clang,AppleClang")
    elseif(ARG_LANG STREQUAL "Fortran")
        # Flang ships under two ids depending on CMake version and build.
        set(_gnuish "GNU,LLVMFlang,Flang")
    else()
        message(FATAL_ERROR
            "multifloats_pin_fp_semantics: unsupported LANG '${ARG_LANG}'")
    endif()

    target_compile_options(${tgt} PUBLIC
        # GCC/Clang/flang: pin contraction off. Emitted after any inherited
        # CMAKE_<LANG>_FLAGS on the command line, so it neutralizes even
        # -march=native.
        $<$<COMPILE_LANG_AND_ID:${ARG_LANG},${_gnuish}>:-ffp-contract=off>
        # Intel: -fp-model=precise is the analog, and also disables the
        # reassociation that -fp-model=fast would apply.
        $<$<COMPILE_LANG_AND_ID:${ARG_LANG},IntelLLVM>:-fp-model=precise>)
endfunction()
