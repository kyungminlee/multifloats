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
# Measured: header-inline DD multiply/divide over 200k random pairs hashes to
# 55e2065186e14a71 with contraction off and to b686cb3e8ffb7507 when the two
# products above are allowed to fuse.
#
# Scope: every option here is PRIVATE. They govern how this project's own
# library sources are compiled and nothing else; no multifloats target
# carries a compile or link option in its interface, in the build tree or in
# the installed export set. A consumer's flags are the consumer's business.
#
# That is safe because the code a consumer compiles protects itself.
# float64x2.h carries the arithmetic operators inline, so a consumer compiles
# the error-free transformations into its *own* translation units — and the
# header pins their semantics from the source: pragmas on Clang-family
# compilers, a contraction barrier around the contractible products on GCC,
# and on GCC under -ffast-math and its parts the operators are compiled with
# those switches turned back off (MULTIFLOATS_FP_STRICT_BEGIN /
# MULTIFLOATS_NO_CONTRACT). The `fp_contract_pinned` test holds that to
# account: a consumer TU doing header-inline DD multiply/divide must hash the
# same with and without contraction requested.
#
# The C++ library sources pin themselves the same way (src/fp_strict.hh), so
# for them the options below are a second line of defence. Fortran has no
# source-level equivalent, so for the Fortran module they are the only one:
# -fno-fast-math cancels a -ffast-math / -Ofast inherited from
# CMAKE_<LANG>_FLAGS (on Intel, -fp-model=precise already does), and the
# contraction pin keeps the module bit-identical to the C++ kernels.

# multifloats_pin_fp_semantics(<target> LANG <CXX|Fortran>)
#
# Attaches the strict-FP options for <lang> to <target> as PRIVATE compile
# (and link) options. All flags are guarded by COMPILE_LANG_AND_ID /
# LINK_LANG_AND_ID generator expressions, so a target that mixes languages
# only ever sees the flags that apply to each source.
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

    # -fno-fast-math comes first: on Clang it resets the contraction mode,
    # so -ffp-contract=off has to follow it. Both are emitted after any
    # inherited CMAKE_<LANG>_FLAGS on the command line, so they neutralize
    # even -Ofast -march=native.
    target_compile_options(${tgt} PRIVATE
        $<$<COMPILE_LANG_AND_ID:${ARG_LANG},${_gnuish}>:-fno-fast-math>
        $<$<COMPILE_LANG_AND_ID:${ARG_LANG},${_gnuish}>:-ffp-contract=off>
        # Intel: -fp-model=precise is the analog, and also disables the
        # reassociation that -fp-model=fast would apply.
        $<$<COMPILE_LANG_AND_ID:${ARG_LANG},IntelLLVM>:-fp-model=precise>)
    # Exceptions: the optimizer must not raise a floating-point exception the
    # source would not have — e.g. turn a guarded division into an
    # unconditional one plus a select. GCC is covered by -fno-fast-math
    # (-ftrapping-math is its default). LLVM assumes the opposite by default
    # and needs to be told; flang has no such switch yet.
    if(ARG_LANG STREQUAL "CXX")
        target_compile_options(${tgt} PRIVATE
            $<$<COMPILE_LANG_AND_ID:CXX,Clang,AppleClang,IntelLLVM>:-ffp-exception-behavior=strict>)
    else()
        target_compile_options(${tgt} PRIVATE
            $<$<COMPILE_LANG_AND_ID:Fortran,IntelLLVM>:-fp-speculation=safe>)
    endif()
    # The same at link time: an LTO link re-reads the driver flags, and a
    # -ffast-math there re-enables -fno-math-errno for the whole library
    # (GCC then expands llrint/llround inline instead of calling libm).
    target_link_options(${tgt} PRIVATE
        $<$<LINK_LANG_AND_ID:${ARG_LANG},${_gnuish}>:-fno-fast-math>)
endfunction()
