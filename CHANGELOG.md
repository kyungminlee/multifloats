# Changelog

All user-visible changes to `multifloats` are recorded here. Format
follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and
the project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

Dates are ISO-8601 UTC.

## [Unreleased]

## [0.14.0] — 2026-12-07

Numeric behavior changes in three places: C++ programs that were compiled
without the FP flags 0.13.0 exported (or with icx/icpx defaults) now get full
double-double accuracy from the inline operators, `rsqrt(+inf)` returns `+0`,
and Fortran `sign(x, -0.0)` is correct under ifx. Results for correctly built
0.13.0 programs are otherwise unchanged. The C ABI is unchanged. The CMake
targets no longer add compile options to consumers (see Changed).

### Fixed

- **Header-inline arithmetic no longer depends on the consumer's compiler
  flags.** A C++ program built with icx/icpx at its default `-fp-model=fast`,
  without the flags the CMake package used to export, silently computed `+ - * /` to
  plain double precision (~1e-16). The header now pins strict semantics itself
  on Clang-family compilers. On GCC, an FMA target without
  `-ffp-contract=off` produced a low limb that differed from the library's by
  rounding; the header now yields the same bits either way.
- **`-ffast-math` is no longer a compile error for consumers**, and no longer
  changes results. Clang-family compilers keep the inline operators strict by
  pragma. GCC compiles them with the fast-math switches turned back off, which
  it will not inline into a fast-math caller, so such a build is correct but
  slower than one without `-ffast-math`. Under `-ffinite-math-only` the
  operators still handle NaN and infinity; the consumer's own code must not
  pass them around as plain `double`, as that option promises. On Clang an
  explicit `-ffp-contract=fast` or `-ffast-math` on an FMA target still
  changes the low limb by rounding (accuracy is unaffected).
- `rsqrt(+inf)` returned NaN; it now returns `+0`.
- **Fortran `sign(x, y)` ignored the sign of a negative-zero `y` when built
  with ifx**, returning `+|x|`. ifx defaults to `-assume nominus0`, under which
  the intrinsic `SIGN` the module relied on does not see `-0.0`. The module now
  reads the sign bit directly, independent of that option.

### Changed

- **The CMake targets no longer put any compile option on consumers.**
  `-ffp-contract=off` / `-fp-model=precise` were `PUBLIC` on `multifloats` and
  `multifloatsf` since 0.13.0 and travelled through the installed export set
  onto every consumer translation unit. They are `PRIVATE` again: the header
  now protects its own inline operators (see Fixed), so the flags only govern
  how the library's own sources are compiled. `MULTIFLOATS_PIN_FP_SEMANTICS`
  accordingly controls the library build only.
  The `cxx_std_17` compile feature is private as well; the header still needs
  C++17 and now says so with an `#error` under an older standard.
- The library targets are compiled with a private `-fno-fast-math` (GCC,
  Clang, flang), so a `-ffast-math` / `-Ofast` in `CMAKE_<LANG>_FLAGS` no
  longer reaches the kernels. The library sources additionally pin strict
  semantics themselves (`src/fp_strict.hh`, included first), so a build that
  bypasses those flags still produces correct code on GCC, including under
  `-ffp-contract=fast` on an FMA target. Clang and icpx are covered the same
  way except for `-ffinite-math-only`, which cannot be undone from source
  there and is rejected with an `#error`.
- On Clang and icpx the library sources are now compiled with
  `-ffp-exception-behavior=strict` (and the matching pragma in
  `src/fp_strict.hh`; `-fp-speculation=safe` for ifx), so the optimizer cannot
  speculate a floating-point operation and raise an exception the source
  would not have. GCC already behaves this way by default. Results and speed
  are unchanged.
- `sqrt` and `rsqrt` guard their special cases with a single integer compare.
  Against 0.13.0 the inline `sqrt` is 10–15% faster on Clang and icpx and
  about 3–6% slower on GCC; results are unchanged.

### Documentation

- `doc/user/precision.md` notes that a program running with FTZ/DAZ enabled
  (icx/icpx default `-fp-model=fast`, or a `-ffast-math` link) makes the
  library treat subnormal limbs as zero; no library-side flag can prevent it.
- The Fortran module source states the compiler flags it requires when built
  outside the provided CMake (it cannot pin floating-point semantics itself).

## [0.13.0] — 2026-12-06

Numeric behavior changes at edge cases only: complex `pow` of a zero base,
`nextafter` at the ends of the range, `ldexp` / `scalbn` with `|n| > 1022`,
and Fortran `nearest`, `sum(array)` and formatted `read` of `Inf`. Results
for ordinary arguments are unchanged — the seeded fuzz, crosscheck, MPFR and
Boost comparison outputs are byte-identical to 0.12.0. The C ABI is unchanged;
C++ objects that use `operator<<` must be recompiled against the new header
(see Changed).

### Fixed

- **Complex `pow` of a zero base** (`cpowdd`, `std::pow`) returned zero for
  every exponent, including `0^0` and `0^(-1)`. It now matches glibc `cpow`,
  libquadmath `cpowq` and native Fortran complex `**`: zero for `Re(w) > 0`
  (with their signed imaginary zero: `+0` when `Im(w) < 0`, `-0` otherwise),
  `Inf + NaN i` for `Re(w) < 0`, NaN otherwise. The match is exact for
  exponents with finite or NaN components; for an exponent with an infinite
  component `cpowq`'s result depends on the signs of the base's zeros, which
  the kernel ignores (see the comment above `pow` in
  `src/complex64x2/std.inc`).

- **`nextafter` at the range ends.** `nextafter(DBL_MAX, -inf)` returned
  `-Inf` and `nextafter(±inf, ∓inf)` returned NaN. As with `double`, an
  infinity now steps inward to `±(DBL_MAX, 0)`, which steps outward to
  infinity and inward by one double-double ulp.

- **Fortran `complex ** complex` now calls the C kernel `cpowdd`** instead of
  a second `exp(w * log(z))` implementation in Fortran. A zero base
  therefore follows the entry above.

- **Fortran `nearest` steps one double-double ulp.** It used to step the
  leading limb by one `double` ulp and zero the low limb — a move about 2^53
  times too large that also discarded the low limb of its argument. It now
  delegates to `nextafterdd` toward ±Inf, so
  `nearest(nearest(x, 1), -1) == x`.

- **Fortran `sum(array)` renormalizes with a full two-sum.** The whole-array
  form finished with a fast two-sum that assumes the running total dominates
  the accumulated error term; after heavy cancellation that does not hold and
  low-order bits were dropped. It now matches `sum(array, dim)`.

- **Fortran formatted `read` of `Inf`** into `real64x2` or `cmplx64x2` no
  longer leaves NaN in the low limb. The split goes through `from_qp`, the
  same conversion assignment from `real(16)` uses.

- `ldexp` / `scalbn` no longer overflow or underflow spuriously when
  `|n| > 1022` but the result is representable.
- Build: a parallel Makefile build could leave `generated/multifloats.f90`
  empty, failing the `fortran_abi_sync` test intermittently.
- Release workflow: the Linux build jobs are pinned to Ubuntu 24.04, so the
  LLVM 19 and 20 entries keep working after `ubuntu-latest` moved to 26.04.

### Changed

- Fortran `modulo` delegates to the C kernel `modulodd` instead of
  re-deriving the floored remainder from `fmoddd`. Results are unchanged.

- `codegen/gen_constants.py --check` compares the header against the output
  of the same writer the write mode uses, and both modes exit non-zero when
  a generated constant misses its tolerance. The symbol-audit scripts fail
  on an empty symbol list instead of passing vacuously.

- The Linux non-LTO release tarball is installed from `build/src`, so it no
  longer carries the Fortran package Config and sources without a Fortran
  library to go with them. The combined per-platform tarball is unaffected.

- Internal cleanup from a second code-smell pass over the kernels, the
  Fortran template and the tests (named constants, a table-driven Fortran
  dispatch, `cdd` `findloc` generated from the `dd` template), and the fuzz
  generator's documented input mix now matches what it draws.

- The runtime AVX2+FMA matmul dispatch (`MULTIFLOATS_MM_DISPATCH`) now also
  applies to Clang-family compilers (Clang, icx/icpx) on x86-64 Linux; it was
  GCC-only. Measured on an AVX2+FMA CPU, `matmul` is ~4.5x faster with icpx
  2026.2 and ~1.9x faster with Clang 19. Results are unchanged.

- The compiled library no longer depends on the C++ runtime library or on
  `libgcc_s`. `libmultifloats.so` needs only libm and libc, and a C or Fortran
  program links the static archive with just `-lm`; the installed CMake
  package no longer adds `stdc++` to a consumer's link line. The library is
  built with `-fno-exceptions`, and the matmul CPU-feature cache no longer
  uses a guarded local static.
- `multifloats::operator<<` is now defined inline in the header, as a template
  over the stream's traits, instead of being a function in the library. Source
  code using it is unaffected. A C++ object compiled against an older header
  must be recompiled: the archive no longer contains the symbol. The C ABI
  and `MULTIFLOATS_ABI_VERSION` are unchanged.

## [0.12.0] — 2026-08-03

Numeric results are unchanged on every platform this project has ever built
on. The minor bump is for a build-interface change: consumers now inherit the
floating-point options the library is compiled under, which on FMA-capable
targets changes the low limb they compute from the header-inline operators.

### Changed

- **Strict FP semantics now reach consumers.** `-ffp-contract=off` (and
  `-fp-model=precise` on Intel) were attached `PRIVATE`, so they pinned the
  compiled library and stopped there. But `float64x2`'s arithmetic operators
  are defined inline in the public header — a consumer compiles the
  error-free transformations into its *own* translation units, and two of them
  (`operator*`'s `p01 += p10` and `operator/`'s `qlo = e00 + one_prod(...)`)
  are mul-then-add and contract into an FMA under the compiler default. The
  options are now `PUBLIC` and travel through the installed export set, so a
  consumer's DD results match the library's on any target ISA.

  This is a reproducibility fix, not an accuracy fix. Measured against a
  `__float128` oracle over 500k random pairs, both settings land within ~2
  DD-eps (contraction is marginally *more* accurate for multiply). It was also
  invisible on baseline x86-64, which has no FMA in the base ISA to contract
  into; the divergence affected `-march=native`, `-mfma`, and all AArch64.

  Consumers who would rather not have a whole-translation-unit flag imposed
  can configure with `-DMULTIFLOATS_PIN_FP_SEMANTICS=OFF`; see below.

- The FP options were also duplicated between `src/` and `fsrc/` as four
  compiler-id branches. They now come from one definition,
  `cmake/FloatingPointSemantics.cmake`.

- **The test tree moved to `test/CMakeLists.txt`.** The root `CMakeLists.txt`
  was 506 lines, ~300 of them test and benchmark scaffolding that is neither
  installed nor exported; it is now 171. Same 16 ctests, same names, and
  executables still land in the build root, so the `build/cpp_fuzz` /
  `build/cpp_bench` invocations in the docs and in
  `scripts/build_op_matrix.py` are unaffected.

### Added

- **`MULTIFLOATS_PIN_FP_SEMANTICS`** (default `ON`). `OFF` attaches no FP
  options at all, trading cross-ISA bit-identity — which nothing in this
  project's documented behavior promises — for leaving the consumer's own
  translation units alone. Caveat: on an FMA-capable target the C++ and
  Fortran front ends may then contract differently, which can perturb the
  three-way bit-identity `precision_abi_equivalence` asserts.
- **`fp_contract_pinned` ctest.** Builds `test/support/fp_contract_probe.cc`
  twice — plainly, and with contraction explicitly requested — and diffs the
  result hashes. Nothing else in the suite would catch the pinning being
  dropped, because baseline x86-64 has no FMA to fuse into.

- **`doc/dev/artifacts.md`** — one manifest for what the build produces: the
  four axes (LTO, shared library, precompiled Fortran module, compiler
  identity), the archive and targets-file naming matrix, what each of the
  three compiler tags (`gcc-15`, `gfortran-15`, `gfortran-mod16`) classifies
  and why they are not interchangeable, and how two differently-configured
  builds share one `--prefix`.

### Fixed

- Sized the `fpclassify` failure-report buffer in `test/unit/fuzz.cc` for its
  longest input; `cpp_fuzz` now builds warning-free.
- Documentation claimed a default build produces a compiler-tagged
  `libmultifloatsf-lto-<compiler>.a`. It produces plain `libmultifloatsf.a`,
  and installs no Fortran archive at all unless
  `MULTIFLOATSF_INSTALL_PRECOMPILED_MOD=ON` — the default ships the `.f90`
  source and lets `find_package` compile the module. README.md additionally
  told consumers to link that filename directly, which fails against a
  default install.
- **GCC 12 is auto-detected.** Release binaries have been built for GCC 12
  all along, but the configure probes looked only for `g++-13`/`14`/`15`, so
  on a machine whose newest GCC was 12 no compiler was found and
  `-DCMAKE_CXX_COMPILER` had to be passed by hand. Both probes now fall back
  to 12, newest-first ordering unchanged. Confirmed by building the library
  and running the full ctest set (16/16) under gcc-12/g++-12/gfortran-12.
  The documented requirement now names the floor explicitly instead of only
  listing the Homebrew macOS versions. The benchmark harness keeps its
  stricter GCC 13+ requirement — `!GCC$ ATTRIBUTES NOINLINE` is rejected by
  gfortran 12 — and `benchmark/README.md` now records why.
- Corrected stale file paths, numeric comments, and API claims across the
  headers, README, docs, and helper scripts, and removed dead declarations,
  an unused generated constant, and an unused CMake helper. No behavioral
  change; verified bit-identical over 233054 dumped values.

## [0.11.1] — 2026-08-02

Packaging only — no changes to numeric behavior, the ABI, or the public
headers.

### Fixed

- **The installed package is now consumable from C.** `find_package(multifloats)`
  failed outright in a `project(app LANGUAGES C)` project: the Config's
  archive selector keyed its compiler tag on `CMAKE_CXX_COMPILER_ID`, which is
  empty when `CXX` was never enabled, so the tag collapsed to `-`, matched no
  installed build, and the error blamed the install tree rather than the
  consumer's language list. The selector now falls back to the `C` and then
  the `Fortran` compiler identity — sound because the tag tracks the
  toolchain's LTO bytecode format, a property of the compiler version rather
  than of the language front end.
- **`find_package(multifloatsf)` in a Fortran-only project.** It inherited the
  same failure through its `find_dependency(multifloats)`, which is why
  `test/integration/consumer-fortran` had to enable `CXX` to work around it.
  Both single-language shapes now work as documented, with no `CXX` anywhere
  in the consumer.
- **libm and the C++ runtime are now in the exported link interface.**
  `multifloats::multifloats` named neither, though the compiled objects call
  `fma` / `sqrt` / `ilogb` / `hypot` and use `std::ostream` / static-local
  guards. C++ and Fortran consumers never noticed — their linker driver adds
  both implicitly — but a C consumer failed with `undefined reference to fma`
  and then `std::ostream::write`, and could not fix it without knowing which
  C++ runtime the archive had been built against. The runtime is read from
  `CMAKE_CXX_IMPLICIT_LINK_LIBRARIES`, so a libc++ toolchain exports `c++`
  rather than `stdc++`.

### Added

- **`consumer_c_smoke` ctest** (`scripts/check_consumer_c.sh` +
  `test/integration/consumer-c/`) — installs to a scratch prefix and builds a
  `LANGUAGES C` consumer against it, exercising the plain C ABI, the
  libm-dependent `sqrtdd`, and `to_charsdd` (whose TU needs the C++ runtime).
  It is a separate project from `consumer-fortran` on purpose: the entire
  content of each test is its language list, and a project enabling both would
  catch neither defect, since each is about a language being *absent*.

### Changed

- `test/integration/consumer-fortran` is now `LANGUAGES Fortran`, dropping the
  `CXX` it only ever enabled to dodge the selector defect above.

## [0.11.0] — 2026-07-24

Documentation delivery and packaging only — no changes to numeric behavior,
the ABI, the public headers, or the compiled contents of the shipped
libraries.

### Added

- **Markdown user guide in every install tree.** `cmake --install` now places
  README, LICENSE, CHANGELOG, and `doc/user/*.md` under
  `share/doc/multifloats/`, so every release tarball carries the guide.
- **Developer guide on the published site.** The rendered site gains the
  developer documentation and a real root landing page (`doc/index.md`)
  replacing the previous redirect stub.

### Changed

- Documentation toolchain converged on the scheme shared with eplinalg and
  epblas-parallel: `doc/build.sh` is the canonical build entry (substituting
  `@PROJECT_VERSION@` from the `VERSION` file into `conf.py.in` /
  `Doxyfile.in`), with a shared Sphinx configuration shape (furo, MyST,
  copybutton, design, breathe).
- Developer document filenames normalized to lowercase-kebab:
  `boost-comparison.md`, `boost-op-matrix.md`, `math-gaps.md`,
  `naming-suggestion.md`, `triple-double.md`.

### Removed

- The `multifloats-vX.Y.Z-docs-html.tar.gz` release asset, the HTML manual
  inside the combined bundles, and the `build-docs` release job — GitHub
  Pages (https://kyungminlee.github.io/multifloats/) is now the sole channel
  for rendered HTML. `doc/Makefile` and the `_extra` root redirect are gone.

## [0.10.3] — 2026-07-20

Packaging and documentation delivery only — no changes to numeric behavior,
the ABI, the public headers, or the compiled contents of the shipped
libraries.

### Added

- **Offline user manual in the release artifacts.** The combined
  per-platform bundles now include the HTML manual under
  `share/doc/multifloats/html/`, and each release additionally attaches a
  standalone `multifloats-vX.Y.Z-docs-html.tar.gz`. The manual is built once
  per release by a new `build-docs` workflow job that shares its build
  recipe (composite action `.github/actions/build-docs`) with the GitHub
  Pages publish, so the two cannot drift.
- **Docs root redirect.** The built site's root `index.html` now redirects
  to the user manual (`user/index.html`); previously the site root — both
  published and offline — had no entry page.

### Fixed

- The unanchored `build-*/` pattern in `.gitignore` matched unrelated
  directories (it silently swallowed `.github/actions/build-docs/`); it is
  now anchored to the repository root.

## [0.10.2] — 2026-07-19

Internal refactoring and tooling hardening from a whole-repository code-smell
audit — no changes to numeric behavior, the ABI, the public headers, or the
contents of the shipped artifacts. Every kernel refactor was verified
bit-identical (the fuzzer's byte-for-byte output is unchanged across seeds).

### Added

- **`*f64x2` alias parity check.** New `scripts/check_f64x2_aliases.sh` and
  ctest `f64x2_alias_parity` verify, in both directions, that every `*f64x2`
  declaration in the public header has a forwarder in
  `src/float64x2/f64x2_aliases.inc` (plus `to_charsf64x2`) and vice versa.
- **Benchmark key-coverage audit.** `benchmark/build_benchmark_md.py` now
  warns on stderr when `ops.py` and the bench/fuzz JSON inputs disagree on
  covered keys.
- **CI on `develop`.** The CI workflow now also runs on pushes to `develop`,
  not just `main` and pull requests.

### Changed

- **Duplicated kernel tails consolidated** (all bit-identical): the two
  hand-rolled TSUM accumulator macros now use the shared
  `tsum3`/`tsum3_finalize` primitives; `exp10` and `pow` share the extracted
  `exp2_from_triple` tail; `erfc` and `erfc_scaled` share the 8-way
  asymptotic fit selector; 19 hand-written quiet-NaN stanzas collapse to
  `_nan_dd()`; the io formatter's digit loop runs on a single `float64x2`
  accumulator instead of raw hi/lo helper calls.
- **fypp unary delegates table-driven.** The 36 near-identical `#:elif`
  branches in `UNARY_DD_DD` are generated from one `UNARY_DELEGATE` mapping;
  an unhandled name now aborts generation (`#:stop`) instead of silently
  emitting a zero result.
- **Test infrastructure deduplicated.** The scalar-DD C-ABI `bind(c)`
  interfaces used by three Fortran test programs live in one shared module
  (`test/support/c_abi_bindings.f90`); the canonical fuzz input generator
  moved to `test/unit/test_common.hh` — the cross-language checker's copy had
  drifted, and now shares it again (its fuzz input distribution reverts to
  the canonical one); Boost double-double adapters live in
  `test_common_boost.hh`; `fuzz.cc`'s ~1000-line main loop is split into
  per-family functions with byte-identical output.
- **Benchmark table single-sourced.** The 62 ops shared between the C and
  Fortran tables in `benchmark/ops.py` derive from one table; three
  descriptions that had drifted between the copies were corrected.
- **Shell symbol scans share one helper** (`scripts/lib/c_abi_symbols.sh`)
  instead of three diverging grep pipelines.

### Fixed

- `check_fortran_abi_sync.sh` did not strip leading `*`/`&` from header
  declarations, unlike the other symbol-audit scripts.
- `bench_abi` now `error stop`s on an unknown op name instead of silently
  timing nothing.

### Removed

- Dead code: the unused `three_sum` helper, an unreachable emitter arm in
  `codegen/gen_constants.py`, and six unreferenced private interface
  declarations in the generated Fortran module.

## [0.10.1] — 2026-07-17

Repository-internal cleanup only — no changes to numeric behavior, the ABI, the
public headers, or the contents of the shipped artifacts.

### Changed

- **Comment and dead-code cleanup.** Corrected stale post-refactor path
  references in source comments, fixed comments that had drifted from the
  code, removed two orphaned comment blocks describing implementations that
  were never adopted, dropped a redundant local in the Bessel recurrence, and
  deleted an unused private Fortran helper (`from_cqp`).
- **Test smoke shims** for the BLAS consumer moved under
  `test/integration/blas/`.

## [0.10.0] — 2026-07-16

Repository reorganization only — no changes to numeric behavior, the ABI, the
public headers, or the contents of the shipped artifacts.

### Changed

- **Source tree reorganized to a target-template layout.** Kernel `.inc`
  fragments are grouped into per-module subdirectories (`src/float64x2/`,
  `src/complex64x2/`); the test suite is split into `test/unit/`,
  `test/integration/`, and `test/data/`; `external/` → `extern/`, the
  constants generator moved to `codegen/`, and `bench/` → `benchmark/`.
  Documentation was reorganized into `doc/user/` and `doc/dev/`, with
  `conf.py` / `Doxyfile` now templated from the root `VERSION` file, and
  `CHANGELOG.md` promoted to the repository root. Build target names, ctest
  names, and installed-package layout are unchanged.

### Added

- **`example/`** — minimal, self-contained C++ and Fortran programs that
  compute π to full double-double precision, wired against an installed
  package with `find_package()` as a consumption template.

## [0.9.1] — 2026-07-15

Release-pipeline fixes only — no changes to numeric behavior, the ABI, or
the shipped library sources.

### Fixed

- **The release workflow now runs the test suite.** Every release job that
  invoked `ctest` configured with `BUILD_TESTING` left at its default (`OFF`),
  so each per-job test step executed **zero** tests — the matrix built the
  artifacts but validated nothing. `BUILD_TESTING` is now enabled wherever a
  test step runs (GCC entries on the LTO matrix, both non-LTO jobs, and the
  newest macOS entry), so the full suite — including the `check_exported_symbols`
  Mach-O audit — actually gates a release. Non-GCC LTO entries stay untested:
  their C++ tests need libquadmath / `-fext-numeric-literals` (GCC-only).

- **`workflow_dispatch` validation runs no longer fail at packaging.** The
  archive-naming steps derived the tarball name from `GITHUB_REF_NAME`
  assuming a slash-free tag (`v0.9.0`); a manual run from a branch whose name
  contains `/` made `tar` target a nonexistent subdirectory and failed every
  job. The ref name is now slash-sanitized at each naming site (a no-op on
  real `v*` tags), restoring the workflow's documented "verify the full matrix
  without cutting a tag" path.

## [0.9.0] — 2026-07-14

New distributable artifact — no changes to numeric behavior or the ABI.

### Added

- **Prebuilt shared library (`libmultifloats.so.2` / `libmultifloats.2.dylib`).**
  The release now ships a versioned shared object per platform (Linux x86-64
  and macOS arm64), built from the same non-LTO objects as the portable static
  archive and installed alongside it with the usual soname + developer symlinks
  (`libmultifloats.so.2.0.0` ← `.so.2` ← `.so`). Its `SOVERSION` tracks
  `MULTIFLOATS_ABI_VERSION`, so the shared object is versioned on exactly the
  stable C-ABI axis. Its dynamic symbol table exports **only** the extern `"C"`
  C ABI (286 symbols): hidden visibility keeps the `multifloats::` C++ API and
  the weak-COMDAT header inlines out of the `dynsym`, so the DSO surface is
  exactly the C ABI a `-lmultifloats` / `dlopen` consumer relies on. The ELF
  build links with full RELRO + `BIND_NOW` (`-z relro -z now`) and
  `--no-undefined` (self-contained: `libstdc++`/`libm` recorded `NEEDED`);
  the Mach-O build uses `-bind_at_load`.

  `find_package(multifloats)` is unchanged — it still routes to the static
  archive via its LTO/non-LTO selector; the shared object is for direct binary
  linking and `dlopen`.

- **`MULTIFLOATS_BUILD_SHARED` build option** (default `OFF`). Opt in to also
  build the versioned shared library from the same compiled objects as the
  static archive. The release turns it on in its non-LTO jobs.

- **`check_shared_exports` ctest** (`scripts/check_shared_exports.sh`). Audits
  the shared object's dynamic symbol table, asserting it exports only the
  declared extern `"C"` C ABI — stricter than `check_exported_symbols` (which
  also permits the `multifloats::` C++ API in the static archive). Fails —
  naming the demangled offender — on any visibility regression that widens the
  DSO ABI. ELF-only; runs in the Linux release job against the built `.so`.

## [0.8.2] — 2026-07-06

Build and packaging only — no changes to numeric behavior or the ABI.

### Removed

- **`MULTIFLOATS_STRIP_SYMBOLS` build option and its `localize_symbols.sh`
  post-build strip.** The strip mutated the installed archive (`objcopy
  --keep-global-symbols` + `strip --strip-unneeded`) to localize stray
  globals, but every global in the archive is already declared API, so it
  removed zero real leaks. Its one concrete effect was to localize the weak
  COMDAT copies of the header-inline C++ API (`multifloats::hypot`, …), which
  GNU ld then rejected as "relocation refers to discarded section" at the
  consumer's link — forcing the option OFF on every non-LTO release job.
  Installed archives are no longer post-processed.

### Added

- **`check_exported_symbols` ctest** (`scripts/check_exported_symbols.sh`).
  A non-destructive replacement for the removed strip: it asserts the
  installed archive exports only the declared public API as strong-global
  symbols (the `MULTIFLOATS_API` C ABI, the `multifloats::` C++ API, and
  `std::…<float64x2>` specializations) and fails the build — naming the
  offender — if a translation-unit-internal helper escapes with external
  linkage. It holds identically for LTO and non-LTO builds.

## [0.8.1] — 2026-07-06

Packaging only — no changes to numeric behavior or the ABI.

### Added

- **Per-compiler non-LTO `libmultifloatsf`.** The release now ships a
  non-LTO Fortran archive for every compiler in the matrix
  (`libmultifloatsf-nolto-<ftn-tag>.a`) alongside the existing LTO one, so a
  consumer whose linker lacks the matching LTO plugin still gets a precompiled
  module. A Fortran archive can't be compiler-agnostic the way the C++ non-LTO
  archive is — its `.mod` interface is version-locked — so each compiler gets
  its own. `multifloatsfConfig.cmake` prefers the LTO archive and falls back to
  the non-LTO one for the same compiler before the source-build path.

### Changed

- **Installed archives now carry an explicit `-lto-`/`-nolto-` axis label.**
  C++: `libmultifloats-lto-<cxx-tag>.a` (LTO, default) and the portable
  compiler-agnostic `libmultifloats-nolto.a` (non-LTO). Fortran:
  `libmultifloatsf-<lto|nolto>-<ftn-tag>.a`. The CMake targets files and the
  `find_package` selectors were renamed to match; consumers using
  `find_package(multifloats)` / `find_package(multifloatsf)` are unaffected.
  The non-LTO release tarball infix changed from `-no-lto` to `-nolto` for
  consistency.

## [0.8.0] — 2026-06-16

### Fixed

- **Decimal output lost roughly two-thirds of its digits for `|x| ≥ 1`.** The
  `to_chars`/`operator<<` formatter scaled the value into `[1, 10)` by iterated
  multiplication by `0.1`, each step injecting ~1 ulp of error, so a 32-digit DD
  printed only ~14 correct digits. Scaling now uses a table of exact
  `10^(2^k)` double-double constants applied by binary exponentiation, giving
  29–32 correct digits. (Formatter only; there is no decimal parser.)
- `pow`/`powi` of a signed-zero base returned the wrong signed zero/infinity for
  odd integer exponents (`powi(-0, 3)` gave `+0`), and `powr(∞, 0)` returned `1`
  instead of NaN. Both now follow C99/IEEE: `powi` carries `sign(base)` for odd
  `n` and yields `±0`/`±∞` by exponent sign; `powr(∞, 0)` is NaN.
- Several complex functions diverged from C99 Annex G on special values:
  `cexp` mishandled `∞ + i∞`, and `cdiv` (the `cdivdd` C-ABI) did not run the
  G.6.4.4 recovery for `NaN + iNaN` results arising from inf/zero operands. The
  branch-cut signed zero of `cpow`, `cacosh`, and `catanh` was also wrong on the
  axes. These now match the Annex G special-value tables.
- The fused `sincos`/`sinhcosh` kernels and the `catanh` branch point did not
  preserve a signed zero on their odd component; added ±0 fast-paths so
  `sin`/`sinh` return the input's signed zero (`cos`/`cosh` return 1) and the
  `catanh` branch point carries `sign(Im z)`.
- `operator<` / `operator>` on `float64x2` returned `true` for some NaN
  comparisons — e.g. `(NaN, 0) < (1, 2⁻⁶⁰)`. The low-limb comparison fell
  through on an unordered (NaN) high limb instead of requiring an equal high
  limb; the round-2 fix corrected `<=`/`>=` but left `<`/`>`. Now NaN-correct
  (and the C-ABI `ltdd`/`gtdd`/`*f64x2` exports inherit it). Only triggered
  when the right operand had a nonzero low limb, which is why it was missed.
- `remainder` / `remquo` rounded the quotient with `round` (ties away from
  zero) instead of round-to-nearest-**even**, so they were wrong on every
  half-integer quotient — `remainder(1, 2)` gave `-1` instead of `+1`. Now use
  `roundeven`, matching glibc/IEEE 754. (These two lose `constexpr`, since
  correct rounding pins the FE mode; the C library versions were never
  constexpr.)
- The Fortran `find_package(multifloatsf)` consumer source-recompile path
  (`multifloatsfConfig.cmake.in`) set a correctness flag only for IntelLLVM,
  missing `-ffp-contract=off` for GNU/flang — so a consumer recompiling the
  shipped `.f90` on an FMA-capable target (AArch64, or under `-march`/`-mcpu`)
  could silently fuse the error-free transformations. Now mirrors the
  producer-side guard. (Source recompile is the default Fortran distribution
  model, so this was the live exposure.)
- The **Fortran** ordered comparisons (`<`, `<=`, `>`, `>=` on `real64x2`, and
  the `min`/`max`/`dim` built on them) had the same NaN fall-through the C++
  operators just lost — the low-limb compare fired on an unordered high limb,
  so e.g. `(NaN,0) < (1, 2⁻⁶⁰)` returned `.true.`. The C++ fix had never been
  mirrored into the Fortran reimplementation. Now NaN-correct.
- The **Fortran** `dim` (fdim) returned `0` instead of NaN for a NaN argument;
  added the NaN guard the C++ `fdim` already has.
- `floor`/`ceil`/`round`/`nearbyint`/`rint`/`roundeven` and `modf`'s fractional
  part flipped a `-0.0` input to `+0.0` (a renormalization artifact on the
  exact-integer path). They now preserve the sign of zero, matching libm.
- The π-scaled odd functions `sinpi`/`tanpi`/`asinpi`/`atanpi` did not preserve
  a signed zero (`sinpi(-0)` gave `+0`); the odd-function signed-zero contract
  the codebase enforces on `sin`/`tan` now covers their π-scaled siblings.

### Changed

- **Breaking:** `fromfp`/`ufromfp`/`fromfpx`/`ufromfpx` now take their `rnd`
  argument as the **C23 `FP_INT_*`** rounding-direction macros (the name these
  functions implement), not the `FE_*` rounding-environment macros they
  previously (non-conformantly) expected — these have different values, so a
  portable caller writing `fromfp(x, FP_INT_UPWARD, …)` had silently been
  getting round-to-nearest. Pass `FP_INT_UPWARD`/`FP_INT_DOWNWARD`/
  `FP_INT_TOWARDZERO`/`FP_INT_TONEARESTFROMZERO`/`FP_INT_TONEAREST`. Verified
  bit-for-bit against glibc `fromfp` for every mode.
- Documented the `MULTIFLOATS_MM_DISPATCH` build option; removed a dead local
  in `lgamma_rational` and refreshed a stale CMake comment that still described
  the old ifunc/target_clones matmul dispatch.

### Known limitations

- **Sign of a zero *result* component may differ from libquadmath/glibc.** The
  DD primitives `operator*`, `operator/`, and `td_to_dd` renormalize a zero
  result to `+0` (the `two_sum`/`fast_two_sum` step flushes the sign), so a
  function whose final value is a signed zero produced *through* one of these
  primitives can return `+0` where a reference returns `-0`. This affects only
  the sign of an exact-zero output, never magnitude or any nonzero result. A
  root-cause fix in the three primitives was measured at ~3% on the
  transcendental kernels and backed out to keep the hot multiply path fast; the
  per-function ±0 fast-paths above cover the cases that matter most in practice
  (odd elementary functions and complex branch points).

## [0.7.5] — 2026-06-16

### Changed

- **Reworked the matmul FMA dispatch** (added in 0.7.4) from `target_clones` +
  `flatten` to a two-copy `#pragma GCC target` approach. The whole matmul
  implementation (panels + drivers) is now compiled twice — a portable baseline
  and an AVX2+FMA copy whose `gemm_panel` vectorizes to packed `vfmadd…pd` — and
  the public `matmul_mm`/`mv`/`vm` pick one by CPUID at runtime. The 0.7.4
  `target_clones`+`flatten` clone did **not** actually vectorize the hot
  accumulation loop (no measurable speedup); the new form is **~5x faster** on
  an AVX2+FMA CPU. Scoped to GCC, since only GCC's vectorizer packs this
  compensated DD MAC loop — Clang/icx emit scalar FMA even at `-march=haswell`,
  so they use the baseline (still hardware *scalar* FMA at runtime via glibc's
  `fma` ifunc). Still bit-identical to the scalar baseline; opt out with
  `MULTIFLOATS_MM_DISPATCH=OFF`.

## [0.7.4] — 2026-06-16

### Added

- **Runtime-dispatched packed FMA for matmul.** The `matmul_mm`/`mv`/`vm`
  kernels are now multi-versioned (`target_clones` + `flatten`): a single
  portable binary uses vectorized `vfmadd…pd` on AVX2+FMA CPUs and a baseline
  that runs anywhere otherwise, selected by a GNU IFUNC resolver via CPUID at
  load. matmul is the only place DD arithmetic vectorizes to packed FMA (the
  scalar transcendental EFTs are sequential chains that don't), so this is
  matmul-specific. Verified bit-identical to the scalar baseline. Opt out with
  the `MULTIFLOATS_MM_DISPATCH=OFF` CMake option. x86-64 ELF GCC/Clang only;
  a no-op on AArch64 (FMA is baseline) and Apple/Mach-O.

### Fixed

- The library is now compiled with `-ffp-contract=off` on GCC/Clang — both the
  C++ (`multifloats`) and Fortran (`multifloatsf`) builds — the analog of the
  existing IntelLLVM `-fp-model=precise`. The compilers' default
  `-ffp-contract=fast` fuses an incidental `a*b + c` into a single-rounded FMA
  on any FMA-capable target — which happens with no special flag on AArch64
  (FMA is in the base ISA) and whenever a consumer builds with `-march`/`-mfma`
  — silently changing the rounding the error-free transformations depend on.
  Pinning it off makes every build bit-identical to the reference regardless
  of target ISA, with no measured speed cost (the explicit `std::fma` still
  lowers to glibc's ifunc-dispatched hardware FMA).
- The released Linux artifacts are now built with `-march=sandybridge` (AVX,
  2011) instead of `-march=haswell`. Haswell inlines `vfmadd` and so SIGILL'd
  on any pre-2013 CPU; Sandy Bridge has AVX but no FMA, so the archives never
  inline an FMA instruction and run on any AVX CPU, while the new matmul
  dispatch still delivers packed FMA at runtime where the CPU supports it.

### Removed

- The `MULTIFLOATS_NATIVE_FMA` CMake option (added in 0.7.3). It compiled the
  library with `-mfma`, which inlines `vfmadd` and therefore raises an illegal
  instruction (SIGILL) on any CPU without FMA — unacceptable for a library
  that must run anywhere. It is unnecessary in the first place: `std::fma`
  lowers to glibc's `fma`, a GNU IFUNC whose resolver already selects the
  hardware-FMA implementation at load time on capable CPUs (and a software
  fallback otherwise), so the stock portable binary already uses hardware FMA
  at runtime where present and never crashes on older hardware. A consumer who
  fully controls their target CPUs can still pass `-mfma`/`-march` via
  `CMAKE_CXX_FLAGS` at their own risk.

## [0.7.3] — 2026-06-16

### Fixed

- Complex `sin`/`cos`/`sinh`/`cosh` returned NaN in the component that should
  be a signed zero when one factor overflowed and the paired trig factor was
  exactly 0 (e.g. `sin(0 + 1000i)` gave `(-nan, inf)` instead of `(0, inf)`).
  The `0·∞` limit for these entire functions is a signed zero; normal values
  are unchanged. Matches libquadmath.

### Added

- `MULTIFLOATS_NATIVE_FMA` CMake option (default OFF). Compiles the library
  with `-mfma` on x86 (GCC/Clang/Intel) so every DD multiply's `std::fma`
  lowers to a hardware instruction instead of a libm call — measured ~12%
  faster on the transcendental kernels. The resulting binary then requires a
  CPU with FMA (x86: Haswell / 2013+); the default build stays portable. Only
  changes `std::fma` lowering (correctly rounded either way), so the
  error-free transformations keep identical results.

### Changed

- The MPFR precision test now gates pass/fail on the honest 200-bit
  DD-vs-MPFR error (≤ ~100 DD ulp for the full-/reduced-DD and compound
  tiers), not just the `__float128` reference (which floors out for several
  ops). A kernel falling off full double-double now fails CI.
- Widened the matmul fuzz beyond the fixed 8×8×8 to cover contraction
  dimensions larger than the renormalization interval, plus non-square and
  size-1 shapes.
- Documented the `cbrt` / `pow` / `pown` / `powr` / `rootn` / `compoundn`
  precision (full double-double; the larger worst-case constants are input
  amplification, not kernel error).

## [0.7.2] — 2026-06-15

### Fixed

- **`operator<=` / `operator>=` on `float64x2` returned `true` for any NaN
  comparison** (e.g. `NaN <= 1`). They were defined as `!(r < *this)` /
  `!(*this < r)`, so NaN's unordered-false was negated into a wrong `true` —
  corrupting any sort, clamp, or branch built on DD `<=`/`>=`, and reaching
  the C ABI (`ledd`/`gedd`). Now computed limbwise as the ordered IEEE result.
- `tgamma(±0)` returns `±∞` (the simple pole) instead of NaN.
- `std::sqrt(std::complex<float64x2>)`: `sqrt(x ± i∞) = +∞ ± i∞` for every `x`
  (C99 Annex G.6.4.2); previously the infinite-imaginary case gave NaN.
- `pow(1, y) = 1` for every `y` (including NaN/±∞), and `pow(-1, ±∞) = 1`.
- `bessel_y0`/`y1`/`yn(+∞)` return `+0`; `bessel_j0`/`j1`/`jn(NaN)` return NaN.
- The odd functions `sin`, `tan`, `sinh`, `tanh`, `asinh`, `atanh`, `expm1`,
  `log1p`, `erf` now preserve a signed zero (`f(-0) = -0`).
- Undefined behavior at extreme Bessel orders: `n = -n` at `INT_MIN`, and the
  `2·k` recurrence coefficients overflowing `int` for orders `> 2³⁰`, are now
  computed without signed-integer overflow.
- The Fortran package's `multifloatsfConfigVersion.cmake` shipped
  `PACKAGE_VERSION ".0.0"`, so `find_package(multifloatsf <version>)` never
  matched. `MULTIFLOATS_ABI_VERSION` is now parsed at the top level and both
  the C++ and Fortran subprojects inherit it.

## [0.7.1] — 2026-06-15

### Fixed

- `fdim` now returns NaN when either argument is NaN (the bare `x > y`
  comparison was false for NaN and wrongly yielded 0).
- `remquo` clamps the stored `int` quotient for very large `x / y`; casting
  an out-of-range double to `int` was undefined behavior. C only mandates
  the low-order quotient bits, so the clamped value is conforming.
- `ufromfp` routes the (possibly negative) low limb through `intmax_t`
  before the `uintmax_t` cast; casting a negative double to unsigned was
  undefined behavior.
- `std::log(std::complex<float64x2>)` renormalizes a non-canonical operand
  such as `(0, ε)` before its zero test, so a finite nonzero argument no
  longer returns `log|z| = -∞`.
- Complex division (`cdiv`) guards its fast path against overflow for very
  large `|denominator|` (was returning NaN).
- `fmin`/`fmax` propagate the non-NaN operand symmetrically (NaN previously
  leaked through depending on argument order).

## [0.7.0] — 2026-06-15

### Changed

- **Precision: the entire real and complex transcendental surface is now
  full double-double** (~1e-32, ≈ 1 DD ulp) against a 200-bit MPFR
  reference. Kernels that were previously a few to many DD ulp short are
  now closed:
  - `erfc_scaled` (`erfcx`) — full DD via a triple-double `x²` in the
    large-negative reflection (worst case was ~7e-30).
  - Bessel `bessel_j0`/`j1`/`jn`/`y0`/`y1`/`yn` — full DD via a
    triple-double Hankel asymptotic phase and a triple-double integer-order
    recurrence with a corrected `2k/x` coefficient (were ~1e-29 to ~1e-27
    near the zeros of `y0`/`Y_n`).
  - `gamma` — full DD via a triple-double Stirling log-Γ (was ~1.4e-31).
  - Complex `pow` — full DD via a triple-double complex `log z` (was ~1.9e-29).
  - Complex `log1p` — full DD via a compensated `2a + a² + b²` (was ~3.5e-29).
  - Complex division real part — full DD via the compensated `dd_cross_diff`
    numerator (was ~2.6e-30).
  Only `mod`/`modulo`/`remainder` remain short of full DD, and only at
  extreme (~2⁶⁵) arguments where the integer-quotient reduction degrades.

### Added

- Internal triple-double `log` and `atan2` kernels (`detail::log_td`,
  `detail::atan2_td`) — one Newton step from the DD result using the
  existing TD `exp`/`sincos`. Not part of the public ABI.
- Documentation site (Sphinx + Breathe + MyST, published to GitHub Pages):
  a C/C++ API reference generated from the header via Doxygen, the
  getting-started / building / precision / matmul / error-handling guides,
  and a measured precision report. The public header now carries `///`
  Doxygen comments across its surface.

### Fixed

- Test oracle: the 200-bit MPFR references for `exp2m1`/`exp10m1`/`log2p1`/
  `log10p1` used the naive cancelling forms (`exp2(x) − 1`, `log2(1 + x)`),
  mis-measuring those (full-DD) kernels at ~1e-28. Switched to the
  cancellation-free `expm1`/`log1p` identities.
- Documentation: corrected the precision classification across the README,
  precision guide, and benchmark to measured (200-bit MPFR) values. Several
  functions previously labelled "near-DD"/"single-double" (the trig and
  hyperbolic families, `erf`/`erfc`, the Bessel family, the complex inverse
  trig, `sinpi`/`cospi`/`tanpi`, `fma`, …) are full DD — the earlier figures
  were float128-reference artifacts.

### Internal

- `complex64x2`: split the `struct float64x2 re, im;` member declaration into
  two declarations (ABI-identical; the layout `static_assert`s are unchanged),
  so standards-based C++ tooling parses the struct cleanly.

## [0.6.0] — 2026-05-12

### Added

- C ABI: C99 classification and ordered/unordered comparison
  predicates — `isnormaldd`, `fpclassifydd`, `isunordereddd`,
  `isgreaterdd`, `isgreaterequaldd`, `islessdd`, `islessequaldd`,
  `islessgreaterdd`. The C++ side already exposed these via ADL on
  `float64x2`; this closes the `<math.h>` C99 gap on the C surface.
  `nexttoward` is intentionally omitted: its sole distinction from
  `nextafter` is the `long double` direction argument, which carries
  less precision than DD on every supported platform.
- C ABI: C23-style `f64x2`-suffixed aliases for every `*dd` entry
  point (143 symbols — `sinf64x2`, `cabsf64x2`, `matmulf64x2_mm`, …).
  Aliases are zero-overhead linker-level aliases of the strong `*dd`
  symbol, so `sinf64x2(x)` and `sindd(x)` resolve to the same address.
  Both spellings are permanent: `dd` matches libquadmath's `q` style
  and the double-double literature; `f64x2` mirrors C23 / glibc's
  `_Float128` → `f128` convention while truthfully naming the layout
  (two binary64 limbs, not binary128).

## [0.4.1] — 2026-04-26

### Added

- `MULTIFLOATS_HIDDEN_VISIBILITY` CMake option (default ON, preserves
  prior behavior). Turn OFF to drop `-fvisibility=hidden` /
  `-fvisibility-inlines-hidden` on the C++ kernels — useful when
  embedding `libmultifloats.a` into a downstream shared library that
  needs to re-export a wider C++ surface, or for symbol-level debugging
  / profiling.

### Changed

- README refreshed for the v0.4 layout: the unified C/C++ header is now
  documented at its real location `include/multifloats/float64x2.h`
  (with `include/multifloats.h` kept as a compatibility shim), the LTO
  archive naming convention (`libmultifloats-<compiler>.a` when
  `MULTIFLOATS_USE_LTO=ON`) is called out, and the build options table
  now includes `MULTIFLOATS_USE_LTO`, `MULTIFLOATS_HIDDEN_VISIBILITY`,
  and `MULTIFLOATSF_INSTALL_PRECOMPILED_MOD`.

## [0.4.0] — 2026-04-25

### Changed

- **Default CMake build is now library-only.** A plain
  `cmake -S . -B build` produces just `multifloats` and
  `multifloatsf`. Tests, benchmarks, the `blas-multifloat` smoke
  target, and the MPFR / Boost comparison harnesses are all opt-in.
  Use `-DBUILD_TESTING=ON` for the test suite (which also brings in
  `blas-multifloat`), `-DMULTIFLOATS_BUILD_BENCH=ON` for the
  microbenchmarks, `-DBUILD_MPFR_TESTS=ON` for the 3-way MPFR
  precision check, and `-DMULTIFLOATS_BUILD_BOOST_COMPARE=ON` for
  the `boost::multiprecision::cpp_double_double` comparison
  (fetches Boost ≥ 1.89 via FetchContent). See README "Build" for
  the full table. Consumers that previously relied on the
  default-ON `BUILD_TESTING` (via `include(CTest)`) or on the
  default-on-top-level `MULTIFLOATS_BUILD_BENCH` need to opt in
  explicitly.

### Added

- C23 `<math.h>` additions: `fmaximum`, `fminimum`, `fmaximum_num`,
  `fminimum_num` (C23 NaN-quiet/propagating min/max with signed-zero
  pinning), and `exp10` (10^x via TD-internal `exp2(x · log2(10))`,
  full DD precision — fuzz max_rel 4.2e-32, on the DD floor with
  `exp` / `exp2` / `log10`). Wired through the C ABI as `exp10dd`
  and the Fortran `dd_exp10_full` delegate. Closes the C99 + C11 +
  C17 `<math.h>` coverage and adds the C23 min/max + exp10 set.
- More C23 `<math.h>` additions: `fmaximum_mag` / `fminimum_mag` /
  `fmaximum_mag_num` / `fminimum_mag_num` (by-magnitude min/max with
  the same NaN + signed-zero rules as the canonical C23 min/max),
  `nextup` / `nextdown` (IEEE 754 next-toward-±inf), `roundeven`
  (ties-to-even rounding independent of the FE rounding mode),
  `llogb` (long-returning ilogb), `pown` (C23 spelling for the existing
  `powi` integer-power kernel — same body), and `rsqrt` (1/sqrt at full
  DD precision via Newton-Raphson with two_prod-captured residual:
  fuzz max_rel 9.6e-32, ~3× the DD floor). All new fuzz rows run on
  cpp_fuzz seed 42 1M iterations.
- C23 cancellation-safe exp/log companions: `exp2m1` (2^x − 1),
  `exp10m1` (10^x − 1), `log2p1` (log2(1+x)), `log10p1` (log10(1+x)).
  Each splits at |x| = 0.5 between the cancellation-free direct form
  (large |x|: `exp2(x) − 1`, `log2(1+x)` etc.) and the precision-safe
  composition over `expm1`/`log1p` (small |x|: `expm1(x · ln2)`,
  `log1p(x) · log2(e)` etc.). Fuzz max_rel 4.5–9.5e-32, on the DD
  floor with the underlying `expm1`/`log1p`. C ABI exports as
  `exp2m1dd`, `exp10m1dd`, `log2p1dd`, `log10p1dd`; Fortran delegates
  `dd_exp2m1_full` / `dd_exp10m1_full` / `dd_log2p1_full` /
  `dd_log10p1_full`. New `inv_ln10` constant in `dd_constants.hh`.

  Note: the fuzz oracles for `exp2m1` / `exp10m1` originally used
  `exp2q(x) − 1` / `powq(10, x) − 1` and reported ~1% rel-err. The
  bug was in libquadmath, not multifloats: `exp2q` / `powq` lose
  ~1% precision when `|x| ≲ 1e-30` because their result floor (one
  qp ulp ≈ 2e-34 around 1) drops below the dominant Taylor term
  `x · ln(base)`. Replaced with cancellation-free `expm1q(x · ln(base))`
  oracles that hold across the small-x range.
- C23 `powr(x, y)` (strict mathematical power, NaN for `x < 0` or
  `0^0` or `1^±inf`) and `rootn(x, n)` (n-th root with full odd /
  even / signed-zero / negative-x dispatch). `powr` forwards to `pow`
  inside the strict domain; `rootn` forwards to `pow(x, 1/n)` with
  appropriate sign handling for negative `x` with odd `n`. Fuzz:
  `powr` 1.77e-31 (matches `pow`), `rootn` 4.69e-32 (full DD).
- Final C23 `<math.h>` cluster: `compoundn(x, n)` (= (1+x)^n via
  cancellation-safe `exp(n · log1p(x))`), the round-to-int family
  `fromfp` / `ufromfp` / `fromfpx` / `ufromfpx` (all five C23 rounding
  modes — including `FE_TONEARESTFROMZERO` when defined — with
  `width`-based overflow detection that raises `FE_INVALID`; the `*x`
  variants additionally raise `FE_INEXACT` if rounding moved the value),
  and the IEEE 754 metadata cluster: `canonicalize` (identity for
  finite DD, sNaN→qNaN), `iseqsig` (= `==` since multifloats only emits
  qNaN), `totalorder` / `totalordermag` (lexicographic `(hi, lo)` key
  ordering with the standard IEEE 754 sign-magnitude key transform,
  matching `std::totalOrder<double>` on tie-broken hi limbs), and
  `getpayload` / `setpayload` / `setpayloadsig` (NaN payload extraction
  and injection over the leading limb's IEEE qNaN/sNaN encoding).
  Fuzz: `compoundn` 9.8e-31 (about 30× DD floor at n=10 large-x; bound
  by the DD-multiply error in `n · log1p(x)` — full DD requires TD-mul,
  matching `pow`'s amplification regime). All other entries are
  property tests, no max_rel column. With these, multifloats covers
  every C23 `<math.h>` operation that has a meaningful binding for a
  paired-double type. Narrowing arith (`fadd`/`dadd`/...) is the only
  category left out — it's about destination-precision rounding rules
  that don't apply to a non-IEEE-encoded DD type.
- `boost::multiprecision::cpp_double_double` precision and speed
  comparison harnesses (`boost_dd_fuzz`, `boost_dd_bench`) plus a
  `bjn_probe` regime sweep, gated behind
  `-DMULTIFLOATS_BUILD_BOOST_COMPARE=ON`. Documented in
  `doc/developer/BOOST_COMPARISON.md`.
- Worst-case input printer in both `cpp_fuzz` and `boost_dd_fuzz`
  precision reports — alongside `max_rel` / `mean_rel`, each op now
  prints the `(i1, i2, ref, got)` sample that produced its worst
  rel-err. Makes stochastic precision anomalies debuggable from a
  single run rather than requiring a custom probe rebuild.
- Fuzz coverage for `cbrt`, `fma_cxx`, `lerp`, `modulo`,
  `remainder`, `remquo`, `fpclassify`, `nextafter`, `nexttoward`,
  and `nan(tag)`.

### Fixed

- `multifloats::sqrt` Karp–Markstein refinement step now uses
  `two_prod(c, c)` (FMA-based exact scalar product) instead of a
  full DD multiply for the residual `x − c²`. ~2.2× faster, max_rel
  3.5e-32 vs 4.1e-32 prior.

## [0.3.4] — 2026-04-24

### Changed

- Bump CI action versions to the Node-24-native majors:
  `actions/checkout@v4` → `@v6`,
  `actions/upload-artifact@v4` → `@v7`,
  `actions/download-artifact@v4` → `@v8`.
  Supersedes the v0.3.3 `FORCE_JAVASCRIPT_ACTIONS_TO_NODE24` env opt-in,
  which is now redundant and removed. No workflow logic changes; the
  basic `name`/`path` inputs we use are stable across these majors.

## [0.3.3] — 2026-04-24

### Fixed

- Silence gfortran's `-Wlto-type-mismatch` on the Fortran ↔ C bind(c)
  boundary (≈1500 warnings per build). The Fortran bridge types
  `float64x2_t` / `complex64x2_t` are still layout-compatible with
  `multifloats::float64x2` / `std::complex<multifloats::float64x2>`
  (pinned by header static_asserts + verified by
  `precision_abi_equivalence` and `crosscheck_cpp_fortran`); only the
  type *names* differ, which gfortran's LTO type-checker flags.
  Scoped `-Wno-lto-type-mismatch` to GNU + LTO builds on the
  `multifloatsf` target.

### Changed

- CI / release workflows opt in to the Node.js 24 runtime
  (`FORCE_JAVASCRIPT_ACTIONS_TO_NODE24: true`) to silence the
  `actions/checkout@v4` / `actions/upload-artifact@v4` /
  `actions/download-artifact@v4` Node 20 deprecation warnings. Safe
  to drop after GitHub's 2026-06-02 force-default-to-Node-24
  transition.

## [0.3.2] — 2026-04-24

### Fixed

- Release-CI install failure on every non-GCC matrix entry (Intel
  oneAPI, LLVM Flang). The dual-variant `.f90` install in v0.3.0/0.3.1
  expected both `multifloats-quad.f90` and `multifloats-noquad.f90` to
  exist, but the non-GCC entries used `cmake --build --target
  multifloats --target multifloatsf`, which bypasses ALL-linked custom
  targets and only generated the variant the build host's REAL(16)
  probe had picked. `add_dependencies(multifloatsf
  multifloatsf_sources)` wires both fypp expansions as a side effect
  of building the library target.

## [0.3.1] — 2026-04-24

### Added

- **Dual-mode Fortran package distribution**: `find_package(multifloatsf)`
  now prefers a precompiled compiler-tagged archive + `.mod` when one
  matches the consumer's Fortran compiler (`multifloatsfTargets-<tag>.cmake`
  under `<prefix>/lib/cmake/multifloatsf/`), and falls back to the
  source-build path otherwise. Release tarballs now ship one tagged
  precompiled variant per build-matrix entry alongside the pre-expanded
  `.f90` source — consumers whose compiler exactly matches skip the
  module recompile entirely.
- `-DMULTIFLOATSF_INSTALL_PRECOMPILED_MOD=ON` wired into all release CI
  configure steps (`build-lto`, `build-lto-mac`) so the release artifact
  set carries per-compiler precompiled bundles.

### Changed

- `multifloatsfConfig.cmake` selector reworked from "always source" to
  "precompiled preferred, source fallback". The `@FC_DETECT_CODE@`
  placeholder in the template is now expanded at library-configure time
  from the `_FC_DETECT_CODE` snippet in `cmake/FortranCompiler.cmake`, so
  producer and consumer compute identical compiler tags.

## [0.3.0] — 2026-04-24

### Breaking

- **C++ type unification** (commit `6f1c472`): the parallel
  `float64x2_t` (C POD) and `multifloats::float64x2` (C++ class) types
  were collapsed into one `struct float64x2 { double limbs[2]; }` used
  by both languages. `_limbs` → `limbs`; `.hi` / `.lo` field accesses
  on the old C POD become `.limbs[0]` / `.limbs[1]`. Similarly
  `complex64x2_t` is gone — C sees `struct complex64x2 { float64x2 re, im; }`,
  C++ sees `using complex64x2 = std::complex<float64x2>;`. Fortran
  `bind(c)` interop types (`type dd_c`) switched from `hi, lo` fields
  to `limbs(2)`. Linker symbol set, calling convention, and on-disk
  layout are all unchanged; `MULTIFLOATS_ABI_VERSION` stays at 2.
- **C++ namespace move** (commit `6f1c472`): the public header no
  longer injects `float64x2` / `complex64x2` into the global namespace
  via `using multifloats::…`. External C++ consumers must spell the
  types as `multifloats::float64x2` / `multifloats::complex64x2`, or
  add their own `using multifloats::float64x2;` at TU scope. The
  extern "C" `*dd` prototypes now sit inside `namespace multifloats`
  — function calls resolve via ADL when the argument type is a
  `multifloats::float64x2` (common case, no user action) or via
  explicit qualification otherwise.
- **Fortran module distribution model** (commit `22ea804`): the
  default install no longer ships a compiler-tagged `.mod` + archive.
  Instead the pre-expanded `multifloats-quad.f90` and
  `multifloats-noquad.f90` sources are installed under
  `<prefix>/share/multifloatsf/src/` and a
  `multifloatsfConfig.cmake` lets consumers `find_package(multifloatsf)`
  + compile the module with their own Fortran compiler. Cross-compiler
  consumers are now viable (gfortran-13 library ↔ gfortran-15
  consumer, flang ↔ ifx, etc.). Precompiled `.mod` install is retained
  as an opt-in flag (`-DMULTIFLOATSF_INSTALL_PRECOMPILED_MOD=ON`) for
  distro packagers.

- **Fortran-surface prefix rename** (commit `44b3a64`, 2026-04-17): the
  remaining `mf_` / `cx_` / `MF_` tokens in the Fortran module were
  normalized to `dd_` / `cdd_` / `DD_` to match the already-renamed C
  ABI (`sindd`, `matmuldd_mm`, …). The type `complex128x2` was also
  renamed to `complex64x2` so both types share the "number of dp
  limbs" naming convention (`float64x2` = 2 dp limbs,
  `complex64x2` = two `float64x2` components).

  This breaks any caller that imported these by name. The two derived
  type names `float64x2` / `complex64x2` and the generic-intrinsic
  names (`sin`, `matmul`, `sum`, `+`, `=`, …) are unaffected, so code
  that uses only generics — the vast majority of user code — needs no
  changes. Only callers that reached for the specific module procedure
  or the public constants need to adapt.

  **Migration table (search/replace, word-boundary):**

  | Old                       | New                        |
  | ------------------------- | -------------------------- |
  | `mf_*`                    | `dd_*`                     |
  | `cx_*`                    | `cdd_*`                    |
  | `MF_*`                    | `DD_*`                     |
  | `complex128x2`            | `complex64x2`              |
  | `mf_real`                 | `dd_real`                  |
  | `mf_to_double`            | `dd_to_double`             |
  | `mf_set_fma_renorm_interval` | `dd_set_fma_renorm_interval` |
  | `MF_ZERO` / `MF_ONE` / `MF_TWO` / `MF_HALF` / `MF_EIGHT` | `DD_ZERO` / … |
  | `MF_SAFMIN` / `MF_SAFMAX` | `DD_SAFMIN` / `DD_SAFMAX`  |
  | `MF_TSML` / `MF_TBIG` / `MF_SSML` / `MF_SBIG` | `DD_TSML` / … |
  | `MF_RTMIN` / `MF_RTMAX`   | `DD_RTMIN` / `DD_RTMAX`    |
  | `MF_FMA_RENORM_INTERVAL`  | `DD_FMA_RENORM_INTERVAL`   |

  A single `sed -i -E 's/\b(mf_|cx_|MF_)/\1/g'` with the obvious
  replacements is sufficient for most code bases. The rename is a
  textual change only; kernel behavior is bit-identical.

### Added

- **Fortran source-distribution package** (commit `22ea804`):
  `cmake/multifloatsfConfig.cmake.in`, both `multifloats-{quad,noquad}.f90`
  variants, and `test/consumer-fortran/` + `scripts/check_consumer_fortran.sh`
  as a new `consumer_fortran_smoke` ctest driving install → configure →
  build → run of a find_package-based consumer.
- **Layout static_asserts** on `multifloats::float64x2` (commit
  `6f1c472`): `std::is_standard_layout_v` + `std::is_trivially_copyable_v`,
  replacing the pre-refactor tautological `sizeof(a)==sizeof(a)`
  boundary check.
- C++ I/O: `to_string(float64x2, int precision=32)` and
  `operator<<(std::ostream&, float64x2 const&)` (audit #5).
- Fortran `sincos` / `sinhcosh` generic subroutines delegating to
  `sincosdd` / `sinhcoshdd` (audit #6).
- Complex DD transcendentals `clog2dd`, `clog1pdd`, `cexpm1dd`,
  `csinpidd`, `ccospidd` (audit #7) and matching Fortran generics
  `log2`, `log10`, `log1p`, `expm1`, `sinpi`, `cospi`.
- Ten new regression tests spanning log2/log1p/expm1/cbrt edges
  (#13), C-ABI equivalence (#14), non-square matmul shapes (#15),
  complex branch cuts (#16), huge-argument trig (#17), a tolerance
  ratchet (#18), and fuzz seed-determinism (#19).
- Minimal Fortran / C / C++ example snippets in `README.md` (#24).
- `CHANGELOG.md` with migration guide (this file, audit #20).
- TOC + per-section provenance in `src/dd_constants.hh`, emitted by
  `scripts/gen_constants.py` (#22). Coefficient groups now carry
  explicit citations to their libquadmath source (erfq / atanq /
  asinq / lgammaq / j0q / j1q), mpmath, or in-house Taylor/Remez.
- Inline formula comments for erf, erfc, and bessel polynomial
  evaluation sites (#23).
- `test/test_common.hh` unifying `to_q` / `from_q` / `q_rel_err` /
  `qstr` test helpers across `test.cc` / `fuzz.cc` / `bench.cc`
  (#21).
- `bench/` harness with `run_benchmarks.py` and auto-generated
  `BENCHMARK.md`.

### Changed

- **Precision**: division preserves non-finite lo limb (audit #1);
  `atan2dd(±0,±0)` picks the quadrant from low limbs when both hi's
  are zero (#2); Bessel Miller recurrence start index uses a DD-scale
  threshold (1e32 + `k < 1000` cap) instead of the old dp threshold
  (#4).
- **Performance**: Estrin polynomial evaluation replaces Horner at 7
  hot sites; measured speedups 1.78–1.88× on sin/cos/exp/tan and
  1.83× on hyperbolic (#11). Precision stays under 1 DD ulp.
- **Matmul**: `DD_FMA_RENORM_INTERVAL` default of 8 is now documented
  with an empirical tuning table (#12). Periodic renormalization
  gives ~50× precision gain at k=65k for only 3–4% overhead over
  ri=0.
- **README**: new "Error handling" section documenting the strict
  NaN-in-NaN-out policy (no errno, no fenv, no exceptions) (#9) and
  a "Matmul API and GEMM relationship" section (#8).
- **Test naming**: ctest `NAME` fields prefixed by category
  (`precision_*`, `fuzz_*`) so `ctest -R precision_` selects one
  group at a time (#27).
- **Source layout**: `multifloats_math.cc` was split into 9 topical
  `.inc` files pulled into a single compiled TU, preserving all
  cross-kernel inlining without requiring `-flto` (#26).

### Fixed

- **`isinf(float64x2)`** now scans both limbs (commit `6f1c472`),
  matching `isnan` / `isfinite`. A non-canonical DD with finite `hi`
  and infinite `lo` (constructible via the C ABI) previously
  classified as not-finite, not-inf, not-nan.
- `catandd` imaginary part lost ~7 decimals when `|b|` is small and
  `|a|` moderate (num/den ≈ 1, cancellation in `0.25·log(num/den)`):
  max_rel dropped from 3.3e-25 to 9.5e-32, mean_rel from 4.4e-28 to
  1.2e-32. Now delegates to `catanhdd` via `catan(z) = −i·catanh(iz)`,
  inheriting the Kahan `log1p(4a/den)` form and the unit-circle
  `dd_x2y2m1` denominator. Bench cost: ~6% slower (0.0016 → 0.0017 s
  / 4096 ops).
- `casindd` used the textbook `−i·log(iz + sqrt(1 − z²))` which lost
  ~3 decimals near the real-axis branch cuts because `1 − z²` cancels
  catastrophically when `|Re z| ≈ 1`. Now delegates to `casinhdd` via
  `asin(z) = −i·asinh(iz)`, inheriting the libquadmath-ported 10-region
  branch schedule. max_rel on cdd_asin_re dropped from 7.5e-29 to
  4.0e-32, cdd_asin_im from 7.6e-29 to 4.2e-32 (≈1800× better worst
  case). `cacosdd` = π/2 − casin inherits the Im-part fix, so
  cdd_acos_im also improved from 7.6e-29 to 4.2e-32; cdd_acos_re is
  unchanged (bottlenecked by the π/2 subtraction, not casindd).
  Bench cost: none (0.0034 → 0.0033 s / 4096 ops, within noise).
  casinhdd's own signed-zero trailer reproduces the C99 G.6.2.2
  branch-cut sign fixup for `|Re z| > 1 ± 0` (#16.4 still covered).
- `cacosdd` real part lost up to ~6 decimals of relative precision
  when |z| > 1 with tiny Im — the π/2 − asin.re subtraction was capped
  at DD-absolute of π/2 (~1e-32), which inflated to ~1e-27 relative when
  the true output was ~1e-6 (e.g. z ≈ 26.6 − 4e-5 i, acos(z).re ≈
  1.67e-6 vs the reference). Now domain-splits: |z| ≤ 1 keeps the direct
  π/2 − asin form (no cancellation there); |z| > 1 routes through
  cacoshdd via `acos(z) = −i·acosh(z)` so Re(acos) = Im(acosh), putting
  the small output on a non-cancelling path. max_rel on cdd_acos_re
  dropped from 1.04e-28 to 3.65e-32 (≈2800× better worst case, both
  vs `cacosq` and vs 200-bit MPFR). cdd_acos_im stays at 4.2e-32.
  Bench cost: ~10% slower (0.0034 → 0.0037 s / 4096 ops) from the
  cacoshdd Kahan-form overhead on the |z| > 1 half of inputs. Branch-
  cut signs for `|x| > 1 ± 0` still pass via the Im-signbit-directed
  conj-reflection (test/test.cc:562-565 still green).
- `cacoshdd` real part had the mirror problem: when |z| < 1, acosh(z)
  lies near iπ/2 (acosh(0) = iπ/2 exactly), so Re(acosh) is small and
  Kahan's `2·log(sqrt((z+1)/2) + sqrt((z−1)/2))` capped Re at
  DD-absolute of π/2 / 2 ≈ 1e-32. At the fuzz worst z ≈ −2.4e-4 +
  2.5e-7 i the output .re ≈ 2.5e-7 gave ~6e-26 relative. Symmetric fix:
  domain-split on |z|². |z| < 1 now delegates to cacosdd via the mirror
  identity `acosh(z) = i · acos(z)` for Im(z) ≥ +0, or
  `conj(i · acos(conj z))` for Im(z) < 0 (incl. −0). Component-wise
  (Re acosh, Im acosh) = (−Im acos, ±Re acos), routing the small
  component onto the full-DD Im(acos) path; |z| ≥ 1 keeps Kahan's
  original form (stable near z ≈ 1). The cacos↔cacosh mutual-
  delegation cycle terminates: cacos only routes for |z| > 1, cacosh
  only for |z| < 1, so neither recurses back. max_rel on cdd_acosh_re
  dropped from 2.95e-28 to 4.19e-32 (≈7000× better worst case, both
  vs `cacoshq` and vs 200-bit MPFR). All six complex inverse
  transcendentals (asin/acos/atan/asinh/acosh/atanh) × (re/im) are
  now at full DD (~4e-32 max_rel). Bench cost: within noise (0.0036 →
  0.0035 s / 4096 ops median over 3 runs).
- `catanhdd(±1 + 0i)` returned NaN; now short-circuits at the
  branch-point singularity to `(copysign(inf, re), +0)` (#16.3).
- `casindd` / `cacosdd` lost the signed-zero imag-part sign because
  `2·(-0) = +0` in DD multiply; post-pass re-applies the input's sign
  to both limbs when they disagree (#16.4).
- `atan2_full` and `csqrtdd` used `x >= 0.0` which is `true` for
  `-0.0`; switched to `std::signbit` so `clog(x + -0i)` now returns
  the expected `-π` on the negative real axis (#16.1, #16.2).

### Removed

- Empty placeholder `src/dd_constants.f90.inc` (commit `c5fe91d`).
  The Fortran module materializes its named constants directly via
  the `DD_CONST` macro; the include file was a no-op left over from
  an earlier split.
- Scratch `work-gemini/` directory and unused `external/` samples
  (`erf.cpp`, `float64x2-sample.{cpp,hpp}`, `v3.12.1.tar.gz`) (#28).

## [0.1.0] — 2026-04-13

Initial tagged release. See the release workflow at
`.github/workflows/release.yml` for the build matrix (GCC 12–14,
LLVM Flang 19–21, Intel oneAPI 2024–2025). The tag predates the
Fortran-surface prefix rename: callers pinned to `v0.1.0` see the
old `mf_*` / `cx_*` names.
