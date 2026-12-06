# Installation

This page gets you from a fresh checkout to installed libraries you can link
against. For every build knob (tests, benchmarks, comparison harnesses, LTO,
shared library) see the contributor docs in
[`doc/dev/`](https://github.com/kyungminlee/multifloats/tree/main/doc/dev).

## Requirements

- CMake ≥ 3.27.
- A Fortran 2018 compiler with `REAL(KIND=16)` support and a C++17 compiler
  with `__float128` / libquadmath — GCC **12 or newer**; release binaries
  are built for GCC 12/13/14/15. On macOS this means Homebrew GCC 13/14/15
  (Apple Clang and Apple-shipped LLVM Flang are not sufficient).
- [`fypp`](https://fypp.readthedocs.io/) on `PATH` — the Fortran source is
  generated from `fsrc/multifloats.fypp` at configure time.

## Build the libraries

```sh
cmake -B build -S .
cmake --build build
```

A default build produces only the two installable libraries:

- **`libmultifloats-lto-<compiler>.a`** — the C / C++ kernels (LTO build,
  the default; the portable non-LTO build is `libmultifloats-nolto.a`). The
  API is header-only via `include/multifloats/float64x2.h`; this archive holds
  the out-of-line math bodies and the `extern "C"` `*dd` entry points.
- **`libmultifloatsf.a`** — the Fortran module library. A default install does
  not ship it: it installs the Fortran **source** instead, under
  `share/multifloatsf/src/`, and `find_package(multifloatsf)` compiles the
  module with your compiler. With
  `-DMULTIFLOATSF_INSTALL_PRECOMPILED_MOD=ON` the archive is installed as
  `libmultifloatsf-<lto|nolto>-<compiler>.a` — always compiler-tagged, since a
  Fortran `.mod` is version-locked.

Everything else — tests, benchmarks, MPFR / Boost comparison harnesses — is
opt-in and is **not** pulled into a default consumer build.

## Link against multifloats

Both libraries are exported as CMake packages. Prefer
`find_package(multifloats)` / `find_package(multifloatsf)` over hard-coded
`-l` flags so the compiler-tagged archive name is resolved automatically:

```cmake
find_package(multifloats REQUIRED)   # C / C++
find_package(multifloatsf REQUIRED)  # Fortran
target_link_libraries(app PRIVATE multifloats::multifloats)
```

### Enabled languages

Enable only the languages your own sources are written in. A project that
uses nothing but the C ABI needs `project(app LANGUAGES C)`, and one that uses
nothing but the Fortran module needs `project(app LANGUAGES Fortran)` — you do
not have to enable `CXX` to consume a package whose implementation happens to
be C++.

The compiled library needs libm and nothing else: it does not reference the
C++ runtime library (libstdc++ / libc++) or the shared GCC runtime
(`libgcc_s`). `multifloats::multifloats` carries libm in its link interface,
so a C or Fortran program links cleanly through its own compiler driver. Both
single-language shapes are pinned by
[`test/integration/consumer-c`](https://github.com/kyungminlee/multifloats/tree/main/test/integration/consumer-c)
and
[`consumer-fortran`](https://github.com/kyungminlee/multifloats/tree/main/test/integration/consumer-fortran).

One thing does follow from the toolchain: an LTO install ships a
compiler-tagged archive, and `find_package` matches that tag against whichever
of `CXX` / `C` / `Fortran` your project enables. Build the consumer with the
same toolchain version that built the library, or install the portable non-LTO
build (`-DMULTIFLOATS_USE_LTO=OFF`) as a fallback.

For a direct compile, link the archive by name:

```sh
c++ -std=c++17 main.cc -lmultifloats
```

From C or Fortran, add libm by hand — the CMake package does it for you, a
raw command line cannot:

```sh
cc main.c -lmultifloats -lm
```

Next: [Usage](usage.md) walks through a first program in each language.
