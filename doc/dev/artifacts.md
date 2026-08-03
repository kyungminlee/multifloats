# Artifacts

What the build produces, what gets installed, and why the filenames carry the
tags they do. For the switches themselves see
[Configure](configure.md#cmake-options); for the commands see
[Build](build.md).

The short version: several builds of multifloats are meant to coexist under
one `--prefix`, so anything whose contents depend on the toolchain is named
after the axis that makes it incompatible. Everything below was read off an
actual install tree, not off the CMake source.

## The axes

| Axis | Switch | Default | Affects |
| ---- | ------ | ------- | ------- |
| LTO | `MULTIFLOATS_USE_LTO` | ON | Archive contents (compiler bytecode vs machine code) and therefore the archive and targets-file names. |
| Shared library | `MULTIFLOATS_BUILD_SHARED` | OFF | Adds `libmultifloats.so.<ABI>` next to the archive. |
| Precompiled Fortran module | `MULTIFLOATSF_INSTALL_PRECOMPILED_MOD` | OFF | Whether a `.mod` + tagged Fortran archive are installed at all. |
| Compiler identity | — | detected | The tag embedded in the names above. |

The four are independent; the tables below give each one's effect separately.

## Built targets

| Target | Kind | Built when |
| ------ | ---- | ---------- |
| `multifloats` | static | always |
| `multifloats_shared` | shared | `MULTIFLOATS_BUILD_SHARED=ON` |
| `multifloatsf` | static | always |

Test and benchmark executables are declared in `test/CMakeLists.txt`, are never
installed, and always land in the build root (`build/cpp_fuzz`, …) — see
[Test](test.md) and [Benchmark](benchmark.md).

## Installed names

| Artifact | LTO on | LTO off |
| -------- | ------ | ------- |
| C++ archive | `libmultifloats-lto-<cxx-tag>.a` | `libmultifloats-nolto.a` |
| C++ targets file | `multifloatsTargets-lto-<cxx-tag>.cmake` | `multifloatsTargets-nolto.cmake` |
| Fortran archive † | `libmultifloatsf-lto-<fc-tag>.a` | `libmultifloatsf-nolto-<fc-tag>.a` |
| Fortran targets file † | `multifloatsfTargets-lto-<fc-tag>.cmake` | `multifloatsfTargets-nolto-<fc-tag>.cmake` |

† only with `MULTIFLOATSF_INSTALL_PRECOMPILED_MOD=ON`.

The asymmetry in the C++ row is deliberate: the **non-LTO** C++ archive is
plain machine code, portable across compilers sharing a platform ABI, so it
needs no compiler tag — only the `-nolto` label that keeps it distinct from the
per-compiler LTO archives. A Fortran archive is never compiler-agnostic (its
`.mod` interface and module-mangled symbols are version-locked), so **both**
Fortran variants carry the compiler tag.

In a default build the Fortran archive is plain `libmultifloatsf.a`, untagged,
because nothing installs it — the default distribution model ships the
fypp-expanded `.f90` source instead, and the consumer compiles the module with
their own compiler (see [Build](build.md#the-generated-mod-note)).

Everything else is invariant across all four axes: the headers, both
`Config.cmake` / `ConfigVersion.cmake` pairs, the `.f90` + `.fypp` sources
under `share/multifloatsf/src/`, and the docs under `share/doc/multifloats/`.

## The three tags are three different things

| Tag | Example | Set by | Classifies by |
| --- | ------- | ------ | ------------- |
| `<cxx-tag>` | `gcc-15` | `MULTIFLOATS_CXX_TAG`, `cmake/CxxCompilerTag.cmake` | LTO **bytecode producer** |
| `<fc-tag>` | `gfortran-15` | `FORTRAN_COMPILER_TAG`, `cmake/FortranCompiler.cmake` | Fortran **front end** |
| `.mod` dir | `fmod/gfortran-mod16` | `FORTRAN_MOD_COMPAT_TAG`, same file | `.mod` **format version** |

`gcc-15` and `gfortran-15` are not two spellings of one fact, and the code
should not be "simplified" to use one: the bytecode tag merges front ends that
emit the same IR (LLVM Flang is tagged `clang-<major>`), whereas the front-end
tag must keep them apart (`flang-<major>`). Both CMake files carry the full
rationale.

The `.mod` directory is tagged by format version rather than compiler version
because GCC holds a `.mod` format across several majors — `gfortran-15` and
`gfortran-mod16` both describe the same compiler.

## Two builds, one prefix

A default (LTO) install and an `-DMULTIFLOATS_USE_LTO=OFF
-DMULTIFLOATS_BUILD_SHARED=ON -DMULTIFLOATSF_INSTALL_PRECOMPILED_MOD=ON`
install into the same prefix produce:

```
lib/libmultifloats-lto-gcc-15.a
lib/libmultifloats-nolto.a
lib/libmultifloats.so -> libmultifloats.so.2 -> libmultifloats.so.2.0.0
lib/libmultifloatsf-nolto-gfortran-15.a
lib/fmod/gfortran-mod16/multifloats.mod
lib/cmake/multifloats/multifloatsTargets-lto-gcc-15.cmake
lib/cmake/multifloats/multifloatsTargets-nolto.cmake
lib/cmake/multifloats/multifloatsConfig.cmake
lib/cmake/multifloatsf/multifloatsfTargets-nolto-gfortran-15.cmake
lib/cmake/multifloatsf/multifloatsfConfig.cmake
```

Nothing collides, and `find_package(multifloats)` still resolves. The one file
both installs write is `Config.cmake` — which is why it is generated
identically no matter which axes the build was configured with. It is a
selector, not a description of the build that produced it: it discovers which
tagged targets files are actually present and picks the best fit. If it varied
per build, whichever install ran last would win and could leave a prefix whose
Config cannot see its own archives.

The `.so` version suffix is the C **ABI** version
(`MULTIFLOATS_ABI_VERSION`, parsed from `include/multifloats/float64x2.h`),
not the release version from `VERSION` — the two move independently. See
[Release](release.md).
