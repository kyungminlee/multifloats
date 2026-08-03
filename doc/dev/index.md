# Developer docs

Internal documentation for people working *on* multifloats (not consumers of
it). The user-facing manual is in [`doc/user/`](../user/index.md).

## The workflow, end to end

| Step | Where |
| ---- | ----- |
| **Configure** | [`configure.md`](configure.md) — requirements, toolchain, the CMake options table, LTO / shared-library / dispatch flags. |
| **Build** | [`build.md`](build.md) — the compile/install steps, the codegen prerequisite, and the generated `.mod` distribution model. |
| **Codegen** | [`codegen.md`](codegen.md) — the mpmath constant generator and the fypp Fortran template, plus their drift-detection ctests. |
| **Test** | [`test.md`](test.md) — every ctest target, the MPFR 3-way oracle, and the checklist for validating a precision/speed change. |
| **Debug** | [`debugging.md`](debugging.md) — reproduce, isolate kernel-vs-reference, sanitizers, gdb on DD values, symbol/ABI failures. |
| **Benchmark** | [`benchmark.md`](benchmark.md) — the benchmark harness, how to run it, and the measured DD-vs-quad speedups ([`benchmark/results.md`](benchmark/results.md)). |
| **Release** | [`release.md`](release.md) — versioning, cutting a tag, what the release workflow does, artifacts, dry-runs. |

## Internals & reference

- [`artifacts.md`](artifacts.md) — what the build produces and installs: the
  four build axes, the archive/targets-file naming matrix, what the three
  compiler tags each classify, and how two builds share one prefix.
- [`architecture.md`](architecture.md) — internal design and module map: the
  load-bearing invariants, supported argument ranges, the verified precision
  envelope, designs measured and rejected, pitfalls, and code landmarks.
- [`triple-double.md`](triple-double.md) — the narrow triple-double path
  (`float64x3`, `exp_full_td`, `sincos_full_td`, the `cexpm1dd` regime split).
- [`math-gaps.md`](math-gaps.md) — unimplemented surface vs C23 `<math.h>` and
  Fortran intrinsics: candidates to implement later.
- [`boost-comparison.md`](boost-comparison.md) +
  [`boost-op-matrix.md`](boost-op-matrix.md) — correctness/perf reference
  against `boost::multiprecision::cpp_double_double`.
- [`naming-suggestion.md`](naming-suggestion.md) — the intended naming scheme
  for `fsrc/multifloats.fypp`.

## Conventions

- **C++ is the source of truth** for the numeric kernels; port Fortran to C++
  when a compiler blocks optimization.
- **Fixes land one-per-commit**, gated by the fuzz/bench deltas and the
  tolerance ratchets in `test/unit/test.cc` — see [`test.md`](test.md).

```{toctree}
:hidden:

configure
build
codegen
test
debugging
benchmark
release
artifacts
architecture
triple-double
math-gaps
boost-comparison
boost-op-matrix
naming-suggestion
```
