// Regression guard for the FP-contraction contract (MULTIFLOATS_PIN_FP_SEMANTICS).
//
// float64x2's arithmetic operators are defined inline in the public header, so
// a consumer compiles the error-free transformations into its own translation
// units. Two of them are mul-then-add over inline code and therefore
// contractible into an FMA:
//
//   operator*:  p01 = one_prod(x, y);  p01 += p10;
//   operator/:  qlo = e00 + one_prod(q1, rhs.limbs[1]);
//
// Under the compiler default (-ffp-contract=fast) those fuse on any
// FMA-capable target — every AArch64 machine, and x86-64 under -march=native
// or -mfma — producing different low limbs than a pinned build. Accuracy is
// not the issue (both settings sit within ~2 DD-eps); cross-ISA bit-identity
// is.
//
// This binary hashes both limbs of a long DD multiply/divide run. The
// `fp_contract_pinned` ctest builds it twice, once plainly and once with
// contraction explicitly requested, and diffs the two hashes. The strict-FP
// options that multifloats attaches PUBLIC-ly land after the target's own
// options on the command line, so a pinned build must produce the same hash
// either way. If the pinning is ever narrowed back to PRIVATE or dropped, the
// contracted build diverges and the test fails.
#include "multifloats.h"

#include <cstdint>
#include <cstdio>
#include <cstring>

using multifloats::float64x2;

static uint64_t mix(uint64_t &s) {
  s ^= s << 13;
  s ^= s >> 7;
  s ^= s << 17;
  return s;
}

int main() {
  uint64_t s = 0x9e3779b97f4a7c15ULL;
  uint64_t h = 1469598103934665603ULL;  // FNV-1a offset basis
  for (int i = 0; i < 100000; ++i) {
    double a0 = (double)(int64_t)mix(s) * 1e-18;
    double a1 = a0 * 1e-17 * (double)(int64_t)mix(s) * 1e-18;
    double b0 = (double)(int64_t)mix(s) * 1e-18;
    double b1 = b0 * 1e-17 * (double)(int64_t)mix(s) * 1e-18;
    float64x2 a(a0, a1), b(b0, b1);

    float64x2 prod = a * b;
    float64x2 quot = a / b;
    double lanes[4] = {prod.limbs[0], prod.limbs[1], quot.limbs[0],
                       quot.limbs[1]};
    for (double lane : lanes) {
      uint64_t bits;
      std::memcpy(&bits, &lane, sizeof(bits));
      h ^= bits;
      h *= 1099511628211ULL;
    }
  }
  std::printf("fp-contract probe hash = %016llx\n", (unsigned long long)h);
  return 0;
}
