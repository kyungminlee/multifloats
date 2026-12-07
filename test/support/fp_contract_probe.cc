// Regression guard for the header's FP-contraction protection.
//
// float64x2's arithmetic operators are defined inline in the public header, so
// a consumer compiles the error-free transformations into its own translation
// units. Two of them are mul-then-add over inline code and therefore
// contractible into an FMA:
//
//   operator*:  p01 = one_prod(x, y);  p01 += p10;
//   operator/:  qlo = e00 + one_prod(q1, rhs.limbs[1]);
//
// Left alone, those fuse on any FMA-capable target — every AArch64 machine,
// and x86-64 under -march=native or -mfma — producing different low limbs
// than an unfused build. Accuracy is not the issue (both sit within ~2
// DD-eps); cross-ISA bit-identity is.
//
// multifloats puts no compile option on a consumer's command line, so the
// header has to prevent the fusion itself (MULTIFLOATS_FP_STRICT_BEGIN /
// MULTIFLOATS_NO_CONTRACT in float64x2.h).
//
// This binary hashes both limbs of a long DD multiply/divide run. The
// `fp_contract_pinned` ctest builds it twice, once plainly and once with
// contraction explicitly requested, and diffs the two hashes. If the header's
// protection is ever dropped, the contracted build diverges and the test
// fails.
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

// Inputs are assembled from bits, not computed: the probe's own arithmetic
// must not depend on the flags under test (a fast-math build would
// reassociate it), or the two builds would differ for reasons that have
// nothing to do with the header.
static double from_bits(uint64_t r, int exponent) {
  uint64_t bits = (r & 0x800fffffffffffffULL) |
                  ((uint64_t)(1023 + exponent) << 52);
  double d;
  std::memcpy(&d, &bits, sizeof(d));
  return d;
}

// A normalized DD: leading limb in [2^-30, 2^31), trailing limb at most a
// quarter ulp of it.
static float64x2 next_dd(uint64_t &s) {
  int e = (int)(mix(s) % 61) - 30;
  double hi = from_bits(mix(s), e);
  double lo = from_bits(mix(s), e - 55);
  return float64x2(hi, lo);
}

int main() {
  uint64_t s = 0x9e3779b97f4a7c15ULL;
  uint64_t h = 1469598103934665603ULL;  // FNV-1a offset basis
  for (int i = 0; i < 100000; ++i) {
    float64x2 a = next_dd(s), b = next_dd(s);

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
