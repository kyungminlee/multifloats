/* Smoke test for the installed multifloats package, consumed from C.
 * Exercises the three things a C-only link can get wrong:
 *   - the plain C ABI entry points (adddd — resolves inside the archive),
 *   - a transcendental that bottoms out in libm (sqrtdd → fma / sqrt), and
 *   - to_charsdd, whose translation unit pulls in the C++ runtime.
 * The printed values are stable to the final ULP so the driver script can
 * match them. */
#include <multifloats/float64x2.h>
#include <stdio.h>

int main(void) {
    float64x2 x = {1.0, 0.0};
    float64x2 y = {2.0, 0.0};
    /* z = 3.0 exactly. */
    float64x2 z = adddd(x, y);
    /* libm path. */
    float64x2 r = sqrtdd(y);
    /* pi/4 -> pi, then formatted through the C++-side to_chars. */
    float64x2 pi = muldd((float64x2){4.0, 0.0}, atandd(x));

    char buf[MULTIFLOATS_DD_CHARS_BUFSIZE];
    char *end = to_charsdd(pi, 30, buf, buf + sizeof buf);
    if (end == NULL) {
        fprintf(stderr, "to_charsdd: buffer too small\n");
        return 1;
    }

    printf("z      = %24.17e%24.17e\n", z.limbs[0], z.limbs[1]);
    printf("sqrt2  = %24.17e%24.17e\n", r.limbs[0], r.limbs[1]);
    printf("pi     = %.*s\n", (int)(end - buf), buf);
    printf("ok\n");
    return 0;
}
