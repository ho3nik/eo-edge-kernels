/* Checks the over-full share and the frame-offset break share of physmap.h on
 * frame maps with known answers (DESIGN §2f).
 *
 *   cc -O2 -D_GNU_SOURCE -o physmap_check tests/physmap_check.c && ./physmap_check
 *
 * Geometry of the A76 L2: 1024 sets of 64-byte lines, 8 ways, so 16 page
 * colors at 4 KiB pages. Planes are 2 MiB (512 pages) apart. */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "../src/physmap.h"

#define PPP 512UL
static int fails;

static void expect(const char *what, double got, double want, double tol) {
    int ok = fabs(got - want) <= tol;
    printf("%s %-58s got %.4f want %.4f\n", ok ? "ok  " : "FAIL", what, got, want);
    fails += !ok;
}

int main(void) {
    if (sysconf(_SC_PAGESIZE) != 4096) { printf("skip: page size is not 4 KiB\n"); return 0; }
    const size_t k = 47, stripes = 2, plane = PPP * 4096, npg = stripes * k * PPP + 64;
    uint64_t *m = malloc(npg * 8);
    const char *buf = (const char *)(uintptr_t)(1UL << 30);       /* page aligned; only its page number is used */
    uint64_t x = 88172645463325252ULL;

    /* frames follow virtual pages with one constant offset: every plane in the
     * same color at every offset, so all 47 > 8 lines share a set */
    for (size_t i = 0; i < npg; i++) m[i] = 1000003 * 16 + i;
    double per[2];
    expect("constant offset, pow2: every line over-full", eok_overfull(m, npg, buf, k, plane, plane, stripes, 1024, 8, per), 1, 1e-12);
    expect("constant offset, pow2: second stripe", per[1], 1, 1e-12);
    expect("constant offset, 16 planes, 16 ways: none over-full", eok_overfull(m, npg, buf, 16, plane, plane, 1, 1024, 16, NULL), 0, 1e-12);
    /* the 37-line pad gives the 47 planes 47 different line offsets in a page:
     * no two share a set */
    expect("constant offset, pad 37: none over-full", eok_overfull(m, npg, buf, k, plane + 37 * 64, plane, 1, 1024, 8, NULL), 0, 1e-12);
    expect("constant offset: no break in the frame offset", eok_dshare(m, npg, buf, 16), 0, 1e-12);

    /* frames whose color is plane index mod 16: 47 planes spread 3/3/3.../2 over
     * 16 colors, so no set holds more than 3 lines */
    for (size_t i = 0; i < npg; i++) { size_t plane_i = (i / PPP) % k; m[i] = 16 * (100000 + i) + plane_i % 16; }
    expect("colors by plane index: none over-full", eok_overfull(m, npg, buf, k, plane, plane, stripes, 1024, 8, NULL), 0, 1e-12);

    /* m planes of 47 share color 0, the rest spread over the other 15: m > 8
     * puts exactly m of 47 planes in an over-full set */
    for (int mm = 6; mm <= 24; mm += 6) {
        for (size_t i = 0; i < npg; i++) {
            size_t pi = (i / PPP) % k, j = i % PPP, c0 = j % 16;
            size_t col = pi < (size_t)mm ? c0 : (c0 + 1 + (pi - (size_t)mm) % 15) % 16;
            m[i] = 16 * (200000 + i) + col;
        }
        char what[96];
        snprintf(what, sizeof what, "graded m = %d: share m/47 if m > 8, else 0", mm);
        expect(what, eok_overfull(m, npg, buf, k, plane, plane, 1, 1024, 8, NULL), mm > 8 ? (double)mm / 47 : 0, 1e-12);
    }

    /* random frames: Binomial(47, 1/16) per color; the share of planes in a
     * color with 9 or more is about 0.4% */
    for (size_t i = 0; i < npg; i++) { x ^= x << 13; x ^= x >> 7; x ^= x << 17; m[i] = 1 + (x >> 20); }
    /* expected share: a plane is over-full when 8 or more of the other 46
     * planes share its color, P(Bin(46, 1/16) >= 8) */
    double cum = 0, p = 1.0 / 16;
    for (int j = 8; j <= 46; j++) {
        double c = lgamma(47) - lgamma(j + 1) - lgamma(47 - j);
        cum += exp(c + j * log(p) + (46 - j) * log(1 - p));
    }
    const double sh = eok_overfull(m, npg, buf, k, plane, plane, stripes, 1024, 8, NULL);
    expect("random frames, pow2: binomial tail", sh, cum, 0.002);
    expect("random frames: frame offset breaks at almost every page", eok_dshare(m, npg, buf, 16), 15.0 / 16, 0.01);

    /* a missing frame is reported, not guessed */
    m[5] = 0;
    expect("missing frame gives -1", eok_overfull(m, npg, buf, k, plane, plane, 1, 1024, 8, NULL), -1, 0);
    free(m);
    printf("%s\n", fails ? "FAILED" : "all passed");
    return fails != 0;
}
