/* K1: per-scene cloud mask + NDVI.
 *
 *   valid  = SCL in {4,5,6,7} (20 m, nearest) and B04 > 0 and B08 > 0
 *   rho    = max(DN + offset, 0)   (offset 0 for the Earth Search L2A DNs,
 *                                   which already have the baseline-04.00
 *                                   offset removed; decided per scene by
 *                                   data/fetch.py and read from offsets.i32)
 *   NDVI   = (rho8 - rho4) / (rho8 + rho4), NaN if invalid
 *
 * SCL classes 4..7 are contiguous, so validity is one unsigned compare:
 * (uint8)(s - 4) < 4. One SCL byte covers a 2 x 2 block of 10 m pixels.
 *
 * Variants:
 *   auto      one plain-C loop, left to the auto-vectorizer
 *   simd_div  explicit SIMD; mask row built first as 1.0f / NaN multipliers
 *   simd_rcp  as simd_div with reciprocal estimate + Newton steps
 *   i16       as auto, output int16 q = rne(float32(NDVI) * 1e4), 32767 =
 *             invalid; can write straight into the date-blocked stack layout
 */
#include <math.h>
#include <stdint.h>
#include <string.h>
#include "kernels.h"
#include "par.h"
#include "simd.h"

#define CHUNK 1024

typedef struct {
    const uint16_t *b04, *b08;
    const uint8_t *scl;
    float *out;
    int16_t *out16;
    size_t gstride;            /* i16: elements between 64-pixel groups */
    int H, W, dn_offset;
} k1_ctx;

static inline int scl_ok(uint8_t s) { return (uint8_t)(s - 4) < 4; }

/* plain C, one SCL byte per pixel pair: the shape both GCC and Clang
 * vectorize. Written with `restrict`; without it neither compiler vectorizes
 * this loop at all. */
static inline float ndvi1(uint16_t d4, uint16_t d8, int sok, float off) {
    float r = (float)d4 + off, n = (float)d8 + off;
    r = r > 0 ? r : 0;
    n = n > 0 ? n : 0;
    float v = (n - r) / (n + r);
    return (sok & (d4 != 0) & (d8 != 0)) ? v : NAN;
}

static void auto_rows(size_t lo, size_t hi, int tid, void *p) {
    k1_ctx *c = (k1_ctx *)p;
    (void)tid;
    const int W = c->W;
    const float off = (float)c->dn_offset;
    for (size_t i = lo; i < hi; i++) {
        const uint16_t *restrict b4 = c->b04 + i * W, *restrict b8 = c->b08 + i * W;
        const uint8_t *restrict s = c->scl + (i / 2) * (size_t)(W / 2);
        float *restrict o = c->out + i * W;
        for (int j2 = 0; j2 < W / 2; j2++) {
            int sok = scl_ok(s[j2]);
            o[2 * j2] = ndvi1(b4[2 * j2], b8[2 * j2], sok, off);
            o[2 * j2 + 1] = ndvi1(b4[2 * j2 + 1], b8[2 * j2 + 1], sok, off);
        }
    }
}

/* int16 NDVI: q = round-half-even(float32(NDVI) * 1e4). Adding and removing
 * 1.5 * 2^23 rounds to nearest even for |x| < 2^22 in plain float arithmetic,
 * so it vectorizes everywhere and matches numpy.rint on the same float32
 * product (needs -ffp-contract=off: an FMA would round the product away). */
#define EOK_RNE(x) (((x) + 12582912.0f) - 12582912.0f)
static inline int16_t ndvi1_q(uint16_t d4, uint16_t d8, int sok, float off) {
    float r = (float)d4 + off, n = (float)d8 + off;
    r = r > 0 ? r : 0;
    n = n > 0 ? n : 0;
    float den = n + r;
    float q = EOK_RNE((n - r) / den * 10000.0f);
    int ok = sok & (d4 != 0) & (d8 != 0) & (den > 0);
    return ok ? (int16_t)(int)q : (int16_t)32767;
}

/* rows -> 64-pixel groups; group g lands at out16 + g * gstride, so gstride
 * 64 is the plain image (any even W; a partial last group is written in
 * place) and gstride 64*T the date-blocked stack (W a multiple of 64) */
static void i16_rows(size_t lo, size_t hi, int tid, void *p) {
    k1_ctx *c = (k1_ctx *)p;
    (void)tid;
    const int W = c->W;
    const float off = (float)c->dn_offset;
    for (size_t i = lo; i < hi; i++) {
        const uint8_t *s = c->scl + (i / 2) * (size_t)(W / 2);
        if (c->gstride == 64 && W % 64) {             /* plain image, any even W */
            const uint16_t *restrict b4 = c->b04 + i * W, *restrict b8 = c->b08 + i * W;
            int16_t *restrict o = c->out16 + i * W;
            for (int j2 = 0; j2 < W / 2; j2++) {
                int sok = scl_ok(s[j2]);
                o[2 * j2] = ndvi1_q(b4[2 * j2], b8[2 * j2], sok, off);
                o[2 * j2 + 1] = ndvi1_q(b4[2 * j2 + 1], b8[2 * j2 + 1], sok, off);
            }
            continue;
        }
        for (int g = 0; g < W / 64; g++) {
            const uint16_t *restrict b4 = c->b04 + i * W + 64 * g, *restrict b8 = c->b08 + i * W + 64 * g;
            const uint8_t *restrict sg = s + 32 * g;
            int16_t *restrict o = c->out16 + (i * (size_t)(W / 64) + g) * c->gstride;
            for (int j2 = 0; j2 < 32; j2++) {
                int sok = scl_ok(sg[j2]);
                o[2 * j2] = ndvi1_q(b4[2 * j2], b8[2 * j2], sok, off);
                o[2 * j2 + 1] = ndvi1_q(b4[2 * j2 + 1], b8[2 * j2 + 1], sok, off);
            }
        }
    }
}

/* explicit SIMD: mask multipliers for a chunk, then vector arithmetic */
static void simd_rows(size_t lo, size_t hi, int tid, void *p, int use_rcp) {
    k1_ctx *c = (k1_ctx *)p;
    (void)tid;
    const int W = c->W;
    float mrow[CHUNK];
    const vf32 voff = vf32_set1((float)c->dn_offset), zero = vf32_set1(0.0f);
    for (size_t i = lo; i < hi; i++) {
        const uint16_t *restrict b4 = c->b04 + i * W, *restrict b8 = c->b08 + i * W;
        const uint8_t *restrict s = c->scl + (i / 2) * (size_t)(W / 2);
        float *restrict o = c->out + i * W;
        for (int j0 = 0; j0 < W; j0 += CHUNK) {
            int w = W - j0 < CHUNK ? W - j0 : CHUNK;     /* even: W is even */
            for (int k2 = 0; k2 < w / 2; k2++) {
                int j = j0 + 2 * k2, sok = scl_ok(s[j >> 1]);
                mrow[2 * k2] = (sok & (b4[j] != 0) & (b8[j] != 0)) ? 1.0f : NAN;
                mrow[2 * k2 + 1] = (sok & (b4[j + 1] != 0) & (b8[j + 1] != 0)) ? 1.0f : NAN;
            }
            int k = 0;
            for (; k + VF32_LANES <= w; k += VF32_LANES) {
                int j = j0 + k;
                vf32 r = vf32_max(vf32_add(vf32_from_u16(b4 + j), voff), zero);
                vf32 n = vf32_max(vf32_add(vf32_from_u16(b8 + j), voff), zero);
                vf32 num = vf32_sub(n, r), den = vf32_add(n, r);
                vf32 v = use_rcp ? vf32_mul(num, vf32_rcp_nr(den)) : vf32_div(num, den);
                vf32_store(o + j, vf32_mul(v, vf32_load(mrow + k)));
            }
            for (; k < w; k++) {                         /* tail */
                int j = j0 + k;
                float r = (float)b4[j] + c->dn_offset, n = (float)b8[j] + c->dn_offset;
                r = r > 0 ? r : 0;
                n = n > 0 ? n : 0;
                o[j] = (n - r) / (n + r) * mrow[k];
            }
        }
    }
}
static void simd_div_rows(size_t lo, size_t hi, int tid, void *p) { simd_rows(lo, hi, tid, p, 0); }
static void simd_rcp_rows(size_t lo, size_t hi, int tid, void *p) { simd_rows(lo, hi, tid, p, 1); }

int k1_ndvi(const char *variant, const uint16_t *b04, const uint16_t *b08, const uint8_t *scl,
            int dn_offset, int H, int W, float *out, int nt) {
    if (W % 2) return -3;                 /* pixel pairs share one SCL byte */
    k1_ctx c = {b04, b08, scl, out, NULL, 0, H, W, dn_offset};
    eok_range_fn fn;
    if (!strcmp(variant, "auto")) fn = auto_rows;
    else if (!strcmp(variant, "simd_div")) fn = simd_div_rows;
    else if (!strcmp(variant, "simd_rcp")) fn = simd_rcp_rows;
    else return -1;
    eok_parallel_for((size_t)H, nt, 2, fn, &c);
    return 0;
}

int k1_ndvi_i16(const uint16_t *b04, const uint16_t *b08, const uint8_t *scl, int dn_offset,
                int H, int W, int16_t *out, size_t gstride, int nt) {
    if (W % 2 || (gstride != 64 && W % 64)) return -3;
    k1_ctx c = {b04, b08, scl, NULL, out, gstride, H, W, dn_offset};
    eok_parallel_for((size_t)H, nt, 2, i16_rows, &c);
    return 0;
}
