/* K2: per-pixel temporal median of valid NDVI over T scenes.
 *
 * Output = numpy.nanmedian: mean of the two middle values for even counts,
 * NaN when no scene is valid.
 *
 * Pixel-major input [P][T] (each pixel's time series contiguous):
 *   pm_qsort       compact valid values, qsort
 *   pm_insertion   compact, insertion sort
 *   pm_select      compact, Hoare/Wirth quickselect for the lower middle,
 *                  min of the upper partition for the upper middle
 * Date-major input [T][P] (one image per scene, as delivered):
 *   dm_net_auto    the median network applied to a block of 64 pixels held in
 *                  a small L1 array, comparator table in a loop; plain C left
 *                  to the auto-vectorizer
 *   dm_net_simd    the same network in straight-line code on VF32_LANES pixels
 *                  per block, so the compiler can keep wires in registers
 *   dm_net_i16     as dm_net_simd on int16 NDVI*1e4: twice the lanes
 * Fused (raw B04/B08/SCL stack in, median out; no per-scene NDVI in memory):
 *   fused_f32, fused_i16
 *
 * Invalid values become +inf (float) or 32767 (int16) sentinels, so they sort
 * to the top and the median rank of each lane is chosen from its valid count.
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "kernels.h"
#include "network.h"
#include "par.h"
#include "simd.h"

#define SENT16 ((int16_t)32767)
#define INFF (__builtin_inff())

/* ------------------------------------------------------------------------ */
/* pixel-major baselines                                                     */
/* ------------------------------------------------------------------------ */
static int cmp_f(const void *a, const void *b) {
    float x = *(const float *)a, y = *(const float *)b;
    return (x > y) - (x < y);
}

static inline int compact(const float *x, int T, float *buf) {
    int k = 0;
    for (int t = 0; t < T; t++) {
        float v = x[t];
        if (v == v) buf[k++] = v;
    }
    return k;
}

static inline float med_sorted(const float *b, int k) {
    if (!k) return NAN;
    return 0.5f * (b[(k - 1) / 2] + b[k / 2]);
}

/* Wirth's selection: on return a[k] is the k-th smallest, a[0..k-1] <= a[k]
 * <= a[k+1..n-1]. */
static float wirth(float *a, int n, int k) {
    int l = 0, m = n - 1;
    while (l < m) {
        float x = a[k];
        int i = l, j = m;
        do {
            while (a[i] < x) i++;
            while (x < a[j]) j--;
            if (i <= j) { float t = a[i]; a[i] = a[j]; a[j] = t; i++; j--; }
        } while (i <= j);
        if (j < k) l = i;
        if (k < i) m = j;
    }
    return a[k];
}

typedef struct {
    const float *x;        /* pm: [P][T]; dm: [T][P] */
    const int16_t *x16;    /* dm int16: [T][P] */
    const uint16_t *b04, *b08;
    const uint8_t *scl;
    const int *off;
    float *out;
    size_t P;
    int T, H, W, mode;
} k2_ctx;

static void pm_rows(size_t lo, size_t hi, int tid, void *p) {
    k2_ctx *c = (k2_ctx *)p;
    (void)tid;
    float buf[256];
    const int T = c->T;
    for (size_t i = lo; i < hi; i++) {
        int k = compact(c->x + i * T, T, buf);
        float r;
        if (c->mode == 0) {
            qsort(buf, (size_t)k, sizeof(float), cmp_f);
            r = med_sorted(buf, k);
        } else if (c->mode == 1) {
            for (int a = 1; a < k; a++) {
                float v = buf[a];
                int b = a - 1;
                while (b >= 0 && buf[b] > v) { buf[b + 1] = buf[b]; b--; }
                buf[b + 1] = v;
            }
            r = med_sorted(buf, k);
        } else {
            if (!k) r = NAN;
            else {
                int lo_r = (k - 1) / 2, hi_r = k / 2;
                float a = wirth(buf, k, lo_r), b = a;
                if (hi_r != lo_r) {
                    b = buf[lo_r + 1];
                    for (int q = lo_r + 2; q < k; q++) b = buf[q] < b ? buf[q] : b;
                }
                r = 0.5f * (a + b);
            }
        }
        c->out[i] = r;
    }
}

/* ------------------------------------------------------------------------ */
/* date-major network: table-driven, auto-vectorized                         */
/* ------------------------------------------------------------------------ */
#define AB 64                                   /* pixels per block */
static void dm_auto_blocks(size_t lo, size_t hi, int tid, void *p) {
    k2_ctx *c = (k2_ctx *)p;
    (void)tid;
    const size_t P = c->P;
    float w[NET_T][AB];
    int k[AB];
    for (size_t p0 = lo; p0 < hi; p0 += AB) {
        int n = (int)(hi - p0 < AB ? hi - p0 : AB);
        for (int l = 0; l < AB; l++) k[l] = 0;
        for (int t = 0; t < NET_T; t++) {
            const float *x = c->x + (size_t)t * P + p0;
            for (int l = 0; l < AB; l++) {
                float v = l < n ? x[l] : NAN;
                int ok = v == v;
                w[t][l] = ok ? v : INFF;
                k[l] += ok;
            }
        }
        for (int q = 0; q < NET_LEN; q++) {
            float *a = w[NET[q][0]], *b = w[NET[q][1]];
            for (int l = 0; l < AB; l++) {
                float x = a[l], y = b[l];
                a[l] = x < y ? x : y;
                b[l] = x < y ? y : x;
            }
        }
        for (int l = 0; l < n; l++) {
            int kk = k[l];
            c->out[p0 + l] = kk ? 0.5f * (w[NET_OUT[(kk - 1) / 2]][l] + w[NET_OUT[kk / 2]][l]) : NAN;
        }
    }
}

/* ------------------------------------------------------------------------ */
/* date-major network: straight-line SIMD, wires in registers where possible */
/* ------------------------------------------------------------------------ */
#define CMPF(i, j) { vf32 a_ = w[i], b_ = w[j]; w[i] = vf32_min(a_, b_); w[j] = vf32_max(a_, b_); }
#define CMPI(i, j) { vi16 a_ = w[i], b_ = w[j]; w[i] = vi16_min(a_, b_); w[j] = vi16_max(a_, b_); }

static inline void select_f32(vf32 *w, vk32 kv, float *out, int n) {
    float s[NET_R + 1][VF32_LANES];
    int32_t k[VF32_LANES];
    for (int r = 0; r <= NET_R; r++) vf32_store(s[r], w[NET_OUT[r]]);
    vk32_store(k, kv);
    for (int l = 0; l < n; l++)
        out[l] = k[l] ? 0.5f * (s[(k[l] - 1) / 2][l] + s[k[l] / 2][l]) : NAN;
}

static inline void select_i16(vi16 *w, vk16 kv, float *out, int n) {
    int16_t s[NET_R + 1][VI16_LANES], k[VI16_LANES];
    for (int r = 0; r <= NET_R; r++) vi16_store(s[r], w[NET_OUT[r]]);
    vk16_store(k, kv);
    for (int l = 0; l < n; l++)
        out[l] = k[l] ? ((float)((int)s[(k[l] - 1) / 2][l] + (int)s[k[l] / 2][l]) * 0.5f) / 10000.0f
                      : NAN;
}

static void dm_simd_blocks(size_t lo, size_t hi, int tid, void *p) {
    k2_ctx *c = (k2_ctx *)p;
    (void)tid;
    const size_t P = c->P, L = VF32_LANES;
    const vf32 inf = vf32_set1(INFF);
    float tail[NET_T][VF32_LANES];
    for (size_t p0 = lo; p0 < hi; p0 += L) {
        int n = (int)(hi - p0 < L ? hi - p0 : L);
        vf32 w[NET_T];
        vk32 kv = vk32_zero();
        for (int t = 0; t < NET_T; t++) {
            const float *x = c->x + (size_t)t * P + p0;
            vf32 v;
            if (n == (int)L) v = vf32_load(x);
            else {
                for (int l = 0; l < (int)L; l++) tail[t][l] = l < n ? x[l] : NAN;
                v = vf32_load(tail[t]);
            }
            v = vf32_nan_to_inf(v);
            kv = vk32_count_lt(kv, v, inf);
            w[t] = v;
        }
        NET_UNROLLED(CMPF)
        select_f32(w, kv, c->out + p0, n);
    }
}

static void dm_i16_blocks(size_t lo, size_t hi, int tid, void *p) {
    k2_ctx *c = (k2_ctx *)p;
    (void)tid;
    const size_t P = c->P, L = VI16_LANES;
    const vi16 sent = vi16_set1(SENT16);
    int16_t tail[VI16_LANES];
    for (size_t p0 = lo; p0 < hi; p0 += L) {
        int n = (int)(hi - p0 < L ? hi - p0 : L);
        vi16 w[NET_T];
        vk16 kv = vk16_zero();
        for (int t = 0; t < NET_T; t++) {
            const int16_t *x = c->x16 + (size_t)t * P + p0;
            vi16 v;
            if (n == (int)L) v = vi16_load(x);
            else {
                for (int l = 0; l < (int)L; l++) tail[l] = l < n ? x[l] : SENT16;
                v = vi16_load(tail);
            }
            kv = vk16_count_lt(kv, v, sent);
            w[t] = v;
        }
        NET_UNROLLED(CMPI)
        select_i16(w, kv, c->out + p0, n);
    }
}

/* ------------------------------------------------------------------------ */
/* fused: raw stack -> mask + NDVI in registers -> network -> median         */
/* ------------------------------------------------------------------------ */
static inline int scl_ok(uint8_t s) { return (uint8_t)(s - 4) < 4; }

/* Per row: build each scene's validity multipliers (1.0f / NaN) for the row
 * in a T x W buffer (385 KB at T=47, W=2048: L2-resident, never DRAM), with a
 * plain loop the compiler vectorizes; then run SIMD blocks along the row. */
static void build_masks(const k2_ctx *c, size_t i, float *m) {
    const size_t P = c->P;
    const int W = c->W;
    for (int t = 0; t < NET_T; t++) {
        const uint16_t *b4 = c->b04 + (size_t)t * P + i * W, *b8 = c->b08 + (size_t)t * P + i * W;
        const uint8_t *s = c->scl + (size_t)t * (P / 4) + (i / 2) * (size_t)(W / 2);
        float *mt = m + (size_t)t * W;
        for (int j = 0; j < W; j++) {
            int ok = scl_ok(s[j >> 1]) & (b4[j] != 0) & (b8[j] != 0);
            mt[j] = ok ? 1.0f : NAN;
        }
    }
}

static inline vf32 ndvi_at(const k2_ctx *c, int t, size_t i, int j, const float *m) {
    const size_t P = c->P;
    const size_t q = (size_t)t * P + i * (size_t)c->W + j;
    const vf32 off = vf32_set1((float)c->off[t]), zero = vf32_set1(0.0f);
    vf32 r = vf32_max(vf32_add(vf32_from_u16(c->b04 + q), off), zero);
    vf32 n = vf32_max(vf32_add(vf32_from_u16(c->b08 + q), off), zero);
    vf32 v = vf32_div(vf32_sub(n, r), vf32_add(n, r));
    return vf32_mul(v, vf32_load(m + (size_t)t * c->W + j));
}

static void fused_f32_rows(size_t lo, size_t hi, int tid, void *p) {
    k2_ctx *c = (k2_ctx *)p;
    (void)tid;
    const int W = c->W, L = VF32_LANES;
    const vf32 inf = vf32_set1(INFF);
    float *m = malloc(sizeof(float) * (size_t)NET_T * W);
    for (size_t i = lo; i < hi; i++) {
        build_masks(c, i, m);
        for (int j = 0; j < W; j += L) {
            vf32 w[NET_T];
            vk32 kv = vk32_zero();
            for (int t = 0; t < NET_T; t++) {
                vf32 v = vf32_nan_to_inf(ndvi_at(c, t, i, j, m));
                kv = vk32_count_lt(kv, v, inf);
                w[t] = v;
            }
            NET_UNROLLED(CMPF)
            select_f32(w, kv, c->out + i * (size_t)W + j, L);
        }
    }
    free(m);
}

#if VI16_LANES == 2 * VF32_LANES
static void fused_i16_rows(size_t lo, size_t hi, int tid, void *p) {
    k2_ctx *c = (k2_ctx *)p;
    (void)tid;
    const int W = c->W, L = VI16_LANES, H2 = VF32_LANES;
    const vi16 sent = vi16_set1(SENT16);
    const vf32 four = vf32_set1(4.0f), q = vf32_set1(10000.0f);
    float *m = malloc(sizeof(float) * (size_t)NET_T * W);
    for (size_t i = lo; i < hi; i++) {
        build_masks(c, i, m);
        for (int j = 0; j < W; j += L) {
            vi16 w[NET_T];
            vk16 kv = vk16_zero();
            for (int t = 0; t < NET_T; t++) {
                /* invalid -> +inf -> clamp 4.0 -> 40000 -> saturates to 32767 */
                vf32 a = vf32_min(vf32_nan_to_inf(ndvi_at(c, t, i, j, m)), four);
                vf32 b = vf32_min(vf32_nan_to_inf(ndvi_at(c, t, i, j + H2, m)), four);
                vi16 v = vi16_from_f32x2(vf32_mul(a, q), vf32_mul(b, q));
                kv = vk16_count_lt(kv, v, sent);
                w[t] = v;
            }
            NET_UNROLLED(CMPI)
            select_i16(w, kv, c->out + i * (size_t)W + j, L);
        }
    }
    free(m);
}
#endif

/* ------------------------------------------------------------------------ */
int k2_median_pm(const char *variant, const float *pm, int T, size_t P, float *out, int nt) {
    if (T > 256) return -2;
    k2_ctx c;
    memset(&c, 0, sizeof c);
    c.x = pm; c.T = T; c.P = P; c.out = out;
    if (!strcmp(variant, "pm_qsort")) c.mode = 0;
    else if (!strcmp(variant, "pm_insertion")) c.mode = 1;
    else if (!strcmp(variant, "pm_select")) c.mode = 2;
    else return -1;
    eok_parallel_for(P, nt, 64, pm_rows, &c);
    return 0;
}

int k2_median_dm(const char *variant, const float *dm, int T, size_t P, float *out, int nt) {
    if (T != NET_T) return -2;
    k2_ctx c;
    memset(&c, 0, sizeof c);
    c.x = dm; c.T = T; c.P = P; c.out = out;
    if (!strcmp(variant, "dm_net_auto")) eok_parallel_for(P, nt, AB, dm_auto_blocks, &c);
    else if (!strcmp(variant, "dm_net_simd")) eok_parallel_for(P, nt, 64, dm_simd_blocks, &c);
    else return -1;
    return 0;
}

int k2_median_dm_i16(const int16_t *dm, int T, size_t P, float *out, int nt) {
    if (T != NET_T) return -2;
    k2_ctx c;
    memset(&c, 0, sizeof c);
    c.x16 = dm; c.T = T; c.P = P; c.out = out;
    eok_parallel_for(P, nt, 64, dm_i16_blocks, &c);
    return 0;
}

int k2_median_fused(const char *variant, const uint16_t *b04, const uint16_t *b08,
                    const uint8_t *scl, const int *dn_offset, int T, int H, int W,
                    float *out, int nt) {
    if (T != NET_T) return -2;
    k2_ctx c;
    memset(&c, 0, sizeof c);
    c.b04 = b04; c.b08 = b08; c.scl = scl; c.off = dn_offset;
    c.T = T; c.H = H; c.W = W; c.P = (size_t)H * W; c.out = out;
    if (W % VI16_LANES || H % 2) return -3;   /* rows hold whole SIMD blocks */
    if (!strcmp(variant, "fused_f32")) eok_parallel_for((size_t)H, nt, 2, fused_f32_rows, &c);
#if VI16_LANES == 2 * VF32_LANES
    else if (!strcmp(variant, "fused_i16")) eok_parallel_for((size_t)H, nt, 2, fused_i16_rows, &c);
#endif
    else return -1;
    return 0;
}

int k2_network_T(void) { return NET_T; }
int k2_network_len(void) { return NET_LEN; }
