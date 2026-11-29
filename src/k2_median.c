/* K2: per-pixel temporal median of valid NDVI over T scenes.
 *
 * Output = numpy.nanmedian: mean of the two middle values for even counts,
 * NaN when no scene is valid.
 *
 * Work is split into groups of 64 pixels. A group kernel reads, for each of
 * the T dates, 64 consecutive elements at base + t * tstride, so one code path
 * serves every layout of the study (see k2_stack in kernels.h):
 *   pow2   date-major, plane pitch = P (a power of two at the study size)
 *   pad    date-major, pitch = P + 37 cache lines
 *   pad+pf the same with software prefetch `pf` groups ahead
 *   blk    date-blocked [P/64][T][64]: each group is one contiguous record
 *   copyin date-major, 4 groups of all dates copied into an L1 buffer first
 *
 * Group kernels:
 *   qs_branchy, qs_branchless, net_scalar   in k2_scalar.c (no vectorization)
 *   net_f32      the median network, straight-line SIMD over VF32_LANES pixels
 *   net_i16      the same on int16 NDVI*1e4: twice the lanes
 *   net_f32_i16  the float network reading the int16 stack, converting in
 *                registers: same bytes as net_i16, half the lanes (RQ4b)
 * Fused (raw B04/B08/SCL in, median out, no NDVI stack in memory):
 *   fused_f32, fused_i16, on date-major planes or blocked records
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
#define G 64
#define PF(a) __builtin_prefetch((const void *)(a), 0, 3)

typedef void (*k2_gfn)(const void *base, size_t ts, int T, size_t gid, float *out);

/* scalar group kernels (k2_scalar.c) */
void k2s_qs_wirth(const void *b, size_t ts, int T, size_t gid, float *out);
void k2s_qs_branchy(const void *b, size_t ts, int T, size_t gid, float *out);
void k2s_qs_branchless(const void *b, size_t ts, int T, size_t gid, float *out);
void k2s_net_scalar(const void *b, size_t ts, int T, size_t gid, float *out);

/* ------------------------------------------------------------------------ */
/* SIMD network group kernels                                                */
/* ------------------------------------------------------------------------ */
#define CMPF(i, j) { vf32 a_ = w[i], b_ = w[j]; w[i] = vf32_min(a_, b_); w[j] = vf32_max(a_, b_); }
#define CMPI(i, j) { vi16 a_ = w[i], b_ = w[j]; w[i] = vi16_min(a_, b_); w[j] = vi16_max(a_, b_); }

static inline void select_f32(vf32 *w, vk32 kv, float *out) {
    float s[NET_R + 1][VF32_LANES];
    int32_t k[VF32_LANES];
    for (int r = 0; r <= NET_R; r++) vf32_store(s[r], w[NET_OUT[r]]);
    vk32_store(k, kv);
    for (int l = 0; l < VF32_LANES; l++)
        out[l] = k[l] ? 0.5f * (s[(k[l] - 1) / 2][l] + s[k[l] / 2][l]) : NAN;
}

/* float wires holding int16 values: same output rule as select_i16 */
static inline void select_f32q(vf32 *w, vk32 kv, float *out) {
    float s[NET_R + 1][VF32_LANES];
    int32_t k[VF32_LANES];
    for (int r = 0; r <= NET_R; r++) vf32_store(s[r], w[NET_OUT[r]]);
    vk32_store(k, kv);
    for (int l = 0; l < VF32_LANES; l++)
        out[l] = k[l] ? ((s[(k[l] - 1) / 2][l] + s[k[l] / 2][l]) * 0.5f) / 10000.0f : NAN;
}

static inline void select_i16(vi16 *w, vk16 kv, float *out) {
    int16_t s[NET_R + 1][VI16_LANES], k[VI16_LANES];
    for (int r = 0; r <= NET_R; r++) vi16_store(s[r], w[NET_OUT[r]]);
    vk16_store(k, kv);
    for (int l = 0; l < VI16_LANES; l++)
        out[l] = k[l] ? ((float)((int)s[(k[l] - 1) / 2][l] + (int)s[k[l] / 2][l]) * 0.5f) / 10000.0f
                      : NAN;
}

static void g_net_f32(const void *bv, size_t ts, int T, size_t gid, float *out) {
    const float *b = (const float *)bv;
    const vf32 inf = vf32_set1(INFF);
    (void)T; (void)gid;
    for (int sub = 0; sub < G; sub += VF32_LANES) {
        vf32 w[NET_T];
        vk32 kv = vk32_zero();
        for (int t = 0; t < NET_T; t++) {
            vf32 v = vf32_nan_to_inf(vf32_load(b + (size_t)t * ts + sub));
            kv = vk32_count_lt(kv, v, inf);
            w[t] = v;
        }
        NET_UNROLLED(CMPF)
        select_f32(w, kv, out + sub);
    }
}

static void g_net_i16(const void *bv, size_t ts, int T, size_t gid, float *out) {
    const int16_t *b = (const int16_t *)bv;
    const vi16 sent = vi16_set1(SENT16);
    (void)T; (void)gid;
    for (int sub = 0; sub < G; sub += VI16_LANES) {
        vi16 w[NET_T];
        vk16 kv = vk16_zero();
        for (int t = 0; t < NET_T; t++) {
            vi16 v = vi16_load(b + (size_t)t * ts + sub);
            kv = vk16_count_lt(kv, v, sent);
            w[t] = v;
        }
        NET_UNROLLED(CMPI)
        select_i16(w, kv, out + sub);
    }
}

static void g_net_f32_i16(const void *bv, size_t ts, int T, size_t gid, float *out) {
    const int16_t *b = (const int16_t *)bv;
    const vf32 sent = vf32_set1(32767.0f);
    (void)T; (void)gid;
    for (int sub = 0; sub < G; sub += VF32_LANES) {
        vf32 w[NET_T];
        vk32 kv = vk32_zero();
        for (int t = 0; t < NET_T; t++) {
            vf32 v = vf32_from_i16(b + (size_t)t * ts + sub);
            kv = vk32_count_lt(kv, v, sent);
            w[t] = v;
        }
        NET_UNROLLED(CMPF)
        select_f32q(w, kv, out + sub);
    }
}

static k2_gfn pick(const char *v, int type) {
    if (type == K2_F32) {
        if (!strcmp(v, "qs_wirth")) return k2s_qs_wirth;
        if (!strcmp(v, "qs_branchy")) return k2s_qs_branchy;
        if (!strcmp(v, "qs_branchless")) return k2s_qs_branchless;
        if (!strcmp(v, "net_scalar")) return k2s_net_scalar;
        if (!strcmp(v, "net_f32")) return g_net_f32;
    } else {
        if (!strcmp(v, "net_i16")) return g_net_i16;
        if (!strcmp(v, "net_f32_i16")) return g_net_f32_i16;
    }
    return NULL;
}

/* ------------------------------------------------------------------------ */
/* group driver: layouts, prefetch, copy-in                                  */
/* ------------------------------------------------------------------------ */
static inline void prefetch_group(const k2_stack *s, size_t g, size_t es) {
    const char *base = (const char *)s->x + g * s->gstride * es;
    for (int t = 0; t < s->T; t++)
        for (size_t o = 0; o < G * es; o += 64) PF(base + (size_t)t * s->tstride * es + o);
}

static void run_groups(const k2_stack *s, k2_gfn fn, size_t g0, size_t g1, float *out) {
    const size_t es = s->type == K2_I16 ? 2 : 4, ng = s->P / G;
    const char *x = (const char *)s->x;
    size_t g = g0;
    if (s->copyin && s->gstride == G) {
        /* 4 groups = 256 consecutive pixels of every date, copied to one
         * buffer (T * 1 KB for float), then processed as a blocked strip */
        enum { S = 4 * G };
        char *buf = eok_alloc((size_t)s->T * S * es);
        for (; g + 4 <= g1; g += 4) {
            for (int t = 0; t < s->T; t++)
                memcpy(buf + (size_t)t * S * es, x + (g * G + (size_t)t * s->tstride) * es, S * es);
            for (int q = 0; q < 4; q++) fn(buf + (size_t)q * G * es, S, s->T, g + q, out + (g + q) * G);
        }
        free(buf);
    }
    for (; g < g1; g++) {
        if (s->pf && g + (size_t)s->pf < ng) prefetch_group(s, g + (size_t)s->pf, es);
        fn(x + g * s->gstride * es, s->tstride, s->T, g, out + g * G);
    }
}

typedef struct {
    const k2_stack *s;
    k2_gfn fn;
    float *out;
} k2_job;

static void k2_chunk(size_t lo, size_t hi, int tid, void *p) {
    k2_job *j = (k2_job *)p;
    (void)tid;
    run_groups(j->s, j->fn, lo, hi, j->out);
}

static int check(const char *variant, const k2_stack *s, k2_gfn *fn) {
    if (s->T != NET_T && strncmp(variant, "qs_", 3)) return -2;  /* networks are built for NET_T */
    if (s->T > 256 || s->P % G) return -3;
    *fn = pick(variant, s->type);
    return *fn ? 0 : -1;
}

int k2_median(const char *variant, const k2_stack *s, float *out, int nt) {
    k2_gfn fn;
    int e = check(variant, s, &fn);
    if (e) return e;
    k2_job j = {s, fn, out};
    eok_parallel_for(s->P / G, nt, s->copyin ? 4 : 1, k2_chunk, &j);
    return 0;
}

int k2_median_range(const char *variant, const k2_stack *s, size_t g0, size_t g1, float *out) {
    k2_gfn fn;
    int e = check(variant, s, &fn);
    if (e) return e;
    run_groups(s, fn, g0, g1, out);
    return 0;
}

/* ------------------------------------------------------------------------ */
/* fused: raw stack -> mask + NDVI in registers -> network -> median         */
/* ------------------------------------------------------------------------ */
static inline int scl_ok(uint8_t s) { return (uint8_t)(s - 4) < 4; }

/* one group's operands for date t: 64 B04 and B08 values and the SCL bytes;
 * lane l uses SCL byte sidx(l) */
typedef struct {
    const uint16_t *b4, *b8;
    const uint8_t *s;
} fops;

static inline fops fused_ops(const k2_raw *r, size_t g, int t) {
    fops o;
    if (r->blk) {
        const uint8_t *blk = r->blk + g * k2_blk_bytes(r->T);
        o.b4 = (const uint16_t *)(blk + (size_t)t * K2_DATE);
        o.b8 = (const uint16_t *)(blk + (size_t)t * K2_DATE + 128);
        o.s = blk + (size_t)r->T * K2_DATE + (size_t)t * 16;
    } else {
        const size_t gw = (size_t)r->W / G, i = g / gw, c = g % gw;
        o.b4 = r->b04 + (size_t)t * r->pitch + i * r->W + c * G;
        o.b8 = r->b08 + (size_t)t * r->pitch + i * r->W + c * G;
        o.s = r->scl + (size_t)t * r->spitch + (i / 2) * (size_t)(r->W / 2) + c * (G / 2);
    }
    return o;
}

/* output position of lane `sub` of group g */
static inline float *fused_out(const k2_raw *r, size_t g, int sub, float *out) {
    if (r->blk) {
        const size_t bw = (size_t)r->W / 32, bi = g / bw, bj = g % bw;
        return out + (2 * bi + (size_t)(sub / 32)) * r->W + 32 * bj + (size_t)(sub % 32);
    }
    const size_t gw = (size_t)r->W / G, i = g / gw, c = g % gw;
    return out + i * r->W + c * G + (size_t)sub;
}

/* validity multipliers m[t][l] = 1.0f or NaN for one group */
/* the same 32-iteration loop for both layouts, so the compiler vectorizes
 * them alike: in a blocked record both rows share one 16-byte SCL row, which
 * is duplicated into a 32-byte row first */
static inline void mask64(const uint16_t *restrict b4, const uint16_t *restrict b8,
                          const uint8_t *restrict s, float *restrict mt) {
    for (int l2 = 0; l2 < 32; l2++) {
        int sok = scl_ok(s[l2]);
        mt[2 * l2] = (sok & (b4[2 * l2] != 0) & (b8[2 * l2] != 0)) ? 1.0f : NAN;
        mt[2 * l2 + 1] = (sok & (b4[2 * l2 + 1] != 0) & (b8[2 * l2 + 1] != 0)) ? 1.0f : NAN;
    }
}

static inline void fused_masks(const k2_raw *r, size_t g, float m[][G]) {
    uint8_t s2[32];
    for (int t = 0; t < NET_T; t++) {
        fops o = fused_ops(r, g, t);
        if (r->blk) {
            memcpy(s2, o.s, 16);
            memcpy(s2 + 16, o.s, 16);
            mask64(o.b4, o.b8, s2, m[t]);
        } else {
            mask64(o.b4, o.b8, o.s, m[t]);
        }
    }
}

static inline vf32 ndvi_vec(const uint16_t *b4, const uint16_t *b8, const float *m, float off,
                            int has_off) {
    vf32 r = vf32_from_u16(b4), n = vf32_from_u16(b8);
    if (has_off) {
        const vf32 o = vf32_set1(off), z = vf32_set1(0.0f);
        r = vf32_max(vf32_add(r, o), z);
        n = vf32_max(vf32_add(n, o), z);
    }
    return vf32_mul(vf32_div(vf32_sub(n, r), vf32_add(n, r)), vf32_load(m));
}

static inline void fused_prefetch(const k2_raw *r, size_t g) {
    if (r->blk) {
        const uint8_t *blk = r->blk + g * k2_blk_bytes(r->T);
        for (size_t q = 0; q < k2_blk_bytes(r->T); q += 64) PF(blk + q);
        return;
    }
    for (int t = 0; t < r->T; t++) {
        fops o = fused_ops(r, g, t);
        PF(o.b4); PF(o.b4 + 32); PF(o.b8); PF(o.b8 + 32); PF(o.s);
    }
}

/* per group: the T dates' operand pointers, computed once */
typedef struct {
    const uint16_t *b4[NET_T], *b8[NET_T];
} fptrs;

static inline void fused_ptrs(const k2_raw *r, size_t g, fptrs *p) {
    for (int t = 0; t < NET_T; t++) {
        fops o = fused_ops(r, g, t);
        p->b4[t] = o.b4;
        p->b8[t] = o.b8;
    }
}

static inline void fused_group_f32(const k2_raw *r, size_t g, float *out, int has_off) {
    float m[NET_T][G];
    fptrs p;
    const vf32 inf = vf32_set1(INFF);
    fused_masks(r, g, m);
    fused_ptrs(r, g, &p);
    for (int sub = 0; sub < G; sub += VF32_LANES) {
        vf32 w[NET_T];
        vk32 kv = vk32_zero();
        for (int t = 0; t < NET_T; t++) {
            vf32 v = vf32_nan_to_inf(ndvi_vec(p.b4[t] + sub, p.b8[t] + sub, m[t] + sub, (float)r->off[t], has_off));
            kv = vk32_count_lt(kv, v, inf);
            w[t] = v;
        }
        NET_UNROLLED(CMPF)
        select_f32(w, kv, fused_out(r, g, sub, out));
    }
}

#if VI16_LANES == 2 * VF32_LANES
static inline void fused_group_i16(const k2_raw *r, size_t g, float *out, int has_off) {
    float m[NET_T][G];
    const vi16 sent = vi16_set1(SENT16);
    const vf32 four = vf32_set1(4.0f), q = vf32_set1(10000.0f);
    const int H2 = VF32_LANES;
    fptrs p;
    fused_masks(r, g, m);
    fused_ptrs(r, g, &p);
    for (int sub = 0; sub < G; sub += VI16_LANES) {
        vi16 w[NET_T];
        vk16 kv = vk16_zero();
        for (int t = 0; t < NET_T; t++) {
            const uint16_t *b4 = p.b4[t], *b8 = p.b8[t];
            const float off = (float)r->off[t];
            /* invalid -> NaN -> +inf -> clamp 4.0 -> 40000 -> saturates to 32767 */
            vf32 a = vf32_min(vf32_nan_to_inf(ndvi_vec(b4 + sub, b8 + sub, m[t] + sub, off, has_off)), four);
            vf32 b = vf32_min(vf32_nan_to_inf(ndvi_vec(b4 + sub + H2, b8 + sub + H2, m[t] + sub + H2, off, has_off)), four);
            vi16 v = vi16_from_f32x2(vf32_mul(a, q), vf32_mul(b, q));
            kv = vk16_count_lt(kv, v, sent);
            w[t] = v;
        }
        NET_UNROLLED(CMPI)
        select_i16(w, kv, fused_out(r, g, sub, out));
    }
}
#endif

typedef struct {
    const k2_raw *r;
    int i16, has_off;
    float *out;
} kf_job;

static void fused_range(const k2_raw *r, int i16, int has_off, size_t g0, size_t g1, float *out) {
    const size_t ng = k2_fused_groups(r);
    for (size_t g = g0; g < g1; g++) {
        if (r->pf && g + (size_t)r->pf < ng) fused_prefetch(r, g + (size_t)r->pf);
#if VI16_LANES == 2 * VF32_LANES
        if (i16) {
            if (has_off) fused_group_i16(r, g, out, 1);
            else fused_group_i16(r, g, out, 0);
            continue;
        }
#endif
        if (has_off) fused_group_f32(r, g, out, 1);
        else fused_group_f32(r, g, out, 0);
    }
}

static void kf_chunk(size_t lo, size_t hi, int tid, void *p) {
    kf_job *j = (kf_job *)p;
    (void)tid;
    fused_range(j->r, j->i16, j->has_off, lo, hi, j->out);
}

size_t k2_fused_groups(const k2_raw *r) { return (size_t)r->H * r->W / G; }

static int fused_check(const char *variant, const k2_raw *r, int *i16, int *has_off) {
    if (r->T != NET_T) return -2;
    if (r->W % G || r->H % 2) return -3;
    if (!strcmp(variant, "fused_f32")) *i16 = 0;
#if VI16_LANES == 2 * VF32_LANES
    else if (!strcmp(variant, "fused_i16")) *i16 = 1;
#endif
    else return -1;
    *has_off = 0;
    for (int t = 0; t < r->T; t++) *has_off |= r->off[t] != 0;
    return 0;
}

int k2_fused(const char *variant, const k2_raw *r, float *out, int nt) {
    int i16, has_off, e = fused_check(variant, r, &i16, &has_off);
    if (e) return e;
    kf_job j = {r, i16, has_off, out};
    eok_parallel_for(k2_fused_groups(r), nt, 1, kf_chunk, &j);
    return 0;
}

int k2_fused_range(const char *variant, const k2_raw *r, size_t g0, size_t g1, float *out) {
    int i16, has_off, e = fused_check(variant, r, &i16, &has_off);
    if (e) return e;
    fused_range(r, i16, has_off, g0, g1, out);
    return 0;
}

int k2_network_T(void) { return NET_T; }
int k2_network_len(void) { return NET_LEN; }
