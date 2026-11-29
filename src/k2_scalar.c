/* K2 scalar group kernels for the RQ3 ladder:
 *
 *   qs_wirth       compact valid values with a branch, then Wirth's
 *                  quickselect (Hoare-style partition, pivot a[k]): the
 *                  textbook baseline, reported but not part of the ladder
 *   qs_branchy     compact with a branch; quickselect with a Lomuto partition
 *                  written with a branch; pivot = median of three elements at
 *                  hashed positions (a function of the pixel and the range,
 *                  never of the values, so input order cannot change the work)
 *   qs_branchless  the same algorithm and pivot without data-dependent
 *                  branches in the inner loops: compaction by conditional
 *                  increment, and the standard branch-free Lomuto step (swap
 *                  a[i] and a[j] unconditionally, then i += a[j] < x), which
 *                  leaves the compiler no select to turn back into a branch.
 *                  The data-dependent branches left are the O(log n) "which
 *                  side holds rank k" decisions
 *   net_scalar     the median network one pixel at a time
 *
 * This file is built with -fno-tree-vectorize -fno-tree-slp-vectorize so the
 * scalar variants stay scalar; tools/check_asm.sh checks the disassembly.
 * Each kernel processes one 64-pixel group: element (t, l) at b[t*ts + l];
 * gid is the group's index in the image (it seeds the pivot hash).
 * k2s_qs_count() runs the same quickselects with counters (untimed).
 */
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include <string.h>
#include "network.h"

#define G 64
#define INFF (__builtin_inff())
#define AI static inline __attribute__((always_inline))
/* scalar min/max as single branch-free instructions (no NaN reaches them);
 * NAN2INF maps NaN to +inf without a branch */
#if defined(__aarch64__)
#define SMIN(a, b) __builtin_fminf(a, b)     /* FMINNM */
#define SMAX(a, b) __builtin_fmaxf(a, b)     /* FMAXNM */
#define NAN2INF(v) __builtin_fminf(v, INFF)
#else
#define SMIN(a, b) ((a) < (b) ? (a) : (b))  /* minss/maxss operand order */
#define SMAX(a, b) ((a) < (b) ? (b) : (a))
#if defined(__SSE__)
#include <immintrin.h>
/* minss returns its second operand when the first is NaN */
#define NAN2INF(v) _mm_cvtss_f32(_mm_min_ss(_mm_set_ss(v), _mm_set_ss(INFF)))
#else
#define NAN2INF(v) ((v) == (v) ? (v) : INFF)
#endif
#endif


/* ------------------------------------------------------------- Wirth */
static int compact_branchy(const float *x, size_t ts, int T, float *buf) {
    int k = 0;
    for (int t = 0; t < T; t++) {
        float v = x[(size_t)t * ts];
        if (v == v) buf[k++] = v;
    }
    return k;
}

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

void k2s_qs_wirth(const void *bv, size_t ts, int T, size_t gid, float *out) {
    const float *b = (const float *)bv;
    float buf[256];
    (void)gid;
    for (int l = 0; l < G; l++) {
        int k = compact_branchy(b + l, ts, T, buf);
        if (!k) { out[l] = NAN; continue; }
        int lo = (k - 1) / 2, hi = k / 2;
        float a = wirth(buf, k, lo), c = a;
        if (hi != lo) {
            c = buf[lo + 1];
            for (int q = lo + 2; q < k; q++)
                if (buf[q] < c) c = buf[q];
        }
        out[l] = 0.5f * (a + c);
    }
}

/* ------------------------------------------- Lomuto, hashed median-of-3 */
static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 27; x *= 0x94D049BB133111EBULL;
    return x ^ (x >> 31);
}

/* index (one of i0, i1, i2) holding the median of their values, by
 * arithmetic on 0/1 flags so no compiler turns it into branches; the same
 * code for both variants */
AI int med3_index(const float *a, int i0, int i1, int i2) {
    float v0 = a[i0], v1 = a[i1], v2 = a[i2];
    int c01 = v0 < v1, c12 = v1 < v2, c02 = v0 < v2;
    int m1 = c01 == c12, m0 = (c01 != c02) & !m1, m2 = 1 - m1 - m0;
    return m1 * i1 + m0 * i0 + m2 * i2;
}

/* k-th smallest of a[0..n-1]. branchy/count are compile-time constants at
 * each call site (always_inline), so each variant gets its own clean loop. */
AI float lomuto_select(float *a, int n, int k, uint64_t seed, int branchy, int count, long *ncmp,
                       long *nswp) {
    int l = 0, r = n - 1, round = 0;
    while (l < r) {
        uint64_t h = mix64(seed ^ ((uint64_t)l << 40) ^ ((uint64_t)r << 48) ^ (uint64_t)round++);
        uint32_t m = (uint32_t)(r - l + 1);
        int p = med3_index(a, l + (int)((h & 0x1FFFFF) % m), l + (int)(((h >> 21) & 0x1FFFFF) % m),
                           l + (int)((h >> 42) % m));
        if (count) *ncmp += 3;
        float x = a[p];
        a[p] = a[r];
        a[r] = x;
        int i = l;
        if (branchy) {
            for (int j = l; j < r; j++) {
                if (count) (*ncmp)++;
                if (a[j] < x) {
                    float t = a[i]; a[i] = a[j]; a[j] = t;
                    i++;
                    if (count) (*nswp)++;
                }
            }
        } else {
            /* invariant a[l..i-1] < x <= a[i..j-1]; the unconditional swap
             * either moves v below the boundary (i advances) or exchanges two
             * elements >= x (i stays), so no select is needed */
            for (int j = l; j < r; j++) {
                float v = a[j];
                a[j] = a[i];
                a[i] = v;
                i += v < x;
                if (count) { (*ncmp)++; (*nswp)++; }
            }
        }
        a[r] = a[i];
        a[i] = x;
        if (i == k) break;                   /* O(log n) data-dependent exits */
        int right = i < k;
        l = right ? i + 1 : l;
        r = right ? r : i - 1;
    }
    return a[k];
}

AI int compact(const float *x, size_t ts, int T, float *buf, int branchy) {
    int k = 0;
    if (branchy) {
        for (int t = 0; t < T; t++) {
            float v = x[(size_t)t * ts];
            if (v == v) buf[k++] = v;
        }
    } else {
        for (int t = 0; t < T; t++) {
            float v = x[(size_t)t * ts];
            buf[k] = v;
            k += v == v;
        }
    }
    return k;
}

/* median of one pixel's valid values; upper middle (even counts) = min of the
 * elements above rank lo after the selection */
AI float qs_pixel(const float *x, size_t ts, int T, uint64_t seed, int branchy, int count,
                  long *ncmp, long *nswp) {
    float buf[256];
    int k = compact(x, ts, T, buf, branchy);
    if (!k) return NAN;
    int lo = (k - 1) / 2, hi = k / 2;
    float a = lomuto_select(buf, k, lo, seed, branchy, count, ncmp, nswp), c = a;
    if (hi != lo) {
        c = buf[lo + 1];
        for (int q = lo + 2; q < k; q++) {
            if (count) (*ncmp)++;
            if (branchy) { if (buf[q] < c) c = buf[q]; }
            else c = SMIN(buf[q], c);
        }
    }
    return 0.5f * (a + c);
}

void k2s_qs_branchy(const void *bv, size_t ts, int T, size_t gid, float *out) {
    const float *b = (const float *)bv;
    for (int l = 0; l < G; l++)
        out[l] = qs_pixel(b + l, ts, T, (uint64_t)gid * G + (uint64_t)l, 1, 0, NULL, NULL);
}

void k2s_qs_branchless(const void *bv, size_t ts, int T, size_t gid, float *out) {
    const float *b = (const float *)bv;
    for (int l = 0; l < G; l++)
        out[l] = qs_pixel(b + l, ts, T, (uint64_t)gid * G + (uint64_t)l, 0, 0, NULL, NULL);
}

/* instrumented run over n_groups groups starting at gid0 (untimed): returns
 * comparisons and swaps summed over all pixels */
void k2s_qs_count(int branchy, const float *x, size_t ts, size_t gstride, int T, size_t gid0,
                  size_t n_groups, long *ncmp, long *nswp) {
    *ncmp = *nswp = 0;
    for (size_t g = 0; g < n_groups; g++)
        for (int l = 0; l < G; l++) {
            uint64_t seed = (uint64_t)(gid0 + g) * G + (uint64_t)l;
            if (branchy) qs_pixel(x + g * gstride + l, ts, T, seed, 1, 1, ncmp, nswp);
            else qs_pixel(x + g * gstride + l, ts, T, seed, 0, 1, ncmp, nswp);
        }
}

/* ------------------------------------------------------------ network */
#define CMPS(i, j) { float a_ = w[i], b_ = w[j]; w[i] = SMIN(a_, b_); w[j] = SMAX(a_, b_); }

void k2s_net_scalar(const void *bv, size_t ts, int T, size_t gid, float *out) {
    const float *b = (const float *)bv;
    (void)T; (void)gid;
    for (int l = 0; l < G; l++) {
        float w[NET_T], s[NET_R + 1];
        int k = 0;
        for (int t = 0; t < NET_T; t++) {
            float v = b[(size_t)t * ts + l];
            w[t] = NAN2INF(v);
            k += v == v;
        }
        NET_UNROLLED(CMPS)
        for (int r = 0; r <= NET_R; r++) s[r] = w[NET_OUT[r]];
        out[l] = k ? 0.5f * (s[(k - 1) / 2] + s[k / 2]) : NAN;
    }
}
