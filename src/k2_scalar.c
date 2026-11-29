/* K2 scalar group kernels for the RQ3 ladder:
 *
 *   qs_branchy     compact valid values with a branch, then Wirth's
 *                  quickselect (pivot a[k], data-dependent inner loops)
 *   qs_branchless  compact with a conditional increment, then quickselect
 *                  with a Lomuto partition written with conditional moves and
 *                  the same pivot rule; the only data-dependent branches left
 *                  are the O(log n) "which side holds rank k" decisions
 *   net_scalar     the median network one pixel at a time
 *
 * This file is built with -fno-tree-vectorize -fno-tree-slp-vectorize so the
 * scalar variants stay scalar; tools/check_asm.sh checks the disassembly.
 * Each kernel processes one 64-pixel group: element (t, l) at b[t*ts + l].
 */
#include <math.h>
#include <stddef.h>
#include <stdint.h>
#include "network.h"

#define G 64
#define INFF (__builtin_inff())

/* ------------------------------------------------------------ branchy */
static int compact_branchy(const float *x, size_t ts, int T, float *buf) {
    int k = 0;
    for (int t = 0; t < T; t++) {
        float v = x[(size_t)t * ts];
        if (v == v) buf[k++] = v;
    }
    return k;
}

/* Wirth: on return a[k] is the k-th smallest, a[0..k-1] <= a[k] <= rest */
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

void k2s_qs_branchy(const void *bv, size_t ts, int T, float *out) {
    const float *b = (const float *)bv;
    float buf[256];
    for (int l = 0; l < G; l++) {
        int k = compact_branchy(b + l, ts, T, buf);
        if (!k) { out[l] = NAN; continue; }
        int lo = (k - 1) / 2, hi = k / 2;
        float a = wirth(buf, k, lo), c = a;
        if (hi != lo) {                       /* upper middle: min of the rest */
            c = buf[lo + 1];
            for (int q = lo + 2; q < k; q++)
                if (buf[q] < c) c = buf[q];
        }
        out[l] = 0.5f * (a + c);
    }
}

/* --------------------------------------------------------- branchless */
static inline float fsel(int c, float a, float b) { return c ? a : b; }

static int compact_branchless(const float *x, size_t ts, int T, float *buf) {
    int k = 0;
    for (int t = 0; t < T; t++) {
        float v = x[(size_t)t * ts];
        buf[k] = v;
        k += v == v;
    }
    return k;
}

/* k-th smallest of a[0..n-1]; pivot a[k] like Wirth, moved to the end, then a
 * Lomuto partition whose body has no data-dependent branch */
static float qsel_branchless(float *a, int n, int k) {
    int l = 0, r = n - 1;
    while (l < r) {
        float x = a[k];
        a[k] = a[r];
        a[r] = x;
        int i = l;
        for (int j = l; j < r; j++) {
            float v = a[j], ai = a[i];
            int lt = v < x;
            a[j] = fsel(lt, ai, v);
            a[i] = fsel(lt, v, ai);
            i += lt;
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

void k2s_qs_branchless(const void *bv, size_t ts, int T, float *out) {
    const float *b = (const float *)bv;
    float buf[256];
    for (int l = 0; l < G; l++) {
        int k = compact_branchless(b + l, ts, T, buf);
        int kk = k ? k : 1;
        int lo = (kk - 1) / 2, hi = kk / 2;
        buf[0] = k ? buf[0] : 0.0f;
        float a = qsel_branchless(buf, kk, lo), c = buf[lo + 1 < kk ? lo + 1 : lo];
        for (int q = lo + 2; q < kk; q++) c = fsel(buf[q] < c, buf[q], c);
        c = fsel(hi != lo, c, a);
        out[l] = k ? 0.5f * (a + c) : NAN;
    }
}

/* ------------------------------------------------------------ network */
#if defined(__aarch64__)
#define SMIN(a, b) __builtin_fminf(a, b)     /* FMINNM: one instruction */
#define SMAX(a, b) __builtin_fmaxf(a, b)
#else
#define SMIN(a, b) ((a) < (b) ? (a) : (b))  /* minss/maxss operand order */
#define SMAX(a, b) ((a) < (b) ? (b) : (a))
#endif
#define CMPS(i, j) { float a_ = w[i], b_ = w[j]; w[i] = SMIN(a_, b_); w[j] = SMAX(a_, b_); }

void k2s_net_scalar(const void *bv, size_t ts, int T, float *out) {
    const float *b = (const float *)bv;
    (void)T;
    for (int l = 0; l < G; l++) {
        float w[NET_T], s[NET_R + 1];
        int k = 0;
        for (int t = 0; t < NET_T; t++) {
            float v = b[(size_t)t * ts + l];
            int ok = v == v;
            w[t] = ok ? v : INFF;
            k += ok;
        }
        NET_UNROLLED(CMPS)
        for (int r = 0; r <= NET_R; r++) s[r] = w[NET_OUT[r]];
        out[l] = k ? 0.5f * (s[(k - 1) / 2] + s[k / 2]) : NAN;
    }
}
