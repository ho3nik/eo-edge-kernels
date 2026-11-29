/* K3: Getis-Ord Gi* hotspot z-scores on a float32 raster (NaN = invalid).
 *
 *   z = (S - m*mean) / (s * sqrt(max(m*(n-m)/(n-1), 1e-9)))
 *
 * S, m: sum of valid values and count of valid pixels in the (2r+1)^2 window,
 * truncated at the image border. mean, s (sample std), n: over all valid
 * pixels. Output NaN where the centre pixel is invalid. Same as the pipeline.
 *
 * Variants (all threaded over row bands):
 *   naive     O(r^2) per pixel, float accumulation
 *   sep       separable running sums: row pass writes H (sum) and Hm (count)
 *             planes, column pass reads them back           (~28 B/px traffic)
 *   sepfused  row sums kept in a ring buffer of 2r+1 rows per column strip,
 *             so only x is read and z written from DRAM        (~8 B/px)
 *   sat64     summed-area tables in float64 (float32 SATs lose ~1e-1 over a
 *             4 Mpx image, see the precision test)
 */
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include "kernels.h"
#include "par.h"

/* ---------- global statistics (double, deterministic per thread count) ---- */
typedef struct {
    const float *x;
    size_t n;
    double sum[64], ss[64];
    long cnt[64];
    double mean;
} stats_ctx;

static void stats_sum(size_t lo, size_t hi, int tid, void *p) {
    stats_ctx *c = (stats_ctx *)p;
    double s = 0;
    long k = 0;
    for (size_t i = lo; i < hi; i++) {
        float v = c->x[i];
        if (v == v) { s += v; k++; }
    }
    c->sum[tid] = s;
    c->cnt[tid] = k;
}

static void stats_ss(size_t lo, size_t hi, int tid, void *p) {
    stats_ctx *c = (stats_ctx *)p;
    double s = 0, m = c->mean;
    for (size_t i = lo; i < hi; i++) {
        float v = c->x[i];
        if (v == v) { double d = v - m; s += d * d; }
    }
    c->ss[tid] = s;
}

void k3_stats(const float *x, size_t npx, int nt, double *mean, double *sd, long *n) {
    stats_ctx c;
    memset(&c, 0, sizeof c);
    c.x = x;
    c.n = npx;
    eok_parallel_for(npx, nt, 4096, stats_sum, &c);
    double s = 0;
    long k = 0;
    for (int t = 0; t < 64; t++) { s += c.sum[t]; k += c.cnt[t]; }
    c.mean = k ? s / k : 0;
    eok_parallel_for(npx, nt, 4096, stats_ss, &c);
    double ss = 0;
    for (int t = 0; t < 64; t++) ss += c.ss[t];
    *mean = c.mean;
    *n = k;
    *sd = k > 1 ? sqrt(ss / (k - 1)) : 0;
}

/* float math so the final step vectorizes (sqrt/div lanes). n < 2^24 is
 * exact in float; the error budget is ~1e-5 in z against a 1.96 threshold. */
static inline float zscore(float S, float m, double xbar, double sd, long n) {
    float nn = (float)n, inner = m * (nn - m) / (nn - 1.0f);
    if (inner < 1e-9f) inner = 1e-9f;
    return (S - m * (float)xbar) / (sqrtf(inner) * (float)sd);
}

/* ---------- naive ------------------------------------------------------- */
typedef struct {
    const float *x;
    float *z;
    int H, W, r;
    double xbar, sd;
    long n;
    float *Hs, *Hm;          /* sep: row-pass planes */
    double *Ss, *Sm;         /* sat64 */
} k3_ctx;

static void naive_rows(size_t lo, size_t hi, int tid, void *p) {
    k3_ctx *c = (k3_ctx *)p;
    (void)tid;
    const int H = c->H, W = c->W, r = c->r;
    for (size_t ii = lo; ii < hi; ii++) {
        int i = (int)ii;
        int i0 = i - r < 0 ? 0 : i - r, i1 = i + r >= H ? H - 1 : i + r;
        for (int j = 0; j < W; j++) {
            float ctr = c->x[(size_t)i * W + j];
            if (ctr != ctr) { c->z[(size_t)i * W + j] = NAN; continue; }
            int j0 = j - r < 0 ? 0 : j - r, j1 = j + r >= W ? W - 1 : j + r;
            float S = 0, m = 0;
            for (int a = i0; a <= i1; a++) {
                const float *row = c->x + (size_t)a * W;
                for (int b = j0; b <= j1; b++) {
                    float v = row[b];
                    int ok = v == v;
                    S += ok ? v : 0.0f;
                    m += (float)ok;
                }
            }
            c->z[(size_t)i * W + j] = zscore(S, m, c->xbar, c->sd, c->n);
        }
    }
}

/* ---------- separable, unfused ----------------------------------------- */
static void sep_rowpass(size_t lo, size_t hi, int tid, void *p) {
    k3_ctx *c = (k3_ctx *)p;
    (void)tid;
    const int W = c->W, r = c->r;
    for (size_t i = lo; i < hi; i++) {
        const float *x = c->x + i * W;
        float *hs = c->Hs + i * W, *hm = c->Hm + i * W;
        float S = 0, m = 0;
        for (int b = 0; b <= r && b < W; b++) { float v = x[b]; int ok = v == v; S += ok ? v : 0; m += ok; }
        for (int j = 0; j < W; j++) {
            hs[j] = S;
            hm[j] = m;
            int add = j + r + 1, sub = j - r;
            if (add < W) { float v = x[add]; int ok = v == v; S += ok ? v : 0; m += ok; }
            if (sub >= 0) { float v = x[sub]; int ok = v == v; S -= ok ? v : 0; m -= ok; }
        }
    }
}

#define STRIP 256
static void sep_colpass(size_t lo, size_t hi, int tid, void *p) {
    /* lo..hi: column strips */
    k3_ctx *c = (k3_ctx *)p;
    (void)tid;
    const int H = c->H, W = c->W, r = c->r;
    float S[STRIP], M[STRIP];
    for (size_t s = lo; s < hi; s++) {
        int j0 = (int)s * STRIP, w = W - j0 < STRIP ? W - j0 : STRIP;
        for (int k = 0; k < w; k++) { S[k] = 0; M[k] = 0; }
        for (int a = 0; a <= r && a < H; a++)
            for (int k = 0; k < w; k++) { S[k] += c->Hs[(size_t)a * W + j0 + k]; M[k] += c->Hm[(size_t)a * W + j0 + k]; }
        for (int i = 0; i < H; i++) {
            const float *xr = c->x + (size_t)i * W + j0;
            float *zr = c->z + (size_t)i * W + j0;
            for (int k = 0; k < w; k++)
                zr[k] = xr[k] == xr[k] ? zscore(S[k], M[k], c->xbar, c->sd, c->n) : NAN;
            int add = i + r + 1, sub = i - r;
            if (add < H) for (int k = 0; k < w; k++) { S[k] += c->Hs[(size_t)add * W + j0 + k]; M[k] += c->Hm[(size_t)add * W + j0 + k]; }
            if (sub >= 0) for (int k = 0; k < w; k++) { S[k] -= c->Hs[(size_t)sub * W + j0 + k]; M[k] -= c->Hm[(size_t)sub * W + j0 + k]; }
        }
    }
}

/* ---------- separable, fused with a ring buffer of row sums ------------- */
static void rowsum(const float *x, int W, int r, float *hs, float *hm, int j0, int w) {
    /* horizontal window sums for columns j0..j0+w-1 of one row */
    int a0 = j0 - r < 0 ? 0 : j0 - r, a1 = j0 + r >= W ? W - 1 : j0 + r;
    float S = 0, m = 0;
    for (int b = a0; b <= a1; b++) { float v = x[b]; int ok = v == v; S += ok ? v : 0; m += ok; }
    for (int k = 0; k < w; k++) {
        int j = j0 + k;
        hs[k] = S;
        hm[k] = m;
        int add = j + r + 1, sub = j - r;
        if (add < W) { float v = x[add]; int ok = v == v; S += ok ? v : 0; m += ok; }
        if (sub >= 0) { float v = x[sub]; int ok = v == v; S -= ok ? v : 0; m -= ok; }
    }
}

static void sepfused_strips(size_t lo, size_t hi, int tid, void *p) {
    k3_ctx *c = (k3_ctx *)p;
    (void)tid;
    const int H = c->H, W = c->W, r = c->r, R = 2 * r + 1;
    float *ringS = eok_alloc(sizeof(float) * (size_t)R * STRIP);
    float *ringM = eok_alloc(sizeof(float) * (size_t)R * STRIP);
    float S[STRIP], M[STRIP];
    for (size_t s = lo; s < hi; s++) {
        int j0 = (int)s * STRIP, w = W - j0 < STRIP ? W - j0 : STRIP;
        for (int k = 0; k < w; k++) { S[k] = 0; M[k] = 0; }
        /* prime rows 0..r into the ring and the running column sums */
        for (int a = 0; a <= r && a < H; a++) {
            float *hs = ringS + (size_t)(a % R) * STRIP, *hm = ringM + (size_t)(a % R) * STRIP;
            rowsum(c->x + (size_t)a * W, W, r, hs, hm, j0, w);
            for (int k = 0; k < w; k++) { S[k] += hs[k]; M[k] += hm[k]; }
        }
        for (int i = 0; i < H; i++) {
            const float *xr = c->x + (size_t)i * W + j0;
            float *zr = c->z + (size_t)i * W + j0;
            for (int k = 0; k < w; k++)
                zr[k] = xr[k] == xr[k] ? zscore(S[k], M[k], c->xbar, c->sd, c->n) : NAN;
            int add = i + r + 1, sub = i - r;
            if (sub >= 0) {        /* drop row `sub` before its slot is reused */
                float *hs = ringS + (size_t)(sub % R) * STRIP, *hm = ringM + (size_t)(sub % R) * STRIP;
                for (int k = 0; k < w; k++) { S[k] -= hs[k]; M[k] -= hm[k]; }
            }
            if (add < H) {
                float *hs = ringS + (size_t)(add % R) * STRIP, *hm = ringM + (size_t)(add % R) * STRIP;
                rowsum(c->x + (size_t)add * W, W, r, hs, hm, j0, w);
                for (int k = 0; k < w; k++) { S[k] += hs[k]; M[k] += hm[k]; }
            }
        }
    }
    free(ringS);
    free(ringM);
}

/* ---------- summed-area tables in float64 ------------------------------- */
static void sat_rows(size_t lo, size_t hi, int tid, void *p) {
    /* per-row prefix sums (row pass of the SAT), rows lo..hi */
    k3_ctx *c = (k3_ctx *)p;
    (void)tid;
    const int W = c->W;
    for (size_t i = lo; i < hi; i++) {
        double s = 0, m = 0;
        double *Sr = c->Ss + (i + 1) * (size_t)(W + 1), *Mr = c->Sm + (i + 1) * (size_t)(W + 1);
        Sr[0] = 0; Mr[0] = 0;
        const float *x = c->x + i * W;
        for (int j = 0; j < W; j++) {
            float v = x[j];
            int ok = v == v;
            s += ok ? v : 0;
            m += ok;
            Sr[j + 1] = s;
            Mr[j + 1] = m;
        }
    }
}

static void sat_cols(size_t lo, size_t hi, int tid, void *p) {
    /* column prefix over rows, columns lo..hi (row-major walk, vectorizable) */
    k3_ctx *c = (k3_ctx *)p;
    (void)tid;
    const int H = c->H, W = c->W;
    for (int i = 1; i <= H; i++) {
        double *S = c->Ss + (size_t)i * (W + 1), *Sp = S - (W + 1);
        double *M = c->Sm + (size_t)i * (W + 1), *Mp = M - (W + 1);
        for (size_t j = lo; j < hi; j++) { S[j] += Sp[j]; M[j] += Mp[j]; }
    }
}

static void sat_query(size_t lo, size_t hi, int tid, void *p) {
    k3_ctx *c = (k3_ctx *)p;
    (void)tid;
    const int H = c->H, W = c->W, r = c->r;
    const size_t P = (size_t)W + 1;
    for (size_t ii = lo; ii < hi; ii++) {
        int i = (int)ii;
        int i0 = i - r < 0 ? 0 : i - r, i1 = i + r + 1 > H ? H : i + r + 1;
        const double *S0 = c->Ss + (size_t)i0 * P, *S1 = c->Ss + (size_t)i1 * P;
        const double *M0 = c->Sm + (size_t)i0 * P, *M1 = c->Sm + (size_t)i1 * P;
        for (int j = 0; j < W; j++) {
            float ctr = c->x[(size_t)i * W + j];
            int j0 = j - r < 0 ? 0 : j - r, j1 = j + r + 1 > W ? W : j + r + 1;
            double S = S1[j1] - S0[j1] - S1[j0] + S0[j0];
            double m = M1[j1] - M0[j1] - M1[j0] + M0[j0];
            double inner = m * ((double)c->n - m) / ((double)c->n - 1);
            if (inner < 1e-9) inner = 1e-9;
            c->z[(size_t)i * W + j] = ctr == ctr
                ? (float)((S - m * c->xbar) / (sqrt(inner) * c->sd)) : NAN;
        }
    }
}

/* ---------- entry point ------------------------------------------------- */
int k3_gistar(const char *variant, const float *x, float *z, int H, int W, int r, int nt,
              k3_scratch *scr) {
    k3_ctx c;
    memset(&c, 0, sizeof c);
    c.x = x; c.z = z; c.H = H; c.W = W; c.r = r;
    k3_stats(x, (size_t)H * W, nt, &c.xbar, &c.sd, &c.n);
    if (c.n < 2) {
        for (size_t i = 0; i < (size_t)H * W; i++) z[i] = NAN;
        return 0;
    }
    if (!strcmp(variant, "naive")) {
        eok_parallel_for((size_t)H, nt, 1, naive_rows, &c);
    } else if (!strcmp(variant, "sep")) {
        c.Hs = scr->f1; c.Hm = scr->f2;
        eok_parallel_for((size_t)H, nt, 1, sep_rowpass, &c);
        eok_parallel_for((size_t)(W + STRIP - 1) / STRIP, nt, 1, sep_colpass, &c);
    } else if (!strcmp(variant, "sepfused")) {
        eok_parallel_for((size_t)(W + STRIP - 1) / STRIP, nt, 1, sepfused_strips, &c);
    } else if (!strcmp(variant, "sat64")) {
        c.Ss = scr->d1; c.Sm = scr->d2;
        memset(c.Ss, 0, sizeof(double) * (size_t)(W + 1));
        memset(c.Sm, 0, sizeof(double) * (size_t)(W + 1));
        eok_parallel_for((size_t)H, nt, 1, sat_rows, &c);
        eok_parallel_for((size_t)W + 1, nt, 64, sat_cols, &c);
        eok_parallel_for((size_t)H, nt, 1, sat_query, &c);
    } else {
        return -1;
    }
    return 0;
}
