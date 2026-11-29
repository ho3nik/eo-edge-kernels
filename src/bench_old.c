/* Benchmark harness: one kernel variant, timed, checked, reported as JSON.
 *
 *   bench --data data/w2048 --kernel k2 --variant dm_net_simd --threads 4
 *
 * Kernels and variants
 *   k1   (one full tile, band-sequential)  auto simd_div simd_rcp auto_i16
 *   k1q  (first --rows rows of the tile)    bsq bip4 bip10    [layout study]
 *   k2   (growing-season stack)  pm_qsort pm_insertion pm_select
 *                                dm_net_auto dm_net_simd dm_net_i16
 *                                fused_f32 fused_i16
 *                                unfused_f32 unfused_i16   (K1 per scene + K2)
 *   k3   (on the K2 composite)   naive sep sepfused sat64  [--radius r]
 *   xpose  transpose the NDVI stack date-major -> pixel-major (layout cost)
 *
 * --sweep F  (k2 only) replaces the real cloud mask with a synthetic one:
 *   every (scene, pixel) is invalid with probability F, using NDVI computed
 *   with the mask ignored. Isolates the effect of the valid count on runtime.
 *
 * Inputs are built and pages touched before timing; only the kernel is timed.
 * Timing: --warmup runs, then --reps runs; median, quartiles, min reported.
 * Correctness: --check FILE compares the output with a float32 reference
 * (written by python/make_refs.py), NaN pattern and max abs error.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "kernels.h"
#include "par.h"
#include "simd.h"

#ifndef EOK_CC
#define EOK_CC "unknown"
#endif

typedef struct {
    const char *data, *kernel, *variant, *check;
    int threads, reps, warmup, radius, rows, T, W, tile;
    double sweep;
} opts_t;

static void *xmalloc(size_t n) {
    void *p = malloc(n ? n : 1);
    if (!p) { fprintf(stderr, "out of memory (%zu bytes)\n", n); exit(1); }
    memset(p, 0, n);                         /* touch every page before timing */
    return p;
}

static void *load(const char *dir, const char *name, size_t bytes) {
    char path[4096];
    snprintf(path, sizeof path, "%s/%s", dir, name);
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    void *p = xmalloc(bytes);
    size_t got = fread(p, 1, bytes, f);
    fclose(f);
    if (got != bytes) { fprintf(stderr, "%s: expected %zu bytes, got %zu\n", path, bytes, got); exit(1); }
    return p;
}

static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* ------------------------------------------------------------------------ */
typedef struct {
    opts_t *o;
    /* data */
    uint16_t *b04, *b08, *bip;
    uint8_t *scl;
    int *off;
    float *ndvi;          /* [T][P] float */
    int16_t *ndvi16;      /* [T][P] int16 */
    float *pm;            /* [P][T] */
    float *comp, *out;
    k3_scratch scr;
    int H, W, T, N;
    size_t P;
} run_t;

static void sweep_mask(float *x, int T, size_t P, double frac) {
    uint64_t s = 0x9E3779B97F4A7C15ull;
    for (size_t q = 0; q < (size_t)T * P; q++) {
        s ^= s << 13; s ^= s >> 7; s ^= s << 17;        /* xorshift64 */
        if ((double)(s >> 11) * (1.0 / 9007199254740992.0) < frac) x[q] = NAN;
    }
}

/* same rule as k1_ndvi_i16: round-half-even(float32 product) */
static void quantize(const float *x, int16_t *q, size_t n) {
    for (size_t i = 0; i < n; i++) {
        float v = x[i];
        float s = ((v * 10000.0f) + 12582912.0f) - 12582912.0f;
        q[i] = v != v ? (int16_t)32767 : (int16_t)(int)s;
    }
}

/* run once; return 0 or an error code */
static int run_once(run_t *r) {
    opts_t *o = r->o;
    const char *v = o->variant;
    int nt = o->threads;
    if (!strcmp(o->kernel, "k1")) {
        if (!strcmp(v, "auto_i16"))
            return k1_ndvi_i16(r->b04, r->b08, r->scl, r->off[0], r->H, r->W, (int16_t *)r->out, nt);
        return k1_ndvi(v, r->b04, r->b08, r->scl, r->off[0], r->H, r->W, r->out, nt);
    }
    if (!strcmp(o->kernel, "k1q")) {
        if (!strcmp(v, "bsq")) return k1_ndvi("auto", r->b04, r->b08, r->scl, r->off[0], r->H, r->W, r->out, nt);
        return k1_ndvi_bip(r->bip, r->N, r->scl, r->off[0], r->H, r->W, r->out, nt);
    }
    if (!strcmp(o->kernel, "k2")) {
        if (!strncmp(v, "pm_", 3)) return k2_median_pm(v, r->pm, r->T, r->P, r->out, nt);
        if (!strcmp(v, "dm_net_i16")) return k2_median_dm_i16(r->ndvi16, r->T, r->P, r->out, nt);
        if (!strncmp(v, "dm_", 3)) return k2_median_dm(v, r->ndvi, r->T, r->P, r->out, nt);
        if (!strncmp(v, "fused_", 6))
            return k2_median_fused(v, r->b04, r->b08, r->scl, r->off, r->T, r->H, r->W, r->out, nt);
        if (!strcmp(v, "unfused_f32") || !strcmp(v, "unfused_i16")) {
            int i16 = v[8] == 'i';
            for (int t = 0; t < r->T; t++) {
                const uint16_t *b4 = r->b04 + (size_t)t * r->P, *b8 = r->b08 + (size_t)t * r->P;
                const uint8_t *s = r->scl + (size_t)t * (r->P / 4);
                int rc = i16 ? k1_ndvi_i16(b4, b8, s, r->off[t], r->H, r->W, r->ndvi16 + (size_t)t * r->P, nt)
                             : k1_ndvi("simd_div", b4, b8, s, r->off[t], r->H, r->W, r->ndvi + (size_t)t * r->P, nt);
                if (rc) return rc;
            }
            return i16 ? k2_median_dm_i16(r->ndvi16, r->T, r->P, r->out, nt)
                       : k2_median_dm("dm_net_simd", r->ndvi, r->T, r->P, r->out, nt);
        }
        return -1;
    }
    if (!strcmp(o->kernel, "k3"))
        return k3_gistar(v, r->comp, r->out, r->H, r->W, o->radius, nt, &r->scr);
    if (!strcmp(o->kernel, "xpose")) {
        /* blocked transpose [T][P] -> [P][T], threaded over pixel blocks */
        const size_t B = 256;
        for (size_t p0 = 0; p0 < r->P; p0 += B) {
            size_t pe = p0 + B < r->P ? p0 + B : r->P;
            for (int t = 0; t < r->T; t++) {
                const float *src = r->ndvi + (size_t)t * r->P;
                for (size_t q = p0; q < pe; q++) r->pm[q * r->T + t] = src[q];
            }
        }
        return 0;
    }
    return -1;
}

int main(int argc, char **argv) {
    opts_t o = {"data/w2048", "k2", "dm_net_simd", NULL, 1, 10, 2, 3, 2745, 47, 2048, 10980, -1};
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i];
        const char *val = i + 1 < argc ? argv[i + 1] : NULL;
        if (!strcmp(a, "--data") && val) { o.data = val; i++; }
        else if (!strcmp(a, "--kernel") && val) { o.kernel = val; i++; }
        else if (!strcmp(a, "--variant") && val) { o.variant = val; i++; }
        else if (!strcmp(a, "--check") && val) { o.check = val; i++; }
        else if (!strcmp(a, "--threads") && val) { o.threads = atoi(val); i++; }
        else if (!strcmp(a, "--reps") && val) { o.reps = atoi(val); i++; }
        else if (!strcmp(a, "--warmup") && val) { o.warmup = atoi(val); i++; }
        else if (!strcmp(a, "--radius") && val) { o.radius = atoi(val); i++; }
        else if (!strcmp(a, "--rows") && val) { o.rows = atoi(val); i++; }
        else if (!strcmp(a, "--T") && val) { o.T = atoi(val); i++; }
        else if (!strcmp(a, "--W") && val) { o.W = atoi(val); i++; }
        else if (!strcmp(a, "--sweep") && val) { o.sweep = atof(val); i++; }
        else { fprintf(stderr, "unknown or incomplete option %s (see the header of src/bench.c)\n", a); return 2; }
    }
    run_t r;
    memset(&r, 0, sizeof r);
    r.o = &o;
    char sd[4096], td[4096];
    snprintf(sd, sizeof sd, "%s/stack", o.data);
    snprintf(td, sizeof td, "%s/tile", o.data);
    int is_k2 = !strcmp(o.kernel, "k2"), is_k3 = !strcmp(o.kernel, "k3"), is_x = !strcmp(o.kernel, "xpose");
    size_t out_bytes;

    if (!strcmp(o.kernel, "k1") || !strcmp(o.kernel, "k1q")) {
        r.H = !strcmp(o.kernel, "k1q") ? o.rows - o.rows % 2 : o.tile;
        r.W = o.tile;
        r.P = (size_t)r.H * r.W;
        uint16_t *b04 = load(td, "b04.u16", (size_t)o.tile * o.tile * 2);
        uint16_t *b08 = load(td, "b08.u16", (size_t)o.tile * o.tile * 2);
        r.scl = load(td, "scl.u8", (size_t)(o.tile / 2) * (o.tile / 2));
        r.b04 = b04; r.b08 = b08;
        r.off = load(td, "offset.i32", sizeof(int));
        if (!strcmp(o.kernel, "k1q") && strncmp(o.variant, "bip", 3) == 0) {
            r.N = atoi(o.variant + 3);
            if (r.N < 4) { fprintf(stderr, "bipN needs N >= 4\n"); return 2; }
            r.bip = xmalloc(r.P * r.N * 2);
            for (size_t q = 0; q < r.P; q++) {
                uint16_t *rec = r.bip + q * r.N;
                for (int k = 0; k < r.N; k++) rec[k] = (uint16_t)(1000 + 37 * k);  /* other bands */
                rec[2] = b04[q];
                rec[3] = b08[q];
            }
        }
        out_bytes = r.P * (strcmp(o.variant, "auto_i16") ? 4 : 2);
    } else {
        r.T = o.T; r.H = r.W = o.W;
        r.P = (size_t)r.H * r.W;
        r.b04 = load(sd, "b04.u16", (size_t)r.T * r.P * 2);
        r.b08 = load(sd, "b08.u16", (size_t)r.T * r.P * 2);
        r.scl = load(sd, "scl.u8", (size_t)r.T * (r.P / 4));
        r.off = load(sd, "offsets.i32", sizeof(int) * r.T);
        int need_f = is_k3 || is_x || (is_k2 && (strncmp(o.variant, "pm_", 3) == 0 ||
                                                 strncmp(o.variant, "dm_net_a", 8) == 0 ||
                                                 strcmp(o.variant, "dm_net_simd") == 0 ||
                                                 strcmp(o.variant, "unfused_f32") == 0 ||
                                                 strcmp(o.variant, "dm_net_i16") == 0 || o.sweep >= 0));
        if (need_f) {
            r.ndvi = xmalloc(r.T * r.P * sizeof(float));
            uint8_t *scl_used = r.scl;
            if (o.sweep >= 0) {                      /* mask ignored: every SCL valid */
                scl_used = xmalloc((size_t)r.T * (r.P / 4));
                memset(scl_used, 4, (size_t)r.T * (r.P / 4));
            }
            for (int t = 0; t < r.T; t++)
                k1_ndvi("simd_div", r.b04 + (size_t)t * r.P, r.b08 + (size_t)t * r.P,
                        scl_used + (size_t)t * (r.P / 4), r.off[t], r.H, r.W,
                        r.ndvi + (size_t)t * r.P, o.threads);
            if (o.sweep >= 0) {
                sweep_mask(r.ndvi, r.T, r.P, o.sweep);
                if (strncmp(o.variant, "fused", 5) == 0 || strncmp(o.variant, "unfused", 7) == 0) {
                    fprintf(stderr, "--sweep applies to pm_* and dm_* variants\n");
                    return 2;
                }
            }
        }
        if (is_k2 && (!strcmp(o.variant, "dm_net_i16") || !strcmp(o.variant, "unfused_i16"))) {
            r.ndvi16 = xmalloc(r.T * r.P * 2);
            if (!strcmp(o.variant, "dm_net_i16")) quantize(r.ndvi, r.ndvi16, r.T * r.P);
        }
        if (is_k2 && !strncmp(o.variant, "pm_", 3)) {
            r.pm = xmalloc(r.P * r.T * sizeof(float));
            for (size_t q = 0; q < r.P; q++)
                for (int t = 0; t < r.T; t++) r.pm[q * r.T + t] = r.ndvi[(size_t)t * r.P + q];
        }
        if (is_x) r.pm = xmalloc(r.P * r.T * sizeof(float));
        if (is_k3) {
            r.comp = xmalloc(r.P * sizeof(float));
            if (k2_median_dm("dm_net_simd", r.ndvi, r.T, r.P, r.comp, o.threads)) {
                fprintf(stderr, "composite failed\n");
                return 1;
            }
            r.scr.f1 = xmalloc(r.P * sizeof(float));
            r.scr.f2 = xmalloc(r.P * sizeof(float));
            if (!strcmp(o.variant, "sat64")) {
                r.scr.d1 = xmalloc((size_t)(r.H + 1) * (r.W + 1) * sizeof(double));
                r.scr.d2 = xmalloc((size_t)(r.H + 1) * (r.W + 1) * sizeof(double));
            }
        }
        out_bytes = r.P * sizeof(float);
    }
    r.out = xmalloc(out_bytes);

    for (int w = 0; w < o.warmup; w++) {
        int rc = run_once(&r);
        if (rc) { fprintf(stderr, "variant %s/%s failed: %d\n", o.kernel, o.variant, rc); return 1; }
    }
    double *ts = xmalloc(sizeof(double) * (o.reps > 0 ? o.reps : 1));
    for (int k = 0; k < o.reps; k++) {
        double t0 = eok_now();
        int rc = run_once(&r);
        ts[k] = eok_now() - t0;
        if (rc) { fprintf(stderr, "variant %s/%s failed: %d\n", o.kernel, o.variant, rc); return 1; }
    }
    qsort(ts, o.reps, sizeof(double), cmpd);
    double med = ts[o.reps / 2], q1 = ts[o.reps / 4], q3 = ts[(3 * o.reps) / 4];

    /* correctness against a float32 reference */
    double maxerr = -1;
    long nanmis = -1, nvalid = 0;
    if (o.check) {
        FILE *f = fopen(o.check, "rb");
        if (!f) { fprintf(stderr, "cannot open %s\n", o.check); return 1; }
        float *ref = xmalloc(r.P * sizeof(float));
        if (fread(ref, sizeof(float), r.P, f) != r.P) { fprintf(stderr, "short reference\n"); return 1; }
        fclose(f);
        maxerr = 0; nanmis = 0;
        int i16out = !strcmp(o.variant, "auto_i16");
        for (size_t q = 0; q < r.P; q++) {
            float g = i16out ? (((int16_t *)r.out)[q] == 32767 ? NAN : ((int16_t *)r.out)[q] * 1e-4f) : r.out[q];
            float w = ref[q];
            if ((g != g) != (w != w)) { nanmis++; continue; }
            if (w == w) { double e = fabs((double)g - w); if (e > maxerr) maxerr = e; nvalid++; }
        }
        free(ref);
    }
    printf("{\"kernel\":\"%s\",\"variant\":\"%s\",\"isa\":\"%s\",\"cc\":\"%s\",\"threads\":%d,"
           "\"H\":%d,\"W\":%d,\"T\":%d,\"px\":%zu,\"radius\":%d,\"sweep\":%.3f,\"reps\":%d,"
           "\"t_med\":%.6f,\"t_q1\":%.6f,\"t_q3\":%.6f,\"t_min\":%.6f,"
           "\"check_maxerr\":%.3g,\"check_nan_mismatch\":%ld,\"check_valid\":%ld}\n",
           o.kernel, o.variant, EOK_ISA, EOK_CC, o.threads, r.H, r.W, r.T, r.P,
           is_k3 ? o.radius : -1, o.sweep, o.reps, med, q1, q3, ts[0], maxerr, nanmis, nvalid);
    return 0;
}
