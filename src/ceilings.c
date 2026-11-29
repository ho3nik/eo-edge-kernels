/* Measured hardware ceilings for the roofline: bandwidth and peak throughput.
 *
 *   read   : sum of a float32 array          (bytes = N*4)
 *   copy   : a[i] = b[i]                      (bytes = N*8, STREAM convention)
 *   triad  : a[i] = b[i] + s*c[i]             (bytes = N*12, STREAM convention)
 *   fma    : independent vector FMA chains    (2 flops per lane per FMA)
 *   minmax : independent int16 min+max chains (2 ops per lane per pair)
 *   div    : independent float32 divide chains (1 op per lane)
 *
 * STREAM convention: write-allocate traffic is not counted, the same as in the
 * kernels' compulsory-traffic counts, so the two sides of the roofline agree.
 * Each test reports the best of `reps` runs (a ceiling is a best case).
 *
 * Usage: ceilings [--threads N] [--mb MiB_per_array] [--reps R]
 * Output: one JSON object per line.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "par.h"
#include "simd.h"

typedef struct {
    float *a, *b, *c;
    size_t n;
    double sink[64];
    long iters;
} ctx_t;

static void init_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)tid;
    for (size_t i = lo; i < hi; i++) { c->a[i] = 1.0f; c->b[i] = 2.0f; c->c[i] = 0.5f; }
}

static void read_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    vf32 s0 = vf32_set1(0), s1 = s0, s2 = s0, s3 = s0, s4 = s0, s5 = s0, s6 = s0, s7 = s0;
    size_t i = lo, L = VF32_LANES;
    for (; i + 8 * L <= hi; i += 8 * L) {
        s0 = vf32_add(s0, vf32_load(c->b + i));
        s1 = vf32_add(s1, vf32_load(c->b + i + L));
        s2 = vf32_add(s2, vf32_load(c->b + i + 2 * L));
        s3 = vf32_add(s3, vf32_load(c->b + i + 3 * L));
        s4 = vf32_add(s4, vf32_load(c->b + i + 4 * L));
        s5 = vf32_add(s5, vf32_load(c->b + i + 5 * L));
        s6 = vf32_add(s6, vf32_load(c->b + i + 6 * L));
        s7 = vf32_add(s7, vf32_load(c->b + i + 7 * L));
    }
    vf32 s = vf32_add(vf32_add(vf32_add(s0, s1), vf32_add(s2, s3)),
                      vf32_add(vf32_add(s4, s5), vf32_add(s6, s7)));
    float tmp[64];
    vf32_store(tmp, s);
    double acc = 0;
    for (int k = 0; k < VF32_LANES; k++) acc += tmp[k];
    for (; i < hi; i++) acc += c->b[i];
    c->sink[tid] += acc;
}

static void copy_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)tid;
    memcpy(c->a + lo, c->b + lo, (hi - lo) * sizeof(float));
}

static void triad_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)tid;
    const float s = 3.0f;
    for (size_t i = lo; i < hi; i++) c->a[i] = c->b[i] + s * c->c[i];
}

#define CH 12
static void fma_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    vf32 acc[CH], m = vf32_set1(0.999999f), k = vf32_set1(1e-7f);
    for (int j = 0; j < CH; j++) acc[j] = vf32_set1(1.0f + j);
    for (long it = 0; it < c->iters; it++)
        for (int j = 0; j < CH; j++) acc[j] = vf32_fma(acc[j], m, k);
    float tmp[64];
    double s = 0;
    for (int j = 0; j < CH; j++) { vf32_store(tmp, acc[j]); s += tmp[0]; }
    c->sink[tid] += s;
}

static void minmax_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    vi16 v[CH], a = vi16_set1(1000), b = vi16_set1(-1000);
    for (int j = 0; j < CH; j++) v[j] = vi16_set1((int16_t)(j * 7));
    for (long it = 0; it < c->iters; it++)
        for (int j = 0; j < CH; j++) v[j] = vi16_max(vi16_min(v[j], a), b);
    int16_t tmp[64];
    double s = 0;
    for (int j = 0; j < CH; j++) { vi16_store(tmp, v[j]); s += tmp[0]; }
    c->sink[tid] += s;
}

static void div_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    vf32 d[CH], num = vf32_set1(1.0000001f);
    for (int j = 0; j < CH; j++) d[j] = vf32_set1(1.0f + 0.01f * j);
    for (long it = 0; it < c->iters; it++)
        for (int j = 0; j < CH; j++) d[j] = vf32_div(num, d[j]);
    float tmp[64];
    double s = 0;
    for (int j = 0; j < CH; j++) { vf32_store(tmp, d[j]); s += tmp[0]; }
    c->sink[tid] += s;
}

static double best_time(eok_range_fn fn, ctx_t *c, size_t n, int nt, size_t grain, int reps) {
    double best = 1e30;
    for (int r = 0; r < reps; r++) {
        double t0 = eok_now();
        eok_parallel_for(n, nt, grain, fn, c);
        double dt = eok_now() - t0;
        if (dt < best) best = dt;
    }
    return best;
}

int main(int argc, char **argv) {
    int nt = 1, reps = 10;
    double mb = 256;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) nt = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--mb") && i + 1 < argc) mb = atof(argv[++i]);
        else if (!strcmp(argv[i], "--reps") && i + 1 < argc) reps = atoi(argv[++i]);
        else { fprintf(stderr, "usage: %s [--threads N] [--mb MiB] [--reps R]\n", argv[0]); return 2; }
    }
    ctx_t c;
    memset(&c, 0, sizeof c);
    c.n = (size_t)(mb * 1024 * 1024 / sizeof(float));
    c.n -= c.n % (64 * 16);
    c.a = malloc(c.n * sizeof(float));
    c.b = malloc(c.n * sizeof(float));
    c.c = malloc(c.n * sizeof(float));
    if (!c.a || !c.b || !c.c) { fprintf(stderr, "alloc failed\n"); return 1; }
    size_t grain = 4096;
    eok_parallel_for(c.n, nt, grain, init_fn, &c);       /* first touch per thread */

    double t;
    t = best_time(read_fn, &c, c.n, nt, grain, reps);
    printf("{\"test\":\"read\",\"isa\":\"%s\",\"threads\":%d,\"MiB\":%.0f,\"GBps\":%.3f}\n",
           EOK_ISA, nt, mb, c.n * 4.0 / t / 1e9);
    t = best_time(copy_fn, &c, c.n, nt, grain, reps);
    printf("{\"test\":\"copy\",\"isa\":\"%s\",\"threads\":%d,\"MiB\":%.0f,\"GBps\":%.3f}\n",
           EOK_ISA, nt, mb, c.n * 8.0 / t / 1e9);
    t = best_time(triad_fn, &c, c.n, nt, grain, reps);
    printf("{\"test\":\"triad\",\"isa\":\"%s\",\"threads\":%d,\"MiB\":%.0f,\"GBps\":%.3f}\n",
           EOK_ISA, nt, mb, c.n * 12.0 / t / 1e9);

    c.iters = 20000000L / (VF32_LANES >= 8 ? 4 : 1);
    t = best_time(fma_fn, &c, (size_t)nt, nt, 1, reps > 5 ? 5 : reps);
    printf("{\"test\":\"fma\",\"isa\":\"%s\",\"threads\":%d,\"GFLOPs\":%.3f}\n",
           EOK_ISA, nt, (double)nt * c.iters * CH * VF32_LANES * 2 / t / 1e9);
    t = best_time(minmax_fn, &c, (size_t)nt, nt, 1, reps > 5 ? 5 : reps);
    printf("{\"test\":\"minmax_i16\",\"isa\":\"%s\",\"threads\":%d,\"GOPs\":%.3f}\n",
           EOK_ISA, nt, (double)nt * c.iters * CH * VI16_LANES * 2 / t / 1e9);
    c.iters /= 8;
    t = best_time(div_fn, &c, (size_t)nt, nt, 1, reps > 5 ? 5 : reps);
    printf("{\"test\":\"div_f32\",\"isa\":\"%s\",\"threads\":%d,\"GOPs\":%.3f}\n",
           EOK_ISA, nt, (double)nt * c.iters * CH * VF32_LANES / t / 1e9);

    double s = 0;
    for (int k = 0; k < 64; k++) s += c.sink[k];
    fprintf(stderr, "sink %g\n", s);
    free(c.a); free(c.b); free(c.c);
    return 0;
}
