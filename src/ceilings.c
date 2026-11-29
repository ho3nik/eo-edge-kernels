/* Measured hardware ceilings for the pixel roofline.
 *
 * Bandwidth (STREAM convention: write-allocate traffic is not counted, the
 * same as the kernels' compulsory-traffic counts):
 *   read    sum of a float32 array          bytes = N*4
 *   read16  the same with 16-byte loads (the k-stream k = 1 reference)
 *   copy    a[i] = b[i]                      bytes = N*8
 *   triad   a[i] = b[i] + s*c[i]             bytes = N*12
 *   kstream k planes visited round robin, g bytes per visit, each plane read
 *           sequentially. Planes are --plane-mb (2 MiB, the int16 stack's
 *           date plane) apart: pitch = that power of two ("pow2") or that plus
 *           37 cache lines ("pad"); groups of k planes ("stripes") repeat
 *           until --kmb is covered, so streams sit as far apart as the
 *           kernels' streams at every k. Thread t reads the t-th slice
 *           of every plane, as the kernels split pixels. Loads are 16 bytes
 *           on every ISA and no load address depends on an earlier one; k = 1
 *           is a sequential 16-byte-load read and must come within 10% of
 *           `read` where `read` also uses 16-byte vectors (NEON); the
 *           analysis checks it.
 *           --pfd D adds a software prefetch D bytes ahead in the same
 *           stream, once per 64-byte line (the kernels' pad+pf ceiling).
 *   branch  ns per branch on random vs constant loaded bits: the branch
 *           misprediction penalty for the RQ3 cross-check
 * Throughput (independent dependency chains in registers):
 *   fma, minmax_f32, minmax_i16, add_f32, div_f32   vector, per lane
 *   minmax_scalar                                    scalar float min+max
 *
 * Usage: ceilings [--threads N] [--cpus 4-7] [--tests read,kstream,...]
 *                 [--mb MiB] [--reps R] [--k 1,47,141] [--g 16,64,1024]
 *                 [--pitch pow2,pad] [--kmb MiB] [--events a,b,...]
 * Output: one JSON object per line; each test reports the best and the
 * median of `reps` runs (a ceiling is a best case; the median shows spread).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "par.h"
#include "simd.h"
#include "sysinfo.h"

typedef struct {
    float *a, *b, *c;
    size_t n;
    double sink[EOK_MAX_THREADS];
    long iters;
    /* kstream */
    const char *buf;
    size_t S, pitch, g, pfd, stripes;
    int k, nt;
    long passes;
    /* branch penalty */
    const uint8_t *bits;
    size_t nbits;
} ctx_t;

static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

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

/* the same read with 16-byte loads: the reference for the k-stream k = 1
 * check on ISAs whose vectors are wider than 16 bytes */
static void read16_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    v128f s0 = v128_zero(), s1 = s0, s2 = s0, s3 = s0, s4 = s0, s5 = s0, s6 = s0, s7 = s0;
    const char *b = (const char *)(c->b + lo);
    size_t n = (hi - lo) * sizeof(float), i = 0;
    for (; i + 128 <= n; i += 128) {
        s0 = v128_add(s0, v128_load(b + i));
        s1 = v128_add(s1, v128_load(b + i + 16));
        s2 = v128_add(s2, v128_load(b + i + 32));
        s3 = v128_add(s3, v128_load(b + i + 48));
        s4 = v128_add(s4, v128_load(b + i + 64));
        s5 = v128_add(s5, v128_load(b + i + 80));
        s6 = v128_add(s6, v128_load(b + i + 96));
        s7 = v128_add(s7, v128_load(b + i + 112));
    }
    v128f s = v128_add(v128_add(v128_add(s0, s1), v128_add(s2, s3)), v128_add(v128_add(s4, s5), v128_add(s6, s7)));
    c->sink[tid] += v128_first(s);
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

/* ------------------------------------------------------------- kstream */
/* Visit order: round r reads bytes [r*g, (r+1)*g) of stream 0, then of
 * stream 1, ..., stream k-1. The stream pointer advances by `pitch` inside a
 * round and every load address is independent of earlier loads, so the loop
 * is limited by the memory system, not by an address dependency chain (a
 * first version that computed the next address with selects was latency-bound
 * at about 0.6x STREAM for k = 1). k = 1 is a plain sequential read with the
 * same 16-byte loads. */
static void kstream_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    const size_t span = c->S / (size_t)c->nt, g = c->g, pitch = c->pitch, k = (size_t)c->k, pfd = c->pfd;
    v128f a0 = v128_zero(), a1 = a0, a2 = a0, a3 = a0;
    for (long rep = 0; rep < c->passes; rep++)
    for (size_t st = 0; st < c->stripes; st++) {
        /* stripe st: k planes of S bytes, `pitch` apart (as the kernels' date
         * planes); thread tid reads slice tid of each */
        const char *base = c->buf + st * k * pitch + (size_t)tid * span;
        if (k == 1) {
            v128f b0 = v128_zero(), b1 = b0, b2 = b0, b3 = b0;
            for (size_t o = 0; o + 128 <= span; o += 128) {
                if (pfd) { __builtin_prefetch(base + o + pfd, 0, 3); __builtin_prefetch(base + o + 64 + pfd, 0, 3); }
                a0 = v128_add(a0, v128_load(base + o));
                a1 = v128_add(a1, v128_load(base + o + 16));
                a2 = v128_add(a2, v128_load(base + o + 32));
                a3 = v128_add(a3, v128_load(base + o + 48));
                b0 = v128_add(b0, v128_load(base + o + 64));
                b1 = v128_add(b1, v128_load(base + o + 80));
                b2 = v128_add(b2, v128_load(base + o + 96));
                b3 = v128_add(b3, v128_load(base + o + 112));
            }
            a0 = v128_add(a0, v128_add(v128_add(b0, b1), v128_add(b2, b3)));
            continue;
        }
        for (size_t off = 0; off < span; off += g) {
            const char *q = base + off;
            const int line = (off & 63) == 0;
            if (pfd && line) {
                for (size_t i = 0; i < k; i++) __builtin_prefetch(q + i * pitch + pfd, 0, 3);
            }
            if (g == 16) {
                size_t i = 0;
                for (; i + 4 <= k; i += 4, q += 4 * pitch) {
                    a0 = v128_add(a0, v128_load(q));
                    a1 = v128_add(a1, v128_load(q + pitch));
                    a2 = v128_add(a2, v128_load(q + 2 * pitch));
                    a3 = v128_add(a3, v128_load(q + 3 * pitch));
                }
                /* k % 4 leftover streams, each into its own accumulator so
                 * small k is not limited by one add dependency chain */
                if (i < k) { a0 = v128_add(a0, v128_load(q)); q += pitch; i++; }
                if (i < k) { a1 = v128_add(a1, v128_load(q)); q += pitch; i++; }
                if (i < k) { a2 = v128_add(a2, v128_load(q)); }
            } else {
                for (size_t i = 0; i < k; i++, q += pitch)
                    for (size_t u = 0; u < g; u += 64) {
                        a0 = v128_add(a0, v128_load(q + u));
                        a1 = v128_add(a1, v128_load(q + u + 16));
                        a2 = v128_add(a2, v128_load(q + u + 32));
                        a3 = v128_add(a3, v128_load(q + u + 48));
                    }
            }
        }
    }
    c->sink[tid] += v128_first(v128_add(v128_add(a0, a1), v128_add(a2, a3)));
}

/* --------------------------------------------------------- throughput */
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

static void add_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    vf32 acc[CH], k = vf32_set1(1e-7f);
    for (int j = 0; j < CH; j++) acc[j] = vf32_set1(1.0f + j);
    for (long it = 0; it < c->iters; it++)
        for (int j = 0; j < CH; j++) acc[j] = vf32_add(acc[j], k);
    float tmp[64];
    double s = 0;
    for (int j = 0; j < CH; j++) { vf32_store(tmp, acc[j]); s += tmp[0]; }
    c->sink[tid] += s;
}

static void minmax_i16_fn(size_t lo, size_t hi, int tid, void *p) {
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

static void minmax_f32_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    vf32 v[CH], a = vf32_set1(1000.0f), b = vf32_set1(-1000.0f);
    for (int j = 0; j < CH; j++) v[j] = vf32_set1((float)(j * 7));
    for (long it = 0; it < c->iters; it++)
        for (int j = 0; j < CH; j++) v[j] = vf32_max(vf32_min(v[j], a), b);
    float tmp[64];
    double s = 0;
    for (int j = 0; j < CH; j++) { vf32_store(tmp, v[j]); s += tmp[0]; }
    c->sink[tid] += s;
}

#if defined(__aarch64__)
#define SMIN(a, b) __builtin_fminf(a, b)
#define SMAX(a, b) __builtin_fmaxf(a, b)
#else
#define SMIN(a, b) ((a) < (b) ? (a) : (b))
#define SMAX(a, b) ((a) < (b) ? (b) : (a))
#endif
static void minmax_scalar_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    float v[CH];
    volatile float av = 1000.0f, bv = -1000.0f;
    float a = av, b = bv;
    for (int j = 0; j < CH; j++) v[j] = (float)(j * 7);
    for (long it = 0; it < c->iters; it++)
        for (int j = 0; j < CH; j++) v[j] = SMAX(SMIN(v[j], a), b);
    double s = 0;
    for (int j = 0; j < CH; j++) s += v[j];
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

/* ------------------------------------------------------ branch penalty */
/* A branch on a loaded bit, each side with an empty asm so the compiler cannot
 * turn it into a select. Random bits mispredict about half the time; constant
 * bits never do. penalty = (t_random - t_constant) / (0.5 * n), checked with
 * the mispredict counter when one is available. */
static void branch_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    long a = 0, b = 0;
    for (long it = 0; it < c->iters; it++)
        for (size_t i = 0; i < c->nbits; i++) {
            if (c->bits[i]) { a++; __asm__ volatile(""); }
            else { b += 3; __asm__ volatile(""); }
        }
    c->sink[tid] += (double)(a + b);
}

/* ------------------------------------------------------------- driver */
typedef struct {
    double best, med;
    double t[64];
    int n;
} stat2;

static stat2 timeit(int team, eok_range_fn fn, ctx_t *c, size_t n, int nt, size_t grain, int reps,
                    eok_pmu *pmu) {
    double t[64];
    if (reps > 64) reps = 64;
    if (pmu) eok_pmu_start(pmu);
    for (int r = 0; r < reps; r++) {
        double t0 = eok_now();
        if (team) eok_team(nt, fn, c);
        else eok_parallel_for(n, nt, grain, fn, c);
        t[r] = eok_now() - t0;
    }
    if (pmu) eok_pmu_stop(pmu);
    stat2 s;
    memcpy(s.t, t, sizeof(double) * (size_t)reps);
    s.n = reps;
    qsort(t, (size_t)reps, sizeof(double), cmpd);
    s.best = t[0];
    s.med = t[reps / 2];
    return s;
}

/* huge-page backing of this process (Linux), to tell which page size the
 * k-stream buffer really got */
static long anon_huge_kb(void) {
    FILE *f = fopen("/proc/self/smaps_rollup", "r");
    if (!f) return -1;
    char line[256];
    long v = -1;
    while (fgets(line, sizeof line, f))
        if (!strncmp(line, "AnonHugePages:", 14)) { v = strtol(line + 14, NULL, 10); break; }
    fclose(f);
    return v;
}

static int has(const char *list, const char *name) {
    size_t n = strlen(name);
    for (const char *p = list; (p = strstr(p, name)); p += n)
        if ((p == list || p[-1] == ',') && (p[n] == 0 || p[n] == ',')) return 1;
    return 0;
}

static void emit(const char *test, int nt, const char *unit, double work, stat2 s, const char *extra) {
    printf("{\"test\":\"%s\",\"isa\":\"%s\",\"threads\":%d,\"cpus\":\"", test, EOK_ISA, nt);
    for (int i = 0; i < eok_ncpus && i < nt; i++) printf("%s%d", i ? "," : "", eok_cpus[i]);
    printf("\",\"unit\":\"%s\",\"best\":%.4f,\"median\":%.4f,\"reps\":[", unit, work / s.best / 1e9,
           work / s.med / 1e9);
    for (int i = 0; i < s.n; i++) printf("%s%.4f", i ? "," : "", work / s.t[i] / 1e9);
    printf("]%s}\n", extra ? extra : "");
    fflush(stdout);
}

int main(int argc, char **argv) {
    int nt = 1, reps = 10, cpus[EOK_MAX_THREADS], ncpu = 0;
    double mb = 256, kmb = 512, min_s = 0.5, plane_mb = 2;
    const char *tests = "read,read16,copy,triad,fma,add_f32,minmax_f32,minmax_i16,minmax_scalar,div_f32,branch,kstream";
    const char *klist = "1,47,141", *glist = "16,64", *pitches = "pow2,pad", *events = "", *pflist = "0";
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--threads") && i + 1 < argc) nt = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--cpus") && i + 1 < argc) ncpu = eok_parse_cpus(argv[++i], cpus, EOK_MAX_THREADS);
        else if (!strcmp(argv[i], "--mb") && i + 1 < argc) mb = atof(argv[++i]);
        else if (!strcmp(argv[i], "--kmb") && i + 1 < argc) kmb = atof(argv[++i]);
        else if (!strcmp(argv[i], "--reps") && i + 1 < argc) reps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--min-seconds") && i + 1 < argc) min_s = atof(argv[++i]);
        else if (!strcmp(argv[i], "--tests") && i + 1 < argc) tests = argv[++i];
        else if (!strcmp(argv[i], "--k") && i + 1 < argc) klist = argv[++i];
        else if (!strcmp(argv[i], "--g") && i + 1 < argc) glist = argv[++i];
        else if (!strcmp(argv[i], "--pitch") && i + 1 < argc) pitches = argv[++i];
        else if (!strcmp(argv[i], "--events") && i + 1 < argc) events = argv[++i];
        else if (!strcmp(argv[i], "--pfd") && i + 1 < argc) pflist = argv[++i];
        else if (!strcmp(argv[i], "--plane-mb") && i + 1 < argc) plane_mb = atof(argv[++i]);
        else {
            fprintf(stderr, "usage: %s [--threads N] [--cpus LIST] [--tests LIST] [--mb MiB] [--reps R]\n"
                            "          [--k LIST] [--g LIST] [--pitch pow2,pad] [--pfd BYTES,...] [--kmb MiB]\n"
                            "          [--events LIST] [--min-seconds S]\n",
                    argv[0]);
            return 2;
        }
    }
    if (ncpu && eok_set_cpus(cpus, ncpu)) fprintf(stderr, "warning: pinning failed\n");
    if (nt > EOK_MAX_THREADS) nt = EOK_MAX_THREADS;

    ctx_t c;
    memset(&c, 0, sizeof c);
    c.nt = nt;
    stat2 s;
    if (has(tests, "read") || has(tests, "read16") || has(tests, "copy") || has(tests, "triad")) {
        c.n = (size_t)(mb * 1024 * 1024 / sizeof(float));
        c.n -= c.n % (64 * 16);
        c.a = malloc(c.n * sizeof(float));
        c.b = malloc(c.n * sizeof(float));
        c.c = malloc(c.n * sizeof(float));
        if (!c.a || !c.b || !c.c) { fprintf(stderr, "alloc failed\n"); return 1; }
        size_t grain = 4096;
        eok_parallel_for(c.n, nt, grain, init_fn, &c);          /* first touch per thread */
        if (has(tests, "read")) { s = timeit(0, read_fn, &c, c.n, nt, grain, reps, NULL); emit("read", nt, "GB/s", c.n * 4.0, s, NULL); }
        if (has(tests, "read16")) { s = timeit(0, read16_fn, &c, c.n, nt, grain, reps, NULL); emit("read16", nt, "GB/s", c.n * 4.0, s, NULL); }
        if (has(tests, "copy")) { s = timeit(0, copy_fn, &c, c.n, nt, grain, reps, NULL); emit("copy", nt, "GB/s", c.n * 8.0, s, NULL); }
        if (has(tests, "triad")) { s = timeit(0, triad_fn, &c, c.n, nt, grain, reps, NULL); emit("triad", nt, "GB/s", c.n * 12.0, s, NULL); }
        free(c.a); free(c.b); free(c.c);
    }

    struct { const char *name; eok_range_fn fn; double per_iter; long div; } thr[] = {
        {"fma", fma_fn, (double)CH * VF32_LANES * 2, 1},
        {"add_f32", add_fn, (double)CH * VF32_LANES, 1},
        {"minmax_f32", minmax_f32_fn, (double)CH * VF32_LANES * 2, 1},
        {"minmax_i16", minmax_i16_fn, (double)CH * VI16_LANES * 2, 1},
        {"minmax_scalar", minmax_scalar_fn, (double)CH * 2, 1},
        {"div_f32", div_fn, (double)CH * VF32_LANES, 8},
    };
    for (size_t q = 0; q < sizeof thr / sizeof thr[0]; q++) {
        if (!has(tests, thr[q].name)) continue;
        c.iters = 2000000L / thr[q].div;
        double t0 = eok_now();
        eok_team(nt, thr[q].fn, &c);                              /* calibrate */
        double dt = eok_now() - t0;
        c.iters = (long)(c.iters * (min_s / (dt > 1e-4 ? dt : 1e-4)));
        if (c.iters < 1000) c.iters = 1000;
        s = timeit(1, thr[q].fn, &c, 0, nt, 1, reps < 5 ? reps : 5, NULL);
        emit(thr[q].name, nt, "Gop/s", (double)nt * c.iters * thr[q].per_iter, s, NULL);
    }

    if (has(tests, "branch")) {
        static uint8_t bits[1 << 14];                   /* 16 KB: L1-resident */
        uint64_t st = 88172645463325252ULL;
        double tt[2];
        eok_pmu pm[2];
        c.bits = bits;
        c.nbits = sizeof bits;
        for (int rnd = 0; rnd < 2; rnd++) {
            for (size_t i = 0; i < sizeof bits; i++) {
                st ^= st << 13; st ^= st >> 7; st ^= st << 17;
                bits[i] = rnd ? (uint8_t)(st >> 63) : 1;
            }
            c.iters = 200;
            double t0 = eok_now();
            eok_team(nt, branch_fn, &c);
            double dt = eok_now() - t0;
            c.iters = (long)(c.iters * (min_s / (dt > 1e-4 ? dt : 1e-4))) + 1;
            eok_pmu_open(&pm[rnd], events, ncpu ? cpus[0] : 0);
            stat2 b = timeit(1, branch_fn, &c, 0, nt, 1, reps < 5 ? reps : 5, &pm[rnd]);
            tt[rnd] = b.med / (double)(c.iters * (long)c.nbits);
        }
        char extra[1024];
        int len = snprintf(extra, sizeof extra, ",\"ns_per_branch_const\":%.4f,\"ns_per_branch_random\":%.4f,"
                           "\"penalty_ns_at_half\":%.4f,\"pmu_const\":", tt[0] * 1e9, tt[1] * 1e9,
                           (tt[1] - tt[0]) / 0.5 * 1e9);
        FILE *mf = fmemopen(extra + len, sizeof extra - (size_t)len, "w");
        if (mf) { eok_pmu_json(mf, &pm[0]); fputs(",\"pmu_random\":", mf); eok_pmu_json(mf, &pm[1]); fclose(mf); }
        stat2 b;
        memset(&b, 0, sizeof b);
        b.best = b.med = tt[1];
        emit("branch", nt, "Gbranch/s", 1.0, b, extra);
        eok_pmu_close(&pm[0]);
        eok_pmu_close(&pm[1]);
    }

    if (has(tests, "kstream")) {
        int ks[64], nk = eok_parse_cpus(klist, ks, 64), gs[16], ng = eok_parse_cpus(glist, gs, 16);
        int pfs[8], npf = eok_parse_cpus(pflist, pfs, 8);
        size_t bytes = (size_t)(kmb * 1024 * 1024);
        char *buf = malloc(bytes + (size_t)256 * 4096 + 4096);
        if (!buf) { fprintf(stderr, "alloc failed\n"); return 1; }
        for (size_t i = 0; i + sizeof(float) <= bytes + (size_t)256 * 4096 + 4096; i += sizeof(float)) *(float *)(buf + i) = 1.0f;
        for (int a = 0; a < nk; a++)
            for (int b = 0; b < ng; b++)
                for (int pd = 0; pd < 2; pd++)
                for (int q = 0; q < npf; q++) {
                    if (!has(pitches, pd ? "pad" : "pow2")) continue;
                    c.pfd = (size_t)pfs[q];
                    size_t k = (size_t)ks[a], S = (size_t)(plane_mb * 1024 * 1024);
                    c.buf = buf;
                    c.k = (int)k;
                    c.g = (size_t)gs[b];
                    c.S = S;
                    c.pitch = S + (pd ? 37 * 64 : 0);
                    c.stripes = bytes / (k * c.pitch);
                    if (c.stripes < 1) { fprintf(stderr, "kstream: k=%zu needs --kmb >= %zu\n", k, k * c.pitch >> 20); continue; }
                    if (c.S / (size_t)nt % c.g) continue;
                    c.passes = 1;
                    double t0 = eok_now();
                    eok_team(nt, kstream_fn, &c);
                    double dt = eok_now() - t0;
                    c.passes = (long)(min_s / (dt > 1e-4 ? dt : 1e-4)) + 1;
                    eok_pmu pmu;
                    eok_pmu_open(&pmu, events, ncpu ? cpus[0] : 0);
                    s = timeit(1, kstream_fn, &c, 0, nt, 1, reps < 5 ? reps : 5, &pmu);
                    double work = (double)k * (double)S * (double)c.stripes * (double)c.passes;
                    char extra[1024];
                    int len = snprintf(extra, sizeof extra,
                                       ",\"k\":%zu,\"g\":%zu,\"pitch\":\"%s\",\"pf_bytes\":%zu,\"plane_bytes\":%zu,"
                                       "\"stripes\":%zu,\"bytes_per_rep\":%.0f,\"anon_huge_kb\":%ld,\"pmu_reps\":%d,\"pmu\":",
                                       k, c.g, pd ? "pad" : "pow2", c.pfd, S, c.stripes, work, anon_huge_kb(), reps < 5 ? reps : 5);
                    FILE *mf = fmemopen(extra + len, sizeof extra - (size_t)len, "w");
                    if (mf) { eok_pmu_json(mf, &pmu); fclose(mf); }
                    eok_pmu_close(&pmu);
                    emit("kstream", nt, "GB/s", work, s, extra);
                }
        free(buf);
    }

    double sum = 0;
    for (int k = 0; k < EOK_MAX_THREADS; k++) sum += c.sink[k];
    fprintf(stderr, "sink %g\n", sum);
    return 0;
}
