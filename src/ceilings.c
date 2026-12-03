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
 * Frame maps (DESIGN §2f, v6.4), k-stream only:
 *   --frames          read the frame of every page of the buffer and report,
 *                     per point, the over-full shares m2 (L2) and m3 (L3),
 *                     the first stripe's m2, the frame-offset break share
 *                     d_share and the pages whose frame moved during the run
 *   --mlock           lock the buffer before timing (frames cannot move by
 *                     reclaim; the run script also bars compaction from
 *                     moving locked pages)
 *   --stripe-times    one extra untimed pass, timed stripe by stripe (1 thread),
 *                     reported with each stripe's m2
 *   --framemap FILE   write the raw frame map (physmap.h format)
 *   --l2 SETS,WAYS / --l3 SETS,WAYS   cache geometry, if sysfs lacks it
 * Output: one JSON object per line; each test reports the best and the
 * median of `reps` runs (a ceiling is a best case; the median shows spread).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <fcntl.h>
#include <stdint.h>
#include <sys/mman.h>
#include <time.h>
#include <unistd.h>
#include "par.h"
#include "simd.h"
#include "sysinfo.h"
#include "kstream_gen.h"
#include "physmap.h"

typedef struct {
    float *a, *b, *c;
    size_t n;
    double sink[EOK_MAX_THREADS];
    long iters;
    /* kstream */
    const char *buf;
    size_t S, pitch, g, pfd, stripes, step;
    int k, nt;
    long passes;
    ks_fn gen;                    /* generated loop for (k, g, prefetch), or NULL */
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
 * round, so no load address depends on an earlier load (a first version that
 * computed the next address with selects was latency-bound at about 0.6x
 * STREAM for k = 1).
 *
 * For the design's k list the visits run in generated straight-line loops
 * (tools/gen_kstream.py), one shape for every k, so instructions per byte are
 * nearly constant (tools/kstream_ipb.py measures them per build). Other k use
 * the generic loop below, flagged "loop":"generic" in the output. */
static void kstream_fn(size_t lo, size_t hi, int tid, void *p) {
    ctx_t *c = (ctx_t *)p;
    (void)lo; (void)hi;
    const size_t span = c->S / (size_t)c->nt, g = c->g, pitch = c->pitch, k = (size_t)c->k, pfd = c->pfd;
    if (c->gen) {                 /* the generated straight-line loop (kstream_gen.h) */
        v128f acc[8];
        for (int i = 0; i < 8; i++) acc[i] = v128_zero();
        for (long rep = 0; rep < c->passes; rep++)
            for (size_t st = 0; st < c->stripes; st++)
                c->gen(c->buf + st * k * pitch + (size_t)tid * span, span, pitch, pfd, acc);
        for (int i = 1; i < 8; i++) acc[0] = v128_add(acc[0], acc[i]);
        c->sink[tid] += v128_first(acc[0]);
        return;
    }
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

/* --stripe-times: the same reads on one thread, one stripe at a time, with a
 * clock read between stripes; ms[s] = milliseconds per pass over stripe s */
static void kstream_stripe_times(ctx_t *c, double *ms) {
    ctx_t c2 = *c;
    c2.stripes = 1;
    c2.passes = 1;
    c2.nt = 1;
    for (size_t s = 0; s < c->stripes; s++) ms[s] = 0;
    for (long p = 0; p < c->passes; p++)
        for (size_t s = 0; s < c->stripes; s++) {
            c2.buf = c->buf + s * (size_t)c->k * c->pitch;
            const double t0 = eok_now();
            kstream_fn(0, 0, 0, &c2);
            ms[s] += eok_now() - t0;
        }
    for (size_t s = 0; s < c->stripes; s++) ms[s] = ms[s] / (double)c->passes * 1e3;
    c->sink[0] += c2.sink[0];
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

/* size of the last-level data or unified cache seen by `cpu`, from sysfs;
 * 0 if the kernel does not report one. Buffers are sized to at least 4x
 * this (the STREAM rule), so a sweep cannot be served from the LLC: on the
 * boards that changes nothing (LLC <= 3 MB), on a server host it does. */
static size_t llc_bytes(int cpu) {
    size_t best = 0;
    int best_level = 0;
    for (int i = 0; i < 16; i++) {
        char path[128], buf[64];
        int level = 0;
        size_t sz = 0;
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/type", cpu, i);
        FILE *f = fopen(path, "r");
        if (!f) break;
        int ok = fgets(buf, sizeof buf, f) && strncmp(buf, "Instruction", 11);
        fclose(f);
        if (!ok) continue;
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/level", cpu, i);
        if ((f = fopen(path, "r"))) { if (fgets(buf, sizeof buf, f)) level = atoi(buf); fclose(f); }
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/size", cpu, i);
        if ((f = fopen(path, "r"))) {
            if (fgets(buf, sizeof buf, f)) {
                char *e;
                sz = strtoul(buf, &e, 10);
                if (*e == 'K') sz <<= 10; else if (*e == 'M') sz <<= 20;
            }
            fclose(f);
        }
        if (level > best_level || (level == best_level && sz > best)) { best_level = level; best = sz; }
    }
    return best;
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
    double mb = 0, kmb = 0, min_s = 0.5, plane_mb = 2;     /* 0: automatic size */
    const char *tests = "read,read16,copy,triad,fma,add_f32,minmax_f32,minmax_i16,minmax_scalar,div_f32,branch,kstream";
    const char *klist = "1,47,141", *glist = "16,64", *pitches = "pow2,pad", *events = "", *pflist = "0";
    const char *padlist = NULL;
    long shuffle = 0;
    double idle_s = 10;
    int touch_shuffle = 0;
    int frames = 0, do_mlock = 0, stripe_times = 0;      /* DESIGN §2f */
    const char *framemap = NULL;
    long l2s = 0, l2w = 0, l3s = 0, l3w = 0;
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
        else if (!strcmp(argv[i], "--pads") && i + 1 < argc) padlist = argv[++i];
        else if (!strcmp(argv[i], "--shuffle") && i + 1 < argc) shuffle = atol(argv[++i]);
        else if (!strcmp(argv[i], "--seconds") && i + 1 < argc) idle_s = atof(argv[++i]);
        else if (!strcmp(argv[i], "--touch") && i + 1 < argc) touch_shuffle = !strcmp(argv[++i], "shuffle");
        else if (!strcmp(argv[i], "--frames")) frames = 1;
        else if (!strcmp(argv[i], "--mlock")) do_mlock = 1;
        else if (!strcmp(argv[i], "--stripe-times")) stripe_times = frames = 1;
        else if (!strcmp(argv[i], "--framemap") && i + 1 < argc) { framemap = argv[++i]; frames = 1; }
        else if (!strcmp(argv[i], "--l2") && i + 1 < argc && !eok_parse_geom(argv[i + 1], &l2s, &l2w)) i++;
        else if (!strcmp(argv[i], "--l3") && i + 1 < argc && !eok_parse_geom(argv[i + 1], &l3s, &l3w)) i++;
        else {
            fprintf(stderr, "usage: %s [--threads N] [--cpus LIST] [--tests LIST] [--mb MiB] [--reps R]\n"
                            "          [--k LIST] [--g LIST] [--pitch pow2,pad] [--pads LINES,...] [--pfd BYTES,...]\n"
                            "          [--kmb MiB] [--shuffle SEED] [--seconds S (idle)] [--touch seq|shuffle]\n"
                            "          [--events LIST] [--min-seconds S]\n"
                            "          [--frames] [--mlock] [--stripe-times] [--framemap FILE] [--l2 S,W] [--l3 S,W]\n",
                    argv[0]);
            return 2;
        }
    }
    if (ncpu && eok_set_cpus(cpus, ncpu)) fprintf(stderr, "warning: pinning failed\n");
    if (nt > EOK_MAX_THREADS) nt = EOK_MAX_THREADS;
    /* buffer sizes: at least 4x the last-level cache, and at least 256 MiB
     * (STREAM arrays) or 512 MiB (k-stream footprint at every k) */
    const double llc_mb = (double)llc_bytes(ncpu ? cpus[0] : 0) / (1024.0 * 1024.0);
    if (mb <= 0) mb = 4 * llc_mb > 256 ? 4 * llc_mb : 256;
    if (kmb <= 0) kmb = 4 * llc_mb > 512 ? 4 * llc_mb : 512;
    /* one id per process: repetitions inside a process share its page
     * allocation, so the analysis resamples processes, not repetitions */
    char procid[48];
    snprintf(procid, sizeof procid, "%d-%lx", (int)getpid(), (unsigned long)(eok_now() * 1e6) & 0xffffffUL);
    char sizes[256];
    snprintf(sizes, sizeof sizes, ",\"llc_kb\":%.0f,\"array_mb\":%.0f,\"page\":%ld,\"proc\":\"%s\"",
             llc_mb * 1024, mb, sysconf(_SC_PAGESIZE), procid);

    ctx_t c;
    memset(&c, 0, sizeof c);
    c.nt = nt;
    stat2 s;
    if (has(tests, "read") || has(tests, "read16") || has(tests, "copy") || has(tests, "triad")) {
        c.n = (size_t)(mb * 1024 * 1024 / sizeof(float));
        c.n -= c.n % (64 * 16);
        c.a = eok_alloc(c.n * sizeof(float));
        c.b = eok_alloc(c.n * sizeof(float));
        c.c = eok_alloc(c.n * sizeof(float));
        if (!c.a || !c.b || !c.c) { fprintf(stderr, "alloc failed\n"); return 1; }
        size_t grain = 4096;
        eok_parallel_for(c.n, nt, grain, init_fn, &c);          /* first touch per thread */
        static const struct { const char *name; eok_range_fn fn; double bpe; } st[4] = {
            {"read", read_fn, 4}, {"read16", read16_fn, 4}, {"copy", copy_fn, 8}, {"triad", triad_fn, 12}};
        for (int q = 0; q < 4; q++) {
            if (!has(tests, st[q].name)) continue;
            eok_snap s0, s1;
            eok_snap_take(&s0, cpus, ncpu ? (ncpu < nt ? ncpu : nt) : 0);
            s = timeit(0, st[q].fn, &c, c.n, nt, grain, reps, NULL);
            eok_snap_take(&s1, cpus, ncpu ? (ncpu < nt ? ncpu : nt) : 0);
            char extra[1024];
            int len = snprintf(extra, sizeof extra, "%s,\"sys\":", sizes);
            FILE *mf = fmemopen(extra + len, sizeof extra - (size_t)len, "w");
            if (mf) { eok_snap_json(mf, &s0, &s1); fclose(mf); }
            emit(st[q].name, nt, "GB/s", (double)c.n * st[q].bpe, s, extra);
        }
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

    /* idle: count the given (typically DRAM-controller) events while this
     * process sleeps, so idle traffic can be subtracted from system-wide
     * DRAM counts. --seconds sets the window. */
    if (has(tests, "idle")) {
        eok_pmu pmu;
        eok_pmu_open(&pmu, events, ncpu ? cpus[0] : 0);
        eok_pmu_start(&pmu);
        const double t0 = eok_now();
        struct timespec ts = {(time_t)idle_s, (long)((idle_s - (double)(time_t)idle_s) * 1e9)};
        while (nanosleep(&ts, &ts)) {}
        const double dt = eok_now() - t0;
        eok_pmu_stop(&pmu);
        printf("{\"test\":\"idle\",\"isa\":\"%s\",\"threads\":0,\"seconds\":%.3f%s,\"pmu\":", EOK_ISA, dt, sizes);
        eok_pmu_json(stdout, &pmu);
        printf("}\n");
        fflush(stdout);
        eok_pmu_close(&pmu);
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
        /* pads in cache lines: --pads overrides --pitch (pow2 = 0 lines, pad = 37) */
        int pads[32], npad = 0;
        if (padlist) npad = eok_parse_cpus(padlist, pads, 32);
        else {
            if (has(pitches, "pow2")) pads[npad++] = 0;
            if (has(pitches, "pad")) pads[npad++] = 37;
        }
        int maxpad = 0;
        for (int i = 0; i < npad; i++) if (pads[i] > maxpad) maxpad = pads[i];
        /* footprint at every k: whole stripes of k planes, at least kmb in
         * total (rounded up, so a large k does not fall below the target) */
        const size_t target = (size_t)(kmb * 1024 * 1024), S = (size_t)(plane_mb * 1024 * 1024);
        size_t bytes = target;
        for (int a = 0; a < nk; a++) {
            size_t span = (size_t)ks[a] * (S + (size_t)maxpad * 64), st = (target + span - 1) / span;
            if (st * span > bytes) bytes = st * span;
        }
        /* 2 MiB aligned: plane 0 of every stripe starts on a huge-page boundary
         * at pad 0, and at an offset set only by the pad otherwise */
        char *buf = eok_alloc(bytes + 4096);
        if (!buf) { fprintf(stderr, "alloc failed\n"); return 1; }
        /* --touch shuffle: first-touch the pages in a random order, so the
         * kernel assigns physical frames in that order and the virtual layout
         * (L1D sets, TLB sets) stays the same while physical colors scatter */
        if (touch_shuffle) eok_touch_shuffle(buf, bytes + 4096);
        for (size_t i = 0; i + sizeof(float) <= bytes + 4096; i += sizeof(float)) *(float *)(buf + i) = 1.0f;
        const double contig = phys_contig(buf, bytes);
        const int colors = l2_colors(ncpu ? cpus[0] : 0);
        /* DESIGN §2f: lock the buffer, then map the frame of every page once */
        const int locked = do_mlock ? mlock(buf, bytes + 4096) == 0 : 0;
        const size_t psz = (size_t)sysconf(_SC_PAGESIZE), npg = (bytes + 4096 + psz - 1) / psz;
        uint64_t *map0 = NULL, *map1 = NULL;
        size_t mapped = 0;
        double dsh = -1;
        if (frames) {
            map0 = malloc(npg * sizeof *map0);
            map1 = malloc(npg * sizeof *map1);
            if (map0 && map1) mapped = eok_pfn_map(buf, npg * psz, map0);
            if (mapped == npg) dsh = eok_dshare(map0, npg, buf, colors);
            if (framemap && mapped && eok_write_pfnmap(framemap, buf, npg, map0))
                fprintf(stderr, "warning: cannot write %s\n", framemap);
            if (!l2s) eok_cache_geom(ncpu ? cpus[0] : 0, 2, &l2s, &l2w);
            if (!l3s) eok_cache_geom(ncpu ? cpus[0] : 0, 3, &l3s, &l3w);
        }
        /* configurations, optionally shuffled (--shuffle SEED) so that order
         * effects are randomized across the processes of one point */
        typedef struct { int k, g, pad, pfd; } kcfg;
        kcfg *cf = malloc(sizeof(kcfg) * (size_t)(nk * ng * npad * npf) + 1);
        int ncf = 0;
        for (int a = 0; a < nk; a++)
            for (int b = 0; b < ng; b++)
                for (int d = 0; d < npad; d++)
                    for (int q = 0; q < npf; q++) cf[ncf++] = (kcfg){ks[a], gs[b], pads[d], pfs[q]};
        if (shuffle) {
            unsigned long long x = (unsigned long long)shuffle * 6364136223846793005ULL + 1442695040888963407ULL;
            for (int i = ncf - 1; i > 0; i--) {
                x = x * 6364136223846793005ULL + 1442695040888963407ULL;
                int j = (int)((x >> 33) % (unsigned long long)(i + 1));
                kcfg t = cf[i]; cf[i] = cf[j]; cf[j] = t;
            }
        }
        for (int ci = 0; ci < ncf; ci++) {
            const size_t k = (size_t)cf[ci].k;
            c.pfd = (size_t)cf[ci].pfd;
            c.buf = buf;
            c.k = (int)k;
            c.g = (size_t)cf[ci].g;
            c.S = S;
            c.pitch = S + (size_t)cf[ci].pad * 64;
            c.stripes = (target + k * c.pitch - 1) / (k * c.pitch);
            if (c.S / (size_t)nt % c.g) continue;
            c.gen = ks_lookup(c.k, (int)c.g, c.pfd != 0, &c.step);
            if (c.gen && (c.S / (size_t)nt) % c.step) c.gen = NULL;
            c.passes = 1;
            double t0 = eok_now();
            eok_team(nt, kstream_fn, &c);
            double dt = eok_now() - t0;
            c.passes = (long)(min_s / (dt > 1e-4 ? dt : 1e-4)) + 1;
            eok_pmu pmu;
            eok_snap s0, s1;
            eok_pmu_open(&pmu, events, ncpu ? cpus[0] : 0);
            eok_snap_take(&s0, cpus, ncpu ? (ncpu < nt ? ncpu : nt) : 0);
            s = timeit(1, kstream_fn, &c, 0, nt, 1, reps < 5 ? reps : 5, &pmu);
            eok_snap_take(&s1, cpus, ncpu ? (ncpu < nt ? ncpu : nt) : 0);
            double work = (double)k * (double)S * (double)c.stripes * (double)c.passes;
            char pitchname[16];
            if (cf[ci].pad == 0) snprintf(pitchname, sizeof pitchname, "pow2");
            else if (cf[ci].pad == 37) snprintf(pitchname, sizeof pitchname, "pad");
            else snprintf(pitchname, sizeof pitchname, "pad%d", cf[ci].pad);
            /* DESIGN §2f: over-full shares from the whole map, per-stripe times,
             * and whether any frame moved since the map was read */
            char fx[8192] = "";
            if (frames) {
                double m2 = -1, m3 = -1, m2f = -1, *pst = NULL, *sms = NULL;
                if (mapped == npg && k >= 2) {
                    pst = malloc(c.stripes * sizeof *pst);
                    m2 = eok_overfull(map0, npg, buf, k, c.pitch, S, c.stripes, l2s, l2w, pst);
                    m3 = eok_overfull(map0, npg, buf, k, c.pitch, S, c.stripes, l3s, l3w, NULL);
                    if (pst && m2 >= 0) m2f = pst[0];
                }
                if (stripe_times && nt == 1 && k >= 2 && c.stripes <= 256 && (sms = malloc(c.stripes * sizeof *sms)))
                    kstream_stripe_times(&c, sms);
                const size_t moved = mapped ? eok_frames_moved(buf, npg, map0, map1) : 0;
                int n = snprintf(fx, sizeof fx,
                                 "\"m2\":%.4f,\"m3\":%.4f,\"m2_first\":%.4f,\"d_share\":%.4f,\"l2_sets\":%ld,\"l2_ways\":%ld,"
                                 "\"l3_sets\":%ld,\"l3_ways\":%ld,\"mlocked\":%d,\"pages\":%zu,\"pages_mapped\":%zu,"
                                 "\"frames_moved\":%zu,",
                                 m2, m3, m2f, dsh, l2s, l2w, l3s, l3w, locked, npg, mapped, moved);
                if (stripe_times && pst && m2 >= 0 && c.stripes <= 256) {
                    n += snprintf(fx + n, sizeof fx - (size_t)n, "\"m2_stripes\":[");
                    for (size_t q = 0; q < c.stripes; q++) n += snprintf(fx + n, sizeof fx - (size_t)n, "%s%.4f", q ? "," : "", pst[q]);
                    n += snprintf(fx + n, sizeof fx - (size_t)n, "],");
                }
                if (sms) {
                    n += snprintf(fx + n, sizeof fx - (size_t)n, "\"stripe_ms\":[");
                    for (size_t q = 0; q < c.stripes; q++) n += snprintf(fx + n, sizeof fx - (size_t)n, "%s%.3f", q ? "," : "", sms[q]);
                    n += snprintf(fx + n, sizeof fx - (size_t)n, "],");
                }
                free(pst);
                free(sms);
            }
            char extra[16384];
            int len = snprintf(extra, sizeof extra,
                               ",\"k\":%zu,\"g\":%zu,\"pitch\":\"%s\",\"pad_lines\":%d,\"pf_bytes\":%zu,"
                               "\"plane_bytes\":%zu,\"stripes\":%zu,\"footprint_mb\":%.0f,\"llc_kb\":%.0f,"
                               "\"bytes_per_rep\":%.0f,\"loop\":\"%s\",\"page\":%ld,\"anon_huge_kb\":%ld,"
                               "\"proc\":\"%s\",\"order\":%d,\"touch\":\"%s\",\"phys_contig\":%.4f,\"same_mod2m\":%.4f,"
                               "\"l2_colors\":%d,\"color_load\":%.4f,\"pmu_reps\":%d,%s\"sys\":",
                               k, c.g, pitchname, cf[ci].pad, c.pfd, S, c.stripes,
                               (double)(k * c.pitch * c.stripes) / (1024.0 * 1024.0), llc_mb * 1024, work,
                               c.gen ? "gen" : "generic", sysconf(_SC_PAGESIZE), anon_huge_kb(), procid, ci,
                               touch_shuffle ? "shuffle" : "seq", contig, same_mod2m(buf, k, c.pitch),
                               colors, color_load(buf, k, c.pitch, S, colors), reps < 5 ? reps : 5, fx);
            FILE *mf = fmemopen(extra + len, sizeof extra - (size_t)len, "w");
            if (mf) {
                eok_snap_json(mf, &s0, &s1);
                fprintf(mf, ",\"pmu\":");
                eok_pmu_json(mf, &pmu);
                fclose(mf);
            }
            eok_pmu_close(&pmu);
            emit("kstream", nt, "GB/s", work, s, extra);
        }
        free(cf);
        free(map0);
        free(map1);
        free(buf);
    }

    double sum = 0;
    for (int k = 0; k < EOK_MAX_THREADS; k++) sum += c.sink[k];
    fprintf(stderr, "sink %g\n", sum);
    return 0;
}
