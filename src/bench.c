/* Benchmark harness: one kernel configuration, timed, checked, reported as one
 * JSON line.
 *
 *   bench --data data/w1024 --kernel k2 --variant net_i16 --layout blk \
 *         --threads 4 --cpus 4-7 --events cpu_cycles,l1d_cache_refill --check
 *
 * Kernels (--kernel) and variants (--variant)
 *   k1      full tile             auto simd_div simd_rcp i16
 *   k2      NDVI stack median     qs_wirth qs_branchy qs_branchless net_scalar
 *                                 net_f32 (float stack); net_i16 net_f32_i16 (int16)
 *   fused   raw stack -> median   fused_f32 fused_i16
 *   unfused K1 int16 into a stack, then net_i16 (both timed, one number)
 *   k3      Gi*                   naive sep sepfused sat64; --k3 30m|10m, --radius
 *   xpose   cost of one re-layout pass: --variant f32 | i16 | raw (to blocked)
 *   sysinfo print the static system description and exit
 * Layouts (--layout, k2/fused/unfused): pow2 pow2pf pad pf blk blkpf copyin
 *   pf = pad + software prefetch --pf groups ahead (default 4); pow2pf and
 *   blkpf add the same prefetch to pow2 and blk
 * K2 inputs: --order real|shufQ|shuffled|sorted (valid values permuted among
 *   a Q% subset of each pixel's valid positions, mask fixed); --mask real|synth:F (smooth
 *   random-field masks with valid fraction F, values gap-filled in time)
 * In-core ceilings: --incore KB runs the variant on a pool of distinct
 *   blocked groups of that size per thread, repeatedly, inside each thread.
 *
 * Inputs are built and pages touched before timing; only the kernel is timed.
 * --touch seq|shuffle|shuffle-stack|shuffle-other: first-touch order of every
 *   buffer of 2 MiB or more: address order; random order for all of them; for
 *   the stacks the timed kernel reads only (the NDVI stack of k2, its padded or
 *   blocked copy; the band and mask stacks of fused); for all but those stacks.
 * --frames maps the frame of every page of the stacks and reports their
 *   over-full shares (DESIGN §2f); --mlock locks the stacks before timing and
 *   the record says how many frames moved; --framemap FILE writes the main
 *   stack's raw map.
 * Timing: --warmup calls, then --runs runs of >= --min-seconds each (calls per
 * run calibrated); every run's seconds-per-call is reported for bootstrap CIs.
 * --check compares with the NumPy references in <data>/refs (exact for int16
 * paths; float paths to a stated ulp tolerance; K3 by |dz| and class).
 */
#include <math.h>
#include <stdint.h>
#include <sys/mman.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "kernels.h"
#include "par.h"
#include "simd.h"
#include "sysinfo.h"
#include "physmap.h"

#ifndef EOK_CC
#define EOK_CC "unknown"
#endif
#define G 64
#define PAD_LINES 37

typedef struct {
    const char *data, *kernel, *variant, *layout, *order, *mask, *events, *k3in, *framemap;
    int threads, runs, warmup, radius, pf, check, ncpu, cpus[EOK_MAX_THREADS], frames, mlock;
    double min_s, incore_kb, synth_cell;
    long l2s, l2w, l3s, l3w;                 /* cache geometry overrides (DESIGN §2f) */
} opts_t;

/* --touch: which large buffers are first-touched in random order, which
 * scatters their physical frames (DESIGN §2c; stack-only and all-but-stack
 * in §2f) */
enum { TOUCH_SEQ, TOUCH_ALL, TOUCH_STACK, TOUCH_OTHER };
static int g_touch;
static const char *const touch_name[] = {"seq", "shuffle", "shuffle-stack", "shuffle-other"};

static void *xalloc(size_t n, int stack) {
    void *p = eok_alloc(n);
    if (!p) { fprintf(stderr, "out of memory (%zu bytes)\n", n); exit(1); }
    const int shuf = g_touch == TOUCH_ALL || (stack ? g_touch == TOUCH_STACK : g_touch == TOUCH_OTHER);
    if (shuf && n >= ((size_t)2 << 20)) eok_touch_shuffle(p, n);
    memset(p, 0, n);                         /* touch every page before timing */
    return p;
}
static void *xmalloc(size_t n) { return xalloc(n, 0); }
static void *xmalloc_stack(size_t n) { return xalloc(n, 1); }   /* a stack the timed kernel reads */

static void *load_as(const char *dir, const char *name, size_t bytes, int stack) {
    char path[4096];
    snprintf(path, sizeof path, "%s/%s", dir, name);
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    void *p = xalloc(bytes, stack);
    size_t got = fread(p, 1, bytes, f);
    fclose(f);
    if (got != bytes) { fprintf(stderr, "%s: expected %zu bytes, got %zu\n", path, bytes, got); exit(1); }
    return p;
}
static void *load(const char *dir, const char *name, size_t bytes) { return load_as(dir, name, bytes, 0); }

static long fsize(const char *dir, const char *name) {
    char path[4096];
    snprintf(path, sizeof path, "%s/%s", dir, name);
    FILE *f = fopen(path, "rb");
    if (!f) return -1;
    fseek(f, 0, SEEK_END);
    long n = ftell(f);
    fclose(f);
    return n;
}

static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static uint64_t xs64(uint64_t *s) {
    uint64_t x = *s;
    x ^= x << 13; x ^= x >> 7; x ^= x << 17;
    return *s = x;
}

/* ------------------------------------------------------------------ run */
typedef void (*call_fn)(void *);

typedef struct {
    double *t;              /* seconds per call, one per run */
    int nruns;
    long calls;
    eok_pmu pmu;
    eok_snap s0, s1;
} timing;

static void timed(const opts_t *o, call_fn fn, void *ctx, timing *tm) {
    for (int w = 0; w < o->warmup; w++) fn(ctx);
    double t0 = eok_now();
    fn(ctx);
    double one = eok_now() - t0;
    tm->calls = (long)(o->min_s / (one > 1e-6 ? one : 1e-6)) + 1;
    tm->nruns = o->runs;
    tm->t = xmalloc(sizeof(double) * (size_t)o->runs);
    int nc = o->ncpu ? (o->threads < o->ncpu ? o->threads : o->ncpu) : 0;
    eok_pmu_open(&tm->pmu, o->events, o->ncpu ? o->cpus[0] : 0);
    eok_snap_take(&tm->s0, o->cpus, nc);
    eok_pmu_start(&tm->pmu);
    for (int r = 0; r < o->runs; r++) {
        double a = eok_now();
        for (long c = 0; c < tm->calls; c++) fn(ctx);
        tm->t[r] = (eok_now() - a) / (double)tm->calls;
    }
    eok_pmu_stop(&tm->pmu);
    eok_snap_take(&tm->s1, o->cpus, nc);
}

/* ---------------------------------------------------------------- check */
typedef struct {
    long n, valid, nan_mismatch, bad;
    double maxerr, maxulp;
    int ok;
    const char *rule;
} checkres;

static int32_t f2ord(float f) {
    int32_t i;
    memcpy(&i, &f, 4);
    return i < 0 ? (int32_t)0x80000000 - i : i;
}

/* exact: every value identical; ulp: within `tol` ulp; abs: |d| <= tol */
static checkres compare(const float *x, const float *ref, size_t n, const char *rule, double tol) {
    checkres c = {(long)n, 0, 0, 0, 0, 0, 1, rule};
    for (size_t i = 0; i < n; i++) {
        int xn = x[i] != x[i], rn = ref[i] != ref[i];
        if (xn != rn) { c.nan_mismatch++; continue; }
        if (xn) continue;
        c.valid++;
        double d = fabs((double)x[i] - (double)ref[i]);
        double u = fabs((double)f2ord(x[i]) - (double)f2ord(ref[i]));
        if (d > c.maxerr) c.maxerr = d;
        if (u > c.maxulp) c.maxulp = u;
        if ((!strcmp(rule, "exact") && u > 0) || (!strcmp(rule, "ulp") && u > tol) ||
            (!strcmp(rule, "abs") && d > tol))
            c.bad++;
    }
    c.ok = c.nan_mismatch == 0 && c.bad == 0;
    return c;
}

/* K3 rule: |dz| <= 1e-3 everywhere and >= 99.99% agreement on |z| > 1.96 */
static checkres compare_z(const float *z, const float *ref, size_t n) {
    checkres c = compare(z, ref, n, "abs", 1e-3);
    long agree = 0, tot = 0;
    for (size_t i = 0; i < n; i++) {
        if (ref[i] != ref[i] || z[i] != z[i]) continue;
        tot++;
        agree += (fabsf(z[i]) > 1.96f) == (fabsf(ref[i]) > 1.96f);
    }
    double share = tot ? (double)agree / (double)tot : 1.0;
    c.ok = c.ok && share >= 0.9999;
    c.rule = "k3";
    c.maxulp = share;                 /* reported as class agreement */
    return c;
}

/* ---------------------------------------------------------- the dataset */
typedef struct {
    int T, H, W;
    size_t P;
    uint16_t *b04, *b08;
    uint8_t *scl;
    int *off;
    char sdir[4096], rdir[4096], tdir[4096], kdir[4096];
} dataset;

static void load_stack(const opts_t *o, dataset *s) {
    const int fz = !strcmp(o->kernel, "fused");    /* fused reads these stacks while timed */
    snprintf(s->sdir, sizeof s->sdir, "%s/stack", o->data);
    snprintf(s->rdir, sizeof s->rdir, "%s/refs", o->data);
    snprintf(s->tdir, sizeof s->tdir, "%s/tile", o->data);
    snprintf(s->kdir, sizeof s->kdir, "%s/k3", o->data);
    long ob = fsize(s->sdir, "offsets.i32"), bb = fsize(s->sdir, "b04.u16");
    if (ob <= 0 || bb <= 0) { fprintf(stderr, "no stack in %s\n", s->sdir); exit(1); }
    s->T = (int)(ob / 4);
    s->P = (size_t)bb / 2 / (size_t)s->T;
    s->W = (int)lround(sqrt((double)s->P));
    s->H = (int)(s->P / (size_t)s->W);
    s->b04 = load_as(s->sdir, "b04.u16", 2 * s->P * s->T, fz);
    s->b08 = load_as(s->sdir, "b08.u16", 2 * s->P * s->T, fz);
    s->scl = load_as(s->sdir, "scl.u8", s->P / 4 * s->T, fz);
    s->off = load(s->sdir, "offsets.i32", sizeof(int) * s->T);
}

/* NDVI stacks from the raw stack with the K1 kernels (bit-identical to the
 * NumPy reference), date-major with pitch P */
static float *ndvi_f32(const dataset *s) {
    float *x = xmalloc_stack(sizeof(float) * s->P * s->T);
    for (int t = 0; t < s->T; t++)
        k1_ndvi("auto", s->b04 + s->P * t, s->b08 + s->P * t, s->scl + s->P / 4 * t, s->off[t],
                s->H, s->W, x + s->P * t, 1);
    return x;
}

static int16_t *ndvi_i16(const dataset *s) {
    int16_t *x = xmalloc_stack(sizeof(int16_t) * s->P * s->T);
    for (int t = 0; t < s->T; t++)
        k1_ndvi_i16(s->b04 + s->P * t, s->b08 + s->P * t, s->scl + s->P / 4 * t, s->off[t],
                    s->H, s->W, x + s->P * t, 64, 1);
    return x;
}

/* RQ3 inputs: permute (or sort) the valid values among each pixel's valid
 * positions; the mask is unchanged. "shufQ" permutes the values at a random
 * Q% subset of the valid positions (shuf100 = "shuffled"). Works on a
 * date-major float stack. */
static void reorder(float *x, const dataset *s, const char *order) {
    if (!strcmp(order, "real")) return;
    int sorted = !strcmp(order, "sorted"), q = 100;
    if (!sorted) {
        if (!strcmp(order, "shuffled")) q = 100;
        else if (!strncmp(order, "shuf", 4)) q = atoi(order + 4);
        else { fprintf(stderr, "unknown --order %s\n", order); exit(2); }
        if (q < 1 || q > 100) { fprintf(stderr, "--order shufQ: Q in 1..100\n"); exit(2); }
    }
    float v[256], u[256];
    int pos[256], sel[256];
    for (size_t p = 0; p < s->P; p++) {
        int k = 0;
        for (int t = 0; t < s->T; t++) {
            float a = x[(size_t)t * s->P + p];
            if (a == a) { v[k] = a; pos[k] = t; k++; }
        }
        if (sorted) {
            for (int i = 1; i < k; i++) {                       /* insertion sort */
                float a = v[i];
                int j = i - 1;
                while (j >= 0 && v[j] > a) { v[j + 1] = v[j]; j--; }
                v[j + 1] = a;
            }
        } else {
            uint64_t st = 0x9E3779B97F4A7C15ULL ^ ((uint64_t)(p + 1) * 0xD1B54A32D192ED03ULL);
            for (int i = 0; i < k; i++) sel[i] = i;
            int m = (k * q + 50) / 100;                          /* subset size */
            for (int i = 0; i < m; i++) {                        /* random m-subset */
                int j = i + (int)(xs64(&st) % (uint64_t)(k - i));
                int t = sel[i]; sel[i] = sel[j]; sel[j] = t;
            }
            for (int i = 0; i < m; i++) u[i] = v[sel[i]];
            for (int i = m - 1; i > 0; i--) {                    /* permute within it */
                int j = (int)(xs64(&st) % (uint64_t)(i + 1));
                float a = u[i]; u[i] = u[j]; u[j] = a;
            }
            for (int i = 0; i < m; i++) v[sel[i]] = u[i];
        }
        for (int i = 0; i < k; i++) x[(size_t)pos[i] * s->P + p] = v[i];
    }
}

/* mask sweep: gap-fill each pixel's series in time (nearest earlier valid
 * date, else nearest later), then apply per-scene masks from a smooth random
 * field (bilinear value noise on a `cell`-pixel lattice) thresholded so a
 * fraction `f` of pixels is valid. Returns the adjacent-pixel disagreement. */
static double synth_mask(float *x, const dataset *s, double f, double cell) {
    for (size_t p = 0; p < s->P; p++) {
        float last = NAN;
        for (int t = 0; t < s->T; t++) {
            float *a = &x[(size_t)t * s->P + p];
            if (*a == *a) last = *a; else if (last == last) *a = last;
        }
        float next = NAN;
        for (int t = s->T - 1; t >= 0; t--) {
            float *a = &x[(size_t)t * s->P + p];
            if (*a == *a) next = *a; else *a = next;
        }
    }
    const int gw = (int)ceil(s->W / cell) + 2, gh = (int)ceil(s->H / cell) + 2;
    float *lat = xmalloc(sizeof(float) * (size_t)gw * gh), *fld = xmalloc(sizeof(float) * s->P);
    long dis = 0, pairs = 0;
    for (int t = 0; t < s->T; t++) {
        uint64_t st = 0xA5A5A5A5DEADBEEFULL + (uint64_t)t * 0x9E3779B97F4A7C15ULL;
        for (int i = 0; i < gw * gh; i++) lat[i] = (float)((xs64(&st) >> 11) * (1.0 / 9007199254740992.0));
        static long hist[4096];
        memset(hist, 0, sizeof hist);
        for (int i = 0; i < s->H; i++)
            for (int j = 0; j < s->W; j++) {
                double u = i / cell, w = j / cell;
                int a = (int)u, b = (int)w;
                double fu = u - a, fw = w - b;
                float v = (float)((1 - fu) * ((1 - fw) * lat[a * gw + b] + fw * lat[a * gw + b + 1]) +
                                  fu * ((1 - fw) * lat[(a + 1) * gw + b] + fw * lat[(a + 1) * gw + b + 1]));
                fld[(size_t)i * s->W + j] = v;
                int h = (int)(v * 4095.0f);
                hist[h < 0 ? 0 : h > 4095 ? 4095 : h]++;
            }
        long need = (long)((1.0 - f) * (double)s->P), acc = 0;   /* the (1-f) quantile */
        int th = 0;
        while (th < 4095 && acc + hist[th] <= need) acc += hist[th++];
        float thr = th / 4095.0f;
        for (size_t p = 0; p < s->P; p++)
            if (fld[p] < thr) x[(size_t)t * s->P + p] = NAN;
        for (int i = 0; i < s->H; i++)
            for (int j = 0; j + 1 < s->W; j++) {
                size_t p = (size_t)i * s->W + j;
                dis += (fld[p] < thr) != (fld[p + 1] < thr);
                pairs++;
            }
    }
    free(lat);
    free(fld);
    return (double)dis / (double)pairs;
}

/* ------------------------------------------------- frame maps (§2f) */
/* one large buffer the kernel uses: a date-major stack of `planes` planes
 * (`pitch` bytes apart, `plane` bytes each), or planes = 0 for any other
 * buffer (contiguity only) */
typedef struct {
    const char *name;
    const void *base;
    size_t bytes, pitch, plane;
    int planes;
    uint64_t *map;
    size_t npg, mapped;
    int locked;
} fbuf;

static void fbuf_map(fbuf *b, int lock) {
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE);
    b->npg = (b->bytes + ps - 1) / ps;
    b->locked = lock ? mlock(b->base, b->bytes) == 0 : 0;
    b->map = malloc(b->npg * sizeof *b->map);
    b->mapped = b->map ? eok_pfn_map(b->base, b->npg * ps, b->map) : 0;
}

static void fbuf_json(FILE *f, const fbuf *b, int colors, long l2s, long l2w, long l3s, long l3w) {
    const char *x = b->base;
    const int full = b->map && b->mapped == b->npg;
    double contig = full ? phys_contig(x, b->bytes) : -1, cl = -1, m2 = -1, m3 = -1;
    if (full && b->planes >= 2) {
        cl = color_load(x, (size_t)b->planes, b->pitch, b->plane, colors);
        m2 = eok_overfull(b->map, b->npg, x, (size_t)b->planes, b->pitch, b->plane, 1, l2s, l2w, NULL);
        m3 = eok_overfull(b->map, b->npg, x, (size_t)b->planes, b->pitch, b->plane, 1, l3s, l3w, NULL);
    }
    size_t moved = 0;
    if (b->map && b->mapped) {
        uint64_t *now = malloc(b->npg * sizeof *now);
        if (now) { moved = eok_frames_moved(x, b->npg, b->map, now); free(now); }
    }
    fprintf(f, "\"%s\":{\"mb\":%.2f,\"planes\":%d,\"contig\":%.4f,\"color_load\":%.4f,\"m2\":%.4f,\"m3\":%.4f,"
               "\"d_share\":%.4f,\"mlocked\":%d,\"pages\":%zu,\"pages_mapped\":%zu,\"frames_moved\":%zu}",
            b->name, (double)b->bytes / (1 << 20), b->planes, contig, cl, m2, m3,
            full ? eok_dshare(b->map, b->npg, x, colors) : -1.0, b->locked, b->npg, b->mapped, moved);
}

/* ------------------------------------------------------------ configs */
typedef struct {
    const opts_t *o;
    k2_stack st;
    k2_raw raw;
    float *out;
    const dataset *s;
    int16_t *i16;
    size_t gstride_t, tstride_t;
    const uint16_t *tb4, *tb8;
    const uint8_t *tscl;
    int toff, H, W, radius;
    int16_t *out16;
    const float *k3x;
    k3_scratch scr;
    const void *src;
    void *dst;
    size_t esize;
    int pool_groups;
    void **pools;
    float **pouts;
    long iters;
} cfg_t;

static void call_k2(void *p) { cfg_t *c = p; k2_median(c->o->variant, &c->st, c->out, c->o->threads); }
static void call_fused(void *p) { cfg_t *c = p; k2_fused(c->o->variant, &c->raw, c->out, c->o->threads); }
static void call_unfused(void *p) {
    cfg_t *c = p;
    const dataset *s = c->s;
    for (int t = 0; t < s->T; t++)
        k1_ndvi_i16(s->b04 + s->P * t, s->b08 + s->P * t, s->scl + s->P / 4 * t, s->off[t], s->H, s->W,
                    c->i16 + (size_t)t * c->tstride_t, c->gstride_t, c->o->threads);
    k2_median("net_i16", &c->st, c->out, c->o->threads);
}
static void call_k1(void *p) {
    cfg_t *c = p;
    if (!strcmp(c->o->variant, "i16"))
        k1_ndvi_i16(c->tb4, c->tb8, c->tscl, c->toff, c->H, c->W, c->out16, 64, c->o->threads);
    else
        k1_ndvi(c->o->variant, c->tb4, c->tb8, c->tscl, c->toff, c->H, c->W, c->out, c->o->threads);
}
static void call_k3(void *p) {
    cfg_t *c = p;
    k3_gistar(c->o->variant, c->k3x, c->out, c->H, c->W, c->radius, c->o->threads, &c->scr);
}
static void call_xpose(void *p) {
    cfg_t *c = p;
    if (!strcmp(c->o->variant, "raw"))
        lay_raw_to_blocked(c->s->b04, c->s->b08, c->s->scl, c->s->P, c->s->P / 4, c->s->T, c->s->H,
                           c->s->W, c->dst, c->o->threads);
    else
        lay_to_blocked(c->src, c->s->P, c->dst, c->s->T, c->s->P, c->esize, c->o->threads);
}

/* in-core: each thread loops over its own pool */
static void incore_fn(size_t lo, size_t hi, int tid, void *p) {
    cfg_t *c = p;
    (void)lo; (void)hi;
    for (long it = 0; it < c->iters; it++) {
        int e;
        if (!strcmp(c->o->kernel, "fused")) {
            k2_raw r = c->raw;
            r.blk = c->pools[tid];
            e = k2_fused_range(c->o->variant, &r, 0, (size_t)c->pool_groups, c->pouts[tid]);
        } else {
            k2_stack st = c->st;
            st.x = c->pools[tid];
            e = k2_median_range(c->o->variant, &st, 0, (size_t)c->pool_groups, c->pouts[tid]);
        }
        if (e) { fprintf(stderr, "in-core run failed (%d)\n", e); exit(1); }
    }
}
static void call_incore(void *p) { cfg_t *c = p; eok_team(c->o->threads, incore_fn, c); }

/* ---------------------------------------------------------------- main */
static void usage(const char *a) {
    fprintf(stderr, "usage: %s --data DIR --kernel k1|k2|fused|unfused|k3|xpose|sysinfo --variant V\n"
                    "   [--layout pow2|pad|pf|blk|copyin] [--pf N] [--order real|shuffled|sorted]\n"
                    "   [--mask real|synth:F] [--threads N] [--cpus LIST] [--runs R] [--warmup W]\n"
                    "   [--min-seconds S] [--events LIST] [--incore KB] [--k3 30m|10m] [--radius r]\n"
                    "   [--touch seq|shuffle|shuffle-stack|shuffle-other] [--frames] [--mlock]\n"
                    "   [--framemap FILE] [--l2 SETS,WAYS] [--l3 SETS,WAYS] [--check]\n", a);
    exit(2);
}

int main(int argc, char **argv) {
    opts_t o;
    memset(&o, 0, sizeof o);
    o.data = "data/w1024"; o.kernel = "k2"; o.variant = "net_i16"; o.layout = "blk";
    o.order = "real"; o.mask = "real"; o.events = ""; o.k3in = "30m";
    o.threads = 1; o.runs = 10; o.warmup = 2; o.radius = 3; o.pf = 4;
    o.min_s = 1.0; o.synth_cell = 128;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i], *v = i + 1 < argc ? argv[i + 1] : NULL;
        if (!strcmp(a, "--check")) { o.check = 1; continue; }
        if (!strcmp(a, "--frames")) { o.frames = 1; continue; }
        if (!strcmp(a, "--mlock")) { o.mlock = 1; continue; }
        if (!v) usage(argv[0]);
        if (!strcmp(a, "--data")) o.data = v;
        else if (!strcmp(a, "--kernel")) o.kernel = v;
        else if (!strcmp(a, "--variant")) o.variant = v;
        else if (!strcmp(a, "--layout")) o.layout = v;
        else if (!strcmp(a, "--order")) o.order = v;
        else if (!strcmp(a, "--mask")) o.mask = v;
        else if (!strcmp(a, "--events")) o.events = v;
        else if (!strcmp(a, "--k3")) o.k3in = v;
        else if (!strcmp(a, "--threads")) o.threads = atoi(v);
        else if (!strcmp(a, "--cpus")) o.ncpu = eok_parse_cpus(v, o.cpus, EOK_MAX_THREADS);
        else if (!strcmp(a, "--runs")) o.runs = atoi(v);
        else if (!strcmp(a, "--warmup")) o.warmup = atoi(v);
        else if (!strcmp(a, "--radius")) o.radius = atoi(v);
        else if (!strcmp(a, "--pf")) o.pf = atoi(v);
        else if (!strcmp(a, "--min-seconds")) o.min_s = atof(v);
        else if (!strcmp(a, "--incore")) o.incore_kb = atof(v);
        else if (!strcmp(a, "--synth-cell")) o.synth_cell = atof(v);
        else if (!strcmp(a, "--touch")) {
            g_touch = -1;
            for (int t = 0; t < 4; t++) if (!strcmp(v, touch_name[t])) g_touch = t;
            if (g_touch < 0) { fprintf(stderr, "--touch seq|shuffle|shuffle-stack|shuffle-other\n"); return 2; }
        }
        else if (!strcmp(a, "--framemap")) { o.framemap = v; o.frames = 1; }
        else if (!strcmp(a, "--l2")) { if (eok_parse_geom(v, &o.l2s, &o.l2w)) usage(argv[0]); }
        else if (!strcmp(a, "--l3")) { if (eok_parse_geom(v, &o.l3s, &o.l3w)) usage(argv[0]); }
        else usage(argv[0]);
        i++;
    }
    if (!strcmp(o.kernel, "sysinfo")) {
        eok_sys_static_json(stdout);
        printf("\n");
        return 0;
    }
    if (o.ncpu && eok_set_cpus(o.cpus, o.ncpu)) fprintf(stderr, "warning: pinning failed\n");
    if (o.runs < 1 || o.runs > 1000) o.runs = 10;
    if (o.threads < 1) o.threads = 1;

    cfg_t c;
    memset(&c, 0, sizeof c);
    c.o = &o;
    dataset s;
    memset(&s, 0, sizeof s);
    call_fn fn = NULL;
    double bpp = 0;              /* compulsory bytes per output pixel */
    size_t npx = 0;              /* output pixels per call */
    double phys_c = -1, phys_col = -1;   /* physical layout of the input planes (pagemap) */
    float *ref = NULL;
    const char *rule = "exact";
    double tol = 0, dis = -1;
    int is16 = 0;
    char lay[16];
    snprintf(lay, sizeof lay, "%s", o.layout);

    if (!strcmp(o.kernel, "k1")) {
        load_stack(&o, &s);
        long tb = fsize(s.tdir, "b04.u16");
        int N = (int)lround(sqrt((double)tb / 2));
        c.H = c.W = N;
        c.tb4 = load(s.tdir, "b04.u16", (size_t)N * N * 2);
        c.tb8 = load(s.tdir, "b08.u16", (size_t)N * N * 2);
        c.tscl = load(s.tdir, "scl.u8", (size_t)N * N / 4);
        int *to = load(s.tdir, "offset.i32", sizeof(int));
        c.toff = *to;
        npx = (size_t)N * N;
        if (!strcmp(o.variant, "i16")) { c.out16 = xmalloc(npx * 2); bpp = 4.25 + 2; }
        else { c.out = xmalloc(npx * 4); bpp = 4.25 + 4; }
        fn = call_k1;
        snprintf(lay, sizeof lay, "tile");
        if (o.check) {
            ref = load(s.rdir, "k1_tile.f32", npx * 4);
            rule = !strcmp(o.variant, "simd_rcp") ? "abs" : "exact";
            tol = 2e-6;
        }
    } else if (!strcmp(o.kernel, "k2") || !strcmp(o.kernel, "unfused")) {
        load_stack(&o, &s);
        int unf = !strcmp(o.kernel, "unfused");
        is16 = unf || !strcmp(o.variant, "net_i16") || !strcmp(o.variant, "net_f32_i16");
        const size_t es = is16 ? 2 : 4;
        void *dm;
        if (is16) {
            if (strcmp(o.order, "real") || strcmp(o.mask, "real")) { fprintf(stderr, "--order/--mask need a float variant\n"); return 2; }
            dm = ndvi_i16(&s);
        } else {
            float *f = ndvi_f32(&s);
            reorder(f, &s, o.order);
            if (!strncmp(o.mask, "synth:", 6)) dis = synth_mask(f, &s, atof(o.mask + 6), o.synth_cell);
            dm = f;
        }
        k2_stack st = {NULL, is16 ? K2_I16 : K2_F32, s.T, s.P, s.P, G, 0, 0};
        size_t pad = PAD_LINES * 64 / es;
        if (!strcmp(lay, "pow2") || !strcmp(lay, "copyin") || !strcmp(lay, "pow2pf")) {
            st.x = dm;
            st.copyin = !strcmp(lay, "copyin");
            st.pf = !strcmp(lay, "pow2pf") ? o.pf : 0;
        } else if (!strcmp(lay, "pad") || !strcmp(lay, "pf")) {
            void *x = xmalloc_stack((s.P + pad) * es * s.T);
            lay_repitch(dm, s.P, x, s.P + pad, s.T, s.P, es, 1);
            free(dm);
            st.x = x;
            st.tstride = s.P + pad;
            st.pf = !strcmp(lay, "pf") ? o.pf : 0;
        } else if (!strcmp(lay, "blk") || !strcmp(lay, "blkpf")) {
            void *x = xmalloc_stack(s.P * es * s.T);
            lay_to_blocked(dm, s.P, x, s.T, s.P, es, 1);
            free(dm);
            st.x = x;
            st.tstride = G;
            st.gstride = (size_t)G * s.T;
            st.pf = !strcmp(lay, "blkpf") ? o.pf : 0;
        } else { fprintf(stderr, "unknown --layout %s\n", lay); return 2; }
        c.st = st;
        npx = s.P;
        if (!st.copyin && st.tstride != G) {   /* date-major planes: T streams `tstride` apart */
            phys_c = phys_contig((const char *)st.x, (size_t)s.T * st.tstride * es);
            phys_col = color_load((const char *)st.x, (size_t)s.T, st.tstride * es, s.P * es, l2_colors(o.ncpu ? o.cpus[0] : 0));
        } else {
            phys_c = phys_contig((const char *)st.x, (size_t)s.T * s.P * es);
        }
        c.out = xmalloc(npx * 4);
        bpp = s.T * (double)es + 4;
        fn = call_k2;
        if (unf) {
            if (st.copyin) { fprintf(stderr, "unfused: layouts pow2 pow2pf pad pf blk\n"); return 2; }
            c.s = &s;
            c.i16 = (int16_t *)st.x;                 /* K1 rewrites it every call */
            c.tstride_t = st.tstride;
            c.gstride_t = st.gstride;
            bpp = s.T * (4.25 + 2.0 + 2.0) + 4;
            fn = call_unfused;
        }
        if (o.check) {
            if (!strncmp(o.mask, "synth:", 6)) {
                /* no NumPy reference for synthetic masks: check against the
                 * branchy quickselect on the same input */
                ref = xmalloc(npx * 4);
                k2_median("qs_branchy", &c.st, ref, o.threads);
                rule = "exact";
            } else {
                ref = load(s.rdir, is16 ? "k2_q.f32" : "k2.f32", npx * 4);
                rule = "exact";
            }
        }
    } else if (!strcmp(o.kernel, "fused")) {
        load_stack(&o, &s);
        k2_raw r = {s.b04, s.b08, s.scl, s.P, s.P / 4, NULL, s.off, s.T, s.H, s.W, 0};
        size_t padw = PAD_LINES * 32, pads = PAD_LINES * 64;
        if (!strcmp(lay, "pad") || !strcmp(lay, "pf")) {
            uint16_t *b4 = xmalloc_stack((s.P + padw) * 2 * s.T), *b8 = xmalloc_stack((s.P + padw) * 2 * s.T);
            uint8_t *sc = xmalloc_stack((s.P / 4 + pads) * s.T);
            lay_repitch(s.b04, s.P, b4, s.P + padw, s.T, s.P, 2, 1);
            lay_repitch(s.b08, s.P, b8, s.P + padw, s.T, s.P, 2, 1);
            lay_repitch(s.scl, s.P / 4, sc, s.P / 4 + pads, s.T, s.P / 4, 1, 1);
            r.b04 = b4; r.b08 = b8; r.scl = sc;
            r.pitch = s.P + padw;
            r.spitch = s.P / 4 + pads;
            r.pf = !strcmp(lay, "pf") ? o.pf : 0;
        } else if (!strcmp(lay, "blk") || !strcmp(lay, "blkpf")) {
            uint8_t *blk = xmalloc_stack(s.P / G * k2_blk_bytes(s.T));
            lay_raw_to_blocked(s.b04, s.b08, s.scl, s.P, s.P / 4, s.T, s.H, s.W, blk, 1);
            r.blk = blk;
            r.pf = !strcmp(lay, "blkpf") ? o.pf : 0;
        } else if (!strcmp(lay, "pow2pf")) {
            r.pf = o.pf;
        } else if (strcmp(lay, "pow2")) { fprintf(stderr, "fused layouts: pow2 pow2pf pad pf blk blkpf\n"); return 2; }
        c.raw = r;
        npx = s.P;
        if (!r.blk) {
            phys_c = phys_contig((const char *)r.b04, (size_t)s.T * r.pitch * 2);
            phys_col = color_load((const char *)r.b04, (size_t)s.T, r.pitch * 2, s.P * 2, l2_colors(o.ncpu ? o.cpus[0] : 0));
        } else {
            phys_c = phys_contig((const char *)r.blk, s.P / G * k2_blk_bytes(s.T));
        }
        c.out = xmalloc(npx * 4);
        bpp = s.T * 4.25 + 4;
        fn = call_fused;
        if (o.check) {
            ref = load(s.rdir, !strcmp(o.variant, "fused_i16") ? "k2_q.f32" : "k2.f32", npx * 4);
            rule = "exact";
        }
    } else if (!strcmp(o.kernel, "k3")) {
        load_stack(&o, &s);
        char name[64];
        snprintf(name, sizeof name, "k3_in_%s.f32", o.k3in);
        long nb = fsize(s.kdir, name);
        if (nb <= 0) { fprintf(stderr, "no %s/%s (run python/make_refs.py)\n", s.kdir, name); return 1; }
        int N = (int)lround(sqrt((double)nb / 4));
        c.H = c.W = N;
        c.radius = o.radius;
        npx = (size_t)N * N;
        c.k3x = load(s.kdir, name, npx * 4);
        c.out = xmalloc(npx * 4);
        c.scr.f1 = xmalloc(npx * 4);
        c.scr.f2 = xmalloc(npx * 4);
        if (!strcmp(o.variant, "sat64")) {
            c.scr.d1 = xmalloc((size_t)(N + 1) * (N + 1) * 8);
            c.scr.d2 = xmalloc((size_t)(N + 1) * (N + 1) * 8);
        }
        bpp = 12;
        fn = call_k3;
        snprintf(lay, sizeof lay, "%s", o.k3in);
        if (o.check) {
            snprintf(name, sizeof name, "k3_%s_r%d.f32", o.k3in, o.radius);
            ref = load(s.kdir, name, npx * 4);
            rule = "k3";
        }
    } else if (!strcmp(o.kernel, "xpose")) {
        load_stack(&o, &s);
        c.s = &s;
        npx = s.P;
        if (!strcmp(o.variant, "raw")) {
            c.dst = xmalloc(s.P / G * k2_blk_bytes(s.T));
            bpp = 2 * s.T * 4.25;
        } else {
            c.esize = !strcmp(o.variant, "i16") ? 2 : 4;
            c.src = c.esize == 2 ? (void *)ndvi_i16(&s) : (void *)ndvi_f32(&s);
            c.dst = xmalloc(s.P * c.esize * s.T);
            bpp = 2.0 * s.T * c.esize;
        }
        fn = call_xpose;
        snprintf(lay, sizeof lay, "to_blk");
    } else usage(argv[0]);

    /* in-core ceiling: replace the call by pools of distinct blocked groups */
    if (o.incore_kb > 0) {
        if (strcmp(o.kernel, "k2") && strcmp(o.kernel, "fused")) { fprintf(stderr, "--incore: k2 or fused\n"); return 2; }
        int fz = !strcmp(o.kernel, "fused");
        size_t gbytes = fz ? k2_blk_bytes(s.T) : (size_t)s.T * G * (is16 ? 2 : 4);
        size_t ng = s.P / G;
        c.pool_groups = (int)(o.incore_kb * 1024 / (double)gbytes);
        if (fz) c.pool_groups &= ~1;          /* fused pools are 2 x 32 blocks laid out as rows of 64 */
        if (c.pool_groups < (fz ? 2 : 1)) c.pool_groups = fz ? 2 : 1;
        if ((size_t)c.pool_groups * (size_t)o.threads > ng) { fprintf(stderr, "--incore: pool too large\n"); return 2; }
        c.pools = xmalloc(sizeof(void *) * EOK_MAX_THREADS);
        c.pouts = xmalloc(sizeof(float *) * EOK_MAX_THREADS);
        uint8_t *blk = NULL;
        if (fz) {
            blk = xmalloc(ng * gbytes);
            lay_raw_to_blocked(s.b04, s.b08, s.scl, s.P, s.P / 4, s.T, s.H, s.W, blk, 1);
        }
        for (int t = 0; t < o.threads; t++) {
            /* thread t's pool: distinct consecutive groups, in blocked form */
            size_t g0 = (size_t)t * (ng / (size_t)o.threads);
            char *pool = xmalloc(gbytes * (size_t)c.pool_groups);
            if (fz) {
                memcpy(pool, blk + g0 * gbytes, gbytes * (size_t)c.pool_groups);
            } else {
                const size_t es = is16 ? 2 : 4;
                for (int q = 0; q < c.pool_groups; q++)
                    for (int d = 0; d < s.T; d++)
                        memcpy(pool + ((size_t)q * s.T + (size_t)d) * G * es,
                               (const char *)c.st.x + ((g0 + (size_t)q) * c.st.gstride + (size_t)d * c.st.tstride) * es,
                               G * es);
            }
            c.pools[t] = pool;
            c.pouts[t] = xmalloc(sizeof(float) * G * (size_t)c.pool_groups);
        }
        free(blk);
        c.st.tstride = G;
        c.st.gstride = (size_t)G * s.T;
        c.st.pf = 0;
        c.st.copyin = 0;
        c.st.P = (size_t)c.pool_groups * G;
        c.raw.H = 2;
        c.raw.W = c.pool_groups * 32;
        c.raw.pf = 0;
        /* passes over the pool per call: ~4 M pixels per thread, so thread
         * start-up is noise */
        c.iters = (long)(4000000 / ((size_t)c.pool_groups * G)) + 1;
        npx = (size_t)c.pool_groups * G * (size_t)o.threads * (size_t)c.iters;
        fn = call_incore;
        ref = NULL;
        snprintf(lay, sizeof lay, "incore");
    }

    /* RQ3 work regressors: comparisons and swaps per pixel (untimed) */
    double cmp_px = -1, swp_px = -1;
    if ((!strcmp(o.variant, "qs_branchy") || !strcmp(o.variant, "qs_branchless")) && !is16 &&
        !strcmp(o.kernel, "k2")) {
        long nc, ns;
        k2s_qs_count(!strcmp(o.variant, "qs_branchy"), (const float *)c.st.x, c.st.tstride, c.st.gstride,
                     c.st.T, 0, c.st.P / G, &nc, &ns);
        cmp_px = (double)nc / (double)c.st.P;
        swp_px = (double)ns / (double)c.st.P;
    }

    /* DESIGN §2f: the frames of the stacks the timed kernel reads, mapped
     * (and locked with --mlock) before timing; "stack" is the main one */
    fbuf fb[6];
    int nfb = 0;
    if ((o.frames || o.mlock) && o.incore_kb <= 0) {
        const size_t es = is16 ? 2 : 4;
        if (!strcmp(o.kernel, "k2") || !strcmp(o.kernel, "unfused")) {
            const int dm = !c.st.copyin && c.st.tstride != G;
            fb[nfb++] = (fbuf){"stack", c.st.x, (size_t)s.T * (dm ? c.st.tstride : s.P) * es, c.st.tstride * es, s.P * es,
                               dm ? s.T : 0, NULL, 0, 0, 0};
            fb[nfb++] = (fbuf){"b04", s.b04, 2 * s.P * s.T, 2 * s.P, 2 * s.P, s.T, NULL, 0, 0, 0};
            fb[nfb++] = (fbuf){"b08", s.b08, 2 * s.P * s.T, 2 * s.P, 2 * s.P, s.T, NULL, 0, 0, 0};
            fb[nfb++] = (fbuf){"scl", s.scl, s.P / 4 * s.T, s.P / 4, s.P / 4, s.T, NULL, 0, 0, 0};
            fb[nfb++] = (fbuf){"out", c.out, npx * 4, 0, 0, 0, NULL, 0, 0, 0};
        } else if (!strcmp(o.kernel, "fused")) {
            if (c.raw.blk) {
                fb[nfb++] = (fbuf){"stack", c.raw.blk, s.P / G * k2_blk_bytes(s.T), 0, 0, 0, NULL, 0, 0, 0};
            } else {
                fb[nfb++] = (fbuf){"stack", c.raw.b04, 2 * c.raw.pitch * s.T, 2 * c.raw.pitch, 2 * s.P, s.T, NULL, 0, 0, 0};
                fb[nfb++] = (fbuf){"b08", c.raw.b08, 2 * c.raw.pitch * s.T, 2 * c.raw.pitch, 2 * s.P, s.T, NULL, 0, 0, 0};
                fb[nfb++] = (fbuf){"scl", c.raw.scl, c.raw.spitch * s.T, c.raw.spitch, s.P / 4, s.T, NULL, 0, 0, 0};
            }
            fb[nfb++] = (fbuf){"out", c.out, npx * 4, 0, 0, 0, NULL, 0, 0, 0};
        }
        for (int i = 0; i < nfb; i++) fbuf_map(&fb[i], o.mlock && fb[i].planes);
        if (o.framemap && nfb && fb[0].mapped && eok_write_pfnmap(o.framemap, fb[0].base, fb[0].npg, fb[0].map))
            fprintf(stderr, "warning: cannot write %s\n", o.framemap);
        const int cpu0 = o.ncpu ? o.cpus[0] : 0;
        if (!o.l2s) eok_cache_geom(cpu0, 2, &o.l2s, &o.l2w);
        if (!o.l3s) eok_cache_geom(cpu0, 3, &o.l3s, &o.l3w);
    }

    /* correctness first (the check run is not timed) */
    checkres chk = {0, 0, 0, 0, 0, 0, 1, "none"};
    if (o.check && ref) {
        fn(&c);
        if (!strcmp(o.kernel, "k1") && !strcmp(o.variant, "i16")) {
            long bad = 0, nanm = 0;
            for (size_t i = 0; i < npx; i++) {
                float v = ref[i];
                int16_t q = v != v ? 32767 : (int16_t)(int)(((v * 10000.0f) + 12582912.0f) - 12582912.0f);
                if ((q == 32767) != (c.out16[i] == 32767)) nanm++;
                else if (q != c.out16[i]) bad++;
            }
            chk = (checkres){(long)npx, (long)npx, nanm, bad, 0, 0, nanm == 0 && bad == 0, "exact_i16"};
        } else if (!strcmp(rule, "k3")) {
            chk = compare_z(c.out, ref, npx);
        } else {
            chk = compare(c.out, ref, npx, rule, tol);
        }
        if (!chk.ok) fprintf(stderr, "CHECK FAILED: %s %s %s\n", o.kernel, o.variant, lay);
    }

    timing tm;
    memset(&tm, 0, sizeof tm);
    timed(&o, fn, &c, &tm);

    double *srt = xmalloc(sizeof(double) * (size_t)tm.nruns);
    memcpy(srt, tm.t, sizeof(double) * (size_t)tm.nruns);
    qsort(srt, (size_t)tm.nruns, sizeof(double), cmpd);
    double med = srt[tm.nruns / 2];
    printf("{\"kernel\":\"%s\",\"variant\":\"%s\",\"layout\":\"%s\",\"order\":\"%s\",\"mask\":\"%s\","
           "\"threads\":%d,\"cpus\":\"",
           o.kernel, o.variant, lay, o.order, o.mask, o.threads);
    for (int i = 0; i < o.ncpu && i < o.threads; i++) printf("%s%d", i ? "," : "", o.cpus[i]);
    printf("\",\"isa\":\"%s\",\"cc\":\"%s\",\"page\":%ld,\"T\":%d,\"W\":%d,\"pf\":%d,"
           "\"incore_groups\":%d,\"pixels\":%zu,\"bytes_per_px\":%.3f,\"calls_per_run\":%ld,"
           "\"touch\":\"%s\",\"phys_contig\":%.4f,\"color_load\":%.4f,",
           EOK_ISA, EOK_CC, sysconf(_SC_PAGESIZE), s.T, s.W, o.pf, c.pool_groups, npx, bpp, tm.calls,
           touch_name[g_touch], phys_c, phys_col);
    printf("\"t_med\":%.6g,\"t_min\":%.6g,\"t_q1\":%.6g,\"t_q3\":%.6g,\"mpix_s\":%.4f,\"gbs_compulsory\":%.4f,",
           med, srt[0], srt[tm.nruns / 4], srt[(3 * tm.nruns) / 4], npx / med / 1e6, npx * bpp / med / 1e9);
    printf("\"runs\":[");
    for (int r = 0; r < tm.nruns; r++) printf("%s%.6g", r ? "," : "", tm.t[r]);
    printf("],\"check\":{\"rule\":\"%s\",\"ok\":%s,\"valid\":%ld,\"nan_mismatch\":%ld,\"bad\":%ld,"
           "\"maxerr\":%.3g,\"maxulp_or_share\":%.6g}",
           chk.rule, chk.ok ? "true" : "false", chk.valid, chk.nan_mismatch, chk.bad, chk.maxerr, chk.maxulp);
    if (dis >= 0) printf(",\"synth_disagreement\":%.5f", dis);
    if (cmp_px >= 0) printf(",\"cmp_per_px\":%.4f,\"swaps_per_px\":%.4f", cmp_px, swp_px);
    if (nfb) {                                    /* after timing, so frames_moved covers the timed runs */
        const int colors = l2_colors(o.ncpu ? o.cpus[0] : 0);
        printf(",\"l2_sets\":%ld,\"l2_ways\":%ld,\"l3_sets\":%ld,\"l3_ways\":%ld,\"frames\":{", o.l2s, o.l2w, o.l3s, o.l3w);
        for (int i = 0; i < nfb; i++) {
            if (i) printf(",");
            fbuf_json(stdout, &fb[i], colors, o.l2s, o.l2w, o.l3s, o.l3w);
            free(fb[i].map);
        }
        printf("}");
    }
    printf(",\"pmu_calls\":%ld,\"pmu\":", tm.calls * tm.nruns);
    eok_pmu_json(stdout, &tm.pmu);
    printf(",\"sys\":");
    eok_snap_json(stdout, &tm.s0, &tm.s1);
    printf("}\n");
    return chk.ok ? 0 : 3;
}
