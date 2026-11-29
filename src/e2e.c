/* End-to-end pipeline on one board: compressed COG tiles -> season median ->
 * Gi*, with the time of every stage.
 *
 *   e2e --data data/w1024 --decoder libdeflate --mode separate --threads 4
 *
 * Input: <data>/cog/{b04,b08,scl}.bin and index.i64 (data/fetch_cog.py): for
 * each of the T scenes, one deflate-compressed COG tile per band (TIFF
 * predictor 2), exactly as stored in the Sentinel-2 COGs.
 *
 * Stages (--mode separate):
 *   read      the three band files into memory (cold if the caller drops the
 *             page cache first; see tools/run.sh)
 *   inflate   every tile, threads across scenes (libdeflate or zlib)
 *   predictor TIFF predictor 2 undo: running sum along each row
 *   layout    date-major planes -> fused blocked records (2 x 32 blocks)
 *   median    fused int16 median on the blocked records
 *   gistar    3 x 3 mean to 30 m, then Gi* r = 3 (separable fused)
 * --mode fused: inflate + predictor + layout per tile in one pass, so the
 *   date-major planes are never written to memory.
 *
 * RQ6 ratio = (inflate + predictor) / median, from warm runs.
 * --check: decoded planes must equal the stack files bit for bit, blocked
 * records must equal lay_raw_to_blocked() of the stack, and the median must
 * equal refs/k2_q.f32 exactly.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "kernels.h"
#include "libdeflate.h"
#include "par.h"
#include "sysinfo.h"
#include "zlib.h"

#ifndef EOK_CC
#define EOK_CC "unknown"
#endif
#define G 64

typedef struct {
    int T, W, threads, use_zlib, fused;
    size_t P;
    uint8_t *blob[3];
    size_t blob_n[3];
    int64_t *idx;                  /* [T][3][2] offset, length */
    uint16_t *b04, *b08;           /* date-major planes (separate mode) */
    uint8_t *scl;
    uint8_t *blk;                  /* fused blocked records */
    int *off;
    float *comp, *agg, *z;
    k3_scratch scr;
    int err;
} e2e_t;

static void *xmalloc(size_t n) {
    void *p = eok_alloc(n);
    if (!p) { fprintf(stderr, "out of memory (%zu bytes)\n", n); exit(1); }
    memset(p, 0, n);
    return p;
}

static uint8_t *read_file(const char *dir, const char *name, size_t *n) {
    char path[4096];
    snprintf(path, sizeof path, "%s/%s", dir, name);
    FILE *f = fopen(path, "rb");
    if (!f) { fprintf(stderr, "cannot open %s\n", path); exit(1); }
    fseek(f, 0, SEEK_END);
    long sz = ftell(f);
    fseek(f, 0, SEEK_SET);
    uint8_t *p = eok_alloc((size_t)sz);
    if (!p || fread(p, 1, (size_t)sz, f) != (size_t)sz) { fprintf(stderr, "read %s failed\n", path); exit(1); }
    fclose(f);
    *n = (size_t)sz;
    return p;
}

/* one tile: deflate stream -> out (exactly n bytes) */
static int inflate_tile(const e2e_t *e, struct libdeflate_decompressor *d, const uint8_t *in, size_t in_n,
                        void *out, size_t n) {
    if (e->use_zlib) {
        uLongf dn = (uLongf)n;
        return uncompress(out, &dn, in, (uLong)in_n) == Z_OK && dn == n ? 0 : -1;
    }
    size_t got = 0;
    return libdeflate_zlib_decompress(d, in, in_n, out, n, &got) == LIBDEFLATE_SUCCESS && got == n ? 0 : -1;
}

static inline void undo_u16(uint16_t *row, int w) {
    uint16_t acc = row[0];
    for (int j = 1; j < w; j++) { acc = (uint16_t)(acc + row[j]); row[j] = acc; }
}

static inline void undo_u8(uint8_t *row, int w) {
    uint8_t acc = row[0];
    for (int j = 1; j < w; j++) { acc = (uint8_t)(acc + row[j]); row[j] = acc; }
}

/* ---------------------------------------------------------- separate */
static void inflate_fn(size_t lo, size_t hi, int tid, void *p) {
    e2e_t *e = p;
    (void)tid;
    struct libdeflate_decompressor *d = e->use_zlib ? NULL : libdeflate_alloc_decompressor();
    for (size_t t = lo; t < hi; t++) {
        const int64_t *ix = e->idx + t * 6;
        void *dst[3] = {e->b04 + t * e->P, e->b08 + t * e->P, e->scl + t * (e->P / 4)};
        size_t dn[3] = {e->P * 2, e->P * 2, e->P / 4};
        for (int b = 0; b < 3; b++)
            if (inflate_tile(e, d, e->blob[b] + ix[2 * b], (size_t)ix[2 * b + 1], dst[b], dn[b])) e->err = 1;
    }
    if (d) libdeflate_free_decompressor(d);
}

static void predictor_fn(size_t lo, size_t hi, int tid, void *p) {
    e2e_t *e = p;
    (void)tid;
    const int W = e->W, W2 = e->W / 2;
    for (size_t t = lo; t < hi; t++) {
        for (int i = 0; i < W; i++) {
            undo_u16(e->b04 + t * e->P + (size_t)i * W, W);
            undo_u16(e->b08 + t * e->P + (size_t)i * W, W);
        }
        for (int i = 0; i < W2; i++) undo_u8(e->scl + t * (e->P / 4) + (size_t)i * W2, W2);
    }
}

/* ------------------------------------------------------------- fused */
/* inflate one scene's three tiles into thread scratch, undo the predictor row
 * by row and write each row pair straight into the blocked records */
static void fused_fn(size_t lo, size_t hi, int tid, void *p) {
    e2e_t *e = p;
    (void)tid;
    const int W = e->W, T = e->T, bw = W / 32;
    struct libdeflate_decompressor *d = e->use_zlib ? NULL : libdeflate_alloc_decompressor();
    uint16_t *t4 = eok_alloc(e->P * 2), *t8 = eok_alloc(e->P * 2);
    uint8_t *ts = eok_alloc(e->P / 4);
    for (size_t t = lo; t < hi; t++) {
        const int64_t *ix = e->idx + t * 6;
        if (inflate_tile(e, d, e->blob[0] + ix[0], (size_t)ix[1], t4, e->P * 2) ||
            inflate_tile(e, d, e->blob[1] + ix[2], (size_t)ix[3], t8, e->P * 2) ||
            inflate_tile(e, d, e->blob[2] + ix[4], (size_t)ix[5], ts, e->P / 4)) e->err = 1;
        for (int bi = 0; bi < W / 2; bi++) {
            uint16_t *r4 = t4 + (size_t)(2 * bi) * W, *r8 = t8 + (size_t)(2 * bi) * W;
            uint8_t *rs = ts + (size_t)bi * (W / 2);
            undo_u16(r4, W); undo_u16(r4 + W, W);
            undo_u16(r8, W); undo_u16(r8 + W, W);
            undo_u8(rs, W / 2);
            for (int bj = 0; bj < bw; bj++) {
                uint8_t *blk = e->blk + ((size_t)bi * bw + (size_t)bj) * k2_blk_bytes(T);
                uint8_t *rec = blk + t * K2_DATE;
                memcpy(rec, r4 + 32 * bj, 64);
                memcpy(rec + 64, r4 + W + 32 * bj, 64);
                memcpy(rec + 128, r8 + 32 * bj, 64);
                memcpy(rec + 192, r8 + W + 32 * bj, 64);
                memcpy(blk + (size_t)T * K2_DATE + t * 16, rs + 16 * bj, 16);
            }
        }
    }
    free(t4); free(t8); free(ts);
    if (d) libdeflate_free_decompressor(d);
}

/* 3 x 3 mean of valid pixels (the pipeline's 30 m scale) */
static void aggregate(const float *x, int W, float *out) {
    const int M = W / 3;
    for (int i = 0; i < M; i++)
        for (int j = 0; j < M; j++) {
            float s = 0;
            int n = 0;
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++) {
                    float v = x[(size_t)(3 * i + a) * W + 3 * j + b];
                    if (v == v) { s += v; n++; }
                }
            out[(size_t)i * M + j] = n ? s / (float)n : NAN;
        }
}

static int cmpd(const void *a, const void *b) {
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

enum { S_READ, S_INFLATE, S_PRED, S_LAYOUT, S_DECODE_FUSED, S_MEDIAN, S_GISTAR, NS };
static const char *SNAME[NS] = {"read", "inflate", "predictor", "layout", "decode_fused", "median", "gistar"};

int main(int argc, char **argv) {
    const char *data = "data/w1024", *decoder = "libdeflate", *mode = "separate", *events = "";
    int threads = 1, runs = 10, check = 0, cpus[EOK_MAX_THREADS], ncpu = 0;
    for (int i = 1; i < argc; i++) {
        const char *a = argv[i], *v = i + 1 < argc ? argv[i + 1] : NULL;
        if (!strcmp(a, "--check")) { check = 1; continue; }
        if (!v) { fprintf(stderr, "usage: %s --data DIR [--decoder libdeflate|zlib] [--mode separate|fused]\n"
                                  "        [--threads N] [--cpus LIST] [--runs R] [--events LIST] [--check]\n", argv[0]); return 2; }
        if (!strcmp(a, "--data")) data = v;
        else if (!strcmp(a, "--decoder")) decoder = v;
        else if (!strcmp(a, "--mode")) mode = v;
        else if (!strcmp(a, "--threads")) threads = atoi(v);
        else if (!strcmp(a, "--runs")) runs = atoi(v);
        else if (!strcmp(a, "--cpus")) ncpu = eok_parse_cpus(v, cpus, EOK_MAX_THREADS);
        else if (!strcmp(a, "--events")) events = v;
        else { fprintf(stderr, "unknown option %s\n", a); return 2; }
        i++;
    }
    if (ncpu && eok_set_cpus(cpus, ncpu)) fprintf(stderr, "warning: pinning failed\n");
    if (runs < 1 || runs > 200) runs = 10;
    e2e_t e;
    memset(&e, 0, sizeof e);
    e.threads = threads < 1 ? 1 : threads;
    e.use_zlib = !strcmp(decoder, "zlib");
    e.fused = !strcmp(mode, "fused");
    char cd[4096], sd[4096], rd[4096];
    snprintf(cd, sizeof cd, "%s/cog", data);
    snprintf(sd, sizeof sd, "%s/stack", data);
    snprintf(rd, sizeof rd, "%s/refs", data);
    size_t n;
    e.idx = (int64_t *)read_file(cd, "index.i64", &n);
    e.T = (int)(n / (6 * sizeof(int64_t)));
    e.off = (int *)read_file(sd, "offsets.i32", &n);
    if ((int)(n / 4) != e.T) { fprintf(stderr, "index and offsets disagree on T\n"); return 1; }
    /* the tile size is the inflated size of scene 0's B04 tile */
    {
        size_t bn;
        uint8_t *b = read_file(cd, "b04.bin", &bn);
        size_t cap = (size_t)64 << 20, got = 0;
        uint8_t *tmp = eok_alloc(cap);
        struct libdeflate_decompressor *d = libdeflate_alloc_decompressor();
        if (libdeflate_zlib_decompress(d, b + e.idx[0], (size_t)e.idx[1], tmp, cap, &got) != LIBDEFLATE_SUCCESS) {
            fprintf(stderr, "cannot inflate the first tile\n");
            return 1;
        }
        libdeflate_free_decompressor(d);
        free(tmp);
        free(b);
        e.W = (int)lround(sqrt((double)got / 2));
        e.P = (size_t)e.W * e.W;
    }
    e.b04 = xmalloc(e.P * 2 * e.T);
    e.b08 = xmalloc(e.P * 2 * e.T);
    e.scl = xmalloc(e.P / 4 * e.T);
    e.blk = xmalloc(e.P / G * k2_blk_bytes(e.T));
    e.comp = xmalloc(e.P * 4);
    const int M = e.W / 3;
    e.agg = xmalloc((size_t)M * M * 4);
    e.z = xmalloc((size_t)M * M * 4);
    e.scr.f1 = xmalloc((size_t)M * M * 4);
    e.scr.f2 = xmalloc((size_t)M * M * 4);
    k2_raw r = {NULL, NULL, NULL, 0, 0, e.blk, e.off, e.T, e.W, e.W, 0};

    double *ts[NS];
    for (int s = 0; s < NS; s++) ts[s] = xmalloc(sizeof(double) * (size_t)runs);
    eok_pmu pmu;
    eok_pmu_open(&pmu, events, ncpu ? cpus[0] : 0);
    eok_snap s0, s1;
    eok_snap_take(&s0, cpus, ncpu ? (threads < ncpu ? threads : ncpu) : 0);
    eok_pmu_start(&pmu);
    for (int run = -1; run < runs; run++) {          /* run -1 is a warm-up */
        double t0 = eok_now(), tt[NS] = {0};
        const char *names[3] = {"b04.bin", "b08.bin", "scl.bin"};
        for (int b = 0; b < 3; b++) {
            free(e.blob[b]);
            e.blob[b] = read_file(cd, names[b], &e.blob_n[b]);
        }
        tt[S_READ] = eok_now() - t0;
        if (e.fused) {
            t0 = eok_now();
            eok_parallel_for((size_t)e.T, e.threads, 1, fused_fn, &e);
            tt[S_DECODE_FUSED] = eok_now() - t0;
        } else {
            t0 = eok_now();
            eok_parallel_for((size_t)e.T, e.threads, 1, inflate_fn, &e);
            tt[S_INFLATE] = eok_now() - t0;
            t0 = eok_now();
            eok_parallel_for((size_t)e.T, e.threads, 1, predictor_fn, &e);
            tt[S_PRED] = eok_now() - t0;
            t0 = eok_now();
            lay_raw_to_blocked(e.b04, e.b08, e.scl, e.P, e.P / 4, e.T, e.W, e.W, e.blk, e.threads);
            tt[S_LAYOUT] = eok_now() - t0;
        }
        t0 = eok_now();
        if (k2_fused("fused_i16", &r, e.comp, e.threads)) { fprintf(stderr, "median failed\n"); return 1; }
        tt[S_MEDIAN] = eok_now() - t0;
        t0 = eok_now();
        aggregate(e.comp, e.W, e.agg);
        k3_gistar("sepfused", e.agg, e.z, M, M, 3, e.threads, &e.scr);
        tt[S_GISTAR] = eok_now() - t0;
        if (run >= 0)
            for (int s = 0; s < NS; s++) ts[s][run] = tt[s];
        if (e.err) { fprintf(stderr, "decode failed\n"); return 1; }
    }
    eok_pmu_stop(&pmu);
    eok_snap_take(&s1, cpus, ncpu ? (threads < ncpu ? threads : ncpu) : 0);

    int ok = 1;
    if (check) {
        size_t sn;
        uint16_t *ref4 = (uint16_t *)read_file(sd, "b04.u16", &sn);
        uint16_t *ref8 = (uint16_t *)read_file(sd, "b08.u16", &sn);
        uint8_t *refs = read_file(sd, "scl.u8", &sn);
        if (!e.fused)
            ok &= !memcmp(ref4, e.b04, e.P * 2 * e.T) && !memcmp(ref8, e.b08, e.P * 2 * e.T) &&
                  !memcmp(refs, e.scl, e.P / 4 * e.T);
        uint8_t *rb = xmalloc(e.P / G * k2_blk_bytes(e.T));
        lay_raw_to_blocked(ref4, ref8, refs, e.P, e.P / 4, e.T, e.W, e.W, rb, e.threads);
        ok &= !memcmp(rb, e.blk, e.P / G * k2_blk_bytes(e.T));
        float *q = (float *)read_file(rd, "k2_q.f32", &sn);
        for (size_t i = 0; i < e.P; i++) {
            int qn = q[i] != q[i], cn = e.comp[i] != e.comp[i];
            if (qn != cn || (!qn && q[i] != e.comp[i])) { ok = 0; break; }
        }
        if (!ok) fprintf(stderr, "CHECK FAILED: e2e %s %s\n", decoder, mode);
    }

    double med[NS], mn[NS];
    for (int s = 0; s < NS; s++) {
        qsort(ts[s], (size_t)runs, sizeof(double), cmpd);
        med[s] = ts[s][runs / 2];
        mn[s] = ts[s][0];
    }
    double decode = e.fused ? med[S_DECODE_FUSED] : med[S_INFLATE] + med[S_PRED];
    size_t cbytes = e.blob_n[0] + e.blob_n[1] + e.blob_n[2];
    size_t rbytes = e.P * (size_t)e.T * 4 + e.P / 4 * (size_t)e.T;
    printf("{\"kernel\":\"e2e\",\"decoder\":\"%s\",\"mode\":\"%s\",\"threads\":%d,\"cpus\":\"", decoder, mode, e.threads);
    for (int i = 0; i < ncpu && i < threads; i++) printf("%s%d", i ? "," : "", cpus[i]);
    printf("\",\"cc\":\"%s\",\"T\":%d,\"W\":%d,\"runs\":%d,\"compressed_bytes\":%zu,\"raw_bytes\":%zu,\"stages_med\":{",
           EOK_CC, e.T, e.W, runs, cbytes, rbytes);
    for (int s = 0; s < NS; s++) printf("%s\"%s\":%.6g", s ? "," : "", SNAME[s], med[s]);
    printf("},\"stages_min\":{");
    for (int s = 0; s < NS; s++) printf("%s\"%s\":%.6g", s ? "," : "", SNAME[s], mn[s]);
    printf("},\"stages_runs\":{");
    for (int s = 0; s < NS; s++) {
        printf("%s\"%s\":[", s ? "," : "", SNAME[s]);
        for (int q = 0; q < runs; q++) printf("%s%.6g", q ? "," : "", ts[s][q]);
        printf("]");
    }
    printf("},\"decode_s\":%.6g,\"decode_over_median\":%.4f,\"inflate_GBps_out\":%.4f,\"check\":%s,\"pmu\":",
           decode, decode / med[S_MEDIAN], rbytes / (e.fused ? med[S_DECODE_FUSED] : med[S_INFLATE]) / 1e9,
           check ? (ok ? "true" : "false") : "null");
    eok_pmu_json(stdout, &pmu);
    printf(",\"sys\":");
    eok_snap_json(stdout, &s0, &s1);
    printf("}\n");
    return ok ? 0 : 3;
}
