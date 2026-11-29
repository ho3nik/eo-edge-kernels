/* framebench: the k-stream read on constructed physical layouts (DESIGN §2e).
 *
 * The same virtual layout as the k-stream benchmark (k planes 2 MiB apart, plus
 * a 37-line pad for the padded pitch), with the physical frame behind every
 * 4 KB page chosen on purpose. A pool of 2 MB transparent huge pages supplies
 * physically contiguous, 2 MB-aligned frames; mremap moves single pages or runs
 * out of it into the planes (the frame stays, only its virtual address moves).
 *
 *   ordered   plain allocation, pages first-touched in address order (the default)
 *   shuffled  plain allocation, pages first-touched in random order
 *   rand      random 4 KB frames from the pool
 *   runL      runs of L contiguous frames with random start colors (L = 4, 16, 64)
 *   crowd     page j of every plane in L2 page color j mod 32 (bits 12-16 equal);
 *             frames otherwise random and not contiguous
 *   align     page j of every plane at offset j of some 2 MB block (bits 12-20
 *             equal); not contiguous
 *   block     each plane one whole 2 MB block: bits 0-20 equal, as with 2 MB
 *             pages, but mapped with 4 KB pages
 *
 * Usage: framebench --mode M [--k 47,141] [--pads 0,37] [--reps 2]
 *                   [--min-seconds 0.5] [--mib 1040] [--seed N] [--cpu 0]
 * One JSON line per (k, pad). Needs root (pagemap PFNs) and a large
 * vm.max_map_count, because moved pages become separate mappings.
 */
#include <errno.h>
#include <fcntl.h>
#include <sched.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <time.h>
#include <unistd.h>
#include "../src/simd.h"
#include "../src/kstream_gen.h"
#include "../src/physmap.h"

#define PG 4096UL
#define PLANE (2UL << 20)
#define PPP (PLANE / PG)          /* pages per plane: 512 */
#define BLK (2UL << 20)

static uint64_t rs = 0x9E3779B97F4A7C15ULL;
static uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static void shuffle(size_t *a, size_t n) {
    for (size_t i = n; i > 1; i--) { size_t j = rnd() % i, t = a[i - 1]; a[i - 1] = a[j]; a[j] = t; }
}
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }
static void die(const char *m) { fprintf(stderr, "framebench: %s (%s)\n", m, strerror(errno)); exit(1); }

static void move_pages(char *dst, char *src, size_t n) {   /* n pages, keeping their frames */
    if (mremap(src, n * PG, n * PG, MREMAP_MAYMOVE | MREMAP_FIXED, dst) == MAP_FAILED) die("mremap");
}

/* build `tp` target pages at `tgt` (planes of PPP pages in design order) */
static void construct(char *tgt, size_t tp, const char *mode) {
    if (!strcmp(mode, "ordered") || !strcmp(mode, "shuffled")) {
        if (mmap(tgt, tp * PG, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_FIXED, -1, 0) == MAP_FAILED) die("mmap");
        madvise(tgt, tp * PG, MADV_NOHUGEPAGE);
        if (!strcmp(mode, "ordered")) for (size_t p = 0; p < tp; p++) tgt[p * PG] = 1;
        else eok_touch_shuffle(tgt, tp * PG);
        return;
    }
    /* the pool: 2 MB huge pages, twice the target plus slack */
    const size_t nb = 2 * ((tp * PG + BLK - 1) / BLK) + 8;
    char *raw = mmap(NULL, (nb + 1) * BLK, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (raw == MAP_FAILED) die("pool mmap");
    char *pool = (char *)(((uintptr_t)raw + BLK - 1) & ~(BLK - 1));
    madvise(pool, nb * BLK, MADV_HUGEPAGE);
    for (size_t b = 0; b < nb; b++) pool[b * BLK] = 1;
    /* keep the blocks that really are one 2 MB-aligned contiguous frame run */
    size_t *blk = malloc(nb * sizeof *blk), ng = 0;
    for (size_t b = 0; b < nb; b++) {
        uint64_t f0 = pfn_of(pool + b * BLK);
        int ok = f0 && f0 % PPP == 0;
        for (size_t j = 1; ok && j < PPP; j += 37) ok = pfn_of(pool + b * BLK + j * PG) == f0 + j;
        if (ok && pfn_of(pool + b * BLK + (PPP - 1) * PG) == f0 + PPP - 1) blk[ng++] = b;
    }
    if (ng * PPP < tp + PPP) { fprintf(stderr, "framebench: only %zu huge pages\n", ng); exit(2); }
    shuffle(blk, ng);
    char *P = pool;
    if (!strcmp(mode, "block")) {                       /* whole aligned blocks */
        for (size_t t = 0, i = 0; t < tp; t += PPP, i++) move_pages(tgt + t * PG, P + blk[i] * BLK, tp - t < PPP ? tp - t : PPP);
    } else if (!strcmp(mode, "align") || !strcmp(mode, "crowd")) {
        /* page j of every plane: offset j (align) or color j mod 32 (crowd), from random blocks */
        const size_t cls = !strcmp(mode, "align") ? PPP : 32;
        size_t **q = malloc(cls * sizeof *q), *qn = calloc(cls, sizeof *qn), *qc = calloc(cls, sizeof *qc);
        const size_t per = ng * (PPP / cls);
        for (size_t c = 0; c < cls; c++) q[c] = malloc(per * sizeof **q);
        for (size_t i = 0; i < ng; i++)
            for (size_t j = 0; j < PPP; j++) { size_t c = j % cls; q[c][qn[c]++] = blk[i] * PPP + j; }
        for (size_t c = 0; c < cls; c++) shuffle(q[c], qn[c]);
        for (size_t t = 0; t < tp; t++) {
            size_t c = (t % PPP) % cls;
            if (qc[c] >= qn[c]) { fprintf(stderr, "framebench: class %zu exhausted\n", c); exit(2); }
            move_pages(tgt + t * PG, P + q[c][qc[c]++] * PG, 1);
        }
    } else {                                             /* rand (L = 1) or runL */
        size_t L = !strcmp(mode, "rand") ? 1 : (size_t)atoi(mode + 3);
        if (L < 1 || PPP % L) { fprintf(stderr, "framebench: bad run length\n"); exit(2); }
        size_t *seg = malloc(ng * (PPP / L + 1) * sizeof *seg), ns = 0;
        for (size_t i = 0; i < ng; i++) {               /* a random rotation per block, so start colors vary */
            size_t r = L > 1 ? rnd() % (L < 32 ? L : 32) : 0;
            for (size_t s = r; s + L <= PPP; s += L) seg[ns++] = blk[i] * PPP + s;
        }
        shuffle(seg, ns);
        if (ns * L < tp) { fprintf(stderr, "framebench: not enough runs\n"); exit(2); }
        for (size_t t = 0, i = 0; t < tp; t += L, i++) move_pages(tgt + t * PG, P + seg[i] * PG, tp - t < L ? tp - t : L);
    }
    free(blk);
    munmap(raw, (nb + 1) * BLK);                          /* what is left of the pool */
}

int main(int argc, char **argv) {
    const char *mode = "rand", *klist = "47,141", *plist = "0,37";
    int reps = 2, cpu = 0; double mins = 0.5; size_t mib = 1040;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--mode") && i + 1 < argc) mode = argv[++i];
        else if (!strcmp(argv[i], "--k") && i + 1 < argc) klist = argv[++i];
        else if (!strcmp(argv[i], "--pads") && i + 1 < argc) plist = argv[++i];
        else if (!strcmp(argv[i], "--reps") && i + 1 < argc) reps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--min-seconds") && i + 1 < argc) mins = atof(argv[++i]);
        else if (!strcmp(argv[i], "--mib") && i + 1 < argc) mib = (size_t)atol(argv[++i]);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) rs ^= strtoull(argv[++i], NULL, 10) * 0xD1B54A32D192ED03ULL;
        else if (!strcmp(argv[i], "--cpu") && i + 1 < argc) cpu = atoi(argv[++i]);
        else { fprintf(stderr, "usage: framebench --mode M [--k L] [--pads L] [--reps N] [--min-seconds S] [--mib M] [--seed N]\n"); return 2; }
    }
    rs ^= (uint64_t)getpid() * 0x9E3779B97F4A7C15ULL; rnd();
    cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs); sched_setaffinity(0, sizeof cs, &cs);
    int ks[8], nk = 0, pads[8], np = 0;
    for (char *s = strdup(klist), *t = strtok(s, ","); t && nk < 8; t = strtok(NULL, ",")) ks[nk++] = atoi(t);
    for (char *s = strdup(plist), *t = strtok(s, ","); t && np < 8; t = strtok(NULL, ",")) pads[np++] = atoi(t);
    const int colors = l2_colors(cpu);
    for (int a = 0; a < nk; a++) {
        const size_t k = (size_t)ks[a], stripes = (mib * (1UL << 20) + k * PLANE - 1) / (k * PLANE);
        int maxpad = 0; for (int b = 0; b < np; b++) if (pads[b] > maxpad) maxpad = pads[b];
        const size_t tp = stripes * k * PPP + (stripes * k * (size_t)maxpad * 64 + PG - 1) / PG + 2;
        char *tgt = mmap(NULL, tp * PG + BLK, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
        if (tgt == MAP_FAILED) die("reserve");
        tgt = (char *)(((uintptr_t)tgt + BLK - 1) & ~(BLK - 1));
        double t0 = now();
        construct(tgt, tp, mode);
        const double tbuild = now() - t0;
        /* the layout actually built, from pagemap */
        const double contig = phys_contig(tgt, stripes * k * PLANE);
        const double cload = color_load(tgt, k, PLANE, PLANE, colors);
        size_t same9 = 0, tot9 = 0;                       /* planes sharing bits 12-20 with plane 0 */
        for (size_t j = 0; j < PPP; j += 64)
            for (size_t i = 1; i < k; i++, tot9++)
                same9 += pfn_of(tgt + i * PLANE + j * PG) % PPP == pfn_of(tgt + j * PG) % PPP;
        size_t step = 0;
        ks_fn fn = ks_lookup((int)k, 16, 0, &step);
        if (!fn) { fprintf(stderr, "framebench: no generated loop for k=%zu\n", k); return 2; }
        int order[8]; for (int b = 0; b < np; b++) order[b] = b;
        for (int b = np; b > 1; b--) { int j = (int)(rnd() % (uint64_t)b), t = order[b - 1]; order[b - 1] = order[j]; order[j] = t; }
        for (int bi = 0; bi < np; bi++) {
            const int pad = pads[order[bi]];
            const size_t pitch = PLANE + (size_t)pad * 64, bytes = stripes * k * PLANE;
            v128f acc[8]; for (int i = 0; i < 8; i++) acc[i] = v128_zero();
            for (size_t st = 0; st < stripes; st++) fn(tgt + st * k * pitch, PLANE, pitch, 0, acc);   /* warm-up */
            double gb[16]; int nr = reps < 16 ? reps : 16;
            for (int r = 0; r < nr; r++) {
                long passes = 0; double t = now(), el = 0;
                do { for (size_t st = 0; st < stripes; st++) fn(tgt + st * k * pitch, PLANE, pitch, 0, acc); passes++; el = now() - t; }
                while (el < mins);
                gb[r] = (double)bytes * passes / el / 1e9;
            }
            for (int i = 1; i < 8; i++) acc[0] = v128_add(acc[0], acc[i]);
            printf("{\"test\":\"framebench\",\"mode\":\"%s\",\"k\":%zu,\"pad_lines\":%d,\"stripes\":%zu,\"footprint_mb\":%.0f,"
                   "\"phys_contig\":%.4f,\"color_load\":%.4f,\"l2_colors\":%d,\"same_bits12_20\":%.4f,\"build_s\":%.2f,\"reps\":[",
                   mode, k, pad, stripes, (double)tp * PG / (1 << 20), contig, cload, colors,
                   tot9 ? (double)same9 / (double)tot9 : -1.0, tbuild);
            for (int r = 0; r < nr; r++) printf("%s%.4f", r ? "," : "", gb[r]);
            printf("],\"sink\":%g}\n", (double)v128_first(acc[0]));
            fflush(stdout);
        }
        munmap(tgt, tp * PG);
    }
    return 0;
}
