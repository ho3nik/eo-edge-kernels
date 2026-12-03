/* framebench: the k-stream read on constructed physical layouts (DESIGN §2e, §2f).
 *
 * The same virtual layout as the k-stream benchmark (k planes 2 MiB apart, plus
 * a 37-line pad for the padded pitch), with the physical frame behind every
 * 4 KB page chosen on purpose. mremap moves single pages or runs from a pool
 * into the planes (the frame stays, only its virtual address moves).
 *
 * Modes with a pool of 2 MB transparent huge pages (DESIGN §2e; need THP):
 *   rand      random 4 KB frames from the pool
 *   runL      runs of L contiguous frames with random start colors (L = 4, 16, 64)
 *   crowd     page j of every plane in L2 page color j mod 32 (bits 12-16 equal);
 *             frames otherwise random and not contiguous
 *   align     page j of every plane at offset j of some 2 MB block (bits 12-20
 *             equal); not contiguous
 *   block     each plane one whole 2 MB block: bits 0-20 equal, as with 2 MB
 *             pages, but mapped with 4 KB pages
 * Modes with a pool of ordinary 4 KB pages sorted by color (DESIGN §2f; no THP
 * needed). Colors come from the L2 and L3 geometry (16 and 64 on the A76):
 *   rand4k    frames of uniformly random colors, not contiguous
 *   samel2    page j of every plane in L2 color j mod (L2 colors); the frame's
 *             other bits random
 *   samel3    page j of every plane in L3 color j mod (L3 colors)
 *   gradedM   page j: planes 0..M-1 share L2 color j mod (L2 colors); the other
 *             planes are spread evenly over the other colors (M = 6, 8, 12, 24)
 * Anchors, plain allocation:
 *   ordered   pages first-touched in address order (the default)
 *   shuffled  pages first-touched in random order
 *
 * Usage: framebench --mode M [--k 47,141] [--pads 0,37] [--reps 2]
 *                   [--min-seconds 0.5] [--mib 1040 | --stripes N] [--seed N] [--cpu 0]
 *                   [--pool-factor 3] [--events LIST] [--framemap FILE]
 *                   [--l2 SETS,WAYS] [--l3 SETS,WAYS]
 * One JSON line per (k, pad), with the built layout's contiguity, color load
 * and over-full shares m2 and m3 (physmap.h). The built layout is locked with
 * mlock and its frames are read again after each timing; frames_moved counts
 * the pages whose frame changed (DESIGN §2f discards such processes).
 * --framemap writes FILE.k<k>.
 * Needs root (pagemap PFNs) and a large vm.max_map_count, because moved pages
 * become separate mappings.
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
#include "../src/sysinfo.h"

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

/* ---------------------------------------------- 4 KB pool by color (§2f) */
/* Pool pages bucketed by L3 color (frame mod c3; every L3 color is one L2
 * color, frame mod c2, when c2 divides c3). A pick of an L2 color takes a
 * random L3 bucket of that color, so the frame's higher bits stay random. */
typedef struct { size_t **q, *n, *used; int nb; } pool_t;

static size_t pool_pick(pool_t *p, int b) {
    if (b < 0 || b >= p->nb || p->used[b] >= p->n[b]) { fprintf(stderr, "framebench: pool color %d exhausted (raise --pool-factor)\n", b); exit(2); }
    return p->q[b][p->used[b]++];
}
static size_t pool_pick_l2(pool_t *p, int c2, int col) {
    const int per = p->nb / c2;                    /* L3 buckets per L2 color */
    int b0 = (int)(rnd() % (uint64_t)per);
    for (int t = 0; t < per; t++) {
        int b = col + c2 * ((b0 + t) % per);
        if (p->used[b] < p->n[b]) return pool_pick(p, b);
    }
    return pool_pick(p, col);                      /* exhausted: reports and exits */
}
static size_t pool_pick_any(pool_t *p) {
    int b0 = (int)(rnd() % (uint64_t)p->nb);
    for (int t = 0; t < p->nb; t++) {
        int b = (b0 + t) % p->nb;
        if (p->used[b] < p->n[b]) return pool_pick(p, b);
    }
    return pool_pick(p, 0);
}

static void construct_pool4k(char *tgt, size_t tp, const char *mode, size_t k, size_t stripes, int c2, int c3, double factor) {
    if (c2 < 2 || c3 < c2 || c3 % c2) { fprintf(stderr, "framebench: need L2 and L3 colors (got %d, %d); use --l2/--l3\n", c2, c3); exit(2); }
    const size_t np = (size_t)(factor * (double)tp) + 4096;
    char *pool = mmap(NULL, np * PG, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (pool == MAP_FAILED) die("pool mmap");
    madvise(pool, np * PG, MADV_NOHUGEPAGE);
    eok_touch_shuffle(pool, np * PG);               /* fault every pool page; pages are then picked by color */
    uint64_t *pf = malloc(np * sizeof *pf);
    if (!pf || eok_pfn_map(pool, np * PG, pf) < np) { fprintf(stderr, "framebench: pool frames unreadable (root?)\n"); exit(2); }
    pool_t P = {malloc((size_t)c3 * sizeof(size_t *)), calloc((size_t)c3, sizeof(size_t)), calloc((size_t)c3, sizeof(size_t)), c3};
    for (size_t i = 0; i < np; i++) P.n[pf[i] % (uint64_t)c3]++;
    for (int b = 0; b < c3; b++) { P.q[b] = malloc((P.n[b] + 1) * sizeof(size_t)); P.n[b] = 0; }
    for (size_t i = 0; i < np; i++) { int b = (int)(pf[i] % (uint64_t)c3); P.q[b][P.n[b]++] = i; }
    for (int b = 0; b < c3; b++) shuffle(P.q[b], P.n[b]);
    const int graded = !strncmp(mode, "graded", 6) ? atoi(mode + 6) : -1;
    const size_t body = stripes * k * PPP;
    for (size_t t = 0; t < tp; t++) {
        const size_t j = t % PPP, plane = (t / PPP) % k;
        size_t pg;
        if (t >= body || !strcmp(mode, "rand4k")) pg = pool_pick_any(&P);
        else if (!strcmp(mode, "samel2")) pg = pool_pick_l2(&P, c2, (int)(j % (size_t)c2));
        else if (!strcmp(mode, "samel3")) pg = pool_pick(&P, (int)(j % (size_t)c3));
        else if (graded >= 1) {
            const size_t c0 = j % (size_t)c2;
            const size_t col = plane < (size_t)graded ? c0 : (c0 + 1 + (plane - (size_t)graded) % (size_t)(c2 - 1)) % (size_t)c2;
            pg = pool_pick_l2(&P, c2, (int)col);
        } else { fprintf(stderr, "framebench: unknown mode %s\n", mode); exit(2); }
        move_pages(tgt + t * PG, pool + pg * PG, 1);
    }
    for (int b = 0; b < c3; b++) free(P.q[b]);
    free(P.q); free(P.n); free(P.used); free(pf);
    munmap(pool, np * PG);                          /* what is left of the pool */
}

static int pool4k_mode(const char *m) {
    return !strcmp(m, "rand4k") || !strcmp(m, "samel2") || !strcmp(m, "samel3") || !strncmp(m, "graded", 6);
}

/* build `tp` target pages at `tgt` (planes of PPP pages in design order) */
static void construct(char *tgt, size_t tp, const char *mode, size_t k, size_t stripes, int c2, int c3, double factor) {
    if (!strcmp(mode, "ordered") || !strcmp(mode, "shuffled")) {
        if (mmap(tgt, tp * PG, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_FIXED, -1, 0) == MAP_FAILED) die("mmap");
        madvise(tgt, tp * PG, MADV_NOHUGEPAGE);
        if (!strcmp(mode, "ordered")) for (size_t p = 0; p < tp; p++) tgt[p * PG] = 1;
        else eok_touch_shuffle(tgt, tp * PG);
        return;
    }
    if (pool4k_mode(mode)) { construct_pool4k(tgt, tp, mode, k, stripes, c2, c3, factor); return; }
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
    const char *mode = "rand", *klist = "47,141", *plist = "0,37", *events = "", *framemap = NULL;
    int reps = 2, cpu = 0; double mins = 0.5, factor = 3; size_t mib = 1040, fixed_stripes = 0;
    long l2s = 0, l2w = 0, l3s = 0, l3w = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--mode") && i + 1 < argc) mode = argv[++i];
        else if (!strcmp(argv[i], "--k") && i + 1 < argc) klist = argv[++i];
        else if (!strcmp(argv[i], "--pads") && i + 1 < argc) plist = argv[++i];
        else if (!strcmp(argv[i], "--reps") && i + 1 < argc) reps = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--min-seconds") && i + 1 < argc) mins = atof(argv[++i]);
        else if (!strcmp(argv[i], "--mib") && i + 1 < argc) mib = (size_t)atol(argv[++i]);
        else if (!strcmp(argv[i], "--stripes") && i + 1 < argc) fixed_stripes = (size_t)atol(argv[++i]);
        else if (!strcmp(argv[i], "--pool-factor") && i + 1 < argc) factor = atof(argv[++i]);
        else if (!strcmp(argv[i], "--events") && i + 1 < argc) events = argv[++i];
        else if (!strcmp(argv[i], "--framemap") && i + 1 < argc) framemap = argv[++i];
        else if (!strcmp(argv[i], "--l2") && i + 1 < argc && !eok_parse_geom(argv[i + 1], &l2s, &l2w)) i++;
        else if (!strcmp(argv[i], "--l3") && i + 1 < argc && !eok_parse_geom(argv[i + 1], &l3s, &l3w)) i++;
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) rs ^= strtoull(argv[++i], NULL, 10) * 0xD1B54A32D192ED03ULL;
        else if (!strcmp(argv[i], "--cpu") && i + 1 < argc) cpu = atoi(argv[++i]);
        else {
            fprintf(stderr, "usage: framebench --mode M [--k L] [--pads L] [--reps N] [--min-seconds S] [--mib M | --stripes N]\n"
                            "                  [--seed N] [--cpu C] [--pool-factor F] [--events LIST] [--framemap FILE]\n"
                            "                  [--l2 SETS,WAYS] [--l3 SETS,WAYS]\n");
            return 2;
        }
    }
    rs ^= (uint64_t)getpid() * 0x9E3779B97F4A7C15ULL; rnd();
    cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs); sched_setaffinity(0, sizeof cs, &cs);
    int ks[8], nk = 0, pads[8], np = 0;
    for (char *s = strdup(klist), *t = strtok(s, ","); t && nk < 8; t = strtok(NULL, ",")) ks[nk++] = atoi(t);
    for (char *s = strdup(plist), *t = strtok(s, ","); t && np < 8; t = strtok(NULL, ",")) pads[np++] = atoi(t);
    const int colors = l2_colors(cpu);
    if (!l2s) eok_cache_geom(cpu, 2, &l2s, &l2w);
    if (!l3s) eok_cache_geom(cpu, 3, &l3s, &l3w);
    const int c2 = l2s > 0 ? (int)(l2s * 64 / (long)PG) : colors, c3 = l3s > 0 ? (int)(l3s * 64 / (long)PG) : 0;
    for (int a = 0; a < nk; a++) {
        const size_t k = (size_t)ks[a];
        const size_t stripes = fixed_stripes ? fixed_stripes : (mib * (1UL << 20) + k * PLANE - 1) / (k * PLANE);
        int maxpad = 0; for (int b = 0; b < np; b++) if (pads[b] > maxpad) maxpad = pads[b];
        const size_t tp = stripes * k * PPP + (stripes * k * (size_t)maxpad * 64 + PG - 1) / PG + 2;
        char *tgt = mmap(NULL, tp * PG + BLK, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
        if (tgt == MAP_FAILED) die("reserve");
        tgt = (char *)(((uintptr_t)tgt + BLK - 1) & ~(BLK - 1));
        double t0 = now();
        construct(tgt, tp, mode, k, stripes, c2, c3, factor);
        const double tbuild = now() - t0;
        /* the layout actually built, from pagemap */
        const double contig = phys_contig(tgt, stripes * k * PLANE);
        const double cload = color_load(tgt, k, PLANE, PLANE, colors);
        size_t same9 = 0, tot9 = 0;                       /* planes sharing bits 12-20 with plane 0 */
        for (size_t j = 0; j < PPP; j += 64)
            for (size_t i = 1; i < k; i++, tot9++)
                same9 += pfn_of(tgt + i * PLANE + j * PG) % PPP == pfn_of(tgt + j * PG) % PPP;
        const int locked = mlock(tgt, tp * PG) == 0;   /* frames must stay where they were put */
        uint64_t *map = malloc(tp * sizeof *map), *map2 = malloc(tp * sizeof *map2);
        const size_t mapped = map ? eok_pfn_map(tgt, tp * PG, map) : 0;
        if (framemap && mapped) {
            char path[4096];
            snprintf(path, sizeof path, "%s.k%zu", framemap, k);
            if (eok_write_pfnmap(path, tgt, tp, map)) fprintf(stderr, "framebench: cannot write %s\n", path);
        }
        size_t step = 0;
        ks_fn fn = ks_lookup((int)k, 16, 0, &step);
        if (!fn) { fprintf(stderr, "framebench: no generated loop for k=%zu\n", k); return 2; }
        int order[8]; for (int b = 0; b < np; b++) order[b] = b;
        for (int b = np; b > 1; b--) { int j = (int)(rnd() % (uint64_t)b), t = order[b - 1]; order[b - 1] = order[j]; order[j] = t; }
        for (int bi = 0; bi < np; bi++) {
            const int pad = pads[order[bi]];
            const size_t pitch = PLANE + (size_t)pad * 64, bytes = stripes * k * PLANE;
            const double m2 = mapped == tp ? eok_overfull(map, tp, tgt, k, pitch, PLANE, stripes, l2s, l2w, NULL) : -1;
            const double m3 = mapped == tp ? eok_overfull(map, tp, tgt, k, pitch, PLANE, stripes, l3s, l3w, NULL) : -1;
            v128f acc[8]; for (int i = 0; i < 8; i++) acc[i] = v128_zero();
            for (size_t st = 0; st < stripes; st++) fn(tgt + st * k * pitch, PLANE, pitch, 0, acc);   /* warm-up */
            double gb[16]; int nr = reps < 16 ? reps : 16;
            long total_passes = 0;
            eok_pmu pmu;
            eok_pmu_open(&pmu, events, cpu);
            eok_pmu_start(&pmu);
            for (int r = 0; r < nr; r++) {
                long passes = 0; double t = now(), el = 0;
                do { for (size_t st = 0; st < stripes; st++) fn(tgt + st * k * pitch, PLANE, pitch, 0, acc); passes++; el = now() - t; }
                while (el < mins);
                gb[r] = (double)bytes * passes / el / 1e9;
                total_passes += passes;
            }
            eok_pmu_stop(&pmu);
            const size_t moved = mapped == tp && map2 ? eok_frames_moved(tgt, tp, map, map2) : 0;
            for (int i = 1; i < 8; i++) acc[0] = v128_add(acc[0], acc[i]);
            printf("{\"test\":\"framebench\",\"mode\":\"%s\",\"k\":%zu,\"pad_lines\":%d,\"stripes\":%zu,\"footprint_mb\":%.0f,"
                   "\"phys_contig\":%.4f,\"color_load\":%.4f,\"l2_colors\":%d,\"same_bits12_20\":%.4f,\"build_s\":%.2f,"
                   "\"m2\":%.4f,\"m3\":%.4f,\"l2_sets\":%ld,\"l2_ways\":%ld,\"l3_sets\":%ld,\"l3_ways\":%ld,"
                   "\"pages\":%zu,\"pages_mapped\":%zu,\"mlocked\":%d,\"frames_moved\":%zu,\"pmu_bytes\":%.0f,\"reps\":[",
                   mode, k, pad, stripes, (double)tp * PG / (1 << 20), contig, cload, colors,
                   tot9 ? (double)same9 / (double)tot9 : -1.0, tbuild, m2, m3, l2s, l2w, l3s, l3w, tp, mapped,
                   locked, moved, (double)bytes * (double)total_passes);
            for (int r = 0; r < nr; r++) printf("%s%.4f", r ? "," : "", gb[r]);
            printf("],\"pmu\":");
            eok_pmu_json(stdout, &pmu);
            printf(",\"sink\":%g}\n", (double)v128_first(acc[0]));
            fflush(stdout);
            eok_pmu_close(&pmu);
        }
        free(map); free(map2);
        if (locked) munlock(tgt, tp * PG);
        munmap(tgt, tp * PG);
    }
    return 0;
}
