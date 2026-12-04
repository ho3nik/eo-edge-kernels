/* calib: refill counters against known miss counts (DESIGN §2f).
 *
 *   randline  one 16-byte read from one random line of each page of a buffer
 *             (512 MiB by default). Pages come in groups of eight, the pages
 *             whose last-level page-table entries share one 64-byte line;
 *             groups come in a random order (a bijective hash of the group
 *             index, so no index array is read) and the pages of a group in a
 *             random order. The data line misses every cache level: 1 refill
 *             per read at the L1, L2 and L3. Every read also misses the TLB,
 *             and the walk loads the group's page-table line, which misses
 *             once per group: at most 1/8 more refill per read at the L2 and
 *             L3 if the counters count walks. Expected: L1 1, L2 and L3 1 to
 *             1.125 per read.
 *   l1set     `lines` lines (12 by default) that share one L1 data-cache set by
 *             virtual and by physical address, picked at random, with no L2
 *             set holding more of them than its ways minus one, read round
 *             robin. Twelve lines cycling through 4 L1 ways miss the L1 on at
 *             least 95% of reads under LRU, pseudo-LRU or random replacement,
 *             and all stay in the L2. Expected: about 1 L1 refill per read,
 *             about 0 at the L2 and L3.
 *             --match va: the lines share the L1 index bits above the page
 *             offset by virtual address only; their physical bits take every
 *             value equally often. --match pa: the reverse. Each picks
 *             (ways - 1) lines per value, so the lines crowd one L1 set if the
 *             L1 uses the matched address's bits and fit in the L1 otherwise:
 *             the L1 refills per read say which address indexes the L1.
 *
 * Usage: calib --mode randline|l1set [--cpu C] [--events LIST] [--mib 512]
 *              [--reads N] [--lines 12] [--match both|va|pa] [--l1 SETS,WAYS] [--l2 SETS,WAYS]
 * Output: one JSON line with the reads made and the counter values. Needs root
 * for the frame numbers of l1set.
 */
#include <sched.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <time.h>
#include <unistd.h>
#include "../src/simd.h"
#include "../src/physmap.h"
#include "../src/sysinfo.h"

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }

static uint64_t mix(uint64_t x) {                 /* splitmix64 finalizer */
    x ^= x >> 30; x *= 0xBF58476D1CE4E5B9ULL; x ^= x >> 27; x *= 0x94D049BB133111EBULL; x ^= x >> 31;
    return x;
}

/* a bijection on [0, 2^n): odd multiply and xorshift, twice */
static inline uint64_t perm(uint64_t i, int n) {
    const uint64_t m = (1ULL << n) - 1;
    i = (i * 0x9E3779B97F4A7C15ULL) & m;
    i ^= i >> (n / 2);
    i = (i * 0xD1B54A32D192ED03ULL) & m;
    i ^= i >> (n / 2 + 1);
    return i;
}

int main(int argc, char **argv) {
    const char *mode = "randline", *events = "", *match = "both";
    int cpu = 0, nlines = 0;
    size_t mib = 512;
    long reads = 0, l1s = 0, l1w = 0, l2s = 0, l2w = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--mode") && i + 1 < argc) mode = argv[++i];
        else if (!strcmp(argv[i], "--cpu") && i + 1 < argc) cpu = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--events") && i + 1 < argc) events = argv[++i];
        else if (!strcmp(argv[i], "--mib") && i + 1 < argc) mib = (size_t)atol(argv[++i]);
        else if (!strcmp(argv[i], "--reads") && i + 1 < argc) reads = atol(argv[++i]);
        else if (!strcmp(argv[i], "--lines") && i + 1 < argc) nlines = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--match") && i + 1 < argc) match = argv[++i];
        else if (!strcmp(argv[i], "--l1") && i + 1 < argc && !eok_parse_geom(argv[i + 1], &l1s, &l1w)) i++;
        else if (!strcmp(argv[i], "--l2") && i + 1 < argc && !eok_parse_geom(argv[i + 1], &l2s, &l2w)) i++;
        else {
            fprintf(stderr, "usage: calib --mode randline|l1set [--cpu C] [--events LIST] [--mib M] [--reads N] [--lines L] [--match both|va|pa]\n"
                            "             [--l1 SETS,WAYS] [--l2 SETS,WAYS]\n");
            return 2;
        }
    }
    cpu_set_t cs; CPU_ZERO(&cs); CPU_SET(cpu, &cs); sched_setaffinity(0, sizeof cs, &cs);
    if (!l1s) eok_cache_geom(cpu, 1, &l1s, &l1w);
    if (!l2s) eok_cache_geom(cpu, 2, &l2s, &l2w);
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE);
    v128f acc = v128_zero();
    eok_pmu pmu;
    double t = 0;
    char info[4096] = "";

    if (!strcmp(mode, "randline")) {
        int n = 3;                                       /* pages = 2^n, at least one group of 8 */
        while (((size_t)1 << (n + 1)) * ps <= mib * (1UL << 20)) n++;
        const size_t np = (size_t)1 << n, ng = np / 8, bytes = np * ps;
        char *buf = mmap(NULL, bytes + (2UL << 20), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (buf == MAP_FAILED) { perror("mmap"); return 1; }
        /* 2 MiB-aligned, so each group of eight pages shares one line of page-table entries */
        buf = (char *)(((uintptr_t)buf + (2UL << 20) - 1) & ~((uintptr_t)(2UL << 20) - 1));
        madvise(buf, bytes, MADV_NOHUGEPAGE);
        memset(buf, 1, bytes);
        const long passes = reads > 0 ? (reads + (long)np - 1) / (long)np : 4;
        const uint64_t lpp = ps / 64;
        for (size_t i = 0; i < np; i++)                  /* one untimed pass */
            acc = v128_add(acc, v128_load(buf + i * ps));
        eok_pmu_open(&pmu, events, cpu);
        eok_pmu_start(&pmu);
        const double t0 = now();
        for (long p = 0; p < passes; p++)
            for (size_t g = 0; g < ng; g++) {
                const uint64_t h = mix((uint64_t)p * ng + g), base = (n > 4 ? perm(g, n - 3) : g) * 8;
                for (size_t j = 0; j < 8; j++) {
                    const uint64_t pg = base + (j ^ (h & 7)), line = (h >> (8 + 6 * j)) % lpp;
                    acc = v128_add(acc, v128_load(buf + pg * ps + line * 64));
                }
            }
        t = now() - t0;
        eok_pmu_stop(&pmu);
        reads = passes * (long)np;
        snprintf(info, sizeof info, "\"buffer_mib\":%zu,\"pages\":%zu,\"passes\":%ld", bytes >> 20, np, passes);
    } else if (!strcmp(mode, "l1set")) {
        if (l1s <= 0 || l2s <= 0) { fprintf(stderr, "calib: L1 or L2 geometry unknown; use --l1/--l2\n"); return 2; }
        const size_t way = (size_t)l1s * 64, region = 64UL << 20, np = region / ps;
        const size_t step = way > ps ? way / ps : 1;     /* pages per L1 way: VA bits 12.. of the L1 index */
        char *buf = mmap(NULL, region + (2UL << 20), PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
        if (buf == MAP_FAILED) { perror("mmap"); return 1; }
        buf = (char *)(((uintptr_t)buf + (2UL << 20) - 1) & ~((uintptr_t)(2UL << 20) - 1));
        /* First touch in random order, so every value of the virtual index bits
           meets every value of the physical ones. Touched in address order, the
           frames can come in a few long runs, and a run's fixed offset can leave
           some pairings without a single page. */
        eok_touch_shuffle(buf, region);
        uint64_t *pf = malloc(np * sizeof *pf);
        if (!pf || eok_pfn_map(buf, region, pf) < np) { fprintf(stderr, "calib: frames unreadable (root?)\n"); return 2; }
        /* the pointer array sits at line 16 of an aligned page, so its own cache
           line never shares the L1 set of the lines read (line 0 of a page) */
        static char *line_store[512] __attribute__((aligned(4096)));
        char **line = line_store + 128;
        int nl = 0, *perset = calloc((size_t)l2s, sizeof(int));
        int n = snprintf(info, sizeof info, "\"l1_sets\":%ld,\"l1_ways\":%ld,\"l2_sets\":%ld,\"l2_ways\":%ld,\"lines\":[",
                         l1s, l1w, l2s, l2w);
        const int mva = strcmp(match, "pa") != 0, mpa = strcmp(match, "va") != 0;   /* which bits must match */
        if (!mva && !mpa) { fprintf(stderr, "calib: bad --match\n"); return 2; }
        if (nlines <= 0) nlines = mva && mpa ? 12 : (int)((l1w - 1) * (long)step);
        const int perres = mva && mpa ? nlines : (nlines + (int)step - 1) / (int)step;  /* lines per value of the free bits */
        int *nres = calloc(step, sizeof(int));
        size_t nc = 0, *cand = malloc((np + 1) * sizeof *cand);
        for (size_t v = 0; v < np; v++)                  /* the matched bits are 0 */
            if (pf[v] && (!mva || v % step == 0) && (!mpa || pf[v] % step == 0)) cand[nc++] = v;
        uint64_t x = mix((uint64_t)getpid() + 1);
        for (size_t i = nc; i > 1; i--) {                /* random order, so the lines' addresses form no stride */
            x = mix(x); size_t j = (size_t)(x % i), tmp = cand[i - 1]; cand[i - 1] = cand[j]; cand[j] = tmp;
        }
        for (size_t c = 0; c < nc && nl < nlines && nl < 64; c++) {
            const size_t v = cand[c], l2set = (size_t)((pf[v] * (ps / 64)) % (uint64_t)l2s);
            const size_t res = !mva ? v % step : !mpa ? (size_t)(pf[v] % step) : 0;   /* value of the free bits */
            if (perset[l2set] >= l2w - 1 || nres[res] >= perres) continue;   /* every line stays in the L2 */
            perset[l2set]++; nres[res]++;
            line[nl++] = buf + v * ps;
            n += snprintf(info + n, sizeof info - (size_t)n, "%s{\"page\":%zu,\"pfn\":%llu,\"l2_set\":%zu}",
                          nl > 1 ? "," : "", v, (unsigned long long)pf[v], l2set);
        }
        n += snprintf(info + n, sizeof info - (size_t)n, "],\"match\":\"%s\",\"index_pages\":%zu,\"nlines\":%d", match, step, nl);
        if (nl < nlines) { fprintf(stderr, "calib: found only %d lines\n", nl); return 2; }
        if (reads <= 0) reads = 100000000L;
        const long rounds = reads / nl;
        v128f a[4] = {v128_zero(), v128_zero(), v128_zero(), v128_zero()};
        for (int i = 0; i < nl; i++) a[i & 3] = v128_add(a[i & 3], v128_load(line[i]));
        eok_pmu_open(&pmu, events, cpu);
        eok_pmu_start(&pmu);
        const double t0 = now();
        for (long r = 0; r < rounds; r++)
            for (int i = 0; i < nl; i++) {
                const char *q = line[i];
                __asm__ volatile("" : "+r"(q));          /* the compiler may not reuse an earlier load */
                a[i & 3] = v128_add(a[i & 3], v128_load(q));
            }
        t = now() - t0;
        eok_pmu_stop(&pmu);
        acc = v128_add(v128_add(a[0], a[1]), v128_add(a[2], a[3]));
        reads = rounds * nl;
    } else {
        fprintf(stderr, "calib: unknown mode %s\n", mode);
        return 2;
    }
    printf("{\"test\":\"calib\",\"mode\":\"%s\",\"cpu\":%d,\"reads\":%ld,\"seconds\":%.4f,\"ns_per_read\":%.3f,%s,\"pmu\":",
           mode, cpu, reads, t, t / (double)reads * 1e9, info);
    eok_pmu_json(stdout, &pmu);
    printf(",\"sink\":%g}\n", (double)v128_first(acc));
    eok_pmu_close(&pmu);
    return 0;
}
