/* Trace-driven cache and TLB model of the k-stream benchmark.
 *
 * Replays the exact addresses one thread of `ceilings --tests kstream` reads
 * (k planes `pitch` apart, 16-byte visits round-robin over the planes)
 * through a model of one core's data caches and TLBs, and prints misses per
 * 64-byte data line for each cache level and misses per KB for each TLB
 * level. It predicts the refill and TLB counters the boards measure, before
 * they are measured (DESIGN.md §2b).
 *
 * Model, and what it leaves out:
 *   - caches: set-associative, LRU, 64-byte lines, each level sees only the
 *     misses of the level above (non-inclusive), read-only (no write-backs);
 *   - no hardware prefetchers, so misses are demand misses: a prefetcher can
 *     hide their latency but not the set conflicts that cause them;
 *   - set index from the physical address, except the L1D index bits above the
 *     page offset, which come from the virtual address when --l1va is given
 *     (a VIPT cache that does not behave as PIPT);
 *   - TLBs: an L1 DTLB (fully associative unless ways are given) backed by a
 *     set-associative L2 TLB, both indexed by the low bits of the virtual page
 *     number, LRU. An L2 TLB miss is a page walk. Vendors document TLB sizes
 *     and ways but not their index functions; low page-number bits are the
 *     assumption;
 *   - pages: base pages get random, distinct physical frames (seeded); with
 *     --page 2M the planes sit in 2 MB pages whose physical offset equals the
 *     virtual offset (transparent huge pages).
 *
 * usage: cachesim --k K --pad LINES [--g 16] [--span KB] [--page 4K|16K|2M]
 *                 [--l1 KB,ways] [--l2 KB,ways] [--l3 KB,ways] [--l1va]
 *                 [--dtlb entries[,ways]] [--stlb entries,ways] [--seed N]
 * prints one JSON line.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    int sets, ways, va_bits;      /* va_bits: index bits taken from the VA above the page offset */
    uint64_t *tag;                /* sets x ways */
    uint32_t *age;
    uint64_t acc, miss, stamp;
} cache_t;

static void cache_init(cache_t *c, long kb, int ways) {
    memset(c, 0, sizeof *c);
    if (kb <= 0) return;
    c->ways = ways;
    c->sets = (int)(kb * 1024 / 64 / ways);
    c->tag = calloc((size_t)c->sets * ways, sizeof(uint64_t));
    c->age = calloc((size_t)c->sets * ways, sizeof(uint32_t));
    for (long i = 0; i < (long)c->sets * ways; i++) c->tag[i] = UINT64_MAX;
}

/* look up line `line` in set `set`; LRU replacement; returns 1 on hit */
static int cache_access(cache_t *c, uint64_t set, uint64_t line, int count) {
    uint64_t *t = c->tag + set * (uint64_t)c->ways;
    uint32_t *a = c->age + set * (uint64_t)c->ways;
    c->stamp++;
    if (count) c->acc++;
    int victim = 0;
    for (int w = 0; w < c->ways; w++) {
        if (t[w] == line) { a[w] = (uint32_t)c->stamp; return 1; }
        if (a[w] < a[victim]) victim = w;
    }
    if (count) c->miss++;
    t[victim] = line;
    a[victim] = (uint32_t)c->stamp;
    return 0;
}

typedef struct {
    int entries, ways, sets;      /* ways == entries: fully associative */
    uint64_t *vpn;
    uint32_t *age;
    uint64_t acc, miss, stamp;
} tlb_t;

static void tlb_init(tlb_t *t, int entries, int ways) {
    memset(t, 0, sizeof *t);
    if (entries <= 0) return;
    t->entries = entries;
    t->ways = ways > 0 ? ways : entries;
    t->sets = entries / t->ways;
    t->vpn = malloc(sizeof(uint64_t) * entries);
    t->age = calloc(entries, sizeof(uint32_t));
    for (int i = 0; i < entries; i++) t->vpn[i] = UINT64_MAX;
}

static int tlb_access(tlb_t *t, uint64_t vpn, int count) {
    if (!t->entries) return 0;
    uint64_t set = vpn % (uint64_t)t->sets;
    uint64_t *v = t->vpn + set * t->ways;
    uint32_t *a = t->age + set * t->ways;
    t->stamp++;
    if (count) t->acc++;
    int victim = 0;
    for (int w = 0; w < t->ways; w++) {
        if (v[w] == vpn) { a[w] = (uint32_t)t->stamp; return 1; }
        if (a[w] < a[victim]) victim = w;
    }
    if (count) t->miss++;
    v[victim] = vpn;
    a[victim] = (uint32_t)t->stamp;
    return 0;
}

/* virtual page -> physical frame: random, distinct, stable per page */
typedef struct { uint64_t *vp, *pf; size_t n, cap; uint64_t rng; } pmap_t;

static uint64_t rnd(uint64_t *s) {
    *s ^= *s << 13; *s ^= *s >> 7; *s ^= *s << 17;
    return *s;
}

static uint64_t frame_of(pmap_t *m, uint64_t vpage) {
    size_t h = (size_t)(vpage * 0x9E3779B97F4A7C15ULL) & (m->cap - 1);
    while (m->vp[h] != UINT64_MAX) {
        if (m->vp[h] == vpage) return m->pf[h];
        h = (h + 1) & (m->cap - 1);
    }
    m->vp[h] = vpage;
    m->pf[h] = (rnd(&m->rng) >> 20) & ((1ULL << 26) - 1);   /* frame number in a 2^26-frame space */
    m->n++;
    return m->pf[h];
}

int main(int argc, char **argv) {
    int k = 47, pad = 0, g = 16, l1va = 0, l1w = 12, l2w = 16, l3w = 16, dtlb = 64, dtlbw = 0, stlb = 2048, stlbw = 16;
    long span_kb = 128, l1kb = 48, l2kb = 2048, l3kb = 0, page = 4096, plane = 2L << 20;
    uint64_t seed = 88172645463325252ULL;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--k") && i + 1 < argc) k = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--pad") && i + 1 < argc) pad = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--g") && i + 1 < argc) g = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--span") && i + 1 < argc) span_kb = atol(argv[++i]);
        else if (!strcmp(argv[i], "--page") && i + 1 < argc) {
            const char *p = argv[++i];
            page = !strcmp(p, "16K") ? 16384 : !strcmp(p, "2M") ? (2L << 20) : 4096;
        } else if (!strcmp(argv[i], "--l1") && i + 1 < argc) sscanf(argv[++i], "%ld,%d", &l1kb, &l1w);
        else if (!strcmp(argv[i], "--l2") && i + 1 < argc) sscanf(argv[++i], "%ld,%d", &l2kb, &l2w);
        else if (!strcmp(argv[i], "--l3") && i + 1 < argc) sscanf(argv[++i], "%ld,%d", &l3kb, &l3w);
        else if (!strcmp(argv[i], "--l1va")) l1va = 1;
        else if (!strcmp(argv[i], "--dtlb") && i + 1 < argc) sscanf(argv[++i], "%d,%d", &dtlb, &dtlbw);
        else if (!strcmp(argv[i], "--stlb") && i + 1 < argc) sscanf(argv[++i], "%d,%d", &stlb, &stlbw);
        else if (!strcmp(argv[i], "--seed") && i + 1 < argc) seed ^= strtoull(argv[++i], NULL, 10) * 0x9E3779B97F4A7C15ULL;
        else { fprintf(stderr, "usage: see the header of tools/cachesim.c\n"); return 2; }
    }
    cache_t L1, L2, L3;
    cache_init(&L1, l1kb, l1w);
    cache_init(&L2, l2kb, l2w);
    cache_init(&L3, l3kb, l3w);
    tlb_t T1, T2;
    tlb_init(&T1, dtlb, dtlbw);
    tlb_init(&T2, stlb, stlbw);
    pmap_t pm = {0};
    pm.cap = 1 << 16;                            /* > k x pages per stream for every run here */
    pm.vp = malloc(sizeof(uint64_t) * pm.cap);
    pm.pf = malloc(sizeof(uint64_t) * pm.cap);
    for (size_t i = 0; i < pm.cap; i++) pm.vp[i] = UINT64_MAX;
    pm.rng = seed | 1;

    const uint64_t pitch = (uint64_t)plane + (uint64_t)pad * 64, base = 0x7f0000000000ULL;   /* 2 MiB aligned */
    const uint64_t span = (uint64_t)span_kb * 1024;
    const int lines_per_page_bits = __builtin_ctzl((unsigned long)page) - 6;
    const uint64_t warm = span / 2;                /* count only the second half: steady state */
    uint64_t bytes = 0;
    for (uint64_t off = 0; off < span; off += (uint64_t)g) {
        const int count = off >= warm;
        for (int i = 0; i < k; i++) {
            const uint64_t va = base + (uint64_t)i * pitch + off;
            const uint64_t vpage = va / (uint64_t)page;
            /* TLBs */
            if (!tlb_access(&T1, vpage, count)) tlb_access(&T2, vpage, count);
            /* physical address */
            uint64_t pa;
            if (page >= (2L << 20)) pa = (frame_of(&pm, vpage) << 21) | (va & ((2ULL << 20) - 1));
            else pa = (frame_of(&pm, vpage) * (uint64_t)page) | (va & ((uint64_t)page - 1));
            for (uint64_t b = 0; b < (uint64_t)g; b += 64) {
                const uint64_t pline = (pa + b) >> 6, vline = (va + b) >> 6;
                /* L1D set: page-offset bits are equal in VA and PA; higher bits from the VA if --l1va */
                uint64_t l1set = pline;
                if (l1va) {
                    const uint64_t lowmask = (1ULL << lines_per_page_bits) - 1;
                    l1set = (vline & ~lowmask) | (pline & lowmask);
                }
                l1set &= (uint64_t)L1.sets - 1;
                if (!cache_access(&L1, l1set, pline, count) && L2.sets)
                    if (!cache_access(&L2, pline & ((uint64_t)L2.sets - 1), pline, count) && L3.sets)
                        cache_access(&L3, pline & ((uint64_t)L3.sets - 1), pline, count);
            }
            if (count) bytes += (uint64_t)g;
        }
    }
    const double lines = (double)bytes / 64, kbs = (double)bytes / 1024;
    printf("{\"k\":%d,\"pad\":%d,\"g\":%d,\"page\":%ld,\"l1va\":%d,\"l1_mpl\":%.4f,\"l2_mpl\":%.4f,\"l3_mpl\":%.4f,"
           "\"dtlb_mpkb\":%.4f,\"walks_pkb\":%.4f}\n",
           k, pad, g, page, l1va, L1.miss / lines, L2.sets ? L2.miss / lines : 0.0, L3.sets ? L3.miss / lines : 0.0,
           T1.miss / kbs, T2.entries ? T2.miss / kbs : 0.0);
    return 0;
}
