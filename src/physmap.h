/* Physical memory layout of a buffer, and first touch in random page order.
 *
 * Linux's page allocator often hands out physically contiguous runs for
 * memory touched in order, so planes a power of two apart in virtual memory
 * can sit the same distance apart physically and collide in physically
 * indexed structures even with 4 KB pages (DESIGN.md §2c). These helpers read
 * /proc/self/pagemap (frame numbers need root; without it they return -1) and
 * first-touch a buffer's pages in a random order, which scatters its frames
 * while the virtual layout stays the same.
 *
 * On a virtual machine the frames are guest-physical; a physically indexed
 * cache sees that layout only where the host backs guest memory with huge
 * pages. */
#ifndef EOK_PHYSMAP_H
#define EOK_PHYSMAP_H

#include <fcntl.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

/* Physical layout from /proc/self/pagemap (needs root for frame numbers;
 * returns -1 otherwise). Linux's page allocator often hands out physically
 * contiguous runs, so planes a power of two apart in virtual memory can be the
 * same distance apart physically, and then collide in physically indexed
 * caches even with 4 KB pages. */
static int pm_fd = -2;
static inline uint64_t pfn_of(const void *va) {
    if (pm_fd == -2) pm_fd = open("/proc/self/pagemap", O_RDONLY);
    if (pm_fd < 0) return 0;
    const long ps = sysconf(_SC_PAGESIZE);
    uint64_t e = 0;
    if (pread(pm_fd, &e, 8, (off_t)((uintptr_t)va / (uintptr_t)ps) * 8) != 8) return 0;
    return (e >> 63) ? (e & ((1ULL << 55) - 1)) : 0;
}

/* share of consecutive virtual pages that are also consecutive physically */
static inline double phys_contig(const char *buf, size_t bytes) {
    const long ps = sysconf(_SC_PAGESIZE);
    size_t n = 0, c = 0;
    uint64_t prev = pfn_of(buf);
    if (!prev) return -1;
    for (size_t off = (size_t)ps; off < bytes; off += (size_t)ps) {
        uint64_t f = pfn_of(buf + off);
        if (!f) return -1;
        n++;
        c += f == prev + 1;
        prev = f;
    }
    return n ? (double)c / (double)n : -1;
}

/* share of planes 1..k-1 of the first stripe whose physical distance from
 * plane 0 equals their virtual distance modulo 2 MiB: for the power-of-two
 * pitch, the planes that land in the same physically indexed cache sets */
static inline double same_mod2m(const char *buf, size_t k, size_t pitch) {
    const long ps = sysconf(_SC_PAGESIZE);
    const uint64_t m = (2ULL << 20) - 1;
    uint64_t f0 = pfn_of(buf);
    if (!f0 || k < 2) return -1;
    const uint64_t p0 = f0 * (uint64_t)ps + ((uintptr_t)buf % (uintptr_t)ps);
    size_t same = 0;
    for (size_t i = 1; i < k; i++) {
        const char *va = buf + i * pitch;
        uint64_t f = pfn_of(va);
        if (!f) return -1;
        const uint64_t pa = f * (uint64_t)ps + ((uintptr_t)va % (uintptr_t)ps);
        same += ((pa - p0) & m) == ((uint64_t)(i * pitch) & m);
    }
    return (double)same / (double)(k - 1);
}

/* L2 page colors: (L2 size / ways) / page size, from sysfs; 0 if unknown */
static inline int l2_colors(int cpu) {
    char path[128], buf[64];
    long size = 0, ways = 0;
    snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index2/size", cpu);
    FILE *f = fopen(path, "r");
    if (f) { if (fgets(buf, sizeof buf, f)) { char *e; size = strtol(buf, &e, 10); if (*e == 'K') size <<= 10; else if (*e == 'M') size <<= 20; } fclose(f); }
    snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index2/ways_of_associativity", cpu);
    if ((f = fopen(path, "r"))) { if (fgets(buf, sizeof buf, f)) ways = atol(buf); fclose(f); }
    const long ps = sysconf(_SC_PAGESIZE);
    return (size > 0 && ways > 0 && size / ways >= ps) ? (int)(size / ways / ps) : 0;
}

/* How many of the k planes share one L2 page color at the same offset,
 * averaged over 16 offsets spread through the plane, as a share of k.
 * About 1/colors (balls in bins) for random frames; near 1 when the planes
 * are physically congruent, so their lines compete for the same L2 sets. */
static inline double color_load(const char *buf, size_t k, size_t pitch, size_t plane, int colors) {
    if (colors < 2 || k < 2) return -1;
    const long ps = sysconf(_SC_PAGESIZE);
    int cnt[1024];
    double acc = 0;
    for (int j = 0; j < 16; j++) {
        const size_t o = (plane / 16) * (size_t)j;
        memset(cnt, 0, sizeof(int) * (size_t)(colors < 1024 ? colors : 1024));
        int mx = 0;
        for (size_t i = 0; i < k; i++) {
            uint64_t f = pfn_of(buf + i * pitch + o);
            if (!f) return -1;
            int c = (int)(f % (uint64_t)colors) & 1023;
            if (++cnt[c] > mx) mx = cnt[c];
        }
        acc += mx;
        (void)ps;
    }
    return acc / 16.0 / (double)k;
}


/* ------------------------------------------------ whole-buffer maps (v6.4)
 * DESIGN §2f. The color load above samples the first stripe at 16 offsets.
 * These helpers read the frame of every page once, then measure, line by line,
 * how many of the k planes compete for one cache set. */

/* frame number of every page of [buf, buf + bytes) into out (0 where a page
 * has no readable frame); buf page aligned. Returns the pages with a frame. */
static inline size_t eok_pfn_map(const char *buf, size_t bytes, uint64_t *out) {
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE), np = (bytes + ps - 1) / ps;
    if (pm_fd == -2) pm_fd = open("/proc/self/pagemap", O_RDONLY);
    size_t got = 0, n = 0;
    if (pm_fd >= 0) {
        const off_t first = (off_t)((uintptr_t)buf / ps) * 8;
        while (got < np) {
            size_t want = np - got > 65536 ? 65536 : np - got;
            ssize_t r = pread(pm_fd, out + got, want * 8, first + (off_t)got * 8);
            if (r < 8) break;
            got += (size_t)r / 8;
        }
    }
    for (size_t i = 0; i < np; i++) {
        uint64_t e = i < got ? out[i] : 0;
        out[i] = (e >> 63) ? (e & ((1ULL << 55) - 1)) : 0;
        n += out[i] != 0;
    }
    return n;
}

/* the data or unified cache of `level` seen by `cpu`, from sysfs: sets and
 * ways (0 when the kernel does not describe it) */
static inline void eok_cache_geom(int cpu, int level, long *sets, long *ways) {
    *sets = *ways = 0;
    for (int i = 0; i < 8; i++) {
        char path[160], buf[64];
        long lv = 0, size = 0, w = 0, line = 64;
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/type", cpu, i);
        FILE *f = fopen(path, "r");
        if (!f) break;
        int ok = fgets(buf, sizeof buf, f) && strncmp(buf, "Instruction", 11);
        fclose(f);
        if (!ok) continue;
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/level", cpu, i);
        if ((f = fopen(path, "r"))) { if (fgets(buf, sizeof buf, f)) lv = atol(buf); fclose(f); }
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/size", cpu, i);
        if ((f = fopen(path, "r"))) {
            if (fgets(buf, sizeof buf, f)) { char *e; size = strtol(buf, &e, 10); if (*e == 'K') size <<= 10; else if (*e == 'M') size <<= 20; }
            fclose(f);
        }
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/ways_of_associativity", cpu, i);
        if ((f = fopen(path, "r"))) { if (fgets(buf, sizeof buf, f)) w = atol(buf); fclose(f); }
        snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cache/index%d/coherency_line_size", cpu, i);
        if ((f = fopen(path, "r"))) { if (fgets(buf, sizeof buf, f)) line = atol(buf); fclose(f); }
        if (lv == level && size > 0 && w > 0 && line > 0) { *sets = size / w / line; *ways = w; return; }
    }
}

/* "SETS,WAYS" from the command line; returns 0 on success */
static inline int eok_parse_geom(const char *s, long *sets, long *ways) {
    char *e;
    long a = strtol(s, &e, 10);
    if (*e != ',') return -1;
    long b = strtol(e + 1, NULL, 10);
    if (a <= 0 || b <= 0) return -1;
    *sets = a; *ways = b;
    return 0;
}

/* Over-full share. The k-stream reads line l of k planes (`pitch` apart,
 * `plane` bytes each) together, stripe after stripe from buf. For each stripe
 * and line offset l, each plane's line falls in cache set (physical line
 * number mod `sets`). A line is over-full when its set holds more than `ways`
 * of the k planes' lines at that offset. Returns the share of (plane, line)
 * pairs that are over-full over all stripes, and per stripe in per_stripe if
 * that is not NULL; -1 if a frame is missing. `pfn` maps buf's pages. At the
 * power-of-two pitch every line of a page gives the same count, so this is
 * the share of plane-pages in a color group larger than the ways. */
static inline double eok_overfull(const uint64_t *pfn, size_t npages, const char *buf, size_t k, size_t pitch,
                                  size_t plane, size_t stripes, long sets, long ways, double *per_stripe) {
    if (sets <= 0 || ways <= 0 || k < 1 || !stripes) return -1;
    (void)buf;
    if (k <= (size_t)ways) {                       /* no set can hold more than the ways */
        if (per_stripe) for (size_t s = 0; s < stripes; s++) per_stripe[s] = 0;
        return 0;
    }
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE), lpp = ps / 64, lines = plane / 64;
    uint32_t *cnt = calloc((size_t)sets, sizeof *cnt);
    size_t *touched = malloc(k * sizeof *touched), *set_of = malloc(k * sizeof *set_of);
    double all = 0, res = 0;
    if (!cnt || !touched || !set_of) { res = -1; goto out; }
    for (size_t s = 0; s < stripes; s++) {
        double over = 0;
        for (size_t l = 0; l < lines; l++) {
            size_t nt = 0;
            for (size_t i = 0; i < k; i++) {
                const size_t off = s * k * pitch + i * pitch + l * 64, pg = off / ps;
                if (pg >= npages || !pfn[pg]) { res = -1; goto out; }
                const size_t st = (size_t)((pfn[pg] * lpp + (off % ps) / 64) % (uint64_t)sets);
                set_of[i] = st;
                if (cnt[st]++ == 0) touched[nt++] = st;
            }
            for (size_t i = 0; i < k; i++) over += cnt[set_of[i]] > (uint32_t)ways;
            for (size_t t = 0; t < nt; t++) cnt[touched[t]] = 0;
        }
        if (per_stripe) per_stripe[s] = over / (double)(k * lines);
        all += over;
    }
    res = all / (double)(stripes * k * lines);
out:
    free(cnt); free(touched); free(set_of);
    return res;
}

/* share of pages whose (frame - virtual page number) mod `colors` differs from
 * the previous page's: how often the frame-to-page offset that keeps colors
 * aligned breaks along the buffer; -1 if a frame is missing */
static inline double eok_dshare(const uint64_t *pfn, size_t npages, const char *buf, int colors) {
    if (colors < 2 || npages < 2) return -1;
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE);
    const uint64_t v0 = (uint64_t)((uintptr_t)buf / ps), c = (uint64_t)colors;
    size_t d = 0;
    uint64_t prev = 0;
    for (size_t i = 0; i < npages; i++) {
        if (!pfn[i]) return -1;
        const uint64_t off = (pfn[i] % c + c - (v0 + i) % c) % c;
        if (i && off != prev) d++;
        prev = off;
    }
    return (double)d / (double)(npages - 1);
}

/* raw map: "EOKPFN1\0", page size, pages, virtual address of buf (u64 each),
 * then one u64 frame per page (0 = none). Returns 0 on success. */
static inline int eok_write_pfnmap(const char *path, const char *buf, size_t npages, const uint64_t *pfn) {
    FILE *f = fopen(path, "wb");
    if (!f) return -1;
    const uint64_t h[3] = {(uint64_t)sysconf(_SC_PAGESIZE), (uint64_t)npages, (uint64_t)(uintptr_t)buf};
    int ok = fwrite("EOKPFN1", 1, 8, f) == 8 && fwrite(h, 8, 3, f) == 3 && fwrite(pfn, 8, npages, f) == npages;
    return fclose(f) == 0 && ok ? 0 : -1;
}

/* pages whose frame changed since `before` (re-reads the map into `now`) */
static inline size_t eok_frames_moved(const char *buf, size_t npages, const uint64_t *before, uint64_t *now) {
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE);
    eok_pfn_map(buf, npages * ps, now);
    size_t n = 0;
    for (size_t i = 0; i < npages; i++) n += now[i] != before[i];
    return n;
}

/* first-touch every page of [buf, buf + bytes) in a random order (one write
 * per page), so the kernel assigns frames in that order */
static inline void eok_touch_shuffle(char *buf, size_t bytes) {
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE), np = (bytes + ps - 1) / ps;
    size_t *perm = malloc(sizeof(size_t) * np);
    if (!perm) return;
    for (size_t i = 0; i < np; i++) perm[i] = i;
    unsigned long long x = 0x2545F4914F6CDD1DULL ^ (unsigned long long)(uintptr_t)buf ^ (unsigned long long)getpid() * 0x9E3779B97F4A7C15ULL;
    for (size_t i = np - 1; i > 0; i--) {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        size_t j = (size_t)(x % (unsigned long long)(i + 1)), t = perm[i];
        perm[i] = perm[j]; perm[j] = t;
    }
    for (size_t i = 0; i < np; i++) *(volatile char *)(buf + perm[i] * ps) = 0;
    free(perm);
}

#endif
