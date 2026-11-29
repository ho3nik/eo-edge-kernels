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
