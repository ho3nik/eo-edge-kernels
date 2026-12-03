/* fraghelper: fragments free memory for the "fragmented" state (DESIGN §2f).
 *
 * Allocates a share of MemAvailable (0.8 by default), writes every page in a
 * random order, then releases a random half of the pages one page at a time
 * with madvise(MADV_DONTNEED), so the freed frames return to the allocator
 * scattered. It prints "ready held_mib freed_mib" and holds the other half
 * until SIGTERM or SIGINT.
 *
 * Usage: fraghelper [--share 0.8]
 * tools/run_v64.sh starts it in the background and stops it after the
 * fragmented state's runs.
 */
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <unistd.h>
#include "../src/physmap.h"

static volatile sig_atomic_t stop;
static void on_signal(int s) { (void)s; stop = 1; }

static long mem_available_kb(void) {
    FILE *f = fopen("/proc/meminfo", "r");
    char line[256];
    long v = -1;
    if (!f) return -1;
    while (fgets(line, sizeof line, f))
        if (!strncmp(line, "MemAvailable:", 13)) { v = strtol(line + 13, NULL, 10); break; }
    fclose(f);
    return v;
}

int main(int argc, char **argv) {
    double share = 0.8;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--share") && i + 1 < argc) share = atof(argv[++i]);
        else { fprintf(stderr, "usage: fraghelper [--share 0.8]\n"); return 2; }
    }
    const long avail = mem_available_kb();
    if (avail <= 0 || share <= 0 || share > 0.95) { fprintf(stderr, "fraghelper: bad MemAvailable or share\n"); return 2; }
    const size_t ps = (size_t)sysconf(_SC_PAGESIZE);
    const size_t np = (size_t)((double)avail * 1024.0 * share) / ps, bytes = np * ps;
    char *buf = mmap(NULL, bytes, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (buf == MAP_FAILED) { perror("fraghelper: mmap"); return 1; }
    madvise(buf, bytes, MADV_NOHUGEPAGE);
    eok_touch_shuffle(buf, bytes);                    /* every page, in random order */
    size_t *idx = malloc(np * sizeof *idx);
    if (!idx) { fprintf(stderr, "fraghelper: out of memory\n"); return 1; }
    for (size_t i = 0; i < np; i++) idx[i] = i;
    uint64_t x = 0x9E3779B97F4A7C15ULL ^ (uint64_t)getpid();
    for (size_t i = np - 1; i > 0; i--) {
        x ^= x << 13; x ^= x >> 7; x ^= x << 17;
        size_t j = (size_t)(x % (uint64_t)(i + 1)), t = idx[i];
        idx[i] = idx[j]; idx[j] = t;
    }
    for (size_t i = 0; i < np / 2; i++) madvise(buf + idx[i] * ps, ps, MADV_DONTNEED);
    free(idx);
    signal(SIGTERM, on_signal);
    signal(SIGINT, on_signal);
    printf("ready %zu %zu\n", (np - np / 2) * ps >> 20, (np / 2) * ps >> 20);
    fflush(stdout);
    while (!stop) pause();
    return 0;
}
