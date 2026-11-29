/* Tiny portable parallel-for over [0, n) with pthreads, thread pinning, and a
 * wall clock.
 *
 * Threads are created per call (tens of microseconds; noise next to the
 * millisecond-scale kernels measured here). On Linux, thread t is pinned to
 * the t-th CPU of the list set with eok_set_cpus(); the calling thread runs
 * chunk 0 and is pinned to the first CPU. macOS has no affinity API, so the
 * list is ignored there. */
#ifndef EOK_PAR_H
#define EOK_PAR_H

#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>
#include <sched.h>
#include <stddef.h>
#include <stdlib.h>
#include <time.h>

#define EOK_MAX_THREADS 64

typedef void (*eok_range_fn)(size_t lo, size_t hi, int tid, void *ctx);

typedef struct {
    eok_range_fn fn;
    void *ctx;
    size_t lo, hi;
    int tid;
} eok_job;

/* CPU list for pinning, one copy shared by every translation unit (weak
 * definitions merge); eok_ncpus == 0 means "do not pin" */
__attribute__((weak)) int eok_cpus[EOK_MAX_THREADS];
__attribute__((weak)) int eok_ncpus;

#if defined(__linux__)
static inline int eok_pin_self(int cpu) {
    cpu_set_t s;
    CPU_ZERO(&s);
    CPU_SET(cpu, &s);
    return pthread_setaffinity_np(pthread_self(), sizeof s, &s);
}
#else
static inline int eok_pin_self(int cpu) { (void)cpu; return -1; }
#endif

/* Set the pinning list and pin the calling thread to its first entry.
 * Returns 0 on success, nonzero if pinning failed or is unsupported. */
static inline int eok_set_cpus(const int *cpus, int n) {
    if (n > EOK_MAX_THREADS) n = EOK_MAX_THREADS;
    for (int i = 0; i < n; i++) eok_cpus[i] = cpus[i];
    eok_ncpus = n;
    return n ? eok_pin_self(cpus[0]) : 0;
}

static inline int eok_cpu_of(int tid) {
    return eok_ncpus ? eok_cpus[tid % eok_ncpus] : -1;
}

static void *eok_trampoline(void *p) {
    eok_job *j = (eok_job *)p;
    if (eok_ncpus && j->tid > 0) eok_pin_self(eok_cpu_of(j->tid));
    j->fn(j->lo, j->hi, j->tid, j->ctx);
    return NULL;
}

/* Split [0, n) into `nt` contiguous chunks whose boundaries are multiples of
 * `grain` (so SIMD blocks or rows are never split), run them, and join. */
static inline void eok_parallel_for(size_t n, int nt, size_t grain,
                                    eok_range_fn fn, void *ctx) {
    if (grain == 0) grain = 1;
    if (nt <= 1 || n <= grain) {
        fn(0, n, 0, ctx);
        return;
    }
    if (nt > EOK_MAX_THREADS) nt = EOK_MAX_THREADS;
    pthread_t th[EOK_MAX_THREADS];
    eok_job jobs[EOK_MAX_THREADS];
    size_t units = (n + grain - 1) / grain;
    if ((size_t)nt > units) nt = (int)units;
    size_t base = units / (size_t)nt, extra = units % (size_t)nt, u = 0;
    jobs[0] = (eok_job){fn, ctx, 0, 0, 0};
    for (int t = 0; t < nt; t++) {
        size_t cnt = base + ((size_t)t < extra ? 1 : 0);
        size_t lo = u * grain, hi = (u + cnt) * grain;
        if (hi > n) hi = n;
        if (lo > n) lo = n;
        u += cnt;
        jobs[t] = (eok_job){fn, ctx, lo, hi, t};
        if (t > 0) pthread_create(&th[t], NULL, eok_trampoline, &jobs[t]);
    }
    eok_trampoline(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(th[t], NULL);
}

/* Run fn(tid, tid+1, tid, ctx) once on each of nt pinned threads. For loops
 * that must stay inside one thread (in-core ceilings, k-stream sweeps). */
static inline void eok_team(int nt, eok_range_fn fn, void *ctx) {
    if (nt < 1) nt = 1;
    if (nt > EOK_MAX_THREADS) nt = EOK_MAX_THREADS;
    pthread_t th[EOK_MAX_THREADS];
    eok_job jobs[EOK_MAX_THREADS];
    jobs[0] = (eok_job){fn, ctx, 0, 1, 0};
    for (int t = 1; t < nt; t++) {
        jobs[t] = (eok_job){fn, ctx, (size_t)t, (size_t)t + 1, t};
        pthread_create(&th[t], NULL, eok_trampoline, &jobs[t]);
    }
    eok_trampoline(&jobs[0]);
    for (int t = 1; t < nt; t++) pthread_join(th[t], NULL);
}

static inline double eok_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* parse "0,2,4-7" into cpus[]; returns the count */
static inline int eok_parse_cpus(const char *s, int *cpus, int max) {
    int n = 0;
    while (s && *s && n < max) {
        char *e;
        long a = strtol(s, &e, 10), b = a;
        if (e == s) break;
        if (*e == '-') { s = e + 1; b = strtol(s, &e, 10); }
        for (long c = a; c <= b && n < max; c++) cpus[n++] = (int)c;
        s = *e == ',' ? e + 1 : e;
        if (!*e) break;
    }
    return n;
}

#endif /* EOK_PAR_H */
