/* Tiny portable parallel-for over [0, n) with pthreads, thread pinning, and a
 * wall clock.
 *
 * Worker threads are persistent: created on first use, pinned, and woken per
 * call (spin for up to 200 us, then sleep on a condition variable), so a
 * kernel that dispatches many short passes (the unfused pipeline: 48 per
 * call) does not pay thread creation each time. While core performance
 * counters are open, calls fall back to threads created per call: the
 * counters use perf's `inherit`, which folds a thread's counts into the
 * parent only when that thread exits.
 *
 * On Linux, thread t is pinned to the t-th CPU of the list set with
 * eok_set_cpus(); the calling thread runs chunk 0 and is pinned to the first
 * CPU. macOS has no affinity API, so the list is ignored there. */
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
__attribute__((weak)) int eok_pin_gen;        /* bumped by eok_set_cpus: workers re-pin */
__attribute__((weak)) int eok_pool_off;       /* nonzero while core counters are open */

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
    __atomic_add_fetch(&eok_pin_gen, 1, __ATOMIC_RELEASE);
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

static inline double eok_now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

/* ---------------------------------------------------------- worker pool */
typedef struct {
    pthread_mutex_t mu;
    pthread_cond_t work, done;
    pthread_t th[EOK_MAX_THREADS];
    int nworkers;                 /* workers 1..nworkers exist */
    unsigned gen;                 /* job generation, bumped per call */
    int pending;                  /* workers that have not finished this generation */
    int sleepers;                 /* workers blocked on `work` */
    int njobs;
    eok_job jobs[EOK_MAX_THREADS];
} eok_pool_t;
__attribute__((weak)) eok_pool_t eok_pool = {PTHREAD_MUTEX_INITIALIZER, PTHREAD_COND_INITIALIZER,
                                             PTHREAD_COND_INITIALIZER, {0}, 0, 0, 0, 0, 0, {{0}}};

#define EOK_SPIN_S 200e-6

static inline void eok_relax(void) {
#if defined(__aarch64__)
    __asm__ volatile("yield" ::: "memory");
#elif defined(__x86_64__) || defined(__i386__)
    __asm__ volatile("pause" ::: "memory");
#endif
}

static void *eok_worker(void *p) {
    const int tid = (int)(size_t)p;
    unsigned seen = 0;
    int pinned = -1;
    for (;;) {
        unsigned g = __atomic_load_n(&eok_pool.gen, __ATOMIC_ACQUIRE);
        if (g == seen) {
            const double t0 = eok_now();
            while ((g = __atomic_load_n(&eok_pool.gen, __ATOMIC_ACQUIRE)) == seen && eok_now() - t0 < EOK_SPIN_S)
                eok_relax();
            if (g == seen) {
                pthread_mutex_lock(&eok_pool.mu);
                eok_pool.sleepers++;
                while ((g = eok_pool.gen) == seen) pthread_cond_wait(&eok_pool.work, &eok_pool.mu);
                eok_pool.sleepers--;
                pthread_mutex_unlock(&eok_pool.mu);
            }
        }
        seen = g;
        const int pg = __atomic_load_n(&eok_pin_gen, __ATOMIC_ACQUIRE);
        if (eok_ncpus && pinned != pg) { eok_pin_self(eok_cpu_of(tid)); pinned = pg; }
        if (tid < eok_pool.njobs) {
            eok_job *j = &eok_pool.jobs[tid];
            j->fn(j->lo, j->hi, j->tid, j->ctx);
        }
        if (__atomic_sub_fetch(&eok_pool.pending, 1, __ATOMIC_ACQ_REL) == 0) {
            pthread_mutex_lock(&eok_pool.mu);
            pthread_cond_signal(&eok_pool.done);
            pthread_mutex_unlock(&eok_pool.mu);
        }
    }
    return NULL;
}

/* run jobs[0..nt) with jobs[0] on the calling thread; returns after all */
static inline void eok_run(eok_job *jobs, int nt) {
    if (__atomic_load_n(&eok_pool_off, __ATOMIC_ACQUIRE)) {      /* counted runs */
        pthread_t th[EOK_MAX_THREADS];
        for (int t = 1; t < nt; t++) pthread_create(&th[t], NULL, eok_trampoline, &jobs[t]);
        eok_trampoline(&jobs[0]);
        for (int t = 1; t < nt; t++) pthread_join(th[t], NULL);
        return;
    }
    while (eok_pool.nworkers < nt - 1) {
        const int t = ++eok_pool.nworkers;
        pthread_create(&eok_pool.th[t], NULL, eok_worker, (void *)(size_t)t);
    }
    for (int t = 0; t < nt; t++) eok_pool.jobs[t] = jobs[t];
    eok_pool.njobs = nt;
    __atomic_store_n(&eok_pool.pending, eok_pool.nworkers, __ATOMIC_RELAXED);
    pthread_mutex_lock(&eok_pool.mu);
    __atomic_add_fetch(&eok_pool.gen, 1, __ATOMIC_RELEASE);
    if (eok_pool.sleepers) pthread_cond_broadcast(&eok_pool.work);
    pthread_mutex_unlock(&eok_pool.mu);
    eok_trampoline(&jobs[0]);
    const double t0 = eok_now();
    while (__atomic_load_n(&eok_pool.pending, __ATOMIC_ACQUIRE) && eok_now() - t0 < EOK_SPIN_S) eok_relax();
    if (__atomic_load_n(&eok_pool.pending, __ATOMIC_ACQUIRE)) {
        pthread_mutex_lock(&eok_pool.mu);
        while (__atomic_load_n(&eok_pool.pending, __ATOMIC_ACQUIRE)) pthread_cond_wait(&eok_pool.done, &eok_pool.mu);
        pthread_mutex_unlock(&eok_pool.mu);
    }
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
    eok_job jobs[EOK_MAX_THREADS];
    size_t units = (n + grain - 1) / grain;
    if ((size_t)nt > units) nt = (int)units;
    size_t base = units / (size_t)nt, extra = units % (size_t)nt, u = 0;
    for (int t = 0; t < nt; t++) {
        size_t cnt = base + ((size_t)t < extra ? 1 : 0);
        size_t lo = u * grain, hi = (u + cnt) * grain;
        if (hi > n) hi = n;
        if (lo > n) lo = n;
        u += cnt;
        jobs[t] = (eok_job){fn, ctx, lo, hi, t};
    }
    eok_run(jobs, nt);
}

/* Run fn(tid, tid+1, tid, ctx) once on each of nt pinned threads. For loops
 * that must stay inside one thread (in-core ceilings, k-stream sweeps). */
static inline void eok_team(int nt, eok_range_fn fn, void *ctx) {
    if (nt < 1) nt = 1;
    if (nt > EOK_MAX_THREADS) nt = EOK_MAX_THREADS;
    eok_job jobs[EOK_MAX_THREADS];
    for (int t = 0; t < nt; t++) jobs[t] = (eok_job){fn, ctx, (size_t)t, (size_t)t + 1, t};
    if (nt == 1) { fn(0, 1, 0, ctx); return; }
    eok_run(jobs, nt);
}

/* Allocation aligned to 2 MiB for buffers of 2 MiB or more, 64 bytes
 * otherwise, so every plane's offset within a cache line, a page and a huge
 * page is set by its index and pitch alone (plain malloc returns 16 mod 64,
 * which splits 64-byte visits across two lines). Free with free(). */
static inline void *eok_alloc(size_t n) {
    void *p = NULL;
    const size_t big = (size_t)2 << 20;
    if (posix_memalign(&p, n >= big ? big : 64, n ? n : 1)) return NULL;
    return p;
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
