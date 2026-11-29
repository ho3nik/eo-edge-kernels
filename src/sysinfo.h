/* Run-control helpers for the benchmark harness (Linux; stubs elsewhere):
 *
 *   eok_sys_static_json  page size, THP mode, kernel, CPU parts, governors
 *   eok_snap_take        cpufreq time_in_state + temperatures at one instant
 *   eok_snap_json        what changed between two snapshots: time-weighted mean
 *                        frequency and the share of time at the most-used
 *                        frequency per policy (throttle detection), max temp
 *   eok_pmu_*            hardware counters through perf_event_open: core events
 *                        by sysfs name, resolved against the PMU that owns the
 *                        pinned CPU (so big.LITTLE picks the right one), plus
 *                        uncore events written "pmu/event" (e.g. the RK3588
 *                        DRAM counter rockchip_ddr/read-bytes)
 */
#ifndef EOK_SYSINFO_H
#define EOK_SYSINFO_H

#include <stdint.h>
#include <stdio.h>

#define EOK_MAX_POL 8
#define EOK_MAX_FREQ 64

typedef struct {
    int npol;
    int pol_cpu[EOK_MAX_POL];                 /* first CPU of each policy seen */
    int nf[EOK_MAX_POL];
    long khz[EOK_MAX_POL][EOK_MAX_FREQ];
    long long t10ms[EOK_MAX_POL][EOK_MAX_FREQ];
    int max_mc;                               /* hottest thermal zone, milli-degC */
    double wall;
} eok_snap;

void eok_sys_static_json(FILE *f);
void eok_snap_take(eok_snap *s, const int *cpus, int n);
void eok_snap_json(FILE *f, const eok_snap *a, const eok_snap *b);

#define EOK_MAX_EV 12
typedef struct {
    int n;
    int fd[EOK_MAX_EV];
    char name[EOK_MAX_EV][48];
    double scale[EOK_MAX_EV];
    uint64_t val[EOK_MAX_EV];
    uint64_t enabled[EOK_MAX_EV], running[EOK_MAX_EV];
    int core;                                 /* core (per-thread, inherited) events open */
    char err[160];
} eok_pmu;

/* list: comma-separated sysfs event names ("cpu_cycles,br_mis_pred_retired"),
 * "raw:0x22" codes, or "pmu/event" uncore events. Events that cannot be opened
 * are skipped and named in err. Counting follows threads created afterwards, so
 * while core events are open the worker pool is bypassed (see par.h). */
int eok_pmu_open(eok_pmu *p, const char *list, int cpu);
void eok_pmu_start(eok_pmu *p);
void eok_pmu_stop(eok_pmu *p);
void eok_pmu_json(FILE *f, const eok_pmu *p);
void eok_pmu_close(eok_pmu *p);

#endif
