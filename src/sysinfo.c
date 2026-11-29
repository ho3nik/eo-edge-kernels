/* See sysinfo.h. Linux-only reads of /proc and /sys; other systems get stubs
 * that report nothing. */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include "sysinfo.h"

#include <dirent.h>
#include <errno.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "par.h"

static int read_line(const char *path, char *buf, size_t n) {
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    if (!fgets(buf, (int)n, f)) { fclose(f); return -1; }
    fclose(f);
    buf[strcspn(buf, "\n")] = 0;
    return 0;
}

static long read_long(const char *path) {
    char b[64];
    return read_line(path, b, sizeof b) ? -1 : strtol(b, NULL, 10);
}

static void json_str(FILE *f, const char *s) {
    fputc('"', f);
    for (; *s; s++) {
        if (*s == '"' || *s == '\\') fputc('\\', f);
        if ((unsigned char)*s >= 0x20) fputc(*s, f);
    }
    fputc('"', f);
}

/* ------------------------------------------------------------------ static */
void eok_sys_static_json(FILE *f) {
    char b[512], p[PATH_MAX];
    fprintf(f, "{\"page_size\":%ld", sysconf(_SC_PAGESIZE));
    fprintf(f, ",\"thp\":");
    if (read_line("/sys/kernel/mm/transparent_hugepage/enabled", b, sizeof b)) fprintf(f, "null");
    else json_str(f, b);
    fprintf(f, ",\"kernel\":");
    if (read_line("/proc/sys/kernel/osrelease", b, sizeof b)) fprintf(f, "null");
    else json_str(f, b);
    /* CPU parts (arm64 "CPU part", x86 "model name"), per logical CPU */
    fprintf(f, ",\"cpus\":[");
    FILE *ci = fopen("/proc/cpuinfo", "r");
    int cpu = -1, first = 1;
    char part[128] = "";
    if (ci) {
        while (fgets(b, sizeof b, ci)) {
            char *v = strchr(b, ':');
            if (!v) continue;
            v++;
            while (*v == ' ' || *v == '\t') v++;
            v[strcspn(v, "\n")] = 0;
            if (!strncmp(b, "processor", 9)) cpu = atoi(v);
            else if (!strncmp(b, "CPU part", 8) || !strncmp(b, "model name", 10)) {
                snprintf(part, sizeof part, "%s", v);
                if (cpu < 0) continue;
                char gov[64] = "", path[160];
                snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cpufreq/scaling_governor", cpu);
                read_line(path, gov, sizeof gov);
                snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cpufreq/scaling_min_freq", cpu);
                long mn = read_long(path);
                snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cpufreq/scaling_max_freq", cpu);
                long mx = read_long(path);
                snprintf(path, sizeof path, "/sys/devices/system/cpu/cpu%d/cpufreq/cpuinfo_max_freq", cpu);
                long hw = read_long(path);
                fprintf(f, "%s{\"cpu\":%d,\"part\":", first ? "" : ",", cpu);
                json_str(f, part);
                fprintf(f, ",\"governor\":");
                json_str(f, gov);
                fprintf(f, ",\"min_khz\":%ld,\"max_khz\":%ld,\"hw_max_khz\":%ld}", mn, mx, hw);
                first = 0;
            }
        }
        fclose(ci);
    }
    fprintf(f, "]");
    /* devfreq devices (the RK3588 DRAM controller is "dmc") */
    fprintf(f, ",\"devfreq\":[");
    DIR *d = opendir("/sys/class/devfreq");
    first = 1;
    if (d) {
        struct dirent *e;
        while ((e = readdir(d))) {
            if (e->d_name[0] == '.') continue;
            char gov[64] = "";
            snprintf(p, sizeof p, "/sys/class/devfreq/%s/governor", e->d_name);
            read_line(p, gov, sizeof gov);
            snprintf(p, sizeof p, "/sys/class/devfreq/%s/cur_freq", e->d_name);
            long cur = read_long(p);
            snprintf(p, sizeof p, "/sys/class/devfreq/%s/min_freq", e->d_name);
            long mn = read_long(p);
            snprintf(p, sizeof p, "/sys/class/devfreq/%s/max_freq", e->d_name);
            long mx = read_long(p);
            fprintf(f, "%s{\"name\":", first ? "" : ",");
            json_str(f, e->d_name);
            fprintf(f, ",\"governor\":");
            json_str(f, gov);
            fprintf(f, ",\"cur_hz\":%ld,\"min_hz\":%ld,\"max_hz\":%ld}", cur, mn, mx);
            first = 0;
        }
        closedir(d);
    }
    fprintf(f, "]}");
}

/* --------------------------------------------------------------- snapshots */
static int policy_of(int cpu, char *out, size_t n) {
    char link[160];
    snprintf(link, sizeof link, "/sys/devices/system/cpu/cpu%d/cpufreq", cpu);
    char *r = realpath(link, NULL);
    if (!r) return -1;
    snprintf(out, n, "%s", r);
    free(r);
    return 0;
}

void eok_snap_take(eok_snap *s, const int *cpus, int n) {
    memset(s, 0, sizeof *s);
    char seen[EOK_MAX_POL][PATH_MAX];
    int all[EOK_MAX_THREADS];
    if (n == 0) {                       /* unpinned: look at every online CPU */
        long nc = sysconf(_SC_NPROCESSORS_ONLN);
        n = (int)(nc > EOK_MAX_THREADS ? EOK_MAX_THREADS : nc);
        for (int i = 0; i < n; i++) all[i] = i;
        cpus = all;
    }
    for (int i = 0; i < n && s->npol < EOK_MAX_POL; i++) {
        char pol[PATH_MAX];
        if (policy_of(cpus[i], pol, sizeof pol)) continue;
        int dup = 0;
        for (int k = 0; k < s->npol; k++) dup |= !strcmp(seen[k], pol);
        if (dup) continue;
        char path[PATH_MAX + 32];
        snprintf(path, sizeof path, "%s/stats/time_in_state", pol);
        FILE *f = fopen(path, "r");
        if (!f) continue;
        int k = s->npol;
        snprintf(seen[k], sizeof seen[k], "%s", pol);
        s->pol_cpu[k] = cpus[i];
        long khz;
        long long t;
        while (s->nf[k] < EOK_MAX_FREQ && fscanf(f, "%ld %lld", &khz, &t) == 2) {
            s->khz[k][s->nf[k]] = khz;
            s->t10ms[k][s->nf[k]] = t;
            s->nf[k]++;
        }
        fclose(f);
        s->npol++;
    }
    s->max_mc = -1;
    for (int z = 0; z < 32; z++) {
        char path[96];
        snprintf(path, sizeof path, "/sys/class/thermal/thermal_zone%d/temp", z);
        long v = read_long(path);
        if (v > s->max_mc) s->max_mc = (int)v;
    }
    s->wall = eok_now();
}

void eok_snap_json(FILE *f, const eok_snap *a, const eok_snap *b) {
    fprintf(f, "{\"freq\":[");
    for (int k = 0; k < b->npol; k++) {
        int ka = -1;
        for (int j = 0; j < a->npol; j++) if (a->pol_cpu[j] == b->pol_cpu[k]) ka = j;
        double tot = 0, wsum = 0, top = 0;
        long topk = 0;
        for (int q = 0; q < b->nf[k]; q++) {
            long long d = b->t10ms[k][q];
            if (ka >= 0)
                for (int r = 0; r < a->nf[ka]; r++)
                    if (a->khz[ka][r] == b->khz[k][q]) d -= a->t10ms[ka][r];
            if (d < 0) d = 0;
            tot += (double)d;
            wsum += (double)d * (double)b->khz[k][q];
            if ((double)d > top) { top = (double)d; topk = b->khz[k][q]; }
        }
        fprintf(f, "%s{\"cpu\":%d,\"seconds\":%.2f,\"mean_mhz\":%.1f,\"top_mhz\":%.1f,\"top_share\":%.4f}",
                k ? "," : "", b->pol_cpu[k], tot / 100.0, tot > 0 ? wsum / tot / 1000.0 : 0.0,
                topk / 1000.0, tot > 0 ? top / tot : 0.0);
    }
    fprintf(f, "],\"temp_c\":[%.1f,%.1f],\"wall_s\":%.3f}", a->max_mc / 1000.0, b->max_mc / 1000.0,
            b->wall - a->wall);
}

/* -------------------------------------------------------------------- PMU */
#if defined(__linux__)
#include <linux/perf_event.h>
#include <sys/ioctl.h>
#include <sys/syscall.h>

static long perf_open(struct perf_event_attr *a, pid_t pid, int cpu) {
    return syscall(__NR_perf_event_open, a, pid, cpu, -1, 0);
}

static int list_has(const char *list, int cpu) {
    int c[256];
    int n = eok_parse_cpus(list, c, 256);
    for (int i = 0; i < n; i++) if (c[i] == cpu) return 1;
    return 0;
}

/* the PMU owning `cpu`: one with a "cpus" file listing it (arm64), else "cpu"
 * (x86), else none */
static int core_pmu(int cpu, char *dir, size_t n) {
    DIR *d = opendir("/sys/bus/event_source/devices");
    if (!d) return -1;
    struct dirent *e;
    int found = -1;
    char path[PATH_MAX], b[256];
    while ((e = readdir(d))) {
        if (e->d_name[0] == '.') continue;
        snprintf(path, sizeof path, "/sys/bus/event_source/devices/%s/cpus", e->d_name);
        if (!read_line(path, b, sizeof b) && list_has(b, cpu < 0 ? 0 : cpu)) {
            snprintf(dir, n, "/sys/bus/event_source/devices/%s", e->d_name);
            found = 0;
            break;
        }
    }
    closedir(d);
    if (found && !access("/sys/bus/event_source/devices/cpu/type", R_OK)) {
        snprintf(dir, n, "/sys/bus/event_source/devices/cpu");
        found = 0;
    }
    return found;
}

/* "event=0x11,umask=0x2" against format/<field> = "config:0-15" etc. */
static int encode(const char *pmudir, const char *spec, uint64_t cfg[3]) {
    char buf[256];
    snprintf(buf, sizeof buf, "%s", spec);
    cfg[0] = cfg[1] = cfg[2] = 0;
    for (char *tok = strtok(buf, ","); tok; tok = strtok(NULL, ",")) {
        char *eq = strchr(tok, '=');
        uint64_t val = 1;
        if (eq) { *eq = 0; val = strtoull(eq + 1, NULL, 0); }
        char path[PATH_MAX + 128], fmt[128];
        snprintf(path, sizeof path, "%s/format/%s", pmudir, tok);
        if (read_line(path, fmt, sizeof fmt)) return -1;
        int which = !strncmp(fmt, "config2", 7) ? 2 : !strncmp(fmt, "config1", 7) ? 1 : 0;
        char *c = strchr(fmt, ':');
        if (!c) return -1;
        int lo = atoi(c + 1), hi = lo;
        char *dash = strchr(c, '-');
        if (dash) hi = atoi(dash + 1);
        uint64_t mask = hi - lo >= 63 ? ~0ULL : ((1ULL << (hi - lo + 1)) - 1);
        cfg[which] |= (val & mask) << lo;
    }
    return 0;
}

int eok_pmu_open(eok_pmu *p, const char *list, int cpu) {
    memset(p, 0, sizeof *p);
    if (!list || !*list) return 0;
    char buf[1024];
    snprintf(buf, sizeof buf, "%s", list);
    char core[PATH_MAX] = "";
    int have_core = core_pmu(cpu, core, sizeof core) == 0;
    char *save = NULL;
    for (char *tok = strtok_r(buf, ",", &save); tok && p->n < EOK_MAX_EV; tok = strtok_r(NULL, ",", &save)) {
        struct perf_event_attr a;
        memset(&a, 0, sizeof a);
        a.size = sizeof a;
        a.disabled = 1;
        a.read_format = PERF_FORMAT_TOTAL_TIME_ENABLED | PERF_FORMAT_TOTAL_TIME_RUNNING;
        pid_t pid = 0;
        int ocpu = -1, ok = 0;
        double scale = 1.0;
        char *slash = strchr(tok, '/');
        if (slash) {                                         /* uncore pmu/event */
            char pmudir[PATH_MAX], path[PATH_MAX + 128], spec[256], mask[64];
            *slash = 0;
            snprintf(pmudir, sizeof pmudir, "/sys/bus/event_source/devices/%s", tok);
            snprintf(path, sizeof path, "%s/type", pmudir);
            long type = read_long(path);
            snprintf(path, sizeof path, "%s/events/%s", pmudir, slash + 1);
            uint64_t cfg[3];
            if (type >= 0 && !read_line(path, spec, sizeof spec) && !encode(pmudir, spec, cfg)) {
                a.type = (uint32_t)type;
                a.config = cfg[0]; a.config1 = cfg[1]; a.config2 = cfg[2];
                snprintf(path, sizeof path, "%s/cpumask", pmudir);
                ocpu = read_line(path, mask, sizeof mask) ? 0 : atoi(mask);
                pid = -1;
                snprintf(path, sizeof path, "%s/events/%s.scale", pmudir, slash + 1);
                char sc[64];
                if (!read_line(path, sc, sizeof sc)) scale = strtod(sc, NULL);
                ok = 1;
            }
            *slash = '/';
        } else {
            a.inherit = 1;
            a.exclude_kernel = 1;
            a.exclude_hv = 1;
            if (!strncmp(tok, "raw:", 4)) {
                a.type = PERF_TYPE_RAW;
                if (have_core) {
                    char path[PATH_MAX + 128];
                    snprintf(path, sizeof path, "%s/type", core);
                    long t = read_long(path);
                    if (t >= 0) a.type = (uint32_t)t;
                }
                a.config = strtoull(tok + 4, NULL, 0);
                ok = 1;
            } else {
                char path[PATH_MAX + 128], spec[256];
                snprintf(path, sizeof path, "%s/events/%s", core, tok);
                uint64_t cfg[3];
                if (have_core && !read_line(path, spec, sizeof spec) && !encode(core, spec, cfg)) {
                    snprintf(path, sizeof path, "%s/type", core);
                    a.type = (uint32_t)read_long(path);
                    a.config = cfg[0]; a.config1 = cfg[1]; a.config2 = cfg[2];
                    ok = 1;
                } else if (!strcmp(tok, "cpu_cycles") || !strcmp(tok, "cycles")) {
                    a.type = PERF_TYPE_HARDWARE; a.config = PERF_COUNT_HW_CPU_CYCLES; ok = 1;
                } else if (!strcmp(tok, "inst_retired") || !strcmp(tok, "instructions")) {
                    a.type = PERF_TYPE_HARDWARE; a.config = PERF_COUNT_HW_INSTRUCTIONS; ok = 1;
                } else if (!strcmp(tok, "branch-misses")) {
                    a.type = PERF_TYPE_HARDWARE; a.config = PERF_COUNT_HW_BRANCH_MISSES; ok = 1;
                } else if (!strcmp(tok, "branches")) {
                    a.type = PERF_TYPE_HARDWARE; a.config = PERF_COUNT_HW_BRANCH_INSTRUCTIONS; ok = 1;
                }
            }
        }
        long fd = ok ? perf_open(&a, pid, ocpu) : -1;
        if (fd < 0) {
            size_t l = strlen(p->err);
            snprintf(p->err + l, sizeof p->err - l, "%s%s(%s)", l ? " " : "", tok,
                     ok ? strerror(errno) : "unknown");
            continue;
        }
        p->fd[p->n] = (int)fd;
        p->scale[p->n] = scale;
        if (!slash) p->core = 1;
        snprintf(p->name[p->n], sizeof p->name[p->n], "%s", tok);
        p->n++;
    }
    if (p->core) __atomic_add_fetch(&eok_pool_off, 1, __ATOMIC_RELEASE);
    return p->n;
}

void eok_pmu_start(eok_pmu *p) {
    for (int i = 0; i < p->n; i++) {
        ioctl(p->fd[i], PERF_EVENT_IOC_RESET, 0);
        ioctl(p->fd[i], PERF_EVENT_IOC_ENABLE, 0);
    }
}

void eok_pmu_stop(eok_pmu *p) {
    for (int i = 0; i < p->n; i++) ioctl(p->fd[i], PERF_EVENT_IOC_DISABLE, 0);
    for (int i = 0; i < p->n; i++) {
        uint64_t v[3] = {0, 0, 0};
        if (read(p->fd[i], v, sizeof v) != (ssize_t)sizeof v) v[0] = v[1] = v[2] = 0;
        p->val[i] = v[0];
        p->enabled[i] = v[1];
        p->running[i] = v[2];
    }
}

void eok_pmu_close(eok_pmu *p) {
    for (int i = 0; i < p->n; i++) close(p->fd[i]);
    if (p->core) __atomic_sub_fetch(&eok_pool_off, 1, __ATOMIC_RELEASE);
    p->core = 0;
    p->n = 0;
}
#else
int eok_pmu_open(eok_pmu *p, const char *list, int cpu) {
    (void)cpu;
    memset(p, 0, sizeof *p);
    if (list && *list) snprintf(p->err, sizeof p->err, "no perf_event_open on this OS");
    return 0;
}
void eok_pmu_start(eok_pmu *p) { (void)p; }
void eok_pmu_stop(eok_pmu *p) { (void)p; }
void eok_pmu_close(eok_pmu *p) { (void)p; }
#endif

void eok_pmu_json(FILE *f, const eok_pmu *p) {
    fprintf(f, "{");
    for (int i = 0; i < p->n; i++) {
        double v = (double)p->val[i];
        if (p->running[i] && p->running[i] < p->enabled[i])
            v *= (double)p->enabled[i] / (double)p->running[i];      /* multiplexed */
        fprintf(f, "%s\"%s\":%.6g", i ? "," : "", p->name[i], v * p->scale[i]);
    }
    if (p->err[0]) {
        fprintf(f, "%s\"_unavailable\":", p->n ? "," : "");
        json_str(f, p->err);
    }
    fprintf(f, "}");
}
