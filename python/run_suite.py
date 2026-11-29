#!/usr/bin/env python3
"""Run the full measurement suite on one machine and save everything.

    python python/run_suite.py --data data/w2048 --cc clang [--energy auto]
        [--cpus 4-7 --label a76]  [--quick]

What it does, in order:
  1. system.json : CPU model, cores, governor, memory, compiler, kernel, ISA
  2. ceilings    : bandwidth (read/copy/triad) and peak FMA / int16 min-max /
                   divide, at 1 thread and all threads of the CPU set
  3. kernels     : every variant at 1 thread and all threads, with --check
  4. sweep       : K2 variants under synthetic cloud fractions 0..0.8
  5. radius      : K3 variants at r = 1, 3, 7, 15
Each benchmark is repeated until it has run for >= --min-seconds (default 20 s
on boards, so power meters see steady state). Power is sampled during every
benchmark when a source exists:
  rpi5         vcgencmd pmic_read_adc (sum of rail current x voltage)
  jetson       tegrastats POM_5V_IN (board input, mW)
  powermetrics macOS CPU+GPU+DRAM package estimate (needs sudo)
  none         timing only (VMs, boards without a sensor: see --meter)
Temperatures and throttle flags are logged before and after each benchmark;
throttled runs are flagged in the output, not silently kept.

--cpus restricts everything to a CPU list via taskset (Linux), for per-cluster
runs on big.LITTLE (RK3588S: 0-3 = A55, 4-7 = A76).
--meter W asks you to type the average watts from an external USB meter after
each run (Orange Pi 5 Pro has no on-board sensor).
"""
import argparse
import datetime as dt
import json
import os
import platform
import re
import shutil
import socket
import statistics
import subprocess
import sys
import threading
import time

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

K1 = ["auto", "simd_div", "simd_rcp", "auto_i16"]
K1Q = ["bsq", "bip4", "bip10"]
K2 = ["pm_qsort", "pm_insertion", "pm_select", "dm_net_auto", "dm_net_simd", "dm_net_i16",
      "fused_f32", "fused_i16", "unfused_f32", "unfused_i16"]
K3 = ["naive", "sep", "sepfused", "sat64"]
SWEEP = [0.0, 0.2, 0.4, 0.6, 0.8]
SWEEP_VARIANTS = ["pm_select", "pm_insertion", "dm_net_simd", "dm_net_i16"]
RADII = [1, 3, 7, 15]


def sh(cmd, check=False):
    try:
        return subprocess.run(cmd, shell=True, capture_output=True, text=True, check=check).stdout.strip()
    except Exception:
        return ""


# ---------------------------------------------------------------- system info
def cpu_list(spec):
    out = []
    for part in spec.split(","):
        if "-" in part:
            a, b = part.split("-")
            out += list(range(int(a), int(b) + 1))
        elif part:
            out.append(int(part))
    return out


def system_info(args, nthreads):
    info = {"host": socket.gethostname(), "time": dt.datetime.now().isoformat(timespec="seconds"),
            "machine": platform.machine(), "system": platform.system(), "kernel": platform.release(),
            "python": platform.python_version(), "cc": sh(f"{args.cc} --version | head -1"),
            "threads_used": nthreads, "cpus": args.cpus, "label": args.label}
    if platform.system() == "Linux":
        info["model"] = sh("tr -d '\\0' < /proc/device-tree/model 2>/dev/null") or \
            sh("grep -m1 'model name' /proc/cpuinfo | cut -d: -f2")
        info["lscpu"] = sh("lscpu")
        info["governor"] = sh("cat /sys/devices/system/cpu/cpu*/cpufreq/scaling_governor 2>/dev/null | sort | uniq -c")
        info["max_freq_khz"] = sh("cat /sys/devices/system/cpu/cpu*/cpufreq/cpuinfo_max_freq 2>/dev/null | sort | uniq -c")
        info["mem"] = sh("free -m | head -2")
    elif platform.system() == "Darwin":
        info["model"] = sh("sysctl -n machdep.cpu.brand_string")
        info["mem"] = sh("sysctl -n hw.memsize")
        info["perflevels"] = sh("sysctl hw.perflevel0 hw.perflevel1 2>/dev/null")
    return info


def temps():
    t = {}
    if shutil.which("vcgencmd"):
        t["soc_c"] = sh("vcgencmd measure_temp")
        t["throttled"] = sh("vcgencmd get_throttled")
    for z in sorted(os.listdir("/sys/class/thermal")) if os.path.isdir("/sys/class/thermal") else []:
        p = f"/sys/class/thermal/{z}/temp"
        if z.startswith("thermal_zone") and os.path.exists(p):
            try:
                t[z] = int(open(p).read()) / 1000
            except Exception:
                pass
    return t


def throttled(tb, ta):
    v = ta.get("throttled", "")
    m = re.search(r"0x([0-9a-fA-F]+)", v)
    return bool(m and int(m.group(1), 16) & 0xF)     # bits 0-3: happening now


# ---------------------------------------------------------------- power
class Sampler:
    """Background power sampler; mean watts over the sampled window."""

    def __init__(self, kind):
        self.kind, self.samples, self._stop = kind, [], threading.Event()
        self._th = None
        self._proc = None

    def _rpi5(self):
        while not self._stop.is_set():
            out = sh("vcgencmd pmic_read_adc")
            amps, volts = {}, {}
            for line in out.splitlines():
                m = re.match(r"\s*(\S+)_([AV]) \S+=([0-9.]+)", line)
                if m:
                    (amps if m.group(2) == "A" else volts)[m.group(1)] = float(m.group(3))
            w = sum(amps[k] * volts[k] for k in amps if k in volts)
            if w:
                self.samples.append((time.time(), w))
            time.sleep(0.25)

    def _jetson(self):
        self._proc = subprocess.Popen(["tegrastats", "--interval", "250"], stdout=subprocess.PIPE, text=True)
        for line in self._proc.stdout:
            if self._stop.is_set():
                break
            m = re.search(r"POM_5V_IN (\d+)/", line)
            if m:
                self.samples.append((time.time(), int(m.group(1)) / 1000))

    def _powermetrics(self):
        self._proc = subprocess.Popen(["sudo", "-n", "powermetrics", "-i", "250", "--samplers", "cpu_power"],
                                      stdout=subprocess.PIPE, text=True)
        for line in self._proc.stdout:
            if self._stop.is_set():
                break
            m = re.search(r"Combined Power \(CPU \+ GPU \+ ANE\): (\d+) mW", line)
            if m:
                self.samples.append((time.time(), int(m.group(1)) / 1000))

    def start(self):
        fn = {"rpi5": self._rpi5, "jetson": self._jetson, "powermetrics": self._powermetrics}.get(self.kind)
        if fn:
            self._th = threading.Thread(target=fn, daemon=True)
            self._th.start()
        return self

    def stop(self):
        self._stop.set()
        if self._proc:
            self._proc.terminate()
        if self._th:
            self._th.join(timeout=3)
        ws = [w for _, w in self.samples]
        return (statistics.mean(ws), len(ws)) if ws else (None, 0)


def detect_energy():
    if shutil.which("vcgencmd") and "EXT5V" in sh("vcgencmd pmic_read_adc EXT5V_V 2>&1"):
        return "rpi5"
    if shutil.which("tegrastats"):
        return "jetson"
    if platform.system() == "Darwin" and sh("sudo -n true && echo ok") == "ok":
        return "powermetrics"
    return "none"


def idle_power(kind, seconds=10):
    if kind == "none":
        return None
    s = Sampler(kind).start()
    time.sleep(seconds)
    w, _ = s.stop()
    return w


# ---------------------------------------------------------------- running
def taskset(args):
    return f"taskset -c {args.cpus} " if args.cpus and platform.system() == "Linux" else ""


def bench(args, out, extra, label, power_kind, idle_w):
    """Calibrate reps so the run lasts >= min_seconds, then measure."""
    b = os.path.join(HERE, "build", os.path.basename(args.cc.split()[0]), "bench")
    base = f"{taskset(args)}{b} --data {args.data} {extra}"
    probe = subprocess.run(base + " --reps 1 --warmup 1", shell=True, capture_output=True, text=True)
    if probe.returncode:
        rec = {"label": label, "cmd": extra, "error": probe.stderr.strip()[:300]}
        out.write(json.dumps(rec) + "\n"); out.flush()
        print("   ERROR", label, rec["error"][:120])
        return
    t1 = json.loads(probe.stdout)["t_med"]
    reps = max(args.min_reps, int(args.min_seconds / max(t1, 1e-4)) + 1)
    reps = min(reps, args.max_reps)
    tb = temps()
    s = Sampler(power_kind).start()
    r = subprocess.run(base + f" --reps {reps} --warmup 1", shell=True, capture_output=True, text=True)
    watts, nsamp = s.stop()
    ta = temps()
    if r.returncode:
        rec = {"label": label, "cmd": extra, "error": r.stderr.strip()[:300]}
    else:
        rec = json.loads(r.stdout)
        rec.update({"label": label, "cmd": extra, "power_source": power_kind, "watts_mean": watts,
                    "watts_idle": idle_w, "power_samples": nsamp, "temps_before": tb, "temps_after": ta,
                    "throttled": throttled(tb, ta)})
        if args.meter and power_kind == "none":
            rec["watts_mean"] = float(input(f"  average watts on meter for {label}: "))
            rec["power_source"] = "external_meter"
    out.write(json.dumps(rec) + "\n")
    out.flush()
    msg = rec.get("error") or f"{rec['t_med']*1000:9.2f} ms  x{reps}"
    if rec.get("watts_mean"):
        msg += f"  {rec['watts_mean']:.2f} W"
    if rec.get("throttled"):
        msg += "  THROTTLED"
    print(f"   {label:46s} {msg}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", default="data/w2048")
    ap.add_argument("--cc", default="cc")
    ap.add_argument("--cpus", default="", help="CPU list for taskset, e.g. 4-7")
    ap.add_argument("--label", default="all")
    ap.add_argument("--threads", type=int, default=0, help="default: number of CPUs in --cpus or all")
    ap.add_argument("--energy", default="auto", choices=["auto", "rpi5", "jetson", "powermetrics", "none"])
    ap.add_argument("--meter", action="store_true")
    ap.add_argument("--min-seconds", type=float, default=20.0)
    ap.add_argument("--min-reps", type=int, default=10)
    ap.add_argument("--max-reps", type=int, default=2000)
    ap.add_argument("--quick", action="store_true", help="1 thread count, short runs (smoke test)")
    ap.add_argument("--only", default="", help="comma list of sections: ceilings,k1,k1q,k2,sweep,k3")
    args = ap.parse_args()

    ncpu = len(cpu_list(args.cpus)) if args.cpus else os.cpu_count()
    nt = args.threads or ncpu
    if args.quick:
        args.min_seconds, args.min_reps = 1.0, 3
    kind = detect_energy() if args.energy == "auto" else args.energy
    refs = os.path.join(args.data, "refs")
    man = json.load(open(os.path.join(args.data, "manifest.json")))
    T, W = man["stack"]["T"], man["stack"]["W"]
    host = socket.gethostname().split(".")[0]
    stamp = dt.datetime.now().strftime("%Y%m%d-%H%M%S")
    cc = os.path.basename(args.cc.split()[0])
    rdir = os.path.join(HERE, "results", f"{host}-{args.label}-{cc}-{stamp}")
    os.makedirs(rdir, exist_ok=True)
    sysinfo = system_info(args, nt)
    sysinfo["power_source"] = kind
    print(f"results -> {rdir}\npower source: {kind}; threads: 1 and {nt}")
    idle_w = idle_power(kind)
    sysinfo["idle_watts"] = idle_w
    json.dump(sysinfo, open(os.path.join(rdir, "system.json"), "w"), indent=1)
    sections = set(args.only.split(",")) if args.only else {"ceilings", "k1", "k1q", "k2", "sweep", "k3"}
    tcounts = sorted({1, nt}) if not args.quick else [nt]

    if "ceilings" in sections:
        cb = os.path.join(HERE, "build", cc, "ceilings")
        with open(os.path.join(rdir, "ceilings.jsonl"), "w") as f:
            for t in tcounts:
                r = sh(f"{taskset(args)}{cb} --threads {t} --mb 256 --reps 10")
                f.write(r + "\n")
                print("  ceilings", t, "threads:", " ".join(
                    f"{json.loads(l)['test']}={list(json.loads(l).values())[-1]}" for l in r.splitlines()))

    with open(os.path.join(rdir, "bench.jsonl"), "w") as out:
        common = f"--T {T} --W {W}"
        for t in tcounts:
            if "k1" in sections:
                for v in K1:
                    bench(args, out, f"--kernel k1 --variant {v} --threads {t} --check {refs}/k1_tile.f32",
                          f"k1/{v}/t{t}", kind, idle_w)
            if "k1q" in sections:
                for v in K1Q:
                    bench(args, out, f"--kernel k1q --variant {v} --threads {t} --rows 2745 "
                          f"--check {refs}/k1q_rows2744.f32", f"k1q/{v}/t{t}", kind, idle_w)
            if "k2" in sections:
                for v in K2:
                    ref = "k2_q.f32" if v.endswith("i16") else "k2.f32"
                    bench(args, out, f"--kernel k2 --variant {v} --threads {t} {common} --check {refs}/{ref}",
                          f"k2/{v}/t{t}", kind, idle_w)
                bench(args, out, f"--kernel xpose --variant blocked --threads 1 {common}",
                      f"xpose/blocked/t1", kind, idle_w)
            if "k3" in sections:
                for r in RADII:
                    for v in K3:
                        bench(args, out, f"--kernel k3 --variant {v} --radius {r} --threads {t} {common} "
                              f"--check {refs}/k3_r{r}.f32", f"k3/{v}/r{r}/t{t}", kind, idle_w)
        if "sweep" in sections:
            for f_ in SWEEP:
                for v in SWEEP_VARIANTS:
                    bench(args, out, f"--kernel k2 --variant {v} --threads {nt} {common} --sweep {f_}",
                          f"sweep/{v}/f{f_}", kind, idle_w)
    print("done:", rdir)


if __name__ == "__main__":
    main()
